"""Contrail inputs, basic archive comparison and offline advanced cache aggregation."""

from collections import Counter
import calendar
from datetime import date
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import config as C
from qaei.T1_mission import run as mission_run
from qaei.T2_atmos import calc_waypoints


def ef_to_co2e(EF_J):
    """Convert signed energy forcing (J) to CO2 equivalent (kg), GWP100 convention."""
    ef = np.asarray(EF_J, dtype=float)
    if not np.isfinite(ef).all():
        raise ValueError("EF must be finite; failed simulations are not zero forcing")
    value = ef*C.CONTRAIL_EFFICACY/(C.AGWP100_CO2_W_M2_YR_KG*C.CLIMATE_EARTH_AREA_M2*C.SECONDS_PER_CLIMATE_YEAR)
    return float(value) if value.ndim == 0 else value


def load_contrail_npz(data_dir, name):
    """Return 365 finite EF values (J/flight), dates, distance km and (lon,lat) degree waypoints."""
    ef, times = [], []
    distance, waypoints = None, None
    for month in range(1, 13):
        path = Path(data_dir)/"QAEI_Contrails"/f"{name}_{month:02}.npz"
        with np.load(path, allow_pickle=False) as archive:
            e, t = archive["ef"].astype(float), archive["time"]
            d, w = float(archive["distance_in_km"]), archive["waypoints"]
            if e.ndim != 1 or e.shape != t.shape or not np.isfinite(e).all() or np.isnat(t).any():
                raise ValueError(f"Invalid EF/time values in {path}")
            if distance is not None and not math.isclose(distance, d, rel_tol=1e-8):
                raise ValueError("Archive distances differ between months")
            distance, waypoints = d, w
            ef.append(e)
            times.append(t)
    ef, times = np.concatenate(ef), np.concatenate(times)
    if len(ef) != 365 or len(np.unique(times.astype('datetime64[D]'))) != 365:
        raise ValueError("Expected 365 distinct daily archive values")
    return ef, times, distance, waypoints


def contrail_stats(ef, distance_km, n_flights=730):
    """Return annual signed EF J, CO2e kg, mean J/km and warming/cooling/zero percentages."""
    ef = np.asarray(ef, dtype=float)
    if ef.ndim != 1 or not ef.size or not np.isfinite(ef).all() or distance_km <= 0 or n_flights <= 0:
        raise ValueError("Finite nonempty EF vector and positive distance/flight count required")
    annual = float(ef.mean()*n_flights)
    return dict(EF_annual_J=annual, CO2e_kg=ef_to_co2e(annual),
                mean_EF_J_per_km=float(ef.mean()/distance_km),
                warming_pct=float(100*np.mean(ef > 0)), cooling_pct=float(100*np.mean(ef < 0)),
                zero_pct=float(100*np.mean(ef == 0)))


def basic(data_dir, cfg, scen):
    """Return basic annual archive statistics, monthly J/km and stated SAF EF scaling."""
    ef, times, distance, _ = load_contrail_npz(data_dir, cfg["data_name"])
    factor = C.SAF_CONTRAIL_EF_FACTOR if scen["nvpm_number_factor"] == 0.5 else 1.0
    ef = ef*factor
    result = contrail_stats(ef, distance, cfg["flights_per_year"])
    months = times.astype("datetime64[M]").astype(int) % 12 + 1
    result["monthly_EF_J_per_km"] = [float(ef[months == m].mean()/distance) for m in range(1, 13)]
    return result


def flight_arrays(cfg, scen, date, direction, dep_time_utc=C.CONTRAIL_DEPARTURE_UTC):
    """Return SI aircraft arrays and degree coordinates, including exact mission endpoints.

    T1 scenario EIs are already adjusted. Fuel flow is aircraft-total kg/s,
    mass kg, speed m/s, altitude m, particle EI #/kg, UTC times datetime64[ns].
    """
    if direction not in ("outbound", "return"):
        raise ValueError("direction must be outbound or return")
    mission = mission_run(cfg, scen)
    n = math.ceil(mission.t_s/C.CONTRAIL_WAYPOINT_SECONDS)+1
    seconds = np.linspace(0, mission.t_s, n)
    start, end = cfg["origin"], cfg["destination"]
    if direction == "return":
        start, end = end, start
    lat, lon = calc_waypoints(start, end, n)
    start_time = np.datetime64(f"{date}T{dep_time_utc}", "ns")
    arrays = dict(longitude=lon, latitude=lat,
                  time=start_time+np.rint(seconds*1e9).astype("timedelta64[ns]"),
                  altitude=np.full(n, mission.h_m), true_airspeed=np.full(n, mission.V_m_s),
                  aircraft_mass=mission.mass_final_kg+mission.per_flight["fuel"]*(1-seconds/mission.t_s),
                  fuel_flow=np.full(n, mission.ff_total_kg_s),
                  engine_efficiency=np.full(n, cfg["eta"]),
                  ei_h2o=np.full(n, C.H2O_EI_KG_KG),
                  q_fuel=np.full(n, cfg["lhv_j_kg"]),
                  nvpm_ei_n=np.full(n, mission.emission_indices["EI_n"]))
    return arrays


def prep_pycontrails_input(cfg, scen, date, direction, dep_time_utc=C.CONTRAIL_DEPARTURE_UTC):
    """Build a pyContrails Flight from T1; inputs/outputs have flight_arrays' SI units."""
    from pycontrails import Flight
    return Flight(data=flight_arrays(cfg, scen, date, direction, dep_time_utc),
                  attrs=dict(aircraft_type=cfg["icao_type"], wingspan=cfg["wingspan_m"],
                             n_engine=cfg["engine"]["n_eng"], flight_id=f"{date}_{direction}"))


def cache_signature(cfg, scen, settings):
    """Return a stable SHA256 of physical inputs and settings (SI/explicit settings units)."""
    payload = json.dumps(dict(cfg=cfg, scen=scen, settings=settings), sort_keys=True, allow_nan=False)
    return hashlib.sha256(payload.encode()).hexdigest()


def load_annual_sample(path, cfg):
    """Rebuild weighted annual contrail metrics from the bundled, paired CoCiP results."""
    bundle = json.loads(Path(path).read_text(encoding="utf-8"))
    settings = bundle["settings"]
    signatures = {name: cache_signature(cfg, scenario, settings) for name, scenario in C.SCENARIOS.items()}
    if (bundle["status"] != "sample_complete" or bundle["inputs"] != json.loads(json.dumps(cfg))
            or bundle["signatures"] != signatures or bundle["year"] != C.CONTRAIL_YEAR
            or bundle["departure_utc"] != settings["departure_utc"]
            or settings["departure_utc"] != C.CONTRAIL_DEPARTURE_UTC
            or bundle["cruise_altitude_ft"] != cfg["cruise_alt_ft"]
            or bundle["annual_flights_per_fuel"] != cfg["flights_per_year"]):
        raise ValueError(f"Completed CoCiP sample does not match the assessment configuration: {path}")

    dates = [date.fromisoformat(day) for day in bundle["sample_dates"]]
    if (len(dates) != len(set(dates)) or any(day.year != bundle["year"] for day in dates)
            or Counter(day.month for day in dates) != {month: 2 for month in range(1, 13)}):
        raise ValueError(f"Expected two distinct sample dates in each month: {path}")
    weights = {day.isoformat(): calendar.monthrange(day.year, day.month)[1] / 2 for day in dates}
    expected = {(day, direction, scenario) for day in weights
                for direction in ("outbound", "return") for scenario in C.SCENARIOS}
    values = {(row["date"], row["direction"], row["scenario"]): float(row["EF_J"])
              for row in bundle["flights"]}
    if (len(bundle["flights"]) != len(expected) or bundle["completed_simulations"] != len(expected)
            or values.keys() != expected or not all(math.isfinite(ef) for ef in values.values())):
        raise ValueError(f"CoCiP sample must contain one finite result for each expected flight: {path}")

    result = {}
    annual_flights = cfg["flights_per_year"]
    for scenario in C.SCENARIOS:
        flights = [(ef, weights[day]) for (day, _, name), ef in values.items() if name == scenario]
        total = math.fsum(ef * weight for ef, weight in flights)
        if not math.isclose(total, bundle["annual_estimate"][scenario]["estimate_EF_J"], abs_tol=1e-3):
            raise ValueError(f"CoCiP sample forcing does not reproduce the saved {scenario} estimate: {path}")
        result[scenario] = dict(
            EF_annual_J=total, CO2e_kg=ef_to_co2e(total),
            warming_pct=100 * sum(weight for ef, weight in flights if ef > 0) / annual_flights,
            cooling_pct=100 * sum(weight for ef, weight in flights if ef < 0) / annual_flights,
            zero_pct=100 * sum(weight for ef, weight in flights if ef == 0) / annual_flights,
        )

    low, high = bundle["SAF_minus_BAU"]["approximate_95pct_interval_EF_J"]
    delta = result["SAF"]["EF_annual_J"] - result["BAU"]["EF_annual_J"]
    if not all(math.isfinite(bound) for bound in (low, high)) or not low <= delta <= high:
        raise ValueError(f"Invalid paired CoCiP sampling interval: {path}")
    return result, (ef_to_co2e(low) / 1000, ef_to_co2e(high) / 1000)


def advanced(cache_dir, *, expected_jobs=None):
    """Read completed cache JSON only; sum per-flight J once, without annualising partial pilots.

    expected_jobs is an optional list of job IDs; missing/failed requested jobs
    raise, and outputs include completed-flight count and signed CO2e kg.
    """
    root = Path(cache_dir)
    records = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(root.glob("*.json"))]
    records = [r for r in records if "job_id" in r]
    if expected_jobs is None:
        records = [r for r in records if r.get("settings", {}).get("dt_min", C.CONTRAIL_DT_MIN) == C.CONTRAIL_DT_MIN
                   and r.get("settings", {}).get("humidity_rhi_adj", 0.95) == 0.95]
    if expected_jobs is not None:
        found = {r["job_id"]: r for r in records}
        missing = set(expected_jobs)-found.keys()
        if missing:
            raise ValueError(f"Missing cached jobs: {sorted(missing)}")
        records = [found[j] for j in expected_jobs]
    if not records or any(r["status"] != "complete" for r in records):
        raise ValueError("No complete cache or requested jobs failed/incomplete")
    result = {}
    for scenario in sorted({r["scenario"] for r in records}):
        jobs = [r for r in records if r["scenario"] == scenario]
        ef = np.array([r["EF_J"] for r in jobs], dtype=float)
        if not np.isfinite(ef).all():
            raise ValueError("Nonfinite cached forcing")
        result[scenario] = dict(flights=len(jobs), EF_total_J=float(ef.sum()),
                                CO2e_total_kg=ef_to_co2e(float(ef.sum())),
                                warming_pct=float(100*np.mean(ef > 0)),
                                cooling_pct=float(100*np.mean(ef < 0)), zero_pct=float(100*np.mean(ef == 0)))
    return result
