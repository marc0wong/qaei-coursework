"""Tutorial 1: pure mission and emissions calculations. Internal masses are kg."""

from dataclasses import asdict, dataclass
import math

import numpy as np

import config as C


def _positive(value, name):
    """Validate a finite positive scalar, preserving the caller's units."""
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")


def dms_to_deg(d, m, s, hemi) -> float:
    """Convert nonnegative degrees, arcminutes, arcseconds and N/S/E/W to degrees."""
    hemi = hemi.upper()
    limit = 90 if hemi in ("N", "S") else 180
    if (hemi not in ("N", "S", "E", "W") or
            not all(math.isfinite(x) for x in (d, m, s)) or
            not 0 <= d <= limit or not 0 <= m < 60 or not 0 <= s < 60 or
            (d == limit and (m or s))):
        raise ValueError("Invalid DMS coordinate or hemisphere")
    return (d + m/60 + s/3600) * (-1 if hemi in ("S", "W") else 1)


def isa(h_m) -> tuple[float, float]:
    """Return ISA temperature (K), pressure (Pa) for altitude 0–20,000 m."""
    if not math.isfinite(h_m) or not 0 <= h_m <= 20000:
        raise ValueError("ISA altitude must be within 0–20,000 m")
    if h_m <= C.TROPOPAUSE_M:
        temperature = C.SEA_LEVEL_T_K - C.LAPSE_RATE_K_M * h_m
        pressure = C.SEA_LEVEL_P_PA * (temperature / C.SEA_LEVEL_T_K) ** (
            C.G_M_S2 / (C.R_AIR_J_KG_K * C.LAPSE_RATE_K_M))
    else:
        temperature = C.TROPOPAUSE_T_K
        pressure = C.TROPOPAUSE_P_PA * math.exp(
            -C.G_M_S2 * (h_m - C.TROPOPAUSE_M) / (C.R_AIR_J_KG_K * temperature))
    return temperature, pressure


def calc_LTO(ei_vec, fuel_flow_vec, n_eng=2, times_s=C.LTO_TIMES_S):
    """Return cycle fuel (kg), emissions (EI units × kg fuel).

    EI must be kg/kg for mass output in kg, or #/kg for number output.
    Fuel flows are kg/s per engine; mode times are s, ordered TO/CO/App/Idle.
    """
    ei = np.asarray(ei_vec, dtype=float)
    ff = np.asarray(fuel_flow_vec, dtype=float)
    times = np.asarray(times_s, dtype=float)
    if any(a.shape != (4,) or not np.isfinite(a).all() or (a < 0).any()
           for a in (ei, ff, times)):
        raise ValueError("LTO inputs must each contain four finite nonnegative values")
    if not isinstance(n_eng, int) or n_eng <= 0:
        raise ValueError("n_eng must be a positive integer")
    mode_fuel = n_eng * ff * times
    return float(mode_fuel.sum()), float(np.dot(mode_fuel, ei))


def LTO_fuel_emissions(engine) -> dict:
    """Return contextual LTO fuel/species masses (kg), and nvPM number (#)."""
    result = {}
    for species, key, divisor in (
        ("NOx", "nox_g_kg", 1e3),
        ("nvPM_mass", "nvpm_mass_mg_kg", 1e6),
        ("nvPM_number", "nvpm_number_per_kg", 1.0),
    ):
        fuel, emissions = calc_LTO(
            np.asarray(engine[key]) / divisor, engine["fuel_flow_kg_s"],
            engine["n_eng"], engine.get("lto_times_s", C.LTO_TIMES_S))
        result["fuel"] = fuel
        result[species] = emissions
    return result


def cruise_mission(origin, destination, mach, T=C.TROPOPAUSE_T_K):
    """Return great-circle distance (m), duration (s); endpoints are (lat, lon) degrees."""
    _positive(mach, "Mach")
    _positive(T, "temperature K")
    for lat, lon in (origin, destination):
        if not math.isfinite(lat) or not math.isfinite(lon) or not -90 <= lat <= 90 or not -180 <= lon <= 180:
            raise ValueError("Coordinates must be (latitude, longitude) in degrees")
    lat1, lon1 = np.radians(origin)
    lat2, lon2 = np.radians(destination)
    cosine = math.sin(lat1)*math.sin(lat2) + math.cos(lat1)*math.cos(lat2)*math.cos(lon2-lon1)
    distance = C.EARTH_RADIUS_M * math.acos(float(np.clip(cosine, -1, 1)))
    if tuple(origin) == tuple(destination):
        distance = 0.0
    speed = mach * math.sqrt(C.GAMMA * C.R_AIR_J_KG_K * T)
    return distance, distance / speed


def cruise_fuel(L_over_D, distance_m, mass_final_kg,
                LHV=C.LHV_J_KG, eta=C.OVERALL_EFFICIENCY):
    """Return Breguet fuel (kg), given L/D, distance (m), final mass (kg), LHV (J/kg), efficiency."""
    for value, name in ((L_over_D, "L/D"), (mass_final_kg, "final mass"), (LHV, "LHV"), (eta, "efficiency")):
        _positive(value, name)
    if not math.isfinite(distance_m) or distance_m < 0 or eta > 1:
        raise ValueError("Distance must be nonnegative and efficiency at most one")
    return mass_final_kg * math.expm1(C.G_M_S2 * distance_m / (L_over_D * LHV * eta))


def _reference_flow(ff_engine, M, T, p):
    """Return BFFM2 sea-level reference flow (kg/s per engine) and dimensionless theta/delta."""
    for value, name in ((ff_engine, "engine fuel flow"), (T, "temperature"), (p, "pressure")):
        _positive(value, name)
    if not math.isfinite(M) or M < 0:
        raise ValueError("Mach must be finite and nonnegative")
    theta, delta = T / C.SEA_LEVEL_T_K, p / C.SEA_LEVEL_P_PA
    return ff_engine * theta**3.8 / delta * math.exp(0.2*M*M), theta, delta


def _eedb(ei_vec, ff_vec):
    """Return sorted fuel flow (kg/s) and aligned EI (caller units)."""
    ei, ff = np.asarray(ei_vec, dtype=float), np.asarray(ff_vec, dtype=float)
    if (ei.ndim != 1 or ff.ndim != 1 or ei.shape != ff.shape or ei.size < 2
            or not np.isfinite(ei).all() or not np.isfinite(ff).all()
            or (ei < 0).any() or (ff <= 0).any()):
        raise ValueError("EEDB arrays must be aligned, finite, with positive flows and nonnegative EIs")
    order = np.argsort(ff)
    ff, ei = ff[order], ei[order]
    if (np.diff(ff) == 0).any():
        raise ValueError("EEDB fuel flows must be distinct")
    return ff, ei


def NOx_EI(ei_vec, ff_vec, M, T, p, ff_engine, q=C.HUMIDITY_Q):
    """Return NOx EI (g/kg, NO2 basis) by BFFM2; T K, p Pa, flow kg/s/engine, q kg/kg dry air."""
    reference, theta, delta = _reference_flow(ff_engine, M, T, p)
    ff, ei = _eedb(ei_vec, ff_vec)
    if (ei <= 0).any() or not math.isfinite(q) or q < 0:
        raise ValueError("NOx EIs must be positive and humidity nonnegative")
    sea_level_ei = 10 ** np.interp(np.log10(reference), np.log10(ff), np.log10(ei))
    return float(sea_level_ei * math.sqrt(delta**1.02 / theta**3.3) * math.exp(-19*(q-0.0063)))


def nvPM_EI(ei_mass_vec, ei_num_vec, ff_vec, M, T, p, ff_engine,
            method="BFFM2", *, interp=C.NVPM_INTERP):
    """Return nvPM mass EI (kg/kg), number EI (#/kg); input mass EI mg/kg, flow kg/s/engine, T K, p Pa."""
    if method == "MEEM":
        raise NotImplementedError("MEEM is outside the basic T1 implementation")
    if method != "BFFM2" or interp != "linear":
        raise ValueError("Basic nvPM requires BFFM2 with linear interpolation")
    reference, _, _ = _reference_flow(ff_engine, M, T, p)
    ff, mass = _eedb(ei_mass_vec, ff_vec)
    _, number = _eedb(ei_num_vec, ff_vec)
    return float(np.interp(reference, ff, mass) / 1e6), float(np.interp(reference, ff, number))


def cruise_emissions(engine, m_fuel, t_cruise, M, h_m, scen, *,
                     q=C.HUMIDITY_Q, nvpm_interp=C.NVPM_INTERP):
    """Return per-flight species kg, number #, and scenario-adjusted EIs (NOx g/kg, nvPM kg/kg and #/kg).

    Fuel is aircraft-total kg; duration s; altitude m. Flow is divided by engine count.
    """
    _positive(m_fuel, "cruise fuel")
    _positive(t_cruise, "cruise duration")
    n_eng = engine["n_eng"]
    if not isinstance(n_eng, int) or n_eng <= 0:
        raise ValueError("n_eng must be a positive integer")
    for key in ("nox_factor", "nvpm_number_factor", "nvpm_mass_factor", "fsc"):
        if not math.isfinite(scen[key]) or scen[key] < 0:
            raise ValueError(f"Scenario {key} must be finite and nonnegative")
    T, p = isa(h_m)
    flow = m_fuel / t_cruise / n_eng
    nox = NOx_EI(engine["nox_g_kg"], engine["fuel_flow_kg_s"], M, T, p, flow, q) * scen["nox_factor"]
    mass, number = nvPM_EI(engine["nvpm_mass_mg_kg"], engine["nvpm_number_per_kg"],
                           engine["fuel_flow_kg_s"], M, T, p, flow, interp=nvpm_interp)
    mass *= scen["nvpm_mass_factor"]
    number *= scen["nvpm_number_factor"]
    return {
        "CO2": C.CO2_EI_KG_KG*m_fuel, "H2O": C.H2O_EI_KG_KG*m_fuel,
        "SO2": C.SULPHUR_TO_SO2_FRACTION*scen["fsc"]*C.SO2_TO_S_MASS_RATIO*m_fuel,
        "SO4": C.SULPHUR_TO_SO4_FRACTION*scen["fsc"]*C.SO4_TO_S_MASS_RATIO*m_fuel,
        "NOx": nox/1e3*m_fuel, "nvPM_mass": mass*m_fuel, "nvPM_number": number*m_fuel,
        "EI_NOx": nox, "EI_m": mass, "EI_n": number,
    }


@dataclass(frozen=True)
class MissionResult:
    """Mission SI values; per_flight/annual are kg except nvPM_number (#).

    LTO is a separate contextual cycle with the same species units; EIs are
    NOx g/kg, nvPM mass kg/kg, nvPM number #/kg and already include scenario factors.
    """
    D_m: float
    t_s: float
    V_m_s: float
    h_m: float
    moew_kg: float
    payload_kg: float
    mass_final_kg: float
    ff_total_kg_s: float
    ff_engine_kg_s: float
    per_flight: dict
    annual: dict
    emission_indices: dict
    lto: dict


def run(cfg, scen) -> MissionResult:
    """Run a configured aircraft/scenario; return cruise-only annual masses kg and number #."""
    lf, seats = cfg["load_factor"], cfg["seats"]
    if not math.isfinite(lf) or not 0 <= lf <= 1 or not isinstance(seats, int) or seats <= 0:
        raise ValueError("Load factor must be in [0,1] and seats a positive integer")
    flights = cfg["flights_per_year"]
    if not isinstance(flights, int) or flights <= 0:
        raise ValueError("flights_per_year must be a positive integer")
    altitude = cfg["cruise_alt_ft"]
    if not math.isfinite(altitude) or not 0 <= altitude <= cfg["ceiling_ft"]:
        raise ValueError("Cruise altitude must be nonnegative and below aircraft ceiling")
    h_m = altitude * C.FT_TO_M
    T, _ = isa(h_m)
    D, duration = cruise_mission(cfg["origin"], cfg["destination"], cfg["mach"], T)
    _positive(duration, "route duration")
    moew = cfg["mtow_kg"] - C.PERSON_WITH_BAGGAGE_KG*seats - cfg["fuel_max_kg"]
    _positive(moew, "operating empty mass")
    payload = C.PERSON_WITH_BAGGAGE_KG*seats*lf
    reserve = cfg["reserve_kg"] if cfg["include_reserve"] else 0.0
    if cfg["include_reserve"]:
        _positive(reserve, "reserve fuel kg")
    final_mass = moew + payload + reserve
    fuel = cruise_fuel(cfg["L_over_D"], D, final_mass, cfg["lhv_j_kg"], cfg["eta"])
    if fuel + reserve > cfg["fuel_max_kg"]:
        raise ValueError("Cruise fuel plus carried reserve exceeds fuel capacity")
    if final_mass + fuel > cfg["mtow_kg"]:
        raise ValueError("Initial cruise mass exceeds MTOW")
    emissions = cruise_emissions(cfg["engine"], fuel, duration, cfg["mach"], h_m, scen,
                                 q=cfg["humidity_q"], nvpm_interp=cfg["nvpm_interp"])
    indices = {key: emissions.pop(key) for key in ("EI_NOx", "EI_m", "EI_n")}
    per_flight = {"fuel": fuel, **emissions}
    return MissionResult(D, duration, D/duration, h_m, moew, payload, final_mass,
                         fuel/duration, fuel/duration/cfg["engine"]["n_eng"],
                         per_flight, {k: v*flights for k, v in per_flight.items()},
                         indices, LTO_fuel_emissions(cfg["engine"]))


def main():
    """Print both T1 scenarios as labelled JSON; masses kg, distances m, durations s, EIs as documented."""
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--airline", choices=C.AIRLINES, default=C.CHOSEN)
    parser.add_argument("--altitude-ft", type=float)
    args = parser.parse_args()
    cfg = dict(C.AIRLINES[args.airline])
    if args.altitude_ft is not None:
        cfg["cruise_alt_ft"] = args.altitude_ft
    print(json.dumps({
        "units": {"mass": "kg", "NOx_mass_basis": "NO2", "nvPM_number": "#",
                  "distance": "m", "time": "s", "speed": "m/s", "altitude": "m",
                  "EI_NOx": "g/kg", "EI_m": "kg/kg", "EI_n": "#/kg",
                  "annual_basis": f"{cfg['flights_per_year']} flights/year"},
        "airline": args.airline,
        "scenarios": {s: asdict(run(cfg, scen)) for s, scen in C.SCENARIOS.items()},
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
