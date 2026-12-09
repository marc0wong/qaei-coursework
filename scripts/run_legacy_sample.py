"""Run a paired airline or fixed-altitude sample using the saved G650ER ERA5 windows."""

import argparse
import calendar
from functools import cache
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from netCDF4 import Dataset
import numpy as np
import pandas as pd
from pycontrails import MetDataset
from scipy.stats import t
import xarray as xr

import config as C
from qaei import T3_contrails as T3
from qaei import contrail_runner as runner


def read_hour(path, bounds):
    """Read the required region directly from the NetCDF variables, then decode CF metadata."""
    west, south, east, north = bounds
    with Dataset(path) as source:
        source.set_auto_maskandscale(False)
        lon, lat = (source.variables[key][:] for key in ("longitude", "latitude"))
        # The ARCO radiation subset is rounded inward to native grid points.
        max_edge_gap = .25
        if (lon[0] > west + max_edge_gap or lon[-1] < east - max_edge_gap
                or lat[0] > south + max_edge_gap or lat[-1] < north - max_edge_gap):
            raise ValueError(f"Cached weather does not cover the buffered route: {path}")
        slices = {}
        for name, coordinates, low, high in (("longitude", lon, west, east),
                                               ("latitude", lat, south, north)):
            first = int(coordinates.searchsorted(low - .25))
            last = int(coordinates.searchsorted(high + .25, side="right"))
            slices[name] = slice(first, last)
        variables = {}
        for name, variable in source.variables.items():
            index = tuple(slices.get(dim, slice(None)) for dim in variable.dimensions)
            variables[name] = xr.Variable(variable.dimensions, variable[index], variable.__dict__)
        return xr.decode_cf(xr.Dataset(variables, attrs=source.__dict__))


def cached_weather(cache_dir, signature, t0, t1, bounds, settings):
    """Read the buffered comparison route from local G650ER ERA5 files."""
    weather = []
    for kind in ("met", "rad"):
        if kind == "met":
            variables = (*runner.Cocip.met_variables, *runner.Cocip.optional_met_variables)
            levels = settings["pressure_levels_hpa"]
        else:
            variables = runner.Cocip.rad_variables
            levels = -1
        source = runner.RegionalERA5ARCO(time=(str(t0), str(t1)), variables=variables,
                                       pressure_levels=levels, cachestore=None)
        hours = []
        for timestamp in np.asarray(source.timesteps, dtype="datetime64[h]"):
            path = cache_dir / f"{signature}_{kind}_{timestamp}.nc"
            hour = read_hour(path, bounds)
            if not np.array_equal(hour.time.values.astype("datetime64[h]"), [timestamp]):
                raise ValueError(f"Unexpected timestamp in {path}")
            hours.append(hour)
        window = xr.concat(hours, dim="time", data_vars="minimal", coords="minimal",
                           compat="override", join="exact")
        weather.append(source.finish_regional_window(window))
    return tuple(weather)


def run_altitude_probe(date, cfg, settings, provider, output, altitude_m, *,
                       direction="outbound", scenario="BAU"):
    """Change only altitude for one leg with the requested fuel."""
    checkpoint = output / f"{date}.json"
    fuel = C.SCENARIOS[scenario]
    probe_settings = dict(settings, probe_altitude_m=altitude_m)
    if direction != "outbound":
        probe_settings["probe_direction"] = direction
    signature = T3.cache_signature(cfg, fuel, probe_settings)
    if checkpoint.is_file():
        previous = json.loads(checkpoint.read_text(encoding="utf-8"))
        if previous["signature"] != signature or not np.isfinite(previous["EF_J"]):
            raise ValueError(f"Incompatible altitude result: {checkpoint}")
        return previous
    flight = T3.prep_pycontrails_input(cfg, fuel, date, direction)
    flight.update(altitude=np.full_like(flight["altitude"], altitude_m))
    met, rad = provider(flight)
    evaluated = runner.make_model(met, rad, settings).eval(flight)
    ef = float(np.sum(evaluated["ef"]))
    if not np.isfinite(ef):
        raise ValueError(f"Nonfinite forcing for {date} at {altitude_m:g} m")
    result = dict(date=date, direction=direction, scenario=scenario, EF_J=ef, signature=signature,
                  peak_RHi_pct=float(np.max(evaluated["rhi"])*100),
                  initial_persistence_waypoints=int(np.count_nonzero(evaluated["persistent_1"] == 1)))
    runner.write_json(checkpoint, result)
    print(f"{date} {direction} {scenario} at {altitude_m:g} m: {ef} J", flush=True)
    return result


def weather_provider(date, premium, settings, cache_dir):
    """Open the cached weather window at most once per date and set of bounds."""
    reference = T3.prep_pycontrails_input(premium, C.SCENARIOS["BAU"], date, "outbound")
    _, _, _, signature = runner.weather_window(reference, settings)

    @cache
    def load_weather(t0, t1, bounds):
        print(f"{date}: loading cached ERA5 window {signature}", flush=True)
        return cached_weather(cache_dir, signature, t0, t1, bounds, settings)

    def provider(flight, *_args):
        t0, t1, bounds, _ = runner.weather_window(flight, settings)
        # CoCiP shifts radiation timestamps on the MetDataset it receives.
        return tuple(MetDataset(item.data.copy(deep=False), copy=False)
                     for item in load_weather(t0, t1, tuple(round(x, 9) for x in bounds)))

    return provider


def run_date(date, cfg, premium, settings, cache_dir, output, scenarios, probe_altitude=None,
             *, probe_direction="outbound"):
    """Reuse one cached weather window for all four paired flight cases."""
    provider = weather_provider(date, premium, settings, cache_dir)
    rows = []
    for direction in ("outbound", "return"):
        for scenario in scenarios:
            row = runner.run_job(cfg, scenario, date, direction, output / "flights", cache_dir,
                                 settings, met_provider=provider)
            if row["status"] != "complete":
                raise RuntimeError(f"{row['job_id']}: {row['error']}")
            rows.append(row)
    probe = None
    if probe_altitude is not None:
        probe = run_altitude_probe(date, cfg, settings, provider,
                                   output / f"{probe_direction}_{probe_altitude:g}m", probe_altitude,
                                   direction=probe_direction)
    return rows, probe


def annual_estimate(values, days_by_month):
    """Month-weighted total and approximate design-based 95% sampling interval."""
    by_month = values.groupby(values.index.month)
    samples = by_month.size()
    total = float((by_month.mean() * days_by_month).sum())
    components = days_by_month**2 * (1 - samples / days_by_month) * by_month.var() / samples
    variance = float(components.sum())
    estimate = {"estimate_EF_J": total, "estimate_CO2e_t": T3.ef_to_co2e(total) / 1000,
                "sampling_standard_error_EF_J": float(np.sqrt(variance)),
                "approximate_95pct_interval_CO2e_t": None}
    if variance:
        degrees = variance**2 / float((components**2).sum())
        margin = float(t.ppf(.975, degrees) * np.sqrt(variance))
        estimate["approximate_95pct_interval_CO2e_t"] = [
            T3.ef_to_co2e(bound) / 1000 for bound in (total - margin, total + margin)
        ]
    return estimate


def summarize(frame, sample, cfg, scenarios, airline="LEGACY"):
    working = frame.assign(date=pd.to_datetime(frame["date"]))
    paired = working.pivot(index=["date", "direction"], columns="scenario", values="EF_J")
    daily = paired.groupby(level="date").sum()
    days = pd.Series({month: calendar.monthrange(sample["year"], month)[1]
                      for month in range(1, 13)})
    annual = {}
    for scenario in scenarios:
        ef = paired[scenario]
        annual[scenario] = dict(annual_estimate(daily[scenario], days),
                                sample_warming_flights=int((ef > 0).sum()),
                                sample_cooling_flights=int((ef < 0).sum()),
                                sample_zero_flights=int((ef == 0).sum()))
    route = {"LEGACY": "London Heathrow–Boston", "BUDGET": "London Stansted–Berlin",
             "PREMIUM": "Los Angeles–Mykonos"}[airline]
    return dict(status="sample_complete", airline=airline, aircraft=cfg["aircraft"],
                route=route, year=sample["year"], sample_dates=sample["dates"],
                cruise_altitude_ft=cfg["cruise_alt_ft"], departure_utc=sample["departure_utc"],
                completed_simulations=len(frame), annual_flights_per_fuel=2 * int(days.sum()),
                annual_estimate=annual, SAF_minus_BAU=annual_estimate(daily["SAF"] - daily["BAU"], days),
                weather="Cached G650ER ARCO-ERA5 weather and radiation, cropped to the flight route",
                method="Monthly mean of daily outbound-plus-return forcing, weighted by calendar days",
                uncertainty="Approximate 95% intervals cover date sampling, using stratified "
                            "finite-population variance and Satterthwaite degrees of freedom")


def summarize_altitude_probe(probes, frame, sample, cfg, altitude_m):
    """Compare identical outbound dates, mirroring the return only for annual comparison."""
    ef, archive_dates, _, _ = T3.load_contrail_npz(".", cfg["data_name"])
    archive = dict(zip(archive_dates.astype("datetime64[D]").astype(str), ef))
    outbound = frame.loc[(frame["direction"] == "outbound") & (frame["scenario"] == "BAU")]
    baseline = outbound.set_index("date")["EF_J"]
    probe = pd.DataFrame(probes).set_index("date")["EF_J"]
    dates = sample["dates"]
    cases = pd.DataFrame({"archive": [archive[date] for date in dates],
                          "baseline": baseline.loc[dates].to_numpy(),
                          "at_probe_altitude": probe.loc[dates].to_numpy()},
                         index=pd.DatetimeIndex(dates))
    cases_t = cases.apply(lambda column: T3.ef_to_co2e(column.to_numpy()) / 1000)
    days = pd.Series({month: calendar.monthrange(sample["year"], month)[1]
                      for month in range(1, 13)})
    stats = {}
    for name in cases:
        values = cases[name]
        stats[name] = dict(annual_estimate(2 * values, days),
                           mean_absolute_gap_to_archive_t=float((cases_t[name] - cases_t["archive"]).abs().mean()),
                           sign_agreement_with_archive=int((np.sign(values) == np.sign(cases["archive"])).sum()))
    return dict(status="complete", aircraft=cfg["aircraft"], archive=cfg["data_name"], fuel="BAU",
                test_altitude_m=altitude_m, baseline_altitude_m=cfg["cruise_alt_ft"] * C.FT_TO_M,
                method="Change only altitude on the same 24 outbound BAU cases; mirror outbound forcing "
                       "to represent return flights in every annual estimate in this file.",
                statistics=stats,
                cases=[dict(date=date, CO2e_t=row) for date, row in
                       cases_t.set_axis(dates).to_dict(orient="index").items()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--airline", choices=("LEGACY", "BUDGET", "PREMIUM"), default="LEGACY")
    parser.add_argument("--cruise-altitude-ft", type=float, help="Override the fixed cruise altitude")
    parser.add_argument("--archive-altitude-m", type=float, help="Optional outbound BAU altitude sensitivity")
    args = parser.parse_args()
    premium_output = Path("T3_sample_results")
    cfg = dict(C.AIRLINES[args.airline])
    altitude_tag = ""
    if args.cruise_altitude_ft is not None:
        if not 0 < args.cruise_altitude_ft <= cfg["ceiling_ft"]:
            parser.error("--cruise-altitude-ft must be positive and within the aircraft ceiling")
        cfg["cruise_alt_ft"] = args.cruise_altitude_ft
        altitude_tag = f"_{args.cruise_altitude_ft:g}ft"
    output = Path(f"T3_{args.airline.lower()}{altitude_tag}_sample_results")
    cache_dir = Path(".cache/arco")
    sample = json.loads((premium_output / "sampling.json").read_text(encoding="utf-8"))
    premium_summary = json.loads((premium_output / "summary.json").read_text(encoding="utf-8"))
    premium = premium_summary["inputs"]
    dates = pd.DatetimeIndex(sample["dates"])
    if (not dates.is_unique or set(dates.year) != {sample["year"]}
            or not np.array_equal(np.bincount(dates.month, minlength=13)[1:], np.full(12, 2))):
        raise ValueError("Expected two distinct G650ER sample dates per month")
    scenarios = ("BAU", "SAF")
    first_job = premium_output / "cache" / f"{sample['dates'][0]}_outbound_BAU_30min_0.95.json"
    settings = json.loads(first_job.read_text(encoding="utf-8"))["settings"]
    if settings != runner.settings() or premium_summary["completed"] != sample["expected_jobs"]:
        raise ValueError("The current CoCiP settings must match the completed G650ER sample")
    # Allow newly formed segments to enter the internal grid between its time updates.
    # This changes interpolation coverage without changing CoCiP physics or the ERA5 grid.
    settings.update(met_longitude_buffer=[35., 35.], met_latitude_buffer=[20., 20.],
                    met_level_buffer=[100., 100.])
    altitude = args.archive_altitude_m
    if altitude is not None and not 0 < altitude <= cfg["ceiling_ft"] * C.FT_TO_M:
        parser.error("--archive-altitude-m must be positive and within the aircraft ceiling")
    records = []
    probes = []
    for date in sample["dates"]:
        rows, probe = run_date(date, cfg, premium, settings, cache_dir, output, scenarios, altitude)
        records.extend(rows)
        if probe is not None:
            probes.append(probe)
    fields = ["job_id", "date", "direction", "scenario", "status", "EF_J", "CO2e_kg", "runtime_s"]
    frame = pd.DataFrame.from_records(records, columns=fields)
    if len(frame) != sample["expected_jobs"] or not np.isfinite(frame["EF_J"]).all():
        raise ValueError("Expected all sampled airline cases to complete with finite forcing")
    frame.to_csv(output / "per_flight.csv", index=False)
    runner.write_json(output / "annual_sample.json", summarize(frame, sample, cfg, scenarios, args.airline))
    if probes:
        runner.write_json(output / f"archive_comparison_{altitude:g}m.json",
                          summarize_altitude_probe(probes, frame, sample, cfg, altitude))
    print(f"Completed {len(frame)} simulations. Results saved in {output}.", flush=True)


if __name__ == "__main__":
    main()
