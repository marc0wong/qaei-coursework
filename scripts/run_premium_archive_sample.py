"""Compare the two premium 10 km CoCiP legs with the existing 24-date samples."""

import calendar
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from run_legacy_sample import annual_estimate, run_date, summarize_altitude_probe
from qaei import contrail_runner as runner


def main():
    source = Path("T3_sample_results")
    output = Path("T3_premium_sample_results")
    sample = json.loads((source / "sampling.json").read_text(encoding="utf-8"))
    summary = json.loads((source / "summary.json").read_text(encoding="utf-8"))
    dates = pd.DatetimeIndex(sample["dates"])
    if (not dates.is_unique or set(dates.year) != {sample["year"]}
            or not np.array_equal(np.bincount(dates.month, minlength=13)[1:], np.full(12, 2))):
        raise ValueError("Expected two distinct sample dates per month in one year")

    baseline = pd.read_csv(source / "per_flight.csv")
    outbound = baseline[(baseline["direction"] == "outbound") & (baseline["scenario"] == "BAU")]
    if (len(outbound) != len(dates) or set(outbound["date"]) != set(sample["dates"])
            or not (outbound["status"] == "complete").all() or not np.isfinite(outbound["EF_J"]).all()):
        raise ValueError("The baseline outbound checkpoints do not match the sampled dates")

    cfg = summary["inputs"]
    first = source / "cache" / f"{sample['dates'][0]}_outbound_BAU_30min_0.95.json"
    settings = json.loads(first.read_text(encoding="utf-8"))["settings"]
    if settings != runner.settings():
        raise ValueError("Current settings differ from the completed FL450 sample")
    settings.update(met_longitude_buffer=[35., 35.], met_latitude_buffer=[20., 20.],
                    met_level_buffer=[100., 100.])

    cache = Path(".cache/arco")
    altitude_m = 10_000
    probes = []
    returns = []
    for date in sample["dates"]:
        for direction, destination in (("outbound", probes), ("return", returns)):
            _, probe = run_date(date, cfg, cfg, settings, cache, output, (), altitude_m,
                                probe_direction=direction)
            destination.append(probe)
    result = summarize_altitude_probe(probes, baseline, sample, cfg, altitude_m)
    path = output / "archive_comparison_10000m.json"
    runner.write_json(path, result)
    days = pd.Series({m: calendar.monthrange(sample["year"], m)[1] for m in range(1, 13)})
    pair = pd.DataFrame({"outbound": [row["EF_J"] for row in probes],
                         "return": [row["EF_J"] for row in returns]}, index=dates)
    weights = pd.Series([days[d.month] / 2 for d in dates], index=dates)
    masks = {"warming_pct": pair.gt(0), "cooling_pct": pair.lt(0), "zero_pct": pair.eq(0)}
    annual_legs = 2 * int(days.sum())
    counts = {name: 100 * float(mask.mul(weights, axis=0).sum().sum()) / annual_legs
              for name, mask in masks.items()}
    paired_path = output / "two_direction_10000m.json"
    runner.write_json(paired_path, dict(
        status="sample_complete", year=sample["year"], altitude_m=altitude_m,
        sample_dates=sample["dates"], completed_simulations=len(probes) + len(returns),
        departure_utc=sample["departure_utc"], annual_flights_per_fuel=annual_legs,
        method="Sum the two directions per sampled date, then extrapolate by month length.",
        outbound=annual_estimate(pair["outbound"], days),
        return_leg=annual_estimate(pair["return"], days),
        annual_estimate=dict(annual_estimate(pair.sum(axis=1), days), **counts),
        mirrored_estimate=annual_estimate(2 * pair["outbound"], days),
    ))
    print(f"Completed {len(probes)} outbound and {len(returns)} return BAU simulations. "
          f"Saved {paired_path} and {path}.", flush=True)


if __name__ == "__main__":
    main()
