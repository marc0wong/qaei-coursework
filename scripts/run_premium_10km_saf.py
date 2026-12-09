"""Run the matched G650ER 10 km SAF sample using only local ERA5 checkpoints."""

import calendar
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

from run_legacy_sample import annual_estimate, run_altitude_probe, weather_provider
import config as C
from qaei import contrail_runner as runner


def main():
    source = Path("T3_sample_results")
    output = Path("T3_premium_sample_results")
    bau = json.loads((output / "two_direction_10000m.json").read_text(encoding="utf-8"))
    dates = bau["sample_dates"]
    index = pd.DatetimeIndex(dates)
    if (bau["status"] != "sample_complete" or bau["completed_simulations"] != 48
            or bau["altitude_m"] != 10_000 or not index.is_unique
            or not np.array_equal(np.bincount(index.month, minlength=13)[1:], np.full(12, 2))
            or set(index.year) != {bau["year"]}):
        raise ValueError("A complete matched 10 km BAU sample is required")

    summary = json.loads((source / "summary.json").read_text(encoding="utf-8"))
    cfg = summary["inputs"]
    first = source / "cache" / f"{dates[0]}_outbound_BAU_30min_0.95.json"
    settings = json.loads(first.read_text(encoding="utf-8"))["settings"]
    if settings != runner.settings():
        raise ValueError("Current CoCiP settings differ from the completed reference")
    settings.update(met_longitude_buffer=[35., 35.], met_latitude_buffer=[20., 20.],
                    met_level_buffer=[100., 100.])

    records = {"BAU": [], "SAF": []}
    for date in dates:
        provider = weather_provider(date, cfg, settings, Path(".cache/arco"))
        for fuel, suffix in (("BAU", ""), ("SAF", "_saf")):
            cases = [run_altitude_probe(
                date, cfg, settings, provider, output / f"{direction}_10000m{suffix}",
                10_000, direction=direction, scenario=fuel,
            ) for direction in ("outbound", "return")]
            records[fuel].append([case["EF_J"] for case in cases])

    days = pd.Series({m: calendar.monthrange(bau["year"], m)[1] for m in range(1, 13)})
    weights = pd.Series([days[d.month] / 2 for d in index], index=index)
    pairs = {fuel: pd.DataFrame(values, index=index, columns=["outbound", "return"])
             for fuel, values in records.items()}
    estimates = {}
    for fuel, pair in pairs.items():
        masks = {"warming_pct": pair.gt(0), "cooling_pct": pair.lt(0), "zero_pct": pair.eq(0)}
        counts = {name: 100 * float(mask.mul(weights, axis=0).sum().sum()) / (2 * days.sum())
                  for name, mask in masks.items()}
        estimates[fuel] = dict(
            annual_estimate(pair.sum(axis=1), days), **counts,
            mirrored_estimate=annual_estimate(2 * pair["outbound"], days),
        )
    if not np.isclose(estimates["BAU"]["estimate_EF_J"], bau["annual_estimate"]["estimate_EF_J"]):
        raise ValueError("The BAU checkpoints do not reproduce the saved annual estimate")

    difference = pairs["SAF"] - pairs["BAU"]
    archive_rule = C.SAF_CONTRAIL_EF_FACTOR * pairs["BAU"]["outbound"]
    path = output / "saf_comparison_10000m.json"
    runner.write_json(path, dict(
        status="sample_complete", altitude_m=10_000, year=bau["year"], sample_dates=dates,
        completed_saf_simulations=2 * len(dates), annual_estimate=estimates,
        SAF_minus_BAU=annual_estimate(difference.sum(axis=1), days),
        mirrored_SAF_minus_BAU=annual_estimate(2 * difference["outbound"], days),
        mirrored_SAF_minus_archive_rule=annual_estimate(
            2 * (pairs["SAF"]["outbound"] - archive_rule), days
        ),
    ))
    print(f"Completed {2 * len(dates)} 10 km SAF legs. Saved {path}.", flush=True)


if __name__ == "__main__":
    main()
