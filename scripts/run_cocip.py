"""Run a resumable contrail pilot; annual production requires explicit post-review selection."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C


def main():
    """CLI: paths/date selections unitless; model settings explicitly minutes/hours/GB."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", nargs="?", type=Path, default=Path("."))
    parser.add_argument("--mode", choices=("pilot", "annual", "selected", "summarize", "smoke"), default="pilot")
    parser.add_argument("--dates", nargs="+")
    parser.add_argument("--production-reviewed", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path("T3_results"))
    parser.add_argument("--met-cache", type=Path, default=Path(".cache/arco"))
    parser.add_argument("--max-cache-gb", type=float, default=C.CONTRAIL_CACHE_MAX_GB)
    parser.add_argument("--min-free-gb", type=float, default=C.CONTRAIL_MIN_FREE_GB)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.mode == "annual" and not args.production_reviewed:
        parser.error("Review the pilot first; annual runs require --production-reviewed")
    import numpy as np
    from qaei.contrail_runner import report, run_job, settings, write_json
    cfg = C.AIRLINES[C.CHOSEN]
    root = args.output_dir/"cache"
    if args.mode == "summarize":
        print(report(root, args.output_dir, args.data_dir, cfg))
        return
    dates = args.dates or C.CONTRAIL_PILOT_DATES
    if args.mode == "selected" and not args.dates:
        parser.error("selected mode requires --dates")
    if args.mode == "annual":
        dates = np.arange("2019-01-01", "2020-01-01", dtype="datetime64[D]").astype(str)
    jobs = [(d, direction, scenario, settings()) for d in dates for direction in ("outbound", "return") for scenario in C.SCENARIOS]
    if args.mode == "pilot":
        jobs += [(dates[0], "outbound", "BAU", settings(dt_min=15))]
        jobs += [(d, "outbound", "BAU", settings(humidity=False)) for d in (dates[0], dates[2])]
    if args.mode == "smoke":
        from qaei.contrail_smoke import run_smoke
        run_smoke(args.met_cache, args.output_dir, args.max_cache_gb, args.min_free_gb)
        return
    if args.dry_run:
        for d, direction, scenario, s in jobs:
            print(d, direction, scenario, s["dt_min"], s["humidity_rhi_adj"])
        return
    write_json(args.output_dir/"plan.json", dict(mode=args.mode, jobs=[
        f"{d}_{direction}_{scenario}_{s['dt_min']}min_{s['humidity_rhi_adj']}"
        for d, direction, scenario, s in jobs]))
    for d, direction, scenario, s in jobs:
        result = run_job(cfg, scenario, d, direction, root, args.met_cache, s, args.max_cache_gb, args.min_free_gb)
        if result["status"] != "complete":
            report(root, args.output_dir, args.data_dir, cfg)
            raise SystemExit(1)
    report(root, args.output_dir, args.data_dir, cfg)


if __name__ == "__main__":
    main()
