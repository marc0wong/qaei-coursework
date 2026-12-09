"""Version-pinned ARCO/CoCiP execution, checkpointing and pilot reporting."""

import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import time
import warnings

# Public ARCO reads need no Google account. Avoid experimental bucket discovery
# and credential probes in newer gcsfs releases.
os.environ.setdefault("GCSFS_EXPERIMENTAL_ZB_HNS_SUPPORT", "false")
import fsspec
fsspec.config.conf.setdefault("gs", {})["token"] = "anon"
fsspec.config.conf.setdefault("gcs", {})["token"] = "anon"

import dask
import numpy as np
import pandas as pd
import xarray as xr
from pycontrails import MetDataset
from pycontrails.datalib.ecmwf import ERA5ARCO
from pycontrails.datalib.ecmwf import arco_era5
from pycontrails.datalib.ecmwf import model_levels
from pycontrails.models.cocip import Cocip
from pycontrails.models.humidity_scaling import ConstantHumidityScaling

import config as C
from qaei import T3_contrails as T3

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1]/".cache"/"matplotlib-contrails"))
# Same public ARCO objects via HTTPS. This avoids gcsfs bucket-discovery delays;
# ERA5ARCO still performs the model-level conversion and metadata handling.
for _name in ("MODEL_LEVEL_STORE", "COMBINED_STORE"):
    setattr(arco_era5, _name, getattr(arco_era5, _name).replace("gs://", "https://storage.googleapis.com/"))


def settings(dt_min=C.CONTRAIL_DT_MIN, humidity=True):
    """Return JSON-compatible pinned model settings with explicit units in names."""
    return dict(pycontrails=importlib.metadata.version("pycontrails"), dt_min=dt_min,
                max_age_h=C.CONTRAIL_MAX_AGE_H, max_altitude_m=C.CONTRAIL_MAX_ALTITUDE_M,
                pressure_levels_hpa=list(C.CONTRAIL_PRESSURE_LEVELS_HPA),
                departure_utc=C.CONTRAIL_DEPARTURE_UTC, buffer_deg=C.CONTRAIL_MET_BUFFER_DEG,
                humidity_rhi_adj=0.95 if humidity else None, process_emissions=False,
                aircraft_performance=None, unterstrasser_ice_survival_fraction=False,
                ei_h2o=C.H2O_EI_KG_KG, waypoint_seconds=C.CONTRAIL_WAYPOINT_SECONDS,
                arco_transport="public_https")


class RegionalERA5ARCO(ERA5ARCO):
    """Pinned adapter: crop native grid BEFORE model-to-pressure conversion.

    Upstream time-only chunking otherwise feeds a whole globe to each
    conversion block, even if the final pressure-level output is cropped.
    The physical conversion is still the unchanged pyContrails routine.
    """
    def regional_metdataset(self, bounds):
        """Return a lazy regional MetDataset; bounds geographic degrees."""
        if self.is_single_level:
            return super().open_metdataset().downselect(bounds)
        native, surface = arco_era5._open_arco_model_level_stores(self.timesteps, self.variables)
        west, south, east, north = bounds
        lon = (native.longitude.values+180) % 360-180
        lat = native.latitude.values
        indexes = {"longitude": np.flatnonzero((lon >= west-.25) & (lon <= east+.25)),
                   "latitude": np.flatnonzero((lat >= south-.25) & (lat <= north+.25))}
        native, surface = native.isel(indexes), surface.isel(indexes)
        output = model_levels.ml_to_pl(native, self.pressure_levels, sp=surface)
        mds = MetDataset(output)
        self.set_metadata(mds)
        return mds

    def finish_regional_window(self, dataset):
        """Convert the assembled window to CoCiP variable names and ERA5 units."""
        if self.is_single_level:
            # The upstream open_metdataset call already processed radiation.
            met = MetDataset(dataset)
        else:
            met = self._process_dataset(dataset)
        for variable in self.variables:
            met.data[variable.standard_name].attrs.setdefault("units", variable.units)
        self.set_metadata(met)
        return met


def write_json(path, value):
    """Atomically checkpoint JSON metadata; paths carry no physical units."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".json.tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    temp.replace(path)


def resource_check(cache, max_gb, min_free_gb, additional_bytes=0):
    """Enforce disk-space/cache limits in decimal GB, before materialising data."""
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    used = sum(p.stat().st_size for p in cache.rglob("*") if p.is_file())
    free = shutil.disk_usage(cache).free
    if used+additional_bytes > max_gb*1e9 or free-additional_bytes < min_free_gb*1e9:
        raise RuntimeError(f"Resource limit: cached {used/1e9:.2f} GB, proposed {additional_bytes/1e9:.2f} GB, free {free/1e9:.2f} GB")
    return used


def weather_window(flight, cfg):
    """Return the hourly window, buffered bounds and corresponding cache key."""
    t0 = flight["time"].min().astype("datetime64[h]")-np.timedelta64(1, "h")
    t1 = flight["time"].max().astype("datetime64[h]")+np.timedelta64(cfg["max_age_h"]+2, "h")
    b = cfg["buffer_deg"]
    bounds = (float(flight["longitude"].min()-b), max(-90., float(flight["latitude"].min()-b)),
              float(flight["longitude"].max()+b), min(90., float(flight["latitude"].max()+b)))
    if bounds[0] < -180 or bounds[2] > 180:
        raise ValueError("ARCO regional fetch currently requires a route not crossing the dateline")
    signature = hashlib.sha256(json.dumps([str(t0), str(t1), bounds, cfg["pressure_levels_hpa"], cfg["pycontrails"]]).encode()).hexdigest()[:20]
    return t0, t1, bounds, signature


def fetch_met(flight, cache_dir, cfg_settings, max_gb, min_free_gb):
    """Return regional ARCO MetDatasets (SI), cached after downselection, not globally loaded.

    The same date/region/time window is reused across direction and scenario.
    Metadata preserves the ERA5 radiation accumulation conventions.
    """
    cfg = cfg_settings
    t0, t1, bounds, signature = weather_window(flight, cfg)
    root = Path(cache_dir)
    resource_check(root, max_gb, min_free_gb)
    paths = [root/f"{signature}_{kind}.nc" for kind in ("met", "rad")]
    loaded = []
    for kind, path in zip(("met", "rad"), paths):
        variables = (*Cocip.met_variables, *Cocip.optional_met_variables) if kind == "met" else Cocip.rad_variables
        levels = cfg["pressure_levels_hpa"] if kind == "met" else -1
        source = RegionalERA5ARCO(time=(str(t0), str(t1)), variables=variables,
                                 pressure_levels=levels, cachestore=None)
        if path.is_file():
            with xr.open_dataset(path) as ds:
                cached = ds.load()
            # An older runner may have already assembled an unprocessed window.
            if kind == "met" and all(name in cached for name in source.variable_shortnames):
                loaded.append(source.finish_regional_window(cached))
            else:
                loaded.append(MetDataset(cached))
            continue
        # Keep one copy of each hour. A fully cached window can be assembled offline.
        timestamps = np.asarray(source.timesteps, dtype="datetime64[h]")
        hourly_paths = [root/f"{signature}_{kind}_{ts}.nc" for ts in timestamps]
        mds = None
        if not all(p.is_file() for p in hourly_paths):
            print(f"ARCO {kind}: {t0} to {t1}; region {bounds}", flush=True)
            mds = source.regional_metdataset(bounds)
            if not np.array_equal(mds.data.time.values.astype("datetime64[h]"), timestamps):
                raise ValueError(f"ARCO {kind} does not cover the requested hourly window")
            missing_hours = sum(not p.is_file() for p in hourly_paths)
            additional_bytes = (mds.data.nbytes // len(timestamps))*missing_hours
            resource_check(root, max_gb, min_free_gb, additional_bytes)
            print(f"ARCO {kind}: fetching {missing_hours}/{len(timestamps)} hours", flush=True)
        hours = []
        for i, (timestamp, hourpath) in enumerate(zip(timestamps, hourly_paths)):
            if hourpath.exists():
                with xr.open_dataset(hourpath) as ds:
                    if not np.array_equal(ds.time.values.astype("datetime64[h]"), [timestamp]):
                        raise ValueError(f"Unexpected timestamp in cached hour: {hourpath}")
                    hours.append(ds.load())
                continue
            hour = mds.data.isel(time=[i])
            resource_check(root, max_gb, min_free_gb, hour.nbytes)
            print(f"ARCO {kind}: hour {i+1}/{len(timestamps)} {timestamp}", flush=True)
            for attempt in range(1, 4):
                try:
                    with dask.config.set(scheduler="threads", num_workers=C.CONTRAIL_DOWNLOAD_WORKERS):
                        hour.load()
                    break
                except TimeoutError:
                    if attempt == 3:
                        raise
                    print(f"ARCO {kind}: retrying {timestamp} after timeout ({attempt + 1}/3)", flush=True)
                    time.sleep(5*attempt)
            part = hourpath.with_suffix(".nc.tmp")
            hour.to_netcdf(part)
            part.replace(hourpath)
            hours.append(hour)
        window = xr.concat(hours, dim="time", data_vars="minimal", coords="minimal",
                           compat="override", join="exact")
        loaded.append(source.finish_regional_window(window))
    return tuple(loaded)


def make_model(met, rad, cfg):
    """Construct stock CoCiP with explicit lifetime h, timestep min and SI aircraft inputs."""
    humidity = None if cfg["humidity_rhi_adj"] is None else ConstantHumidityScaling(rhi_adj=cfg["humidity_rhi_adj"])
    buffers = {key: tuple(cfg[key]) for key in ("met_longitude_buffer", "met_latitude_buffer", "met_level_buffer")
               if key in cfg}
    return Cocip(met=met, rad=rad, aircraft_performance=None, process_emissions=False,
                 humidity_scaling=humidity, dt_integration=np.timedelta64(cfg["dt_min"], "m"),
                 max_age=np.timedelta64(cfg["max_age_h"], "h"), max_altitude_m=cfg["max_altitude_m"],
                 verbose_outputs=True, interpolation_bounds_error=True,
                 unterstrasser_ice_survival_fraction=False, **buffers)


def run_job(cfg, scenario, date, direction, root, met_cache, model_settings,
            max_cache_gb=C.CONTRAIL_CACHE_MAX_GB, min_free_gb=C.CONTRAIL_MIN_FREE_GB,
            *, met_provider=None):
    """Run/checkpoint one flight; signed EF J and failures are distinct, and resume checks inputs."""
    from qaei.vortex_comparison import compare_wake
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    scen = C.SCENARIOS[scenario]
    tag = f"{date}_{direction}_{scenario}_{model_settings['dt_min']}min_{model_settings['humidity_rhi_adj']}"
    path = root/f"{tag}.json"
    fingerprint = T3.cache_signature(cfg, scen, model_settings)
    if path.exists():
        previous = json.loads(path.read_text())
        if previous["signature"] != fingerprint:
            raise ValueError(f"Incompatible cached inputs: {tag}; choose a new result directory")
        if previous["status"] == "complete":
            if not (root/f"{tag}.nc").is_file():
                raise ValueError(f"Completed metadata has no flight data: {tag}")
            with xr.open_dataset(root/f"{tag}.nc") as cached:
                if cached.attrs.get("signature") != fingerprint or not np.isfinite(cached["ef"]).all():
                    raise ValueError(f"Corrupt or incompatible flight cache: {tag}")
            print(f"Resume: {tag}", flush=True)
            return previous
    row = dict(job_id=tag, date=date, direction=direction, scenario=scenario,
               signature=fingerprint, settings=model_settings, status="running", EF_J=None)
    write_json(path, row)
    start = time.perf_counter()
    try:
        flight = T3.prep_pycontrails_input(cfg, scen, date, direction)
        provider = fetch_met if met_provider is None else met_provider
        met, rad = provider(flight, met_cache, model_settings, max_cache_gb, min_free_gb)
        # Surface radiation has level=-1, so a pressure-level intersection test
        # would incorrectly reject every aircraft altitude.
        rad_covered = all(np.all((flight[key] >= rad.data[key].values.min()) &
                                  (flight[key] <= rad.data[key].values.max()))
                          for key in ("longitude", "latitude", "time"))
        if not flight.coords_intersect_met(met).all() or not rad_covered:
            raise ValueError("Flight is not fully covered by the meteorological/radiation domain")
        model = make_model(met, rad, model_settings)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = model.eval(flight)
        ef = np.asarray(result["ef"], dtype=float)
        if not np.isfinite(ef).all():
            raise ValueError("CoCiP returned nonfinite EF; this is not a zero-contrail flight")
        # Flight ef is already accumulated over lifetime; never add evolution ef again.
        forcing = float(ef.sum())
        dataset = xr.Dataset({key: ("waypoint", np.asarray(value)) for key, value in result.data.items()
                              if np.asarray(value).ndim == 1 and np.asarray(value).dtype.kind != "O"})
        dataset.attrs.update(signature=fingerprint, scenario=scenario, direction=direction, EF_J=forcing,
                             units_note="SI except latitude/longitude degrees, pressure level hPa; CoCiP 0.66.1")
        dataset.to_netcdf(root/f"{tag}.nc")
        diagnostic = compare_wake(model, cfg["wingspan_m"])
        diagnostic.to_csv(root/f"{tag}_vortex.csv", index=False)
        if getattr(model, "contrail", None) is not None:
            model.contrail.to_csv(root/f"{tag}_evolution.csv", index=False)
        row.update(status="complete", EF_J=forcing, CO2e_kg=T3.ef_to_co2e(forcing),
                   sac_waypoints=int(np.count_nonzero(result["sac"])),
                   vortex_comparison_points=int((diagnostic.get("status", pd.Series(dtype=str)) == "matched").sum()),
                   warnings=[str(w.message) for w in caught])
    except Exception as error:
        row.update(status="failed", error=f"{type(error).__name__}: {error}")
    row["runtime_s"] = time.perf_counter()-start
    row["met_cache_bytes"] = sum(p.stat().st_size for p in Path(met_cache).glob("*.nc"))
    write_json(path, row)
    print(f"{tag}: {row['status']} {row.get('EF_J')} J {row.get('error', '')}", flush=True)
    return row


def report(root, output, data_dir, cfg):
    """Regenerate pilot CSV/JSON/text and figures from checkpoints offline; never annualise a pilot."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    root, output = Path(root), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    rows = [json.loads(p.read_text()) for p in sorted(root.glob("*.json"))]
    rows = [r for r in rows if "job_id" in r]
    frame = pd.DataFrame([{k: r.get(k) for k in ("job_id", "date", "direction", "scenario", "status", "EF_J", "CO2e_kg", "runtime_s", "error", "vortex_comparison_points")} for r in rows])
    frame.to_csv(output/"per_flight.csv", index=False)
    ef, dates, distance, _ = T3.load_contrail_npz(data_dir, cfg["data_name"])
    archive = {str(d.astype("datetime64[D]")): float(e) for d, e in zip(dates, ef)}
    successful = [r for r in rows if r["status"] == "complete"]
    totals = {}
    nominal = [r for r in successful if r["settings"]["dt_min"] == C.CONTRAIL_DT_MIN and r["settings"]["humidity_rhi_adj"] == 0.95]
    for scenario in C.SCENARIOS:
        jobs = [r for r in nominal if r["scenario"] == scenario]
        if jobs:
            values = np.array([r["EF_J"] for r in jobs])
            totals[scenario] = dict(flights=len(jobs), EF_total_J=float(values.sum()), CO2e_total_kg=T3.ef_to_co2e(float(values.sum())),
                                    warming_pct=float(np.mean(values > 0)*100), cooling_pct=float(np.mean(values < 0)*100), zero_pct=float(np.mean(values == 0)*100))
    info = dict(status="pilot_review", completed=len(successful), failed=sum(r["status"] == "failed" for r in rows),
                nominal_pilot_totals=totals, annual_estimate=None,
                note="Partial pilots are not annual impact estimates. Review vortex comparison before production.",
                basic_comparison=[dict(date=r["date"], cocip_EF_J=r["EF_J"], archive_EF_J=archive.get(r["date"])) for r in nominal if r["scenario"] == "BAU" and r["direction"] == "outbound"],
                versions={name: importlib.metadata.version(name) for name in ("pycontrails", "numpy", "xarray", "gcsfs", "zarr", "scipy")},
                annual_runtime_extrapolation_hours=(np.mean([r["runtime_s"] for r in nominal])*1460/3600 if nominal else None),
                resource_note="Annual runtime extrapolates measured per-flight pilot wall time including cache reuse; uncertainty is substantial. Met cache is capped, not automatically deleted.",
                inputs=cfg, limitations=["Constant-altitude cruise; 09:00 UTC both directions", "T1 basic fuel/particle model retained", "LU2025 not integrated into CoCiP", "Supplied archive timestamps say 01:00; use specification 09:00, do not infer timezone", "G650ER use extrapolates published vortex validation"])
    expected_dates = set(np.arange("2019-01-01", "2020-01-01", dtype="datetime64[D]").astype(str))
    coverage = {(r["date"], r["direction"], r["scenario"]) for r in nominal}
    expected_coverage = {(d, direction, scenario) for d in expected_dates for direction in ("outbound", "return") for scenario in C.SCENARIOS}
    if coverage == expected_coverage and len(nominal) == 1460:
        info.update(status="annual_complete", annual_estimate=totals,
                    note="Complete 2019 coverage: 730 flights per scenario; no sampling extrapolation.")
    plan_path = output/"plan.json"
    if plan_path.exists():
        plan = json.loads(plan_path.read_text())
        completed_ids = {r["job_id"] for r in successful}
        info["planned_jobs"] = len(plan["jobs"])
        info["not_completed_jobs"] = [j for j in plan["jobs"] if j not in completed_ids]
    write_json(output/"summary.json", info)
    lines = ["Advanced contrail pilot — review before annual runs", f"Completed {len(successful)}; failed {info['failed']}", info["note"], json.dumps(totals, indent=2),
             *[f"FAILED {r['job_id']}: {r.get('error')}" for r in rows if r['status'] != 'complete'],
             *info["limitations"]]
    (output/"summary.txt").write_text("\n".join(lines)+"\n", encoding="utf-8")
    if nominal:
        fig, ax = plt.subplots(figsize=(10, 5))
        for scenario in C.SCENARIOS:
            jobs = [r for r in nominal if r["scenario"] == scenario]
            ax.scatter([r["date"]+" "+r["direction"] for r in jobs], [r["EF_J"]/1e12 for r in jobs], label=scenario)
        ax.tick_params(axis="x", rotation=70)
        ax.set_ylabel("Per-flight EF (10¹² J)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(output/"Pilot_EF.png", dpi=160)
        plt.close(fig)
        fig, ax = plt.subplots(figsize=(10, 5))
        for scenario in C.SCENARIOS:
            jobs = [r for r in nominal if r["scenario"] == scenario]
            ax.scatter([r["date"]+" "+r["direction"] for r in jobs], [r["CO2e_kg"] for r in jobs], label=scenario)
        ax.tick_params(axis="x", rotation=70)
        ax.set_ylabel("Per-flight contrail CO2e (kg; GWP100, efficacy 0.42)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(output/"Pilot_CO2e.png", dpi=160)
        plt.close(fig)
        archive_pairs = info["basic_comparison"]
        if archive_pairs:
            fig, ax = plt.subplots(figsize=(6, 5))
            ax.scatter([r["archive_EF_J"]/1e12 for r in archive_pairs], [r["cocip_EF_J"]/1e12 for r in archive_pairs])
            ax.set(xlabel="Supplied outbound archive EF (10¹² J)", ylabel="Pilot CoCiP EF (10¹² J)",
                   title=f"Configuration comparison, n={len(archive_pairs)}; not independent validation")
            fig.tight_layout()
            fig.savefig(output/"Archive_comparison.png", dpi=160)
            plt.close(fig)
        sample = next(r for r in nominal if r["scenario"] == "BAU")
        with xr.open_dataset(root/f"{sample['job_id']}.nc") as ds:
            fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
            axes[0].plot(ds["time"], ds["rhi"]*100)
            axes[0].axhline(100, color="k", ls="--")
            axes[0].set_ylabel("RHi (%)")
            axes[1].plot(ds["time"], ds["air_temperature"]-ds["T_critical_sac"])
            axes[1].axhline(0, color="k", ls="--")
            axes[1].set_ylabel("T - T critical SAC (K)")
            fig.autofmt_xdate()
            fig.tight_layout()
            fig.savefig(output/"Formation_conditions.png", dpi=160)
            plt.close(fig)
    files = [root/f"{r['job_id']}_vortex.csv" for r in successful]
    dfs = [pd.read_csv(p).assign(job_id=p.stem) for p in files if p.exists() and p.stat().st_size > 2]
    if dfs:
        diagnostic = pd.concat(dfs, ignore_index=True)
        diagnostic.to_csv(output/"vortex_comparison.csv", index=False)
        matched = diagnostic[diagnostic.status == "matched"]
        if len(matched):
            fig, ax = plt.subplots(figsize=(6, 6))
            ax.scatter(matched.cocip_survival_of_ice, matched.lu2025_survival_of_ice, s=5, alpha=0.3)
            ax.plot([0, 1], [0, 1], "k--")
            ax.set(xlabel="CoCiP survival / activated ice", ylabel="LU2025 survival / activated ice")
            fig.tight_layout()
            fig.savefig(output/"Vortex_comparison.png", dpi=160)
            plt.close(fig)
    return info
