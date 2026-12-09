"""Read-only coursework data inventory: python scripts/inspect_data.py DATA_DIR."""

import argparse
import os
from pathlib import Path
import sys

import numpy as np
import xarray as xr

# Allow direct script invocation without installing the local package.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C

SECONDS_PER_YEAR = 365.25 * 86400


def _cell_areas(ds):
    """Return regular-grid area (m²), using supplied bounds or inferred midpoint edges."""
    for key in ("AREA", "area", "Met_AREAM2", "cs_area"):
        if key in ds and ds[key].attrs.get("units", "").replace(" ", "") in ("m2", "m^2", "m**2"):
            return ds[key]
    if not all(k in ds.coords and ds[k].ndim == 1 for k in ("lat", "lon")):
        raise ValueError("No area in m2 or regular lat/lon coordinates available")
    edges = []
    for name in ("lat", "lon"):
        coord = ds[name]
        values = coord.values
        if len(values) < 2 or not np.all(np.diff(values) > 0):
            raise ValueError("Area inference needs ascending coordinate centres")
        bounds = coord.attrs.get("bounds", f"{name}_bnds")
        if bounds in ds:
            pairs = ds[bounds].values
        else:
            mid = (values[:-1] + values[1:]) / 2
            e = np.r_[values[0]-(mid[0]-values[0]), mid, values[-1]+(values[-1]-mid[-1])]
            if name == "lat":
                e = np.clip(e, -90, 90)
            pairs = np.column_stack((e[:-1], e[1:]))
            print(f"  AREA ASSUMPTION: midpoint {name} bounds")
        edges.append(np.radians(pairs))
    lat, lon = edges
    area = C.EARTH_RADIUS_M**2 * (np.sin(lat[:, 1])-np.sin(lat[:, 0]))[:, None] * (lon[:, 1]-lon[:, 0])[None, :]
    return xr.DataArray(area, dims=("lat", "lon"), coords={"lat": ds.lat, "lon": ds.lon})


def inspect_file(path):
    """Print variable names, shapes, dimensions/units and relevant diagnostics; return success bool."""
    try:
        if path.suffix.lower() == ".npz":
            with np.load(path, allow_pickle=False) as archive:
                print("  keys:", ", ".join(archive.files))
                for key in archive.files:
                    try:
                        value = archive[key]
                    except ValueError as error:
                        print(f"  {key}: not loaded ({error})")
                        continue
                    print(f"  {key}: shape={value.shape}, dtype={value.dtype}, units=not stored by NPZ")
                    if key == "ef":
                        count = int(np.isnan(value).sum())
                        print(f"  ef NaNs: {count}/{value.size}")
        elif path.suffix.lower() in (".nc", ".nc4", ".netcdf"):
            with xr.open_dataset(path) as ds:
                print("  dimensions:", dict(ds.sizes))
                for key, value in ds.variables.items():
                    print(f"  {key}: dims={value.dims}, shape={value.shape}, units={value.attrs.get('units', 'not specified')}")
                nox_key = next((key for key in ds.data_vars if key.lower() == "nox"), None)
                if nox_key is not None:
                    flux = ds[nox_key]
                    units = flux.attrs.get("units", "").replace(" ", "").lower()
                    if units not in ("kgm-2s-1", "kg/m2/s", "kgm^-2s^-1", "kgm**-2s**-1"):
                        raise ValueError(f"NOx integration skipped: unsupported flux units {units!r}")
                    if "time" in flux.dims:
                        print("  NOx integration uses time[0], assumed annual-mean flux")
                        flux = flux.isel(time=0)
                    total = float((flux * _cell_areas(ds)).sum(skipna=False)) * SECONDS_PER_YEAR
                    print(f"  Annual NOx: {total:.8g} kg/year = {total/1e6:.8g} Gg/year (reference 28.1)")
        return True
    except Exception as error:
        print(f"  INSPECTION ERROR: {type(error).__name__}: {error}")
        return False


def main():
    """Inventory every data-directory file; report missing baseline, population and contrail inputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    args = parser.parse_args()
    if not args.data_dir.is_dir():
        parser.error("data_dir must be an existing directory")
    ignored = {".tools", ".venv", ".git", "__pycache__", ".pytest_cache", ".cache",
               ".pytest_tmp", ".pytest_tmp_verification", "T2_results"}
    files = []
    for parent, directories, names in os.walk(args.data_dir):
        directories[:] = [name for name in directories if name not in ignored]
        files.extend(Path(parent) / name for name in names)
    files.sort()
    ok = True
    for path in files:
        print(path.relative_to(args.data_dir))
        ok = inspect_file(path) and ok
    print("\nRequired data status:")
    for folder in ("Emissions", "GC_Output", "QAEI_Contrails"):
        print(f"  {folder}/: {'present' if (args.data_dir/folder).is_dir() else 'missing'}")
    for label, tokens in (("Baseline candidates", ("base", "control", "ctrl")),
                          ("Population files", ("population",))):
        matches = [str(p.relative_to(args.data_dir)) for p in files if any(t in p.name.lower() for t in tokens)]
        print(f"  {label}: {', '.join(matches) if matches else 'none found by filename'}")
    if not any(p.name.startswith("LONG_") and p.suffix == ".npz" for p in files):
        print("  LONG contrail ef NaNs: unknown (no monthly LONG archives found)")
    if not any(p.name == "LONG.nc" for p in files):
        print("  LONG NOx total: unknown (LONG.nc missing)")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
