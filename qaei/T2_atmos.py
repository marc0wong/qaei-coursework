"""T2: conservative fuel gridding and linear response of archived GEOS-Chem fields."""

from dataclasses import dataclass
from pathlib import Path
import math

import numpy as np
import xarray as xr

import config as C
from qaei import T1_mission


def _finite(values, name):
    """Return a float64 array in caller units; reject nonfinite values."""
    values = np.asarray(values, dtype=np.float64)
    if not np.isfinite(values).all():
        raise ValueError(f"{name} contains nonfinite values")
    return values


def calc_waypoints(start, end, N):
    """Return latitude/longitude vectors (degrees), N evenly spaced great-circle points.

    Endpoints are (latitude, longitude) degrees. Antipodal routes are ambiguous.
    """
    if not isinstance(N, (int, np.integer)) or N < 2:
        raise ValueError("N must be an integer at least two")
    endpoints = _finite([start, end], "endpoints")
    if endpoints.shape != (2, 2) or (np.abs(endpoints[:, 0]) > 90).any() or (np.abs(endpoints[:, 1]) > 180).any():
        raise ValueError("Endpoints must be (latitude, longitude) in degrees")
    phi, lam = np.radians(endpoints).T
    xyz = np.column_stack((np.cos(phi)*np.cos(lam), np.cos(phi)*np.sin(lam), np.sin(phi)))
    delta = math.atan2(float(np.linalg.norm(np.cross(xyz[0], xyz[1]))), float(np.dot(xyz[0], xyz[1])))
    if math.pi - delta < 1e-10:
        raise ValueError("Antipodal endpoints do not define a unique great circle")
    f = np.linspace(0, 1, N)
    if delta < 1e-12:
        points = np.repeat(xyz[:1], N, axis=0)
    else:
        points = (np.sin((1-f)*delta)[:, None]*xyz[0] + np.sin(f*delta)[:, None]*xyz[1])/math.sin(delta)
    lat = np.degrees(np.arctan2(points[:, 2], np.hypot(points[:, 0], points[:, 1])))
    lon = np.degrees(np.arctan2(points[:, 1], points[:, 0]))
    lat[[0, -1]], lon[[0, -1]] = endpoints[:, 0], endpoints[:, 1]
    return lat, lon


def calc_area(lat_edges, lon_edges):
    """Return spherical cell areas (m²) for ascending latitude/longitude edges (degrees)."""
    lat, lon = _finite(lat_edges, "latitude edges"), _finite(lon_edges, "longitude edges")
    if any(v.ndim != 1 or v.size < 2 or (np.diff(v) <= 0).any() for v in (lat, lon)):
        raise ValueError("Grid edges must be increasing one-dimensional vectors")
    if (np.abs(lat) > 90).any() or lon[-1]-lon[0] > 360:
        raise ValueError("Latitude must be within [-90,90], longitude span at most 360 degrees")
    return C.EARTH_RADIUS_M**2 * np.diff(np.sin(np.radians(lat)))[:, None] * np.diff(np.radians(lon))[None, :]


def grid_mission(lat, lon, alt_m, fuel_per_point_kg):
    """Return fuel (kg) in [altitude, latitude, longitude] bins: 100 m × 1° × 1°.

    Lat/lon are equal-length degree vectors. Altitude (m) and fuel (kg) may be
    scalars or one value per point. Vertical edges start at zero and cover the
    largest altitude; bins include their lower edge. +180° wraps to -180°.
    Annual scaling belongs to the caller, never this function.
    """
    lat, lon = _finite(lat, "latitude"), _finite(lon, "longitude")
    if lat.ndim != 1 or lat.size == 0 or lat.shape != lon.shape:
        raise ValueError("Latitude and longitude must be matching nonempty vectors")
    alt = np.broadcast_to(_finite(alt_m, "altitude"), lat.shape)
    fuel = np.broadcast_to(_finite(fuel_per_point_kg, "fuel"), lat.shape)
    if (np.abs(lat) > 90).any() or (np.abs(lon) > 180).any() or (alt < 0).any() or (fuel < 0).any():
        raise ValueError("Invalid coordinates, negative altitude or negative fuel")
    iz = np.floor(alt / C.VERTICAL_GRID_M).astype(int)
    iy = np.minimum(np.floor((lat+90)/C.HORIZONTAL_GRID_DEG).astype(int), 179)
    ix = np.floor(((lon+180) % 360)/C.HORIZONTAL_GRID_DEG).astype(int)
    grid = np.zeros((int(iz.max())+1, 180, 360), dtype=np.float64)
    np.add.at(grid, (iz, iy, ix), fuel)
    return grid


def load_gc(data_dir, name):
    """Load validated case/baseline arrays: ozone mol/mol and kg, PM µg/m³, air kg, area m².

    All values are promoted to float64 before any differences are calculated.
    """
    if name not in C.GC_CASE_FILES:
        raise ValueError(f"Unknown CTM case {name!r}; expected {tuple(C.GC_CASE_FILES)}")
    root = Path(data_dir) / "GC_Output"
    required = {"mean_sfc_O3": (6, 48, 48), "mean_sfc_PM": (6, 48, 48),
                "mean_global_O3": (72, 6, 48, 48), "mean_global_air_mass": (72, 6, 48, 48),
                "cs_area": (6, 48, 48)}
    result = {}
    for label, filename in (("case", C.GC_CASE_FILES[name]), ("base", C.GC_BASELINE_FILE)):
        path = root / filename
        if not path.is_file():
            raise FileNotFoundError(f"Missing atmospheric {label} file: {path}")
        with np.load(path, allow_pickle=False) as archive:
            result[label] = {}
            for key, shape in required.items():
                if key not in archive:
                    raise ValueError(f"{path}: missing {key}")
                values = _finite(archive[key], f"{path}: {key}")
                if values.shape != shape:
                    raise ValueError(f"{path}: {key} shape {values.shape}, expected {shape}")
                if (values < 0).any() or (key in ("cs_area", "mean_global_air_mass") and (values <= 0).any()):
                    raise ValueError(f"{path}: invalid negative or zero {key}")
                result[label][key] = values
    if not np.allclose(result["case"]["cs_area"], result["base"]["cs_area"], rtol=1e-10, atol=0):
        raise ValueError("Case and baseline cell areas differ")
    return result


def run_ctm(data_dir, name, nox_annual_kg, *, reference_nox_kg=C.CTM_NOX_REFERENCE_KG_YR):
    """Scale archived case-minus-baseline fields by NOx (kg/year, NO2 basis).

    Return ozone mol/mol and kg, PM kg/m³, area m² and dimensionless k.
    Does not execute a new chemistry-transport simulation.
    """
    if not math.isfinite(nox_annual_kg) or nox_annual_kg < 0 or not math.isfinite(reference_nox_kg) or reference_nox_kg <= 0:
        raise ValueError("Annual NOx must be nonnegative and reference NOx positive")
    gc = load_gc(data_dir, name)
    case, base = gc["case"], gc["base"]
    k = nox_annual_kg / reference_nox_kg
    return {"k": k,
            "dO3_sfc_molmol": (case["mean_sfc_O3"]-base["mean_sfc_O3"])*k,
            "dPM_sfc_kgm3": (case["mean_sfc_PM"]-base["mean_sfc_PM"])*k*1e-9,
            "dO3_mass_kg": (case["mean_global_O3"]-base["mean_global_O3"])*k,
            "area_m2": base["cs_area"]}


def calc_burden(vv, air_mass, mol_mass):
    """Return species mass (kg) from mixing ratio mol/mol, air kg and molar mass kg/mol.

    Signed mixing-ratio changes are allowed; input shapes must match exactly.
    """
    vv, air = _finite(vv, "mixing ratio"), _finite(air_mass, "air mass")
    if vv.shape != air.shape or (air < 0).any() or not math.isfinite(mol_mass) or mol_mass <= 0:
        raise ValueError("Matching shapes, nonnegative air mass and positive molar mass required")
    return float(np.sum(vv*air*(mol_mass/C.MOLAR_MASS_AIR_KG_MOL)))


def calc_column(vv, air_mass, area_m2):
    """Return species column (molecules/cm², DU) from mol/mol, air kg and cell area m².

    Leading axis is vertical; all other axes must match area. Signed changes allowed.
    """
    vv, air, area = _finite(vv, "mixing ratio"), _finite(air_mass, "air mass"), _finite(area_m2, "area")
    if vv.shape != air.shape or vv.shape[1:] != area.shape or (area <= 0).any() or (air < 0).any():
        raise ValueError("Expected matching [level,...] species/air arrays and positive [...] areas")
    mol_m2 = np.sum(vv*air/C.MOLAR_MASS_AIR_KG_MOL, axis=0)/area
    return mol_m2*C.AVOGADRO_PER_MOL/1e4, mol_m2/C.MOL_M2_PER_DU


def calc_exposure(delta_conc, population):
    """Return population-weighted change in input concentration units; population in people/cell."""
    conc, pop = _finite(delta_conc, "concentration"), _finite(population, "population")
    if conc.shape != pop.shape or (pop < 0).any() or pop.sum() <= 0:
        raise ValueError("Matching concentration/population shapes and positive total population required")
    return float(np.sum(conc*pop)/pop.sum())


@dataclass(frozen=True)
class AtmosResult:
    """Atmospheric changes: SI concentrations internally, explicit output conversion properties.

    Surface/population/area and column shapes are [6,48,48]; ozone mass is
    [72,6,48,48]. Exposure fields use mol/mol and kg/m³; population is people/cell.
    """
    k: float
    dO3_global_Tg: float
    dO3_sfc_molmol: np.ndarray
    dPM_sfc_kgm3: np.ndarray
    dO3_mass_kg: np.ndarray
    dO3_column_molec_cm2: np.ndarray
    dO3_column_DU: np.ndarray
    exposure_O3_molmol: float
    exposure_PM_kgm3: float
    population: np.ndarray
    area_m2: np.ndarray

    @property
    def dO3_sfc_pptv(self):
        """Surface ozone change (pptv)."""
        return self.dO3_sfc_molmol*1e12

    @property
    def dPM_sfc_ngm3(self):
        """Surface PM change (ng/m³)."""
        return self.dPM_sfc_kgm3*1e12


def process_atmos(data_dir, name, nox_annual_kg, *, reference_nox_kg=C.CTM_NOX_REFERENCE_KG_YR):
    """Return burden Tg, surface/column changes and population-weighted exposures for annual NOx kg."""
    response = run_ctm(data_dir, name, nox_annual_kg, reference_nox_kg=reference_nox_kg)
    path = Path(data_dir)/"GC_Output"/C.GC_POPULATION_FILE
    if not path.is_file():
        raise FileNotFoundError(f"Missing population file: {path}")
    with xr.open_dataset(path) as ds:
        if "pop" not in ds:
            raise ValueError(f"{path}: missing population-count variable 'pop'")
        field = ds["pop"]
        if "time" in field.dims:
            if field.sizes["time"] != 1:
                raise ValueError("Population file must have one time slice")
            field = field.isel(time=0)
        if set(field.dims) != {"nf", "Ydim", "Xdim"}:
            raise ValueError("Population dimensions must be nf, Ydim, Xdim")
        pop = _finite(field.transpose("nf", "Ydim", "Xdim").values, "population")
    area, mass = response["area_m2"], response["dO3_mass_kg"]
    # The archive already supplies O3 mass: no air-mass conversion is needed here.
    mol_m2 = mass.sum(axis=0)/C.MOLAR_MASS_O3_KG_MOL/area
    return AtmosResult(response["k"], float(mass.sum()/1e9), response["dO3_sfc_molmol"],
                       response["dPM_sfc_kgm3"], mass, mol_m2*C.AVOGADRO_PER_MOL/1e4,
                       mol_m2/C.MOL_M2_PER_DU,
                       calc_exposure(response["dO3_sfc_molmol"], pop),
                       calc_exposure(response["dPM_sfc_kgm3"], pop), pop, area)


def run_assessment(data_dir, cfg):
    """Return T1/T2 scenarios, annual fuel kg grid, coordinates degrees/m and waypoints degrees."""
    missions = {name: T1_mission.run(cfg, scen) for name, scen in C.SCENARIOS.items()}
    mission = missions["BAU"]
    n = math.ceil(mission.D_m/C.WAYPOINT_SPACING_M)+1
    lat, lon = calc_waypoints(cfg["origin"], cfg["destination"], n)
    fuel = grid_mission(lat, lon, mission.h_m, mission.annual["fuel"]/n)
    lat_edges = np.arange(-90, 90+C.HORIZONTAL_GRID_DEG, C.HORIZONTAL_GRID_DEG)
    lon_edges = np.arange(-180, 180+C.HORIZONTAL_GRID_DEG, C.HORIZONTAL_GRID_DEG)
    return {"missions": missions,
            "atmos": {name: process_atmos(data_dir, cfg["data_name"], m.annual["NOx"])
                      for name, m in missions.items()},
            "fuel_grid_kg": fuel, "fuel_kgkm2": fuel.sum(axis=0)/(calc_area(lat_edges, lon_edges)/1e6),
            "lat_edges_deg": lat_edges, "lon_edges_deg": lon_edges,
            "alt_edges_m": np.arange(fuel.shape[0]+1)*C.VERTICAL_GRID_M,
            "waypoint_lat_deg": lat, "waypoint_lon_deg": lon}


def load_plot_grid(data_dir):
    """Load the validated C48 centres and boundaries used by the map outputs."""
    with xr.open_dataset(Path(data_dir)/"GC_Output"/C.GC_GRID_FILE) as ds:
        grid = ds.load()
    for key in ("lat", "lon", "lat_b", "lon_b"):
        expected = (6, 49, 49) if key.endswith("_b") else (6, 48, 48)
        if key not in grid or grid[key].shape != expected:
            raise ValueError(f"Cubed-sphere grid {key} must have shape {expected}")
        _finite(grid[key].values, f"grid {key}")
    return grid


def save_maps(output, grid, result):
    """Write the three coursework BAU maps and return their paths."""
    from qaei import plotting

    plotting.coastline_geometries()
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    fuel, ozone, pm = (output/name for name in ("Fuelburn.png", "Ozone.png", "PM.png"))
    bau = result["atmos"]["BAU"]
    plotting.plot_grid(result["fuel_kgkm2"], result["lat_edges_deg"], result["lon_edges_deg"],
                       "Annual cruise fuel (kg km$^{-2}$)", fuel, log=True)
    plotting.plot_sfc_cs(grid, bau.dO3_sfc_pptv, "Surface ozone change (pptv)", ozone)
    plotting.plot_sfc_cs(grid, bau.dPM_sfc_ngm3, "Surface PM$_{2.5}$ change (ng m$^{-3}$)", pm)
    return fuel, ozone, pm


def save_results(output_dir, data_dir, cfg, result):
    """Save labelled scalars, arrays (units in summary JSON) and BAU maps to output_dir."""
    import json
    output = Path(output_dir)
    scenarios = {}
    for name, atmosphere in result["atmos"].items():
        mission = result["missions"][name]
        scenarios[name] = {
            "distance_km": mission.D_m/1000, "duration_h": mission.t_s/3600,
            "annual_fuel_kg": mission.annual["fuel"], "annual_NOx_kg_NO2": mission.annual["NOx"],
            "annual_CO2_kg": mission.annual["CO2"], "ctm_scale_factor": atmosphere.k,
            "dO3_global_Tg": atmosphere.dO3_global_Tg,
            "exposure_O3_pptv": atmosphere.exposure_O3_molmol*1e12,
            "exposure_PM_ngm3": atmosphere.exposure_PM_kgm3*1e12,
            "area_weighted_column_change_DU": float(np.sum(atmosphere.dO3_column_DU*atmosphere.area_m2)/atmosphere.area_m2.sum()),
        }
    arrays = {key: value for key, value in result.items() if isinstance(value, np.ndarray)}
    units = {"fuel_grid_kg": "kg/year; axes altitude, latitude, longitude",
             "fuel_kgkm2": "kg/km2/year", "lat_edges_deg": "degrees north",
             "lon_edges_deg": "degrees east", "alt_edges_m": "m",
             "waypoint_lat_deg": "degrees north", "waypoint_lon_deg": "degrees east"}
    for name, atmosphere in result["atmos"].items():
        for key, value, unit in (
            ("dO3_sfc_molmol", atmosphere.dO3_sfc_molmol, "mol/mol"),
            ("dPM_sfc_kgm3", atmosphere.dPM_sfc_kgm3, "kg/m3"),
            ("dO3_mass_kg", atmosphere.dO3_mass_kg, "kg; axes level, face, y, x"),
            ("dO3_column_DU", atmosphere.dO3_column_DU, "DU"),
            ("dO3_column_molec_cm2", atmosphere.dO3_column_molec_cm2, "molecules/cm2"),
        ):
            arrays[f"{name}_{key}"] = value
            units[f"{name}_{key}"] = unit+"; surface/column axes face, y, x" if key != "dO3_mass_kg" else unit
    bau = result["atmos"]["BAU"]
    arrays.update(population=bau.population, cs_area_m2=bau.area_m2)
    units.update(population="people/cell; axes face, y, x", cs_area_m2="m2; axes face, y, x")
    assumptions = [
        "Cruise only; constant flow/altitude; both directions share the same track.",
        "CTM reference 28.1e6 kg NOx/year (NO2 basis), following specification; inspected files integrate to 28.0e6.",
        "SAF ozone and PM scale with NOx only; no separate sulphur or soot response is modelled.",
        "Population uses cell counts from pop, not the misleadingly labelled pop_per_m2 field.",
        "Ozone mol/mol, PM ug/m3, ozone mass kg and cell area m2 follow specification Appendix B.",
    ]
    summary = {"aircraft": cfg["aircraft"], "dataset": cfg["data_name"],
               "flights_per_year": cfg["flights_per_year"], "cruise_altitude_ft": cfg["cruise_alt_ft"],
               "ctm_reference_NOx_kg_per_year": C.CTM_NOX_REFERENCE_KG_YR,
               "population_people": float(bau.population.sum()),
               "fuel_grid_total_kg": float(result["fuel_grid_kg"].sum()),
               "scenarios": scenarios, "assumptions": assumptions, "array_units": units}
    grid = load_plot_grid(data_dir)
    for key in ("lat", "lon", "lat_b", "lon_b"):
        arrays[f"cs_{key}_deg"] = grid[key].values
        units[f"cs_{key}_deg"] = "degrees; axes face, y, x (bounds for _b)"
    save_maps(output, grid, result)
    np.savez_compressed(output/"fields.npz", **arrays)
    (output/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    lines = [f"T2: {cfg['aircraft']} | {cfg['data_name']} | {cfg['flights_per_year']} flights/year",
             f"Cruise altitude: {cfg['cruise_alt_ft']:g} ft", ""]
    for name, values in scenarios.items():
        lines.append(name)
        lines.extend(f"  {key} = {value:.10g}" for key, value in values.items())
        lines.append("")
    lines.extend(["Assumptions:", *[f"- {a}" for a in assumptions]])
    (output/"summary.txt").write_text("\n".join(lines)+"\n", encoding="utf-8")
    return summary


def main():
    """Run T2 for a data directory and save kg/degree/m and labelled atmospheric outputs."""
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path)
    parser.add_argument("--airline", choices=C.AIRLINES, default=C.CHOSEN)
    parser.add_argument("--altitude-ft", type=float)
    parser.add_argument("--output-dir", type=Path, default=Path("T2_results"))
    args = parser.parse_args()
    cfg = dict(C.AIRLINES[args.airline])
    if args.altitude_ft is not None:
        cfg["cruise_alt_ft"] = args.altitude_ft
    try:
        result = run_assessment(args.data_dir, cfg)
        summary = save_results(args.output_dir, args.data_dir, cfg, result)
    except (ValueError, FileNotFoundError) as error:
        parser.exit(2, f"T2 error: {error}\n")
    for name, values in summary["scenarios"].items():
        print(f"{name}: ozone {values['dO3_global_Tg']:.8g} Tg; population-weighted "
              f"O3 {values['exposure_O3_pptv']:.8g} pptv; PM {values['exposure_PM_ngm3']:.8g} ng/m3")
    print(f"Saved maps, summary.txt, summary.json and fields.npz to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
