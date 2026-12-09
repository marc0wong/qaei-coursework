# Data inspection — 23 November 2026

The uploaded `Emissions/`, `GC_Output/` and `QAEI_Contrails/` folders are now
present. All supplied NetCDF/NPZ files open successfully with the inspection
script. The earlier note that Premium inputs were missing is superseded.

Run: `python scripts/inspect_data.py .`. Local runtime command:
`.\.tools\python\python.exe scripts/inspect_data.py .`.
The inventory excludes local environments and pytest scratch directories.

## Emissions

| File | Dimensions (time, lev, lat, lon) | Integrated NOx |
|---|---|---|
| `Emissions/LONG.nc` | (1, 32, 180, 360) | 28.0 Gg/year |
| `Emissions/ATLANTIC.nc` | (1, 28, 180, 360) | 28.0 Gg/year |
| `Emissions/EUR.nc` | (1, 30, 180, 360) | 28.0 Gg/year |

All use lowercase **`nox`**, in **kg/m2/s**, with one-dimensional latitude and
longitude coordinates. The vertical sizes differ from the brief's anticipated
72 levels. Integration uses time[0] as an annual-mean flux, all vertical levels,
spherical cell areas inferred from coordinate midpoint bounds, and
365.25 × 86400 seconds/year.

**Normalization discrepancy:** the measured total is 28,000,000 kg/year,
approximately 0.36% below the brief's 28.1 Gg/year. T2 uses **28.1 Gg/year**,
as selected by the user on 1 December 2026, following the stated CTM normalization
in the specification. The discrepancy is recorded in each saved T2 summary.

## Atmospheric output and grid

The actual format is **NumPy archive**, not NetCDF, for the response cases:
`GC_Output/long_data_v2.npz`, `atlantic_data_v2.npz`, `eur_data_v2.npz`.
The baseline is **`GC_Output/base_data_v2.npz`**. All four contain:

| Key | Shape | Type |
|---|---|---|
| `mean_sfc_O3` | (6, 48, 48) | float64 |
| `mean_sfc_PM` | (6, 48, 48) | float32 |
| `year_PM_area_weight` | (365,) | float64 |
| `year_O3_area_weight` | (365,) | float64 |
| `mean_global_air_mass` | (72, 6, 48, 48) | float32 |
| `mean_global_O3` | (72, 6, 48, 48) | float32 |
| `cs_area` | (6, 48, 48) | float64 |

NPZ does not supply named dimensions or unit attributes here. The variable
names/shapes match the brief's atmospheric-output format; concentration and
mass units still need confirmation from the specification/data provenance.

`GC_Output/c48_grid.nc4` supplies `lat`, `lon`, `area` on (6,48,48), and
`lat_b`, `lon_b` on (6,49,49). Their units are not specified in attributes.

## Population

Location: **`GC_Output/Population_2015_c48.nc`**. Both fields have dimensions
(time=1, nf=6, Ydim=48, Xdim=48).

- `pop` contains cell population counts, summing to **7,349,320,558.34 people**.
- `pop_per_m2` behaves as people/m²: multiplying by `cs_area` from the baseline
  reproduces `pop` exactly, cell by cell.
- Its attributes misleadingly say `long_name=population_count`, `units=people`.
  Do not interpret those attributes as making it a count field.
- Future exposure/mortality calculations should use `pop` after removing the
  singleton time dimension, and must not multiply counts by area again.

## Contrails

All three cases have 12 monthly archives, named `CASE_01.npz` through
`CASE_12.npz`. Each contains `distance_in_km`, `waypoints`, `ef`, and `time`.
Each case totals **365 EF records, zero NaNs**.

For Premium LONG specifically:

- All 365 EF values are finite; 365 distinct timestamps cover 2019-01-01 to
  2019-12-31, each at **01:00:00**. The timestamp's meaning/timezone is not
  established; it does not by itself resolve the brief's departure-time question.
- Distance is **11,236.962 km**, close to the T1 great-circle calculation.
- Waypoints have shape **(1124,2)** and endpoints consistent with **(lon,lat)**:
  (-118.408,33.942) to (25.333,37.435).
- NPZ stores no explicit EF units; use the brief's J/flight convention subject
  to specification confirmation.

## Current implementation boundary

T2 is now implemented (1 December 2026), including archived atmospheric response,
fuel gridding, population exposures and offline maps. T1 results remain unchanged
because its mission calculations do not consume these datasets. Contrail
calculations remain deferred to T3.
The two earlier ATLANTIC files at the workspace root remain untouched;
future loaders should target the organized subfolders.
