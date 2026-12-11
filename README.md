# QAEI coursework — annual airline impact assessment

T1 implements the mission and cruise emissions model for Premium (G650ER,
LAX–JMK), Budget (737 MAX 8, STN–BER) and Legacy (A321neo, LHR–BOS).
It calculates BAU and SAF with the same aircraft and mission functions.
T2 connects those cruise emissions to the archived GEOS-Chem response and
grids fuel along the route. T3 supplies both archive and CoCiP contrail
estimates. T4 applies the same basic health, climate and fuel valuation to
both estimates. The CoCiP runner is documented in [CONTRAILS.md](CONTRAILS.md).

## Run the coursework assessment

The default assessment is the Premium Gulfstream G650ER on Los Angeles–Mykonos.
Use Python 3.12 and run these commands from the repository root:

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 main.py /path/to/data
```

On Windows PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe main.py "C:\path\to\data"
```

Use `.` if the coursework input directories are in the repository root. The
data path must contain `Emissions/`, `GC_Output/` and `QAEI_Contrails/`. The
command writes `numerical.dat`,
`Fuelburn.png`, `Ozone.png` and `PM.png` in both `Results_Basic/` and
`Results_Advanced/`. Both sets of maps show BAU. The advanced calculation
reads the bundled 96 completed CoCiP cases in
`results/cocip_cache/premium_sample.json`. It weights two sampled dates per
month and includes both flight directions. The command runs offline with the
coursework data, the sample bundle and the included coastline files.

The basic run uses the full-year supplied contrail archive, mirrors the
outbound for returns and scales signed forcing by 0.70 for SAF. The advanced
run uses the directly simulated BAU and SAF contrail estimates at 45,000 ft.
The sample JSON contains date, direction, fuel and signed energy forcing for
each run, together with the model settings and paired interval. `main.py`
recalculates the annual totals and weighted flight fractions from those records.
Live CoCiP runs use a separate environment described in [CONTRAILS.md](CONTRAILS.md).
The submission also contains the saved FL410 and 10 km report comparisons in
`results/report_sensitivities/`.

To run the tests, use `python -m pytest -q` in the activated environment.
Tests that require the supplied data in the repository root or the separate
CoCiP environment skip when those inputs or dependencies are absent.

### T4 valuation and assumptions

- Mortality is calculated cell by cell using 65% of each cell's population
  as the share aged 30 or over for both pollutants. T4 uses annual-mean ozone
  in ppbv as a proxy for MDA8 and annual-mean PM₂.₅ in µg/m³.
  The air-quality valuation covers the existing NOₓ-driven responses.
- Climate damages use signed tonnes CO₂e and the Tutorial 4 value of
  **$226 per tonne** in 2024 USD. The NOₓ factor is **34.7 kg CO₂e per kg
  NOₓ on the NO₂ mass basis**. CO₂ covers direct cruise emissions.
- The tutorial's US value of a statistical life uses the 2006 and 2024
  calendar-year means of [real GDP per capita](https://fred.stlouisfed.org/data/A939RX0Q048SBEA)
  and the annual [GDP deflator](https://fred.stlouisfed.org/data/A191RD3A086NBEA).
  Those inputs give **$12.93 million in 2024 USD**.
- The [EIA 2024 Gulf Coast jet fuel spot price](https://www.eia.gov/dnav/pet/hist/eer_epjk_pf4_rgc_dpgA.htm)
  is **$2.338 per US gallon**, or **$0.772/kg** assuming 0.8 kg/L. SAF
  costs twice as much per kg.
- SAF net benefit is avoided environmental damages minus extra fuel
  expenditure. The advanced interval carries through the paired
  contrail date-sampling uncertainty. Other valuation inputs are held
  fixed for that interval.

## Run T2 and open your results

From the QAEI project directory:

```powershell
.\.tools\python\python.exe -m qaei.T2_atmos .
```

The final `.` means the current directory contains `Emissions/`, `GC_Output/`
and `QAEI_Contrails/`. For data stored elsewhere, replace it with a quoted path.
The calculation reads the atmospheric case, baseline, population and C48 grid
from `GC_Output/`; the already-inspected emissions file informs the normalization
caveat but is not needed at runtime. It does not run GEOS-Chem or use contrails.

Open these files in **`T2_results/`** in VS Code:

| File | Contents |
|---|---|
| `summary.txt` | Readable BAU/SAF scalar results, units in labels, and assumptions |
| `summary.json` | The same numerical results plus array-key/unit metadata |
| `fields.npz` | Annual fuel grid, coordinates, BAU/SAF atmospheric fields and population |
| `Fuelburn.png` | BAU annual cruise fuel per 1° cell, kg/km²; log colour scale |
| `Ozone.png` | BAU annual-mean surface ozone change, pptv |
| `PM.png` | BAU annual-mean surface PM2.5 change, ng/m³ |

The PNGs show BAU. Both scenarios are included in the summaries and NPZ.
Rerunning overwrites these generated files. Use separate output directories
when comparing airlines or altitudes:

```powershell
.\.tools\python\python.exe -m qaei.T2_atmos . --airline BUDGET --output-dir T2_results/Budget
.\.tools\python\python.exe -m qaei.T2_atmos . --airline LEGACY --output-dir T2_results/Legacy
.\.tools\python\python.exe -m qaei.T2_atmos . --altitude-ft 41000 --output-dir T2_results/FL410
```

### T2 method and assumptions

Fuel is allocated equally among great-circle waypoints at ≤1 km spacing, using
1° horizontal and 100 m vertical bins. The annual grid conserves T1 fuel. The
vertical grid starts at 0 m and extends one bin above its highest occupied lower
edge; its altitude edges are saved. Both directions follow the same track.

For each atmospheric field, `change = (case - baseline) × annual_NOx / 28.1e6`.
Arrays are converted to float64 before subtraction. NOx uses an NO2 mass basis.
The 28.1 million kg/year reference follows the specification, although the
provided emissions files integrate to 28.0 million; changing that denominator
would change results by approximately 0.36%. No alternative is silently applied.

Ozone burden comes from summed ozone mass. Column ozone uses vertically summed
ozone mass divided by 0.048 kg/mol and cell area, then converted to DU and
molecules/cm². Mixing-ratio helpers use air molar mass **0.02897 kg/mol**;
using 28.97 with air in kg would introduce a factor-of-1000 error. Surface ozone
is stored in mol/mol and PM in kg/m³ internally, then displayed as pptv and
ng/m³. Population weighting uses `pop` counts, never density or area twice.

The basic method scales **both ozone and PM with NOx only**. SAF therefore gives
0.95 times the BAU atmospheric change; its reduced sulphur and soot are not
separately represented in these archived CTM cases. Changing cruise altitude
changes T1 emissions and the fuel grid, but does not change the archived CTM
spatial response. These limitations apply to future health calculations too.

Premium defaults give:

| Metric | BAU | SAF |
|---|---:|---:|
| CTM scale factor | 0.0032269681 | 0.0030656197 |
| Global ozone change (Tg) | 0.0005472467 | 0.0005198843 |
| Population-weighted ozone change (pptv) | 0.01774387 | 0.01685668 |
| Population-weighted PM change (ng/m³) | 0.001661109 | 0.001578054 |

These are annual-mean concentration changes attributable to one year's
operations, not emissions masses or deaths.

### Reuse numerical fields

`summary.json` includes an `array_units` entry for every key in `fields.npz`.
Regular fuel arrays have axes `[altitude, latitude, longitude]` or
`[latitude, longitude]`; cubed-sphere surface fields use `[face, y, x]` and ozone
mass uses `[level, face, y, x]`. Coordinate edges, waypoints, cubed-sphere
centres/corners, cell area and population are included.

```python
import numpy as np
with np.load("T2_results/fields.npz", allow_pickle=False) as fields:
    print(fields.files)
    ozone_pptv = fields["BAU_dO3_sfc_molmol"] * 1e12
    pm_ngm3 = fields["BAU_dPM_sfc_kgm3"] * 1e12
```

The `AtmosResult` returned by `process_atmos` keeps SI surface concentrations,
ozone burden in Tg, column quantities, population and cell areas. Its
`dO3_sfc_pptv` and `dPM_sfc_ngm3` properties provide display-unit conversions.
`run_assessment` combines both T1/T2 scenarios with the fuel grid and coordinates.

### Offline maps and setup

Matplotlib and Cartopy are included in `requirements.txt`. Maps use the
public-domain Natural Earth 110m coastlines in `assets/cartopy/`; include these
small shapefile components when sharing the code. To regenerate missing assets,
run this once with network access:

```powershell
.\.tools\python\python.exe scripts/setup_maps.py
```

Subsequent T2 runs never download map data. Missing assets produce an explicit
setup instruction. Matplotlib's default font cache is kept in `.cache/matplotlib/`
to avoid shared Windows user-directory permission conflicts.

## Validation

Run `python -m pytest -q` with your environment's interpreter. Unit checks cover
spherical geometry, antimeridian routing, fuel conservation, burden/column units,
population weighting and linear scaling. Data-dependent tests additionally
check all three archived cases, Premium reference results and offline PNG/NPZ
generation. Those tests skip when the uncommitted coursework data are absent.

## Run T1

From this directory, using the workspace-local Python installed during setup:

```powershell
.\.tools\python\python.exe -m qaei.T1_mission
.\.tools\python\python.exe -m qaei.T1_mission --airline BUDGET
.\.tools\python\python.exe -m qaei.T1_mission --altitude-ft 51000
.\.tools\python\python.exe -m pytest -q
.\.tools\python\python.exe scripts/inspect_data.py .
```

The local embedded Python 3.12.10 and its packages live in the ignored `.tools/`
directory. Its search path is configured for this checkout; recreate an
environment if moving or cloning the project. No system PATH changes were made.

Pytest uses `.pytest_tmp/` for disposable test files, configured in
`pytest.ini`, to avoid Windows permissions conflicts in the shared system Temp
folder. Pytest clears this dedicated scratch directory on each run.

For a normal Python 3.12 installation on a fresh checkout:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m qaei.T1_mission
.\.venv\Scripts\python.exe -m pytest -q
```

NumPy runs the mission model; pytest runs the checks. xarray and netCDF4 are
for the data inspector. No dataset or network connection is needed to run T1.
The installed local environment also includes pypdf for reading tutorial cards.

The T1 command prints both scenarios as JSON with an explicit units header.
It does not save a file automatically. To save a T1 snapshot:

```powershell
.\.tools\python\python.exe -m qaei.T1_mission | Out-File -Encoding utf8 T1_results.json
```

## Follow the calculation

1. `config.py`: aircraft and EEDB cards, airports, constants and assumptions.
2. `dms_to_deg`, `isa`, `cruise_mission`: coordinates, atmosphere, distance and time.
3. `cruise_fuel`: Breguet burn using final mass = MOEW + payload + carried reserve.
4. `calc_LTO`, `LTO_fuel_emissions`: contextual cycle and species unit conversion.
5. `NOx_EI`, `nvPM_EI`: per-engine reference flow, sorted interpolation and EIs.
6. `cruise_emissions`, `run`: species totals, scenario factors and annual scaling.

`run(cfg, scen)` returns a `MissionResult`: `D_m`, `t_s`, `V_m_s`, `h_m`,
mass and flow diagnostics, `per_flight`, `annual`, `emission_indices`, and `lto`.
Mass dictionaries contain `fuel`, `CO2`, `H2O`, `SO2`, `SO4`, `NOx`,
`nvPM_mass` in kg and `nvPM_number` in particles (#).
NOx is on an NO2 mass basis. EIs are kept separate from annual totals:
`EI_NOx` is g/kg, `EI_m` is kg/kg and `EI_n` is #/kg.
These returned EIs already include the scenario factors; future contrail code
must not halve SAF's returned `EI_n` a second time.
LTO remains an unscaled reference-engine cycle, separate from annual cruise totals.

## Premium reference results

At FL450, zero humidity and no reserve:

| Quantity | BAU | SAF |
|---|---:|---:|
| Great-circle distance | 11,237.58 km | same |
| Cruise speed / duration | 259.66 m/s / 12.0217 h | same |
| MOEW / payload / final mass | 23,200 / 1,140 / 24,340 kg | same |
| Cruise fuel per flight | 15,797.71 kg | same |
| Total / per-engine fuel flow | 0.365028 / 0.182514 kg/s | same |
| NOx EI | 7.86292 g/kg | ×0.95 |
| NOx per flight | 124.216 kg | ×0.95 |
| Annual NOx | 90.678 t | ×0.95 |
| Annual CO2 | 36,442.16 t | same |
| Annual fuel | 11,532.33 t | same |
| nvPM mass and number | modelled from BR725 EIs | ×0.5 |
| SO2 and SO4 | from 600 ppm sulphur | zero |

The Breguet reference of 15,805 kg in the brief is rounded; the implemented
equation gives 15,797.71 kg with standard gravity. BAU NOx EI at
FL410/450/510 is 7.88584/7.86292/7.92550 g/kg, within 1% of 7.9 throughout
these reference points. Mass and annual checks use the brief's stated tolerances.

## Assumptions and limits

| Setting | Default and interpretation |
|---|---|
| Flights/year | 730; reverse flight assumed identical in T1 |
| Premium cruise altitude | 45,000 ft, configurable up to 51,000 ft ceiling |
| Budget / Legacy altitude | 35,000 ft each, assumed for comparison |
| Humidity | `q=0`, kg H2O/kg dry air, matching the tutorial convention |
| Reserve | Disabled; set positive `reserve_kg` when enabling it |
| LHV / overall efficiency | 43.2 MJ/kg / 0.3 |
| Passenger plus baggage | 100 kg per occupied seat |
| BAU / SAF sulphur content | 600 ppm / zero, kg sulphur/kg fuel |
| SAF changes | NOx ×0.95; nvPM number and mass ×0.5; fuel and CO2 unchanged |
| NOx interpolation | Log–log BFFM2; endpoint clamping; altitude and humidity correction |
| nvPM interpolation | Linear in reference fuel flow; endpoint clamping; no altitude EI correction |
| Flight model | Constant Mach and altitude, great circle, no wind or climb/descent |
| ISA | Troposphere to 11 km, isothermal 11–20 km; higher inputs rejected |

The BR725 nvPM EI peaks at climb-out, so linear interpolation preserves its
nonmonotonic shape. MEEM raises `NotImplementedError`; optional particle sizing
is deferred. Capacity and MTOW checks raise `ValueError` even with Python
assertions disabled. With reserve enabled, the capacity check includes both
burned fuel and carried reserve. This is a simplified cruise model, not a
complete operational fuel plan.

Aircraft, engine and airport cards are transcribed from Tutorial 1 pp. 16–22.
Load factors and scenarios follow the coursework specification. All card inputs and
named model assumptions are in `config.py`.

## Preliminary data inspection

See `DATA_INSPECTION.md`. All three supplied data folders are now present,
including the LONG case, baseline, population, grid and monthly contrails.
LONG has 365 finite contrail EF values and its NOx input integrates to
28.0 Gg/year, differing slightly from the brief's 28.1. Population cell counts
are in `pop`; `pop_per_m2` has misleading unit attributes. These details
are documented in the T2 implementation; T1 results are unchanged.
The inspection script lists all files, reports
NPZ keys/shapes and NetCDF dimensions/units, checks `ef` NaNs when present, and
integrates recognized NOx fluxes using cell areas and 365.25 days/year.
It never enables pickle loading for object arrays. Unknown units or unreadable
files are reported as errors and give a nonzero exit status.

Coursework input PDFs, NetCDF and NPZ files, local tools and generated
assessment folders are ignored by Git. The compact CoCiP JSON is kept with
the source so the assessment can be reproduced from the supplied inputs.
