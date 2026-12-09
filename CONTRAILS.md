# Advanced contrail assessment

This implements Set 3 with pyContrails CoCiP. T1 emissions and T2 atmospheric
composition remain basic methods. The standalone Lottermoser–Unterstrasser
comparison is a separate diagnostic. The submitted FL450 annual estimate uses
the completed 24-date sample in `results/cocip_cache/premium_sample.json`.

## Environment and commands

The examples use the original local interpreter, `.tools/contrails-python/python.exe`.
For another machine, create a separate Python 3.12 virtual environment, install
`requirements-contrails-lock.txt` in it, and use its Python executable in each
command. `requirements-contrails.txt` lists direct dependencies. The submitted
assessment in `main.py` reads the saved sample without this environment.

```powershell
# List the 16 pilot flights and three sensitivity jobs without downloading.
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --dry-run

# Live ARCO smoke check: B738 LAX–JFK example from the official notebook.
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --mode smoke

# Four seasonal dates, two directions, BAU/SAF, plus sensitivity checks.
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --mode pilot

# Resume/retry one date; settings-compatible completed jobs are skipped.
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --mode selected --dates 2019-01-15

# Rebuild summaries/figures entirely offline from saved results.
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --mode summarize

# Advanced tests, including a real CoCiP evaluation with synthetic weather.
.\.tools\contrails-python\python.exe -m pytest tests/test_T3.py -q
```

The `--mode annual` command below schedules every date of 2019. The submitted
assessment uses the sampled dates recorded in the sample JSON. To regenerate
those case simulations, pass the `sample_dates` list as space-separated dates
with `--mode selected --dates` and choose `--output-dir T3_sample_results`.
The FL450 runs share `.cache/arco` with the sensitivities. The original sample
used `--max-cache-gb 85 --min-free-gb 40`.

```powershell
.\.tools\contrails-python\python.exe scripts/run_cocip.py . --mode annual --production-reviewed
```

This schedules 365 days × two directions × two scenarios (1,460 simulations,
representing 730 flights per scenario). The pilot has only eight nominal
flights per scenario and is never silently extrapolated into annual impacts.

## Physics and inputs

- CoCiP 0.66.1 handles SAC formation, activation, wake losses, persistence,
  spreading, lifetime, optical properties, shortwave/longwave radiation and EF.
- The flight is an idealised constant-altitude great circle with ≤60 s waypoint
  intervals. It starts at 09:00 UTC in each direction, not a linked operational
  return schedule. Climb, descent and winds affecting aircraft ground speed are
  omitted. CoCiP uses ERA5 winds for contrail transport.
- Inputs are G650ER/GLF6, 30.35 m wingspan, two BR725 engines, total-aircraft
  fuel flow, declining mass and T1 scenario-adjusted particle EI. No automatic
  aircraft performance or emissions model replaces these inputs.
- SAF's particle EI is halved **once by T1**. CoCiP is rerun directly; the
  basic archive's assumed 0.7 EF factor is never applied to advanced results.
- Water EI is explicitly 1.24 kg/kg, matching T1 rather than a library default.
- Flight altitude defaults to FL450 (13,716 m). CoCiP's upper domain is explicitly
  16,000 m so the G650ER is not rejected by its standard 13,000 m limit.
- Baseline evolution uses 30 min timesteps and a 20 h maximum age. Sensitivities
  use 15 min steps on the first outbound BAU flight, and no humidity adjustment
  on January/July outbound BAU. Baseline uses `ConstantHumidityScaling(rhi_adj=.95)`,
  matching the official ARCO notebook, without tuning to the supplied archive.
- EF (J) is summed from the **lifetime-integrated flight output**, once. The
  evolution table is diagnostic and is not added again. Signed kg CO2e follows
  the coursework GWP100 convention: efficacy .42, AGWP100 8.8e-14 W m-2 yr kg-1,
  Earth area 5.1e14 m2 and 365.25 days/year. Negative EF is retained as cooling.

## Meteorology and resources

ERA5 comes from public ARCO stores through `ERA5ARCO`, without CDS credentials.
The same Google Storage objects are accessed via public HTTPS rather than the
GCS filesystem's experimental bucket-discovery path. A version-pinned adapter
crops the **native grid before** the library's unchanged model-to-pressure-level
conversion; cropping afterwards still materialises global conversion blocks.
Tests verify this ordering. This adapter uses a private upstream store-opening
helper, so revalidate it before upgrading pyContrails.

Pressure levels cover 70–400 hPa, including wake descent. CoCiP's required and
optional meteorological fields and radiation are retrieved. The time domain
starts one hour before cruise and ends at least 20 h after arrival, with two
extra hours for interpolation/radiation timing. The spatial buffer is 20 degrees.
Unsupported dateline routes fail explicitly; the chosen LAX–JMK route is supported.
Interpolation out of bounds is an error, not zero EF.

Regional meteorology is cached under `.cache/arco/`, shared between both
directions and scenarios. Hourly results are checkpointed individually, using
four parallel raw-chunk reads within each conversion. The runner assembles a
complete cached window offline and supplies CoCiP with standardized ERA5
variable names and units. It stores one copy of each hour. Default limits
are 20 GB processed cache and at least 20 GB free disk, checked before each load.
Raw network transfer can exceed processed-cache size. Existing cache files are
never automatically deleted; reaching a limit checkpoints a failed job and stops.
Use `--max-cache-gb` and `--min-free-gb` to change limits deliberately. The smoke
example is reduced to one FL350 flight and a regional domain rather than the
notebook's global dataset/altitude sweep; its physical model settings are unchanged.

## Saved outputs and interpretation

`T3_results/` contains `plan.json`, `summary.txt`, `summary.json`, `per_flight.csv`,
plots, and `cache/` with one job JSON, flight NetCDF, vortex CSV and (where present)
evolution CSV. The JSON is the atomic completion checkpoint. It records settings,
input fingerprint, elapsed seconds, warnings, meteorology-cache bytes and failure
status. Completed jobs are reused only with matching inputs and a valid flight
cache. Failed jobs retry on rerun. Failed/missing jobs are never interpreted as
zero forcing or dropped from the requested-job list.

Plots include per-flight EF/CO2e, a supplied-archive comparison, example RHi/SAC
conditions and the vortex-survival scatter when matched states exist. No-contrail
flights are valid, including an entire pilot with no persistent contrails. In that
case there may be no matched wake states; this is reported rather than fabricated.

The supplied archive's times are 01:00 although the specification says 09:00 UTC.
We follow the specification and record this mismatch. The pilot comparison is a
configuration comparison, not independent validation; archived inputs need not
match the G650ER's selected altitude, particle EI or other settings.

The offline `advanced()` reader excludes timestep/humidity sensitivity runs by
default to prevent double counting; explicit requested job IDs can be selected.
It reports completed-flight totals and percentages, not an annual estimate for
partial coverage. `summary.json` includes a rough annual runtime projection from
measured nominal job times, including meteorology cache reuse; it is not a
guarantee of production runtime or a climate uncertainty interval.

## Premium FL410 sensitivity

After the 24-date FL450 sample is complete, rerun its dates, clock times,
directions and fuels at fixed FL410 from the cached weather:

```powershell
.\.tools\contrails-python\python.exe scripts/run_legacy_sample.py --airline PREMIUM --cruise-altitude-ft 41000
```

The command reads the existing local ERA5 and radiation hours and writes
`T3_premium_41000ft_sample_results/`. Completed flight checkpoints are reused
on restart. The sensitivity changes the cruise level and uses T1 inputs for
that level. Its cost-benefit comparison substitutes the FL410 contrail
forcing into the FL450 valuation to isolate the contrail effect.

## Premium 10 km archive comparison

Run both directions on the 24 sampled BAU dates at the archive's 10 km
cruise altitude, using the same local ARCO windows and the FL450 case's
aircraft inputs:

```powershell
.\.tools\contrails-python\python.exe scripts/run_premium_archive_sample.py
```

The runner reuses completed checkpoints. It saves the two-direction
estimate in `T3_premium_sample_results/two_direction_10000m.json`.
The separate `archive_comparison_10000m.json` applies the archive's
return convention to both datasets by assigning the outbound forcing to
both legs and applying the monthly sample weights.

Once BAU is complete, run the matched 10 km SAF case:

```powershell
.\.tools\contrails-python\python.exe scripts/run_premium_10km_saf.py
```

This reuses the BAU checkpoints and one cached weather window per date.
It saves the 48 SAF checkpoints and the paired fuel comparison in
`T3_premium_sample_results/saf_comparison_10000m.json`. The two-direction
fuel difference is used for cost--benefit. The separate estimate that
sets return forcing equal to outbound forcing matches the archive's
assumption for comparing its 30% reduction factor.

The FL410 sunlight comparison uses the BAU evolution CSVs in
`T3_premium_41000ft_sample_results/flights/`. For each direction,
sum `rf_sw` and `rf_lw` separately, weighting each row by
`width * segment_length * dt_integration_seconds * days_in_month / 2`.
The negative of their ratio is the fraction of longwave warming offset
by shortwave cooling in this diagnostic.

## Vortex comparison

`qaei/_vendor/lottermoser2025.py` is the original Python code from the
[Lottermoser and Unterstrasser (2025) supplement](https://doi.org/10.5194/acp-25-7903-2025-supplement),
which carries a [CC BY 4.0 notice](https://creativecommons.org/licenses/by/4.0/)
with possible exceptions for individual components. `qaei/vortex_comparison.py`
wraps its U2016, LU2025 bisection and LU2025 analytical-fit versions.

Matching uses actual CoCiP SAC-stage ambient temperature, RHi, activated ice EI,
stable stratification, aircraft mass, speed, air density and wingspan. Water
emission is derived from aircraft-total fuel flow divided by speed (g/m), and
circulation from aircraft lift and initial vortex spacing. Dry/unstable states
are labelled unsupported, not assigned invented survival fractions. Survival
is reported relative to activated ice and relative to emitted soot separately;
activation is not applied twice. CoCiP's minimum-ice initialization can make its
effective activation differ from the raw activation fit.

This is a comparison of alternative parameterizations at matched inputs, not a
new prediction of EF from LU2025. The study's aircraft/parameter validation does
not establish accuracy for the smaller G650ER; extrapolation is explicit.

References:

- ARCO example: https://py.contrails.org/notebooks/ARCO-ERA5.html
- CoCiP: https://py.contrails.org/api/pycontrails.models.cocip.Cocip.html
- Lottermoser & Unterstrasser (2025): https://doi.org/10.5194/acp-25-7903-2025
- Supplement: https://doi.org/10.5194/acp-25-7903-2025-supplement
