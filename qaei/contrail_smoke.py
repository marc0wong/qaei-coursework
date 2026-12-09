"""Single-flight adaptation of the official ARCO CoCiP notebook, with bounded regional caching."""

from pathlib import Path
import time

import numpy as np
from pycontrails import Flight
from pycontrails.models.cocip import Cocip
from pycontrails.models.humidity_scaling import ConstantHumidityScaling
from pycontrails.models.ps_model import PSFlight

from qaei.contrail_runner import fetch_met, settings, write_json


def run_smoke(cache, output, max_gb, min_free_gb):
    """Run the notebook's B738 LAX–JFK FL350 example; EF J, elapsed s, no G650ER substitutions.

    Regional downselection and one altitude replace the notebook's global load
    and altitude sweep to respect the agreed resource limits. All physical
    settings are the notebook's: 1-minute integration, 8h age, rhi_adj=.95.
    """
    start = time.perf_counter()
    flight = Flight(longitude=[-118.40, -73.78], latitude=[33.94, 40.64],
                    altitude_ft=[35000, 35000],
                    time=[np.datetime64("2019-01-01T00"), np.datetime64("2019-01-01T04:30")],
                    aircraft_type="B738", flight_id="official_ARCO_FL350").resample_and_fill()
    cfg = settings(dt_min=1)
    cfg["max_age_h"] = 8
    status_path = Path(output)/"smoke.json"
    write_json(status_path, {"status": "running", "stage": "fetching ERA5 weather"})
    try:
        met, rad = fetch_met(flight, cache, cfg, max_gb, min_free_gb)
        write_json(status_path, {"status": "running", "stage": "evaluating CoCiP"})
        model = Cocip(met=met, rad=rad, dt_integration="1min", max_age="8h",
                      aircraft_performance=PSFlight(), humidity_scaling=ConstantHumidityScaling(rhi_adj=0.95))
        result = model.eval(flight)
        ef = result["ef"]
        if not np.isfinite(ef).all():
            raise ValueError("Smoke example returned nonfinite EF")
    except (Exception, KeyboardInterrupt) as exc:
        error = f"{type(exc).__name__}: {exc}" if str(exc) else type(exc).__name__
        write_json(status_path, {"status": "failed", "error": error,
                                 "runtime_s": time.perf_counter()-start})
        raise
    info = dict(status="complete", source="https://py.contrails.org/notebooks/ARCO-ERA5.html",
                adaptations="Regional materialisation and single FL350 flight; physical model settings unchanged",
                EF_J=float(ef.sum()), runtime_s=time.perf_counter()-start)
    write_json(status_path, info)
    print(info, flush=True)
