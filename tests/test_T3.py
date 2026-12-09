"""Contrail units, scenario handling, checkpoints and matched survival tests."""

from copy import deepcopy
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

import config as C
from qaei import T3_contrails as T3

advanced_env = pytest.mark.skipif(importlib.util.find_spec("pycontrails") is None,
                                  reason="Run advanced tests using the isolated contrails environment")


def test_gwp_signed_conversion():
    assert T3.ef_to_co2e(-2.1e12*1460)/1000 == pytest.approx(-909.21, rel=1e-4)
    assert T3.ef_to_co2e(0) == 0
    with pytest.raises(ValueError):
        T3.ef_to_co2e(np.nan)


def test_stats_include_zero():
    s = T3.contrail_stats([-2, 0, 4, 6], 2, n_flights=100)
    assert s["EF_annual_J"] == 200
    assert s["warming_pct"] == 50
    assert s["cooling_pct"] == 25
    assert s["zero_pct"] == 25


def test_flight_timing_mass_flow_and_saf():
    cfg = C.AIRLINES["PREMIUM"]
    bau = T3.flight_arrays(cfg, C.SCENARIOS["BAU"], "2019-01-15", "outbound")
    saf = T3.flight_arrays(cfg, C.SCENARIOS["SAF"], "2019-01-15", "outbound")
    ret = T3.flight_arrays(cfg, C.SCENARIOS["BAU"], "2019-01-15", "return")
    dt = np.diff(bau["time"])/np.timedelta64(1, "s")
    assert dt.min() > 0 and dt.max() <= 60
    assert bau["time"][0] == np.datetime64("2019-01-15T09:00:00")
    assert bau["altitude"][0] == 13716
    assert ret["longitude"] == pytest.approx(bau["longitude"][::-1])
    assert ret["latitude"] == pytest.approx(bau["latitude"][::-1])
    burned = np.sum(bau["fuel_flow"][:-1]*dt)
    assert burned == pytest.approx(bau["aircraft_mass"][0]-bau["aircraft_mass"][-1])
    assert bau["fuel_flow"][0] == pytest.approx(0.3650280083)
    assert saf["nvpm_ei_n"] == pytest.approx(bau["nvpm_ei_n"]*0.5)
    assert saf["fuel_flow"] == pytest.approx(bau["fuel_flow"])


def test_offline_aggregation_excludes_sensitivity(tmp_path):
    for tag, ef, dt in (("a", -10, 30), ("b", 20, 30), ("sensitivity", 500, 15)):
        (tmp_path/f"{tag}.json").write_text(json.dumps(dict(job_id=tag, scenario="BAU", status="complete", EF_J=ef,
                                                            settings=dict(dt_min=dt, humidity_rhi_adj=.95))))
    result = T3.advanced(tmp_path)["BAU"]
    assert result["EF_total_J"] == 10
    assert result["flights"] == 2
    assert result["cooling_pct"] == 50
    with pytest.raises(ValueError, match="Missing"):
        T3.advanced(tmp_path, expected_jobs=["missing"])
    (tmp_path/"b.json").write_text(json.dumps(dict(job_id="b", scenario="BAU", status="failed", EF_J=None)))
    with pytest.raises(ValueError, match="failed"):
        T3.advanced(tmp_path)


def test_signature_changes_with_physics():
    cfg = deepcopy(C.AIRLINES["PREMIUM"])
    first = T3.cache_signature(cfg, C.SCENARIOS["BAU"], dict(dt_min=30))
    cfg["cruise_alt_ft"] = 41000
    assert first != T3.cache_signature(cfg, C.SCENARIOS["BAU"], dict(dt_min=30))


def test_author_parameterization_example():
    from qaei._vendor.lottermoser2025 import contrail_param
    from qaei.vortex_comparison import survival_fraction
    # Published supplementary example call, with its EI_H2O default 1.26.
    f, h, *_ = contrail_param(2, 217, 120, 2.8e14, .0115, 60.3, 15., 520., 0.)
    assert float(f) == pytest.approx(0.6031558936955113)
    assert h == pytest.approx(427, abs=2)
    f2, _ = survival_fraction(217, 120, 2.8e14, .0115, 60.3, 15, 520, version=2)
    f3, _ = survival_fraction(217, 120, 2.8e14, .0115, 60.3, 15, 520, version=3)
    assert f2 == pytest.approx(f3, abs=.02)
    with pytest.raises(ValueError):
        survival_fraction(217, 99, 2.8e14, .0115, 60.3, 15, 520)


@advanced_env
def test_real_pycontrails_input():
    flight = T3.prep_pycontrails_input(C.AIRLINES["PREMIUM"], C.SCENARIOS["SAF"], "2019-01-15", "outbound")
    assert flight.attrs["aircraft_type"] == "GLF6"
    assert flight.attrs["n_engine"] == 2
    assert flight["nvpm_ei_n"][0] == pytest.approx(0.5*1.4480899633096445e15)


@advanced_env
def test_resource_limit(tmp_path):
    from qaei.contrail_runner import resource_check
    with pytest.raises(RuntimeError, match="Resource limit"):
        resource_check(tmp_path, max_gb=.000000001, min_free_gb=0, additional_bytes=10)


@advanced_env
def test_failed_met_is_checkpointed_and_retried(tmp_path, monkeypatch):
    from qaei import contrail_runner as runner
    calls = []
    def fail_met(*args, **kwargs):
        calls.append(1)
        raise ValueError("Missing meteorology")
    monkeypatch.setattr(runner, "fetch_met", fail_met)
    for _ in range(2):
        record = runner.run_job(C.AIRLINES["PREMIUM"], "BAU", "2019-01-15", "outbound",
                                tmp_path/"results", tmp_path/"met", runner.settings())
        assert record["status"] == "failed" and record["EF_J"] is None
        assert "Missing meteorology" in record["error"]
    assert len(calls) == 2


@advanced_env
def test_incompatible_resume_rejected(tmp_path):
    from qaei import contrail_runner as runner
    root = tmp_path/"results"
    root.mkdir()
    (root/"2019-01-15_outbound_BAU_30min_0.95.json").write_text(json.dumps(
        dict(signature="stale-inputs", status="complete")))
    with pytest.raises(ValueError, match="Incompatible"):
        runner.run_job(C.AIRLINES["PREMIUM"], "BAU", "2019-01-15", "outbound",
                       root, tmp_path/"met", runner.settings())


@advanced_env
def test_native_region_selected_before_pressure_conversion(monkeypatch):
    import xarray as xr
    from qaei import contrail_runner as runner
    coords = dict(time=[np.datetime64("2019-01-01")], model_level=[1],
                  latitude=[-90., 0., 30., 90.], longitude=[0., 10., 90., 180., 270., 350.])
    native = xr.Dataset({"t": (tuple(coords), np.ones((1, 1, 4, 6))*220)}, coords=coords)
    surface = native.t.isel(model_level=0, drop=True)*0+101325
    monkeypatch.setattr(runner.arco_era5, "_open_arco_model_level_stores", lambda *_: (native, surface))
    def conversion(ds, levels, sp):
        assert ds.sizes["latitude"] == 1 and ds.sizes["longitude"] == 4
        assert sp.sizes["longitude"] == 4
        return ds.rename(model_level="level").assign_coords(level=levels)
    monkeypatch.setattr(runner.model_levels, "ml_to_pl", conversion)
    source = runner.RegionalERA5ARCO(time="2019-01-01", variables=["t"], pressure_levels=[200], cachestore=None)
    met = source.regional_metdataset((-100, 10, 20, 40))
    assert met.data.sizes["longitude"] == 4
    assert "t" in met.data
    final = source.finish_regional_window(met.data)
    assert "t" not in final.data
    assert final.data.air_temperature.attrs["units"] == "K"
    assert final.data.attrs["dataset"] == "ERA5"


@advanced_env
def test_hourly_arco_window_can_resume_offline(tmp_path, monkeypatch):
    import xarray as xr
    from pycontrails import MetDataset
    from qaei import contrail_runner as runner

    def regional_data(source, bounds):
        coords = dict(longitude=[0.0, 1.0], latitude=[40.0, 41.0],
                      level=source.pressure_levels, time=source.timesteps)
        shape = tuple(len(values) for values in coords.values())
        variables = {
            (var.standard_name if source.is_single_level else var.short_name):
                (tuple(coords), np.ones(shape)) for var in source.variables
        }
        return MetDataset(xr.Dataset(variables, coords=coords))

    flight = dict(longitude=np.array([0.5]), latitude=np.array([40.5]),
                  time=np.array(["2019-01-15T09"], dtype="datetime64[h]"))
    cfg = {**runner.settings(), "max_age_h": 0}
    monkeypatch.setattr(runner.RegionalERA5ARCO, "regional_metdataset", regional_data)
    met, rad = runner.fetch_met(flight, tmp_path, cfg, 1, 0)
    assert len(list(tmp_path.glob("*.nc"))) == 8  # 4 hourly files per dataset

    def reject_remote(*args):
        pytest.fail("A complete hourly cache must not fetch weather again")

    monkeypatch.setattr(runner.RegionalERA5ARCO, "regional_metdataset", reject_remote)
    cached_met, cached_rad = runner.fetch_met(flight, tmp_path, cfg, 1, 0)
    xr.testing.assert_identical(cached_met.data, met.data)
    xr.testing.assert_identical(cached_rad.data, rad.data)
    assert cached_rad.data.top_net_solar_radiation.attrs["units"] == "J m**-2"


@advanced_env
def test_stock_cocip_synthetic_and_comparison(tmp_path, monkeypatch):
    """Exercise real CoCiP offline under synthetic uniform cold/supersaturated conditions."""
    import xarray as xr
    from pycontrails import MetDataset
    from pycontrails.physics import thermo
    from qaei.contrail_runner import make_model, settings
    from qaei.vortex_comparison import compare_wake

    coords = dict(longitude=[-180., -90., 0., 90., 180.], latitude=[-90., 0., 90.],
                  level=list(C.CONTRAIL_PRESSURE_LEVELS_HPA),
                  time=np.arange("2019-01-15T07", "2019-01-17T00", dtype="datetime64[h]"))
    shape = tuple(len(v) for v in coords.values())
    dims = tuple(coords)
    temp = np.full(shape, 210.)
    p = np.asarray(coords["level"])[None, None, :, None]*100
    q = np.broadcast_to(thermo.q_sat_ice(temp, p)*1.25, shape)
    values = dict(air_temperature=temp, specific_humidity=q, eastward_wind=np.zeros(shape),
                  northward_wind=np.zeros(shape), lagrangian_tendency_of_air_pressure=np.zeros(shape),
                  specific_cloud_ice_water_content=np.zeros(shape))
    met = MetDataset(xr.Dataset({k: (dims, v) for k, v in values.items()}, coords=coords,
                                attrs=dict(provider="ECMWF", dataset="ERA5", product="reanalysis")))
    radcoords = {**coords, "level": [-1]}
    rshape = tuple(len(v) for v in radcoords.values())
    rad = MetDataset(xr.Dataset({"top_net_solar_radiation": (dims, np.full(rshape, 100*3600.)),
                                "top_net_thermal_radiation": (dims, np.full(rshape, -250*3600.))},
                               coords=radcoords, attrs=dict(provider="ECMWF", dataset="ERA5", product="reanalysis")))
    for key in ("top_net_solar_radiation", "top_net_thermal_radiation"):
        rad.data[key].attrs["units"] = "J m**-2"
    met_seed, rad_seed = met.data.copy(deep=True), rad.data.copy(deep=True)
    flight = T3.prep_pycontrails_input(C.AIRLINES["PREMIUM"], C.SCENARIOS["BAU"], "2019-01-15", "outbound")
    cfg = settings()
    cfg["max_age_h"] = 1
    model = make_model(met, rad, cfg)
    result = model.eval(flight)
    assert np.isfinite(result["ef"]).all()
    assert result["ef"].sum() > 0
    comparison = compare_wake(model, C.AIRLINES["PREMIUM"]["wingspan_m"])
    assert (comparison.status == "matched").any()
    good = comparison[comparison.status == "matched"]
    np.testing.assert_allclose(good.lu2025_survival_of_soot,
                               good.lu2025_survival_of_ice*good.activation_fraction)
    # Verify real model -> checkpoint -> offline report, without any network.
    from qaei import contrail_runner as runner
    monkeypatch.setattr(runner, "fetch_met", lambda *args: (
        MetDataset(met_seed.copy(deep=True)), MetDataset(rad_seed.copy(deep=True))))
    record = runner.run_job(C.AIRLINES["PREMIUM"], "BAU", "2019-01-15", "outbound",
                            tmp_path/"cache", tmp_path/"met", cfg)
    assert record["status"] == "complete", record.get("error")
    assert record["EF_J"] > 0
    root = Path(__file__).resolve().parents[1]
    if (root/"QAEI_Contrails"/"LONG_01.npz").exists():
        summary = runner.report(tmp_path/"cache", tmp_path, root, C.AIRLINES["PREMIUM"])
        assert summary["completed"] == 1 and summary["annual_estimate"] is None
        for name in ("summary.txt", "summary.json", "per_flight.csv", "Pilot_EF.png", "Vortex_comparison.png", "Formation_conditions.png"):
            assert (tmp_path/name).stat().st_size > 0
