"""T2 checks: spherical geometry, conserved fuel, physical units and archived CTM scaling."""

import json
import math
from pathlib import Path

import numpy as np
import pytest

import config as C
from qaei import T2_atmos as T2

DATA_ROOT = Path(__file__).resolve().parents[1]
has_data = pytest.mark.skipif(not (DATA_ROOT/"GC_Output"/C.GC_BASELINE_FILE).is_file(),
                              reason="Coursework input data is not committed")


def test_waypoint_geometry_and_spacing():
    cfg = C.AIRLINES["PREMIUM"]
    mission = T2.T1_mission.run(cfg, C.SCENARIOS["BAU"])
    n = math.ceil(mission.D_m/1000)+1
    lat, lon = T2.calc_waypoints(cfg["origin"], cfg["destination"], n)
    assert [lat[0], lon[0]] == pytest.approx(cfg["origin"])
    assert [lat[-1], lon[-1]] == pytest.approx(cfg["destination"])
    phi, lam = np.radians(lat), np.radians(lon)
    haversine = np.sin(np.diff(phi)/2)**2 + np.cos(phi[:-1])*np.cos(phi[1:])*np.sin(np.diff(lam)/2)**2
    spacing = 2*C.EARTH_RADIUS_M*np.arcsin(np.sqrt(haversine))
    assert spacing.max() <= 1000.000001
    assert spacing.sum() == pytest.approx(mission.D_m, rel=1e-10)
    assert 66 < lat.max() < 68


def test_waypoint_dateline_identical_and_antipodal():
    lat, lon = T2.calc_waypoints((0, 179), (0, -179), 5)
    assert np.abs(lon).min() >= 179
    assert lat == pytest.approx(np.zeros(5))
    lat, lon = T2.calc_waypoints((30, 20), (30, 20), 5)
    assert lat == pytest.approx([30]*5)
    assert lon == pytest.approx([20]*5)
    with pytest.raises(ValueError, match="Antipodal"):
        T2.calc_waypoints((0, 0), (0, 180), 10)
    with pytest.raises(ValueError):
        T2.calc_waypoints((91, 0), (0, 0), 10)


def test_grid_area_and_fuel_conservation():
    areas = T2.calc_area(np.arange(-90, 91), np.arange(-180, 181))
    assert areas.shape == (180, 360)
    assert areas.sum() == pytest.approx(4*math.pi*C.EARTH_RADIUS_M**2, rel=1e-12)
    # +180 and -180 are the same bin, +90 belongs in the final latitude bin.
    grid = T2.grid_mission([0, 0, 90], [180, -180, 0], [0, 0, 100], [1, 2, 3])
    assert grid.shape == (2, 180, 360)
    assert grid[0, 90, 0] == 3
    assert grid[1, 179, 180] == 3
    assert grid.sum() == 6
    with pytest.raises(ValueError):
        T2.grid_mission([0], [0], 100, -1)


def test_burden_column_and_exposure_units():
    # Two layers each with one mole of air and 1% species, over two m².
    air = np.full((2, 1), 0.02897)
    vv = np.full((2, 1), 0.01)
    assert T2.calc_burden(vv, air, 0.048) == pytest.approx(0.00096)
    molecules, du = T2.calc_column(vv, air, np.array([2.0]))
    assert molecules == pytest.approx([0.01*6.02214076e23/1e4])
    assert du == pytest.approx([0.01/4.4615e-4])
    assert T2.calc_exposure([-1, 3], [1, 3]) == 2
    with pytest.raises(ValueError):
        T2.calc_exposure([1, 2], [0, 0])
    with pytest.raises(ValueError):
        T2.calc_exposure([1, 2], [1, -1])
    with pytest.raises(ValueError):
        T2.calc_column(vv, air, np.array([0]))


def test_ctm_linear_scaling_and_pm_conversion(monkeypatch):
    base = {"mean_sfc_O3": np.array([1e-8]), "mean_sfc_PM": np.array([10.]),
            "mean_global_O3": np.array([1e9]), "cs_area": np.array([2.])}
    case = {"mean_sfc_O3": np.array([3e-8]), "mean_sfc_PM": np.array([12.]),
            "mean_global_O3": np.array([1.1e9]), "cs_area": np.array([2.])}
    monkeypatch.setattr(T2, "load_gc", lambda *_: {"base": base, "case": case})
    ref = C.CTM_NOX_REFERENCE_KG_YR
    zero, one, two, saf = [T2.run_ctm("unused", "LONG", x*ref) for x in (0, 1, 2, 0.95)]
    for key in ("dO3_sfc_molmol", "dPM_sfc_kgm3", "dO3_mass_kg"):
        assert zero[key] == pytest.approx(np.zeros_like(zero[key]))
        assert two[key] == pytest.approx(one[key]*2)
        assert saf[key] == pytest.approx(one[key]*0.95)
    assert one["dPM_sfc_kgm3"] == pytest.approx([2e-9], abs=1e-20)


def test_loader_errors(tmp_path):
    with pytest.raises(FileNotFoundError, match="case file"):
        T2.load_gc(tmp_path, "LONG")
    with pytest.raises(ValueError, match="Unknown"):
        T2.load_gc(tmp_path, "NOT_AN_AIRLINE")
    folder = tmp_path/"GC_Output"
    folder.mkdir()
    np.savez(folder/C.GC_CASE_FILES["LONG"], mean_sfc_O3=np.zeros((2, 2)))
    with pytest.raises(ValueError, match="shape"):
        T2.load_gc(tmp_path, "LONG")


@has_data
@pytest.mark.parametrize("name", ["LONG", "EUR", "ATLANTIC"])
def test_archived_case_scaling_and_column_consistency(name):
    result = T2.process_atmos(DATA_ROOT, name, 1e5)
    gc = T2.load_gc(DATA_ROOT, name)
    air = gc["base"]["mean_global_air_mass"]
    vv = result.dO3_mass_kg/air*C.MOLAR_MASS_AIR_KG_MOL/C.MOLAR_MASS_O3_KG_MOL
    assert T2.calc_burden(vv, air, C.MOLAR_MASS_O3_KG_MOL)/1e9 == pytest.approx(result.dO3_global_Tg)
    molecules, du = T2.calc_column(vv, air, result.area_m2)
    np.testing.assert_allclose(du, result.dO3_column_DU, rtol=1e-10, atol=1e-14)
    np.testing.assert_allclose(molecules, result.dO3_column_molec_cm2, rtol=1e-10, atol=1e-2)
    assert result.population.sum() == pytest.approx(7349320558.344232)
    assert gc["case"]["mean_global_O3"].dtype == np.float64


@has_data
def test_premium_assessment_and_offline_outputs(tmp_path, monkeypatch):
    from cartopy.io import Downloader
    from PIL import Image

    def no_download(*args, **kwargs):
        raise AssertionError("Map generation attempted a download")

    monkeypatch.setattr(Downloader, "path", no_download)
    cfg = C.AIRLINES["PREMIUM"]
    result = T2.run_assessment(DATA_ROOT, cfg)
    bau, saf = result["atmos"]["BAU"], result["atmos"]["SAF"]
    assert bau.k == pytest.approx(0.0032269681, rel=1e-6)
    assert bau.dO3_global_Tg == pytest.approx(0.000547246675, rel=1e-6)
    assert bau.exposure_O3_molmol*1e12 == pytest.approx(0.0177438746, rel=1e-6)
    assert bau.exposure_PM_kgm3*1e12 == pytest.approx(0.00166110918, rel=1e-6)
    np.testing.assert_allclose(saf.dO3_sfc_molmol, bau.dO3_sfc_molmol*0.95, rtol=1e-12, atol=0)
    np.testing.assert_allclose(saf.dPM_sfc_kgm3, bau.dPM_sfc_kgm3*0.95, rtol=1e-12, atol=0)
    assert result["fuel_grid_kg"].sum() == pytest.approx(result["missions"]["BAU"].annual["fuel"], rel=1e-6)
    assert np.sum(result["fuel_kgkm2"]*T2.calc_area(result["lat_edges_deg"], result["lon_edges_deg"])/1e6) == pytest.approx(result["fuel_grid_kg"].sum())
    summary = T2.save_results(tmp_path, DATA_ROOT, cfg, result)
    for name in ("Fuelburn.png", "Ozone.png", "PM.png"):
        with Image.open(tmp_path/name) as image:
            assert image.width >= 1000 and image.height >= 500
    assert json.loads((tmp_path/"summary.json").read_text())["scenarios"] == summary["scenarios"]
    with np.load(tmp_path/"fields.npz", allow_pickle=False) as archive:
        assert set(archive.files) == set(summary["array_units"])
        assert archive["fuel_grid_kg"].sum() == pytest.approx(summary["fuel_grid_total_kg"])
