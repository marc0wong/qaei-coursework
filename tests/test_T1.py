"""Independent reference checks for Tutorial 1 physics, units and scenario behaviour."""

from copy import deepcopy
import math

import numpy as np
import pytest

import config as C
from qaei.T1_mission import (
    LTO_fuel_emissions, NOx_EI, calc_LTO, cruise_emissions,
    cruise_fuel, cruise_mission, dms_to_deg, isa, nvPM_EI, run,
)


@pytest.fixture
def cfg():
    """Return an isolated Premium configuration (SI except configured altitude ft)."""
    return deepcopy(C.AIRLINES["PREMIUM"])


@pytest.mark.parametrize("hemi,expected", [("N", 12.5), ("E", 12.5), ("S", -12.5), ("w", -12.5)])
def test_dms(hemi, expected):
    assert dms_to_deg(12, 30, 0, hemi) == expected


@pytest.mark.parametrize("args", [(-1, 0, 0, "N"), (90, 1, 0, "N"), (1, 60, 0, "E"), (1, 0, 0, "X")])
def test_invalid_dms(args):
    with pytest.raises(ValueError):
        dms_to_deg(*args)


def test_isa_reference_and_boundary():
    assert isa(0) == (288.15, 101325)
    assert isa(11000) == pytest.approx((216.65, 22632), rel=2e-5)
    assert isa(11000.001) == pytest.approx(isa(11000), rel=2e-5)
    assert isa(13716) == pytest.approx((216.65, 14747.6), rel=1e-4)
    with pytest.raises(ValueError):
        isa(21000)


def test_mission_reference(cfg):
    m = run(cfg, C.SCENARIOS["BAU"])
    assert m.D_m/1000 == pytest.approx(11238, rel=0.005)
    assert m.V_m_s == pytest.approx(259.7, rel=0.001)
    assert m.t_s/3600 == pytest.approx(12.02, rel=0.001)
    assert m.moew_kg == 23200
    assert m.payload_kg == 1140
    assert m.mass_final_kg == 24340
    assert m.per_flight["fuel"] == pytest.approx(15805, rel=0.01)
    assert m.ff_total_kg_s == pytest.approx(0.365, rel=0.002)
    assert m.ff_engine_kg_s == pytest.approx(0.183, rel=0.005)
    assert m.per_flight["NOx"] == pytest.approx(125, rel=0.01)
    assert m.annual["NOx"] == pytest.approx(91000, rel=0.01)
    assert m.annual["CO2"] == pytest.approx(36.5e6, rel=0.01)
    assert m.h_m == 13716
    assert m.per_flight["fuel"] < cfg["fuel_max_kg"]


@pytest.mark.parametrize("altitude", [41000, 45000, 51000])
def test_altitude_reference(cfg, altitude):
    cfg["cruise_alt_ft"] = altitude
    assert run(cfg, C.SCENARIOS["BAU"]).emission_indices["EI_NOx"] == pytest.approx(7.9, rel=0.01)


def test_route_geometry():
    distance, _ = cruise_mission((0, 179), (0, -179), 0.8)
    assert distance == pytest.approx(222389.85, rel=1e-6)
    assert cruise_mission((45, 25), (45, 25), 0.8) == (0, 0)
    assert cruise_mission((0, 0), (0, 180), 0.8)[0] == pytest.approx(math.pi*C.EARTH_RADIUS_M)


def test_lto_units_and_engine_scaling():
    assert calc_LTO([0.01]*4, [1]*4, 2, [1]*4) == (8, 0.08)
    lto = LTO_fuel_emissions(C.BR725)
    assert lto["fuel"] == pytest.approx(609.156)
    assert lto["NOx"] == pytest.approx(5.13196272)
    assert lto["nvPM_mass"] == pytest.approx(0.0615136332)
    assert lto["nvPM_number"] == pytest.approx(8.2902708e17)


def test_nox_log_interpolation_and_clamp():
    # q=.0063 removes humidity correction; sea level, Mach 0 removes flow/altitude corrections.
    assert NOx_EI([100, 10], [1, 0.1], 0, 288.15, 101325, math.sqrt(0.1), 0.0063) == pytest.approx(math.sqrt(1000))
    assert NOx_EI([100, 10], [1, 0.1], 0, 288.15, 101325, 0.01, 0.0063) == pytest.approx(10)
    assert NOx_EI([100, 10], [1, 0.1], 0, 288.15, 101325, 10, 0.0063) == pytest.approx(100)


def test_nox_humidity_factor():
    dry = NOx_EI([10, 20], [0.1, 1], 0, 288.15, 101325, 0.5, 0)
    humid = NOx_EI([10, 20], [0.1, 1], 0, 288.15, 101325, 0.5, 0.0063)
    assert dry/humid == pytest.approx(math.exp(19*0.0063))


def test_nvpm_nonmonotonic_linear_and_units():
    engine = C.BR725
    args = (engine["nvpm_mass_mg_kg"], engine["nvpm_number_per_kg"], engine["fuel_flow_kg_s"], 0, 288.15, 101325)
    mass, number = nvPM_EI(*args, (0.221+0.650)/2)
    assert mass == pytest.approx((20.8+227.3)/2/1e6)
    assert number == pytest.approx((1.09e15+1.65e15)/2)
    assert nvPM_EI(*args, 0.650)[0] > nvPM_EI(*args, 0.789)[0]
    assert nvPM_EI(*args, 0.001)[0] == pytest.approx(22.4e-6)
    assert nvPM_EI(*args, 10)[0] == pytest.approx(216.7e-6)
    with pytest.raises(NotImplementedError):
        nvPM_EI(*args, 0.5, method="MEEM")


def test_saf_factors_and_annual_units(cfg):
    bau, saf = (run(cfg, C.SCENARIOS[s]) for s in ("BAU", "SAF"))
    for key, factor in (("NOx", 0.95), ("nvPM_mass", 0.5), ("nvPM_number", 0.5), ("fuel", 1), ("CO2", 1), ("H2O", 1)):
        assert saf.per_flight[key] == pytest.approx(bau.per_flight[key]*factor)
    assert saf.per_flight["SO2"] == saf.per_flight["SO4"] == 0
    for key in bau.per_flight:
        assert bau.annual[key] == pytest.approx(bau.per_flight[key]*730)
    assert saf.emission_indices["EI_n"] == pytest.approx(bau.emission_indices["EI_n"]*0.5)
    # LTO is contextual and is never added to cruise annual totals.
    assert bau.annual["fuel"] == bau.per_flight["fuel"]*730


def test_engine_count_is_not_hardcoded(cfg):
    two = cfg["engine"]
    one = {**two, "n_eng": 1}
    parameters = (15000, 43000, 0.88, 13716, C.SCENARIOS["BAU"])
    assert cruise_emissions(two, *parameters)["NOx"] != cruise_emissions(one, *parameters)["NOx"]


@pytest.mark.parametrize("airline", list(C.AIRLINES))
def test_airline_cards(airline):
    cfg = C.AIRLINES[airline]
    result = run(cfg, C.SCENARIOS["BAU"])
    assert 0 < result.per_flight["fuel"] <= cfg["fuel_max_kg"]
    assert all(np.isfinite(v) and v >= 0 for v in result.annual.values())


def test_reserve_and_infeasible_mission(cfg):
    baseline = run(cfg, C.SCENARIOS["BAU"])
    cfg.update(include_reserve=True, reserve_kg=1000)
    reserved = run(cfg, C.SCENARIOS["BAU"])
    assert reserved.mass_final_kg == baseline.mass_final_kg+1000
    assert reserved.per_flight["fuel"] > baseline.per_flight["fuel"]
    cfg["reserve_kg"] = 0
    with pytest.raises(ValueError, match="reserve"):
        run(cfg, C.SCENARIOS["BAU"])
    cfg.update(include_reserve=False, L_over_D=5)
    with pytest.raises(ValueError, match="capacity"):
        run(cfg, C.SCENARIOS["BAU"])


def test_invalid_interpolation_inputs():
    with pytest.raises(ValueError):
        NOx_EI([1, 2], [0.1, 0.1], 0, 288.15, 101325, 0.1)
    with pytest.raises(ValueError):
        NOx_EI([0, 2], [0.1, 1], 0, 288.15, 101325, 0.1)
    with pytest.raises(ValueError):
        cruise_fuel(17, -1, 24340)
