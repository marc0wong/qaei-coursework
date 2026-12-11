import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import config as C
import main
from qaei import T3_contrails as T3, T4_impacts as T4


def test_population_response_and_unit_conversion():
    assert T4.pm25_to_morts([12e-6], [8.2e9]) == pytest.approx(4.455, abs=0.001)
    assert T4.o3_to_morts([10], [1e6]) == pytest.approx(44.59)
    atmos = SimpleNamespace(
        dO3_sfc_molmol=np.array([10e-9, -2e-9]),
        dPM_sfc_kgm3=np.array([0., -2e-9]),
        population=np.array([0., 10_000.]),
    )
    health = T4.health_impact(atmos)
    assert health["deaths_O3_per_yr"] == pytest.approx(T4.o3_to_morts([0, -2], [0, 10_000]))
    assert health["deaths_PM25_per_yr"] == pytest.approx(T4.pm25_to_morts([0, -2], [0, 10_000]))
    assert health["deaths_total_per_yr"] < 0
    with pytest.raises(ValueError, match="matching"):
        T4.pm25_to_morts([0, 0], [1])


def test_basic_valuation_and_paired_interval():
    mission = SimpleNamespace(annual={"CO2": 1_000, "NOx": 1_000})
    climate = T4.aggregate_co2e(mission, {"CO2e_kg": -1_000})
    assert climate["climate_total_tCO2e"] == pytest.approx(34.7)
    assert T4.calc_us_vsl() == pytest.approx(12_929_249.84)
    assert T4.co2e_to_usd(262_000 + 48_600 - 910) == pytest.approx(69_989_940)
    price = T4.fuel_cost(1, C.SCENARIOS["BAU"])
    assert price == pytest.approx(0.772042823)
    assert T4.fuel_cost(1, C.SCENARIOS["SAF"]) == pytest.approx(2 * price)
    bau = {"cost_total_USD": 10_000, "fuel_cost_USD": 1_000, "cost_climate_contrail_USD": 226}
    saf = {"cost_total_USD": 8_000, "fuel_cost_USD": 2_000, "cost_climate_contrail_USD": 0}
    result = T4.compare_saf(bau, saf, (-3, 1))
    assert result["net_benefit_USD"] == 1_000
    assert result["net_benefit_sampling_95pct_lower_USD"] == 548
    assert result["net_benefit_sampling_95pct_upper_USD"] == 1_452


def test_bundled_sample_used_as_an_annual_estimate(tmp_path):
    cfg = C.AIRLINES["PREMIUM"]
    contrails, interval = T3.load_annual_sample(main.SAMPLE_PATH, cfg)
    assert contrails["BAU"]["CO2e_kg"] == pytest.approx(-1509.6976)
    assert contrails["SAF"]["CO2e_kg"] == pytest.approx(-867.8475)
    assert contrails["BAU"]["warming_pct"] == pytest.approx(6.16438)
    assert interval == pytest.approx((-7.37793, 8.66163))
    with pytest.raises(ValueError, match="configuration"):
        T3.load_annual_sample(main.SAMPLE_PATH, dict(cfg, cruise_alt_ft=41000))

    incomplete = json.loads(main.SAMPLE_PATH.read_text(encoding="utf-8"))
    incomplete["flights"][0] = incomplete["flights"][1]
    path = tmp_path / "duplicate.json"
    path.write_text(json.dumps(incomplete), encoding="utf-8")
    with pytest.raises(ValueError, match="each expected flight"):
        T3.load_annual_sample(path, cfg)


def test_coursework_outputs(tmp_path):
    data_dir = Path(__file__).resolve().parents[1]
    if not all((data_dir / name).is_dir() for name in ("GC_Output", "QAEI_Contrails")):
        pytest.skip("Coursework data are not installed")
    reports = main.run(data_dir, tmp_path)
    for mode in ("Basic", "Advanced"):
        output = tmp_path / f"Results_{mode}"
        for name in ("Fuelburn.png", "Ozone.png", "PM.png"):
            assert (output / name).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")
        numerical = (output / "numerical.dat").read_text(encoding="utf-8")
        assert "SAF.net_benefit_USD" in numerical
    basic, advanced = (reports[mode] for mode in ("Basic", "Advanced"))
    for scenario in ("BAU", "SAF"):
        for key in ("fuel_burn_kg", "deaths_O3_per_yr", "deaths_PM25_per_yr"):
            assert basic[scenario][key] == advanced[scenario][key]
    assert basic["BAU"]["deaths_O3_per_yr"] == pytest.approx(0.544214535314)
    assert basic["SAF"]["deaths_O3_per_yr"] == pytest.approx(0.517003804448)
    assert basic["SAF"]["net_benefit_USD"] == pytest.approx(4_619_389.84)
    assert advanced["SAF"]["net_benefit_USD"] == pytest.approx(-8_158_923.49)
