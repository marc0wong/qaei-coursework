"""Run the coursework's basic and advanced contrail assessments offline."""

import argparse
from pathlib import Path
import shutil

import config as C
from qaei import T2_atmos as T2, T3_contrails as T3, T4_impacts as T4


SAMPLE_PATH = Path(__file__).resolve().parent / "results" / "cocip_cache" / "premium_sample.json"


def value_scenario(mission, atmos, contrails, scenario):
    """Assemble cruise emissions, environmental impacts and monetary values."""
    annual = mission.annual
    co2e = T4.aggregate_co2e(mission, contrails)
    health = T4.health_impact(atmos)
    values = {
        "fuel_burn_kg": annual["fuel"], "CO2_kg": annual["CO2"], "NOx_kg_NO2": annual["NOx"],
        "nvPM_number": annual["nvPM_number"], "nvPM_mass_kg": annual["nvPM_mass"],
        "SO2_kg": annual["SO2"], "sulphate_kg": annual["SO4"],
        "dO3_global_Tg": atmos.dO3_global_Tg,
        "contrail_EF_J": contrails["EF_annual_J"],
        "contrail_net_warming_pct": contrails["warming_pct"],
        "contrail_net_cooling_pct": contrails["cooling_pct"],
        "contrail_zero_forcing_pct": contrails["zero_pct"],
    }
    return dict(values, **co2e, **health,
                **T4.monetize_impacts(co2e, health, T4.fuel_cost(annual["fuel"], scenario)))


def write_numerical(path, cfg, mode, values):
    """Save scenario-prefixed annual quantities and the interpretation of their units."""
    lines = [
        f"# {cfg['aircraft']} | {cfg['data_name']} | {cfg['flights_per_year']} flights/year | cruise only",
        f"# {mode} contrails | basic T4 valuation | {C.VALUATION_YEAR} USD",
        "# Environmental damages exclude fuel expenditure; net benefit subtracts the extra SAF fuel cost.",
        "# Annual-mean ozone is used as an MDA8 proxy. Air quality uses NOx-driven changes.",
        "# The valuation covers direct CO2 and excludes lifecycle credits and separate sulphur/soot PM responses.",
        f"# Jet fuel benchmark = {C.JET_FUEL_PRICE_USD_PER_KG:.12g} USD/kg",
        f"# Social cost of carbon = {C.SCC_USD_PER_T_CO2:g} USD/tCO2e; US VSL = {T4.calc_us_vsl():.12g} USD",
    ]
    if mode == "Basic":
        lines.append("# The archive mirrors outbound forcing for returns and applies the basic SAF forcing factor.")
    else:
        lines.append("# CoCiP samples two dates per month and simulates both directions separately.")
        lines.append("# The 95% net-benefit interval represents paired contrail date sampling only.")
    for scenario, metrics in values.items():
        lines.append("")
        lines.extend(f"{scenario}.{key} = {value:.12g}" for key, value in metrics.items())
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(data_dir, output_dir=Path(".")):
    """Run the shared mission and atmospheric stages once and write both result sets."""
    cfg = C.AIRLINES[C.CHOSEN]
    advanced, paired_interval = T3.load_annual_sample(SAMPLE_PATH, cfg)
    basic = {name: T3.basic(data_dir, cfg, scenario) for name, scenario in C.SCENARIOS.items()}
    assessment = T2.run_assessment(data_dir, cfg)
    grid = T2.load_plot_grid(data_dir)

    reports = {}
    for mode, contrails, interval in (("Basic", basic, None), ("Advanced", advanced, paired_interval)):
        values = {
            name: value_scenario(assessment["missions"][name], assessment["atmos"][name],
                                 contrails[name], scenario)
            for name, scenario in C.SCENARIOS.items()
        }
        values["SAF"].update(T4.compare_saf(values["BAU"], values["SAF"], interval))
        reports[mode] = values

    basic_dir, advanced_dir = (Path(output_dir)/f"Results_{mode}" for mode in reports)
    maps = T2.save_maps(basic_dir, grid, assessment)
    advanced_dir.mkdir(parents=True, exist_ok=True)
    for path in maps:
        shutil.copyfile(path, advanced_dir/path.name)
    for mode, directory in zip(reports, (basic_dir, advanced_dir)):
        write_numerical(directory/"numerical.dat", cfg, mode, reports[mode])
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir", type=Path, help="Coursework data directory")
    args = parser.parse_args()
    try:
        reports = run(args.data_dir)
    except (OSError, ValueError, KeyError, FloatingPointError) as error:
        parser.exit(2, f"Assessment error: {error}\n")
    for mode, report in reports.items():
        print(f"Results_{mode}  Annual SAF net benefit {report['SAF']['net_benefit_USD']:+,.0f} USD")


if __name__ == "__main__":
    main()
