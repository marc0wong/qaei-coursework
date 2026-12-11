"""Basic annual health, climate and fuel-cost valuation in 2024 USD."""

import math

import numpy as np

import config as C


def _attributable_deaths(concentration, population, beta, baseline_rate):
    """Sum signed excess cases over matched cells containing population counts."""
    change = np.asarray(concentration, dtype=float)
    people = np.asarray(population, dtype=float)
    if change.shape != people.shape or not change.size:
        raise ValueError("Concentration and population must have matching nonempty shapes")
    if not np.isfinite(change).all() or not np.isfinite(people).all() or (people < 0).any():
        raise ValueError("Use finite concentrations and finite nonnegative population counts")
    with np.errstate(over="raise", invalid="raise"):
        return float(np.sum(people * baseline_rate * np.expm1(beta * change)))


def pm25_to_morts(delta_pm_ugm3, pop):
    """Return annual PM2.5-attributable deaths from changes in µg/m³."""
    beta = math.log(C.PM25_MORTALITY_RELATIVE_RISK_PER_UG_M3)
    baseline_rate = C.MORTALITY_POPULATION_FRACTION_30_PLUS * C.PM25_ALL_CAUSE_MORTALITY_RATE
    return _attributable_deaths(delta_pm_ugm3, pop, beta, baseline_rate)


def o3_to_morts(delta_o3_ppbv, pop):
    """Return annual ozone-attributable deaths from changes in ppbv."""
    beta = math.log(C.O3_MORTALITY_RELATIVE_RISK_PER_10_PPBV) / 10
    baseline_rate = C.MORTALITY_POPULATION_FRACTION_30_PLUS * C.O3_RESPIRATORY_MORTALITY_RATE
    return _attributable_deaths(delta_o3_ppbv, pop, beta, baseline_rate)


def health_impact(atmos):
    """Value the exposure fields cell by cell using annual-mean ozone as an MDA8 proxy."""
    ozone = o3_to_morts(atmos.dO3_sfc_molmol * 1e9, atmos.population)
    pm = pm25_to_morts(atmos.dPM_sfc_kgm3 * 1e9, atmos.population)
    return {"deaths_O3_per_yr": ozone, "deaths_PM25_per_yr": pm,
            "deaths_total_per_yr": ozone + pm}


def aggregate_co2e(mission, contrails):
    """Return annual CO2, NOx and signed contrail impacts in metric tonnes CO2e."""
    components = {
        "climate_CO2_tCO2e": mission.annual["CO2"] / 1000,
        "climate_NOx_tCO2e": mission.annual["NOx"] * C.NOX_GWP100 / 1000,
        "climate_contrail_tCO2e": contrails["CO2e_kg"] / 1000,
    }
    return dict(components, climate_total_tCO2e=sum(components.values()))


def calc_us_vsl(year=C.VALUATION_YEAR):
    """Calculate the tutorial US value of a statistical life in the specified year's dollars."""
    income_ratio = C.US_REAL_GDP_PER_CAPITA[year] / C.US_REAL_GDP_PER_CAPITA[2006]
    price_ratio = C.US_GDP_PRICE_DEFLATOR[year] / C.US_GDP_PRICE_DEFLATOR[2006]
    return C.US_VSL_2006_USD * income_ratio**C.US_VSL_INCOME_ELASTICITY * price_ratio


def deaths_to_usd(deaths, vsl=None):
    """Convert attributable deaths to signed health damages in USD."""
    return deaths * (calc_us_vsl() if vsl is None else vsl)


def co2e_to_usd(t_co2e, scc=C.SCC_USD_PER_T_CO2):
    """Convert signed tonnes CO2e to climate damages in 2024 USD."""
    return t_co2e * scc


def fuel_cost(annual_fuel_kg, scenario):
    """Return annual fuel expenditure at the scenario's jet fuel price multiplier."""
    if not math.isfinite(annual_fuel_kg) or annual_fuel_kg < 0:
        raise ValueError("Annual fuel mass must be finite and nonnegative")
    return annual_fuel_kg * C.JET_FUEL_PRICE_USD_PER_KG * scenario["fuel_price_factor"]


def monetize_impacts(co2e, health, fuel_usd):
    """Report annual environmental damages separately from fuel expenditure."""
    damages = {
        "cost_climate_CO2_USD": co2e_to_usd(co2e["climate_CO2_tCO2e"]),
        "cost_climate_NOx_USD": co2e_to_usd(co2e["climate_NOx_tCO2e"]),
        "cost_climate_contrail_USD": co2e_to_usd(co2e["climate_contrail_tCO2e"]),
        "cost_AQ_O3_USD": deaths_to_usd(health["deaths_O3_per_yr"]),
        "cost_AQ_PM25_USD": deaths_to_usd(health["deaths_PM25_per_yr"]),
    }
    return dict(damages, cost_total_USD=sum(damages.values()), fuel_cost_USD=fuel_usd)


def compare_saf(bau, saf, paired_contrail_interval_t=None):
    """Compare avoided damages against extra fuel spending, holding other impacts fixed."""
    avoided = bau["cost_total_USD"] - saf["cost_total_USD"]
    extra_fuel = saf["fuel_cost_USD"] - bau["fuel_cost_USD"]
    net = avoided - extra_fuel
    comparison = {"damages_avoided_USD": avoided, "extra_fuel_cost_USD": extra_fuel,
                  "net_benefit_USD": net}
    if paired_contrail_interval_t is not None:
        low, high = paired_contrail_interval_t  # SAF minus BAU forcing, already in tCO2e
        non_contrail_net = net + saf["cost_climate_contrail_USD"] - bau["cost_climate_contrail_USD"]
        comparison.update(net_benefit_sampling_95pct_lower_USD=non_contrail_net - co2e_to_usd(high),
                          net_benefit_sampling_95pct_upper_USD=non_contrail_net - co2e_to_usd(low))
    return comparison
