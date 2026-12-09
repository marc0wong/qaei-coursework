"""Matched CoCiP and published U2016/LU2025 diagnostics; no feedback into CoCiP."""

import numpy as np
import pandas as pd

import config as C
from qaei._vendor.lottermoser2025 import contrail_param


def survival_fraction(T_K, rhi_percent, ice_ei_per_kg, N_bv_s, wingspan_m,
                      water_g_per_m, circulation_m2_s, *, version=2):
    """Return published ice survival (fraction) and depth m for a scalar stable, supersaturated state.

    EI is activated ice/kg fuel, not soot/kg fuel. Author routine called once
    per state because its bisection implementation is not vectorized. Version 2
    is LU2025 bisection; 3 is its analytical fit; 1 is U2016.
    """
    values = [T_K, rhi_percent, ice_ei_per_kg, N_bv_s, wingspan_m, water_g_per_m, circulation_m2_s]
    if version not in (1, 2, 3) or not np.isfinite(values).all() or min(values) <= 0 or rhi_percent < 100:
        raise ValueError("Published comparison requires finite positive inputs, stable stratification and RHi >=100%")
    f, h, *_ = contrail_param(version, float(T_K), float(rhi_percent), float(ice_ei_per_kg),
                             float(N_bv_s), float(wingspan_m), float(water_g_per_m),
                             float(circulation_m2_s), C.H2O_EI_KG_KG)
    return float(f), float(h)


def compare_wake(cocip, wingspan_m):
    """Return per-SAC-waypoint matched survival diagnostics; ice/soot fractions separately labelled.

    Reads version-pinned CoCiP diagnostics. Unsupported dry/unstable states
    remain explicit statuses; they are not replaced with guessed values.
    """
    from pycontrails.physics import constants, thermo
    flight = getattr(cocip, "_sac_flight", None)
    if flight is None or not len(flight) or "f_surv" not in flight:
        return pd.DataFrame()
    data = flight.dataframe.copy()
    pressure = flight.air_pressure
    theta = thermo.T_potential(data.air_temperature.to_numpy(), pressure)
    n2 = data.dT_dz.to_numpy()*constants.g/theta
    rows = []
    for i, r in data.iterrows():
        # iterate by position: dataframe indexes need not be contiguous
        j = len(rows)
        fuel_per_m = r.fuel_flow/r.true_airspeed
        ice_ei = r.n_ice_per_m_0/fuel_per_m
        activation = ice_ei/r.nvpm_ei_n
        rho = pressure[j]/(C.R_AIR_J_KG_K*r.air_temperature)
        gamma = r.aircraft_mass*C.G_M_S2/(rho*r.true_airspeed*(np.pi/4*wingspan_m))
        row = dict(waypoint=int(r.waypoint), longitude=r.longitude, latitude=r.latitude,
                   time=str(r.time), T_K=r.air_temperature, rhi_percent=r.rhi*100,
                   ice_ei_per_kg=ice_ei, water_g_per_m=C.H2O_EI_KG_KG*fuel_per_m*1000,
                   activation_fraction=activation, cocip_survival_of_ice=r.f_surv,
                   cocip_survival_of_soot=activation*r.f_surv,
                   circulation_m2_s=gamma, status="unsupported")
        if n2[j] > 0 and row["rhi_percent"] >= 100 and ice_ei > 0:
            nbv = float(np.sqrt(n2[j]))
            row["N_bv_s"] = nbv
            for version, label in ((1, "u2016"), (2, "lu2025"), (3, "lu2025_fit")):
                f, depth = survival_fraction(r.air_temperature, row["rhi_percent"], ice_ei, nbv,
                                             wingspan_m, row["water_g_per_m"], gamma, version=version)
                row[f"{label}_survival_of_ice"] = f
                row[f"{label}_survival_of_soot"] = f*activation
                row[f"{label}_depth_m"] = depth
            row["status"] = "matched"
        else:
            row["status"] = "dry_or_unstable_or_no_ice"
        rows.append(row)
    return pd.DataFrame(rows)
