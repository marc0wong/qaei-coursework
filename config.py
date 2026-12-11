"""Aircraft cards, SI constants and named assumptions for the coursework models."""

EARTH_RADIUS_M = 6_371_000.0
G_M_S2 = 9.80665
R_AIR_J_KG_K = 287.05
GAMMA = 1.4
SEA_LEVEL_T_K = 288.15
SEA_LEVEL_P_PA = 101325.0
LAPSE_RATE_K_M = 0.0065
TROPOPAUSE_M = 11000.0
TROPOPAUSE_T_K = 216.65
TROPOPAUSE_P_PA = 22632.0
FT_TO_M = 0.3048
LTO_TIMES_S = (42.0, 132.0, 240.0, 1560.0)  # TO, climb-out, approach, idle

FLIGHTS_PER_YEAR = 730
CRUISE_ALT_FT = 45000.0  # ASSUMPTION: constant Premium cruise altitude
HUMIDITY_Q = 0.0  # ASSUMPTION: kg water per kg dry air, tutorial convention
INCLUDE_RESERVE = False  # ASSUMPTION: no reserve carried in final mass
RESERVE_KG = 0.0  # Must be set positive when INCLUDE_RESERVE is enabled
LHV_J_KG = 43.2e6
OVERALL_EFFICIENCY = 0.3
PERSON_WITH_BAGGAGE_KG = 100.0
# T2: CTM normalization follows the specification; inspected files give 28.0 Gg/yr.
CTM_NOX_REFERENCE_KG_YR = 28.1e6  # NO2 mass basis
WAYPOINT_SPACING_M = 1000.0
HORIZONTAL_GRID_DEG = 1.0
VERTICAL_GRID_M = 100.0
MOLAR_MASS_AIR_KG_MOL = 0.02897
MOLAR_MASS_O3_KG_MOL = 0.048
AVOGADRO_PER_MOL = 6.02214076e23
MOL_M2_PER_DU = 4.4615e-4
GC_CASE_FILES = {"LONG": "long_data_v2.npz", "ATLANTIC": "atlantic_data_v2.npz",
                 "EUR": "eur_data_v2.npz"}
GC_BASELINE_FILE = "base_data_v2.npz"
GC_GRID_FILE = "c48_grid.nc4"
GC_POPULATION_FILE = "Population_2015_c48.nc"
CARTOPY_ASSET_DIR = "assets/cartopy"
COASTLINE_URL = "https://naturalearth.s3.amazonaws.com/110m_physical/ne_110m_coastline.zip"
NOX_GWP_BASIS = "NO2"
# Basic impact and valuation inputs, from Tutorial 4 and the coding brief.
NOX_GWP100 = 34.7  # kg CO2e per kg NOx on the NO2 mass basis
MORTALITY_POPULATION_FRACTION_30_PLUS = 0.65  # Both pollutants, Tutorial 4
PM25_MORTALITY_RELATIVE_RISK_PER_UG_M3 = 1.01
PM25_ALL_CAUSE_MORTALITY_RATE = 0.007
O3_MORTALITY_RELATIVE_RISK_PER_10_PPBV = 1.14
O3_RESPIRATORY_MORTALITY_RATE = 490e-6
VALUATION_YEAR = 2024
SCC_USD_PER_T_CO2 = 226.0  # Tutorial 4 conversion from EPA's USD 2020 estimate
US_VSL_2006_USD = 7.4e6
US_VSL_INCOME_ELASTICITY = 0.7
# FRED A939RX0Q048SBEA, calendar-year means of quarterly real GDP per capita.
US_REAL_GDP_PER_CAPITA = {2006: 54993.5, 2024: 68788.5}
# FRED A191RD3A086NBEA, annual GDP implicit price deflator.
US_GDP_PRICE_DEFLATOR = {2006: 84.071, 2024: 125.587}
# EIA US Gulf Coast kerosene-type jet fuel spot price, calendar-year 2024.
JET_FUEL_PRICE_USD_PER_US_GALLON = 2.338
LITRES_PER_US_GALLON = 3.785411784
JET_FUEL_DENSITY_KG_PER_L = 0.8  # Coding brief assumption
JET_FUEL_PRICE_USD_PER_KG = (
    JET_FUEL_PRICE_USD_PER_US_GALLON / (LITRES_PER_US_GALLON * JET_FUEL_DENSITY_KG_PER_L)
)
# T3: explicit settings, independent of changing pyContrails defaults.
CONTRAIL_YEAR = 2019
CONTRAIL_PILOT_DATES = ("2019-01-15", "2019-04-15", "2019-07-15", "2019-10-15")
CONTRAIL_DEPARTURE_UTC = "09:00:00"  # Start of idealised cruise, both directions
CONTRAIL_WAYPOINT_SECONDS = 60
CONTRAIL_MAX_AGE_H = 20
CONTRAIL_DT_MIN = 30
CONTRAIL_MAX_ALTITUDE_M = 16000.0  # Includes FL510, unlike the library default
CONTRAIL_PRESSURE_LEVELS_HPA = (70, 100, 125, 150, 175, 200, 225, 250, 300, 350, 400)
CONTRAIL_MET_BUFFER_DEG = 20.0
CONTRAIL_CACHE_MAX_GB = 20.0
CONTRAIL_MIN_FREE_GB = 20.0
CONTRAIL_DOWNLOAD_WORKERS = 4  # Parallel raw chunk reads within one hourly conversion
CONTRAIL_EFFICACY = 0.42
AGWP100_CO2_W_M2_YR_KG = 8.8e-14
CLIMATE_EARTH_AREA_M2 = 5.1e14
SECONDS_PER_CLIMATE_YEAR = 365.25*86400
SAF_CONTRAIL_EF_FACTOR = 0.7  # Basic-method assumption only; never used by CoCiP
NVPM_INTERP = "linear"  # ASSUMPTION: no nvPM altitude correction
CO2_EI_KG_KG = 3.16
H2O_EI_KG_KG = 1.24
SULPHUR_TO_SO2_FRACTION = 0.98
SULPHUR_TO_SO4_FRACTION = 0.02
SO2_TO_S_MASS_RATIO = 2.0
SO4_TO_S_MASS_RATIO = 3.0

SCENARIOS = {
    "BAU": dict(nox_factor=1.0, nvpm_number_factor=1.0,
                nvpm_mass_factor=1.0, fsc=600e-6, fuel_price_factor=1.0),
    "SAF": dict(nox_factor=0.95, nvpm_number_factor=0.5,
                nvpm_mass_factor=0.5, fsc=0.0, fuel_price_factor=2.0),
}
# ASSUMPTIONS: SAF mass EI halves; no lifecycle CO2 credit or fuel-burn change.

BR725 = {
    "name": "Rolls-Royce BR700-725A1-12", "uid": "01P11BR016",
    "n_eng": 2, "bypass_ratio": 4.4, "opr": 26.2, "rated_thrust_n": 75700.0,
    "fuel_flow_kg_s": (0.789, 0.650, 0.221, 0.085),  # per engine
    "nox_g_kg": (16.92, 13.32, 7.81, 3.38),
    "nvpm_mass_mg_kg": (216.7, 227.3, 20.8, 22.4),
    "nvpm_number_per_kg": (1.13e15, 1.65e15, 1.09e15, 1.34e15),
}

# Tutorial 1, pp. 19 and 21. Mode ordering matches BR725.
LEAP1B = {
    "name": "CFM International LEAP-1B27", "uid": "01P20CM136",
    "n_eng": 2, "bypass_ratio": 8.3, "opr": 40.5, "rated_thrust_n": 124700.0,
    "fuel_flow_kg_s": (1.014, 0.826, 0.273, 0.095),
    "nox_g_kg": (55.26, 23.26, 11.59, 4.59),
    "nvpm_mass_mg_kg": (0.0, 0.0, 3.2, 0.2),
    "nvpm_number_per_kg": (2.80e10, 2.62e10, 1.11e14, 2.00e13),
}
PW1100G = {
    "name": "Pratt & Whitney PW1130G-JM", "uid": "01P22PW165",
    "n_eng": 2, "bypass_ratio": 11.6, "opr": 38.1, "rated_thrust_n": 147300.0,
    "fuel_flow_kg_s": (1.023, 0.839, 0.279, 0.099),
    "nox_g_kg": (28.88, 22.01, 10.79, 5.74),
    "nvpm_mass_mg_kg": (37.7, 31.4, 0.4, 2.7),
    "nvpm_number_per_kg": (3.12e14, 4.01e14, 4.07e13, 3.25e14),
}

CHOSEN = "PREMIUM"
AIRLINES = {
    "PREMIUM": {
        "aircraft": "Gulfstream G650ER", "icao_type": "GLF6",
        "engine": BR725, "data_name": "LONG",
        # Coordinates are (latitude, longitude), decimal degrees.
        "origin": (33 + 56/60 + 33/3600, -(118 + 24/60 + 29/3600)),
        "destination": (37 + 26/60 + 6/3600, 25 + 20/60 + 53/3600),
        "mtow_kg": 47000.0, "fuel_max_kg": 21900.0, "seats": 19,
        "load_factor": 0.60, "mach": 0.88, "L_over_D": 17.0,
        "wingspan_m": 30.35, "ceiling_ft": 51000.0, "range_m": 13.9e6,
        "cruise_alt_ft": CRUISE_ALT_FT, "flights_per_year": FLIGHTS_PER_YEAR,
        "humidity_q": HUMIDITY_Q, "include_reserve": INCLUDE_RESERVE,
        "reserve_kg": RESERVE_KG, "lhv_j_kg": LHV_J_KG,
        "eta": OVERALL_EFFICIENCY, "nvpm_interp": NVPM_INTERP,
    },
}

# Tutorial 1, pp. 16–17 and 22; load factors from the coding brief.
AIRLINES["BUDGET"] = {
    **AIRLINES["PREMIUM"],
    "aircraft": "Boeing 737 MAX 8", "icao_type": "B38M", "engine": LEAP1B,
    "data_name": "EUR",
    "origin": (51 + 53/60 + 6/3600, 14/60 + 6/3600),
    "destination": (52 + 22/60, 13 + 30/60 + 12/3600),
    "mtow_kg": 82600.0, "fuel_max_kg": 20700.0, "seats": 178,
    "load_factor": 0.99, "mach": 0.79, "L_over_D": 18.0,
    "wingspan_m": 35.92, "ceiling_ft": 41000.0, "range_m": 6.5e6,
    "cruise_alt_ft": 35000.0,  # ASSUMPTION for comparison, below ceiling
}
AIRLINES["LEGACY"] = {
    **AIRLINES["PREMIUM"],
    "aircraft": "Airbus A321neo", "icao_type": "A21N", "engine": PW1100G,
    "data_name": "ATLANTIC",
    "origin": (51 + 28/60 + 39/3600, -(27/60 + 41/3600)),
    "destination": (42 + 21/60 + 47/3600, -(71 + 23/3600)),
    "mtow_kg": 97000.0, "fuel_max_kg": 26300.0, "seats": 206,
    "load_factor": 0.80, "mach": 0.78, "L_over_D": 20.0,
    "wingspan_m": 35.80, "ceiling_ft": 40000.0, "range_m": 7.4e6,
    "cruise_alt_ft": 35000.0,  # ASSUMPTION for comparison, below ceiling
}
