"""
pwr-thermohydraulics-sim (`thermo`) — PWR Thermal-Hydraulics, Fuel Pin Heat Transfer,
W-3 DNBR Core Safety Margin & Loss-of-Flow (LOFA) Transient Simulation Package.

Grounded in Todreas & Kazimi (Nuclear Systems Vol. I & II) and HPR1000 (华龙一号)
reference PWR parameters.

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
"""

from .dnbr import (
    DNBR_CAUTION_LIMIT,
    DNBR_DESIGN_LIMIT,
    FUEL_MELT_LIMIT_C,
    PCT_ECC_LIMIT_C,
    DNBRResult,
    compute_operating_envelope,
    evaluate_dnbr,
    tong_f_factor,
    w3_chf_equivalent_uniform,
)
from .subchannel import (
    PWRCoreSpec,
    RadialPinProfile,
    SubchannelResult,
    axial_power_shape,
    compute_2d_pin_temperature_field,
    compute_radial_pin_profile,
    dittus_boelter_htc,
    nucleate_boiling_superheat,
    solve_chopped_cosine_extrapolated_height,
    solve_subchannel,
    solve_uo2_temperature,
    uo2_conductivity_integral,
    uo2_thermal_conductivity,
    zircaloy4_thermal_conductivity,
)
from .transient import (
    TransientConfig,
    TransientResult,
    ans51_decay_fraction,
    fuel_thermal_time_constant_s,
    nuclear_power_fraction,
    pump_coastdown_flow_fraction,
    simulate_lofa_transient,
    way_wigner_decay_fraction,
)
from .water_props import (
    SaturationProperties,
    WaterProperties,
    saturation_properties,
    saturation_temperature,
    specific_heat_subcooled,
    subcooled_density,
    subcooled_enthalpy,
    subcooled_properties,
    temperature_from_enthalpy,
)

__version__ = "1.0.0"
__author__ = "Zefeng Zhang (Zephyr-zzf27)"

__all__ = [
    "DNBR_CAUTION_LIMIT",
    "DNBR_DESIGN_LIMIT",
    "FUEL_MELT_LIMIT_C",
    "PCT_ECC_LIMIT_C",
    "DNBRResult",
    "PWRCoreSpec",
    "RadialPinProfile",
    "SaturationProperties",
    "SubchannelResult",
    "TransientConfig",
    "TransientResult",
    "WaterProperties",
    "ans51_decay_fraction",
    "axial_power_shape",
    "compute_2d_pin_temperature_field",
    "compute_operating_envelope",
    "compute_radial_pin_profile",
    "dittus_boelter_htc",
    "evaluate_dnbr",
    "fuel_thermal_time_constant_s",
    "nuclear_power_fraction",
    "nucleate_boiling_superheat",
    "pump_coastdown_flow_fraction",
    "saturation_properties",
    "saturation_temperature",
    "simulate_lofa_transient",
    "solve_chopped_cosine_extrapolated_height",
    "solve_subchannel",
    "solve_uo2_temperature",
    "specific_heat_subcooled",
    "subcooled_density",
    "subcooled_enthalpy",
    "subcooled_properties",
    "temperature_from_enthalpy",
    "tong_f_factor",
    "uo2_conductivity_integral",
    "uo2_thermal_conductivity",
    "w3_chf_equivalent_uniform",
    "way_wigner_decay_fraction",
    "zircaloy4_thermal_conductivity",
]
