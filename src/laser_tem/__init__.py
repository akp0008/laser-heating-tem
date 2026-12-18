"""laser_tem: Transient & steady-state laser heating models for thin membranes in a TEM.

Microscopy Hackathon 3 — Challenge 2.9: "How does pulse width change laser heating in a TEM?"
Author: Ayush Kumar Pandey, Department of Physics, Indian Institute of Technology Roorkee, India.

All internal calculations use SI units (m, s, W, J, K).
"""
from .optics import (
    EllipticalGaussianBeam,
    OpticalLayer,
    additive_absorptance,
    apply_tilt_projection,
    convert_to_1e2_radius,
    holey_grid_power_partition,
    incoherent_cascade_absorptance,
    transfer_matrix_optics,
)
from .lumped import (
    SingleModeParams,
    peak_ratio,
    peak_reduction_threshold_table,
    pulse_train_memory_fraction,
    pulse_train_temperature,
    tau_for_peak_reduction,
    temperature_rise_single_pulse,
    temperature_single_pulse,
    thermal_dose_single_pulse,
)
from .multimode import (
    MultiModeModel,
    TwoNodeModel,
    construct_cw_matched_family,
)
from .spatial_pde import (
    Cartesian2DConfig,
    Cartesian2DHeatSolver,
    RadialTwoFieldConfig,
    RadialTwoFieldSolver,
    SIGMA_SB,
)
from .sensitivity import (
    ParameterSpec,
    deterministic_envelope_lhs,
    one_at_a_time_tornado,
    pulse_width_experiment_design_curves,
)

__all__ = [
    "EllipticalGaussianBeam",
    "OpticalLayer",
    "additive_absorptance",
    "apply_tilt_projection",
    "convert_to_1e2_radius",
    "holey_grid_power_partition",
    "incoherent_cascade_absorptance",
    "transfer_matrix_optics",
    "SingleModeParams",
    "peak_ratio",
    "peak_reduction_threshold_table",
    "pulse_train_memory_fraction",
    "pulse_train_temperature",
    "tau_for_peak_reduction",
    "temperature_rise_single_pulse",
    "temperature_single_pulse",
    "thermal_dose_single_pulse",
    "MultiModeModel",
    "TwoNodeModel",
    "construct_cw_matched_family",
    "Cartesian2DConfig",
    "Cartesian2DHeatSolver",
    "RadialTwoFieldConfig",
    "RadialTwoFieldSolver",
    "SIGMA_SB",
    "ParameterSpec",
    "deterministic_envelope_lhs",
    "one_at_a_time_tornado",
    "pulse_width_experiment_design_curves",
]
