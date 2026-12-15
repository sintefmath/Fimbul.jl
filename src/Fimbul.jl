module Fimbul

# Meshing
export fibonacci_pattern_2d
export extruded_mesh, horizontal_fractured_mesh
# Wells
export setup_btes_well, setup_vertical_btes_well
export setup_closed_loop_well, setup_vertical_closed_loop_well
export closed_loop_well_names
export AbstractClosedLoopWell, ClosedLoopGenericWell
export ClosedLoop1UWell, ClosedLoopCoaxialWell
export ClosedLoopRestControl
# Utils for setting up cases
export make_schedule, make_utes_schedule
export set_dirichlet_bcs
# Visualization
export plot_well_data!, plot_mswell_values!
export plot_btes_field, plot_btes_field!
export plot_phase_diagram_contours!, plot_phase_diagram_contours
export plot_reservoir_state_ph!, plot_reservoir_state_ph
export plot_reservoir_state_phase_diagram!, plot_reservoir_state_phase_diagram
# Optimization
export well_mismatch_thermal
# Cases
export analytical_1d
export benchmark_ht_1d
export benchmark_ht_2d
export geothermal_doublet
export egs
export ags
export ates
export btes
export ftes
export coaxial_bhe
export magmatic_intrusion
export egg_geothermal, egg_geothermal_doublet, egg_ates
# Quantities of interest
export QoIData, QoIObjective
export qoi_well_names, qoi_report_times, qoi_report_steps, qoi_schedule_steps
export well_timeseries, combined_well_timeseries
export well_tracer_timeseries, combined_well_tracer_timeseries
export well_enthalpy_at_temperature, well_relative_power, well_initial_temperature
export well_top_pressure, qoi_reference_pressure, initial_reservoir_temperature
export integrate_timeseries, cumulative_timeseries, first_crossing_time
export production_temperature, injection_temperature
export thermal_power, produced_energy, hydraulic_power
export parasitic_power, parasitic_loss_fraction, coefficient_of_performance
export lifetime, thermal_breakthrough_time, tracer_breakthrough_time, thermal_retardation
export levelized_cost_of_heat, levelized_cost_of_energy
export storage_periods, storage_cycles, charged_heat, discharged_heat, recovery_efficiency, mass_recovery
# Other utilities
export thermal_radius_aquifer
# Two-phase geothermal
export H2OSystem
export build_steam_tables_h2o
export steam_tables_h2o

# Load dependencies into namespace
using Jutul, JutulDarcy
using LinearAlgebra, Statistics
using DelimitedFiles
using Gmsh
using Dates
using Integrals

# Meshing
include("meshing/extruded.jl")
include("meshing/fractured.jl")
include("meshing/utils.jl")
# H2O P-H formulation
include("pvt/h2o_variables.jl")
include("pvt/h2o_system.jl")
include("pvt/h2o_setup.jl")
# Wells
include("wells/closed_loop.jl")
include("wells/borehole_fill.jl")
include("wells/closed_loop_u1.jl")
include("wells/closed_loop_coaxial.jl")
include("wells/closed_loop_analytical.jl")
include("wells/rest_control.jl")
# Cases
include("cases/cases.jl")
# Optimization
include("optimization/objectives.jl")
# Quantities of interest
include("qoi/utils.jl")
include("qoi/production.jl")
include("qoi/storage.jl")
include("qoi/objective.jl")
# Other utilities
include("utils.jl")
# Externals
include("ext/ext.jl")

end
