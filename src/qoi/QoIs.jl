"""
    Fimbul.QoIs

Geothermal quantities of interest (QoIs), see [`GeothermalQoI`](@ref). Load
with `using Fimbul.QoIs`.
"""
module QoIs

using Jutul, JutulDarcy
import ..Fimbul: well_state_top_node, H2OSystem, ClosedLoopRestControl

export GeothermalQoI, StepQoI, compute, step_value, is_sum_qoi, normalized
export qoi_times, qoi_step_lengths, qoi_well_names, initial_reservoir_temperature, first_crossing_time
export MassRateQoI, TemperatureQoI, EnthalpyQoI, PressureQoI, TracerQoI
export ThermalPowerQoI, HydraulicPowerQoI, ParasiticPowerQoI, DiscountedQoI, LinearStepQoI
export TimeSeriesQoI, CumulativeQoI, TotalQoI, AverageQoI, IntervalQoI, RatioQoI, ScaledQoI, CrossingQoI
export LifetimeQoI, ThermalBreakthroughQoI, TracerBreakthroughQoI, ThermalRetardationQoI
export ParasiticLossFractionQoI, CoefficientOfPerformanceQoI, LevelizedCostQoI
export storage_periods, storage_cycles, PerPeriodQoI
export ChargedHeatQoI, DischargedHeatQoI, RecoveryEfficiencyQoI, MassRecoveryQoI

include("types.jl")
include("utils.jl")
include("quantities.jl")
include("reductions.jl")
include("storage.jl")
include("economics.jl")

end
