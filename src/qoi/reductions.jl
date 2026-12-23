# Reductions: QoIs computed from the time series of step quantities.

"""
    TimeSeriesQoI(q::StepQoI)

Value of `q` at the end of each output step. The same as computing `q` itself.
"""
struct TimeSeriesQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
end

compute(q::TimeSeriesQoI, ctx::QoIContext) = compute(q.qoi, ctx)

"""
    CumulativeQoI(q::StepQoI)

Cumulative time integral of `q` at the end of each output step (e.g. thermal
power [W] to cumulative energy [J]).
"""
struct CumulativeQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
end

compute(q::CumulativeQoI, ctx::QoIContext) = cumsum(compute(q.qoi, ctx) .* context_step_lengths(ctx))

"""
    TotalQoI(q::StepQoI)

Time integral of `q` over the simulation (e.g. thermal power [W] to energy
[J]). This is a sum over the steps, and is passed to Jutul as a sum objective.
"""
struct TotalQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
end

compute(q::TotalQoI, ctx::QoIContext) = sum(compute(q.qoi, ctx) .* context_step_lengths(ctx))
is_sum_qoi(q::TotalQoI) = true
function (q::TotalQoI)(model, state, dt, step_info, forces)
    return step_value(q.qoi, model, state, step_info) * dt
end

"""
    AverageQoI(q::StepQoI)

Time average of `q` over the simulation. This is a sum over the steps, and is
passed to Jutul as a sum objective.
"""
struct AverageQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
end

function compute(q::AverageQoI, ctx::QoIContext)
    dt = context_step_lengths(ctx)
    return sum(compute(q.qoi, ctx) .* dt) / sum(dt)
end
is_sum_qoi(q::AverageQoI) = true
function (q::AverageQoI)(model, state, dt, step_info, forces)
    return step_value(q.qoi, model, state, step_info) * dt / value(step_info[:total_time])
end

"""
    IntervalQoI(q::StepQoI; interval = si_unit(:year), average = false)

Time integral (or time average with `average = true`) of `q` over consecutive
intervals of length `interval` from time zero, e.g. the energy produced in each
year. Each step is assigned to the interval that contains its end time, so
interval boundaries should coincide with report times for exact results. The
last interval may be incomplete.
"""
struct IntervalQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
    interval::Float64
    average::Bool
end

function IntervalQoI(q::StepQoI; interval = si_unit(:year), average = false)
    return IntervalQoI(q, Float64(interval), average)
end

function compute(q::IntervalQoI, ctx::QoIContext)
    v = compute(q.qoi, ctx)
    t = context_times(ctx)
    dt = context_step_lengths(ctx)
    # Small tolerance so that report times on the boundaries go to the interval
    # that ends there
    ix = [max(ceil(Int, ti / q.interval - 1.0e-8), 1) for ti in t]
    n = maximum(ix)
    out = map(1:n) do k
        sel = ix .== k
        I = sum(v[sel] .* dt[sel])
        q.average ? I / sum(dt[sel]) : I
    end
    return promote_eltype(out)
end

"""
    RatioQoI(a, b)

Ratio of two QoIs, elementwise for time series and other vector QoIs.
"""
struct RatioQoI{A, B} <: GeothermalQoI
    numerator::A
    denominator::B
end

compute(q::RatioQoI, ctx::QoIContext) = compute(q.numerator, ctx) ./ compute(q.denominator, ctx)

Base.:/(a::GeothermalQoI, b::GeothermalQoI) = RatioQoI(a, b)

"""
    CrossingQoI(q::StepQoI, level; direction = :below, extrapolate = false)

First time [s] at which the time series of `q` crosses `level`, see
[`first_crossing_time`](@ref). The series starts at time zero with the value of
the first step.
"""
struct CrossingQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
    level::Float64
    direction::Symbol
    extrapolate::Bool
end

function CrossingQoI(q::StepQoI, level; direction = :below, extrapolate = false)
    direction in (:below, :above) || error("direction must be :below or :above, was $direction.")
    return CrossingQoI(q, Float64(level), direction, extrapolate)
end

function compute(q::CrossingQoI, ctx::QoIContext)
    return first_crossing_time(
        context_times(ctx), compute(q.qoi, ctx), q.level;
        direction = q.direction, extrapolate = q.extrapolate
    )
end

# Initial production temperature and the index of the step to start the search
# from
function initial_production_temperature(T, initial_temperature)
    if initial_temperature === :peak
        i0 = argmax(value.(T))
        return (T[i0], i0)
    elseif initial_temperature === :first
        return (first(T), 1)
    elseif initial_temperature isa Real
        return (initial_temperature, 1)
    else
        error("initial_temperature must be :peak, :first or a temperature, was $initial_temperature.")
    end
end

function check_initial_temperature(T)
    T isa Real || T in (:peak, :first) || error(
        "initial_temperature must be :peak, :first or a temperature, was $T."
    )
    return T
end

"""
    LifetimeQoI(case;
        wells = :all,
        minimum_temperature = nothing,
        temperature_drop = nothing,
        initial_temperature = :peak,
        extrapolate = false
    )

Time [s] until the production temperature (see [`TemperatureQoI`](@ref)) falls
to `minimum_temperature` [K], or by `temperature_drop` [K] below the initial
production temperature. Give exactly one of the two. The value is `Inf` if the
temperature is not reached (or extrapolated from the last step with
`extrapolate = true`).

`initial_temperature` is `:peak` (the highest production temperature, and the
search starts there, so that an initial warm-up of the wellbore is skipped),
`:first` (the production temperature of the first step) or a value [K].
"""
struct LifetimeQoI <: GeothermalQoI
    temperature::TemperatureQoI
    minimum_temperature::Union{Nothing, Float64}
    temperature_drop::Union{Nothing, Float64}
    initial_temperature::Union{Symbol, Float64}
    extrapolate::Bool
end

function LifetimeQoI(
        case::JutulCase;
        wells = :all,
        minimum_temperature = nothing,
        temperature_drop = nothing,
        initial_temperature = :peak,
        extrapolate = false
    )
    isnothing(minimum_temperature) == isnothing(temperature_drop) && error(
        "Give exactly one of minimum_temperature and temperature_drop."
    )
    optional_float(x) = isnothing(x) ? nothing : Float64(x)
    T0 = check_initial_temperature(initial_temperature)
    return LifetimeQoI(
        TemperatureQoI(case, wells = wells, flow = :production),
        optional_float(minimum_temperature), optional_float(temperature_drop),
        T0 isa Real ? Float64(T0) : T0, extrapolate
    )
end

function compute(q::LifetimeQoI, ctx::QoIContext)
    t = context_times(ctx)
    T = compute(q.temperature, ctx)
    T0, i0 = initial_production_temperature(T, q.initial_temperature)
    T_min = isnothing(q.minimum_temperature) ? T0 - q.temperature_drop : q.minimum_temperature
    return first_crossing_time(
        t[i0:end], T[i0:end], T_min;
        direction = :below,
        initial = (i0 == 1 ? 0.0 : t[i0], T0),
        extrapolate = q.extrapolate
    )
end

"""
    ThermalBreakthroughQoI(case;
        wells = :all,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )

Time [s] until the normalized production temperature
`(T0 - T_prod)/(T0 - T_inj)` reaches `fraction`, where `T0` is the initial
production temperature (see [`LifetimeQoI`](@ref) for `initial_temperature`)
and `T_inj` the injection temperature. With `fraction = 0.5`, this is the
arrival of the thermal front; `fraction = 0.1` is an early sign of cooling.
"""
struct ThermalBreakthroughQoI <: GeothermalQoI
    production::TemperatureQoI
    injection::TemperatureQoI
    fraction::Float64
    initial_temperature::Union{Symbol, Float64}
    extrapolate::Bool
end

function ThermalBreakthroughQoI(
        case::JutulCase;
        wells = :all,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )
    T0 = check_initial_temperature(initial_temperature)
    return ThermalBreakthroughQoI(
        TemperatureQoI(case, wells = wells, flow = :production),
        TemperatureQoI(case, wells = wells, flow = :injection),
        Float64(fraction), T0 isa Real ? Float64(T0) : T0, extrapolate
    )
end

function compute(q::ThermalBreakthroughQoI, ctx::QoIContext)
    t = context_times(ctx)
    T_prod = compute(q.production, ctx)
    T_inj = compute(q.injection, ctx)
    T0, i0 = initial_production_temperature(T_prod, q.initial_temperature)
    θ = (T0 .- T_prod) ./ (T0 .- T_inj)
    return first_crossing_time(
        t[i0:end], θ[i0:end], q.fraction;
        direction = :above,
        initial = (i0 == 1 ? 0.0 : t[i0], 0.0),
        extrapolate = q.extrapolate
    )
end

"""
    TracerBreakthroughQoI(case;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        extrapolate = false
    )

Time [s] until the normalized tracer concentration `C_prod/C_inj` of the
production stream reaches `fraction`. Requires a model with tracers and
injectors that inject the tracer.
"""
struct TracerBreakthroughQoI <: GeothermalQoI
    production::TracerQoI
    injection::TracerQoI
    fraction::Float64
    extrapolate::Bool
end

function TracerBreakthroughQoI(
        case::JutulCase;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        extrapolate = false
    )
    return TracerBreakthroughQoI(
        TracerQoI(case, wells = wells, flow = :production, tracer = tracer),
        TracerQoI(case, wells = wells, flow = :injection, tracer = tracer),
        Float64(fraction), extrapolate
    )
end

function compute(q::TracerBreakthroughQoI, ctx::QoIContext)
    C_prod = compute(q.production, ctx)
    C_inj = compute(q.injection, ctx)
    c = ifelse.(C_inj .> 0, C_prod ./ C_inj, 0.0)
    return first_crossing_time(
        context_times(ctx), c, q.fraction;
        direction = :above,
        initial = (0.0, 0.0),
        extrapolate = q.extrapolate
    )
end

"""
    ThermalRetardationQoI(case;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )

Thermal retardation factor: the velocity of the tracer front divided by the
velocity of the thermal front, both measured over the well distance. This
equals the thermal breakthrough time divided by the tracer breakthrough time
(see [`ThermalBreakthroughQoI`](@ref) and [`TracerBreakthroughQoI`](@ref)),
using the same `fraction` for both. Requires a model with tracers.
"""
struct ThermalRetardationQoI{R} <: DerivedQoI
    ratio::R
end

inner_qoi(q::ThermalRetardationQoI) = q.ratio

function ThermalRetardationQoI(
        case::JutulCase;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )
    thermal = ThermalBreakthroughQoI(
        case; wells = wells, fraction = fraction,
        initial_temperature = initial_temperature, extrapolate = extrapolate
    )
    tracer_bt = TracerBreakthroughQoI(
        case; wells = wells, tracer = tracer,
        fraction = fraction, extrapolate = extrapolate
    )
    return ThermalRetardationQoI(RatioQoI(thermal, tracer_bt))
end

"""
    ParasiticLossFractionQoI(case;
        wells = :all,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        timeseries = false,
        hydraulic = NamedTuple(),
        kwargs...
    )

Parasitic losses as a fraction of the gross output: pump electricity
([`ParasiticPowerQoI`](@ref)) divided by the heat produced (minus the
[`ThermalPowerQoI`](@ref), which gets `wells` and the remaining keyword
arguments), or by the gross electricity `conversion_efficiency` times the heat
if a conversion efficiency is given. The ratio of the energies over the
simulation, or the ratio of the powers at each step with `timeseries = true`.
`hydraulic` is passed on to [`HydraulicPowerQoI`](@ref).
"""
struct ParasiticLossFractionQoI{R} <: DerivedQoI
    ratio::R
end

inner_qoi(q::ParasiticLossFractionQoI) = q.ratio

function ParasiticLossFractionQoI(
        case::JutulCase;
        wells = :all,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        timeseries = false,
        hydraulic = NamedTuple(),
        kwargs...
    )
    pump = ParasiticPowerQoI(case; wells = wells, pump_efficiency = pump_efficiency, hydraulic...)
    gross = -ThermalPowerQoI(case; wells = wells, kwargs...)
    isnothing(conversion_efficiency) || (gross = conversion_efficiency * gross)
    if timeseries
        return ParasiticLossFractionQoI(RatioQoI(pump, gross))
    end
    return ParasiticLossFractionQoI(RatioQoI(TotalQoI(pump), TotalQoI(gross)))
end

"""
    CoefficientOfPerformanceQoI(case; timeseries = false, kwargs...)

Coefficient of performance: heat produced divided by the electricity consumed by
the pumps, the inverse of [`ParasiticLossFractionQoI`](@ref) on heat basis
(same keyword arguments, except `conversion_efficiency`).
"""
struct CoefficientOfPerformanceQoI{R} <: DerivedQoI
    ratio::R
end

inner_qoi(q::CoefficientOfPerformanceQoI) = q.ratio

function CoefficientOfPerformanceQoI(case::JutulCase; kwargs...)
    haskey(kwargs, :conversion_efficiency) && error("conversion_efficiency is not used for the coefficient of performance.")
    r = ParasiticLossFractionQoI(case; kwargs...).ratio
    return CoefficientOfPerformanceQoI(RatioQoI(r.denominator, r.numerator))
end
