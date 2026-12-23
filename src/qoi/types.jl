# Typed geothermal quantities of interest (QoIs).
#
# A QoI is described along two axes:
#
# 1. The quantity: a value at each simulation step, computed from the state of
#    that step alone (`StepQoI`, e.g. `ThermalPowerQoI`, `TemperatureQoI`).
# 2. The reduction: how step values are turned into the QoI (`TimeSeriesQoI`,
#    `CumulativeQoI`, `TotalQoI`, `AverageQoI`, `IntervalQoI`, `PerPeriodQoI`,
#    crossing times, ratios, ...).
#
# Everything that does not depend on the simulated states (well names and
# positions, the initial reservoir temperature, the storage periods of the
# schedule, ...) is resolved when the QoI is constructed from the case. The
# states are only used when the QoI is evaluated, so the same QoI can be
# computed after a simulation,
#
#     compute(qoi, case, result)
#
# and used as an objective in the Jutul/JutulDarcy optimization and adjoint
# framework, e.g.
#
#     Jutul.solve_adjoint_sensitivities(case, result.result, qoi)
#
# QoIs that are a sum over the steps (`TotalQoI`, `AverageQoI` and scalings of
# those) are passed to Jutul as sum objectives, so that their adjoint cost is
# linear in the number of steps. All other scalar QoIs are passed as global
# objectives.
#
# Conventions:
# - Strict SI units (s, kg, J, W, K, Pa).
# - Step values are given at the end of each output step (each report step, or
#   each ministep if substates are output). Integrals over time use the step
#   lengths.
# - Flows into the reservoir are positive, flows out of it negative: rates
#   follow the JutulDarcy sign convention, and thermal power has the same
#   sign as the rates. Quantities named for a direction (produced, charged,
#   discharged heat) and pumping power are positive.
# - Wells are selected with the `wells` keyword: `:all`, a single well name, or
#   a collection of well names.

"""
    GeothermalQoI

Abstract type for geothermal quantities of interest. Compute a QoI with
[`compute`](@ref), or use it directly as an objective in Jutul (e.g.
`Jutul.evaluate_objective`, `Jutul.solve_adjoint_sensitivities` or the
optimization interface).
"""
abstract type GeothermalQoI end

"""
    StepQoI <: GeothermalQoI

Abstract type for quantities with one value per simulation step, computed from
the state of that step. A subtype implements

    step_value(q, model, state, step_info)

Computing a `StepQoI` gives its time series, see [`TimeSeriesQoI`](@ref).
Step QoIs can be scaled and combined linearly (`2.0*q`, `q1 + q2`, `q1 - q2`,
`-q`).
"""
abstract type StepQoI <: GeothermalQoI end

"""
    step_value(q::StepQoI, model, state, step_info)

Value of a step QoI for a single state. `step_info` has (at least) the entries
`:time` (time at the end of the step) and `:dt` (length of the step).
"""
function step_value end

# Evaluation context: the outputs of a simulation, with one step info per
# output. Built after a simulation (from the case and the result), or in a
# global objective (from the arguments Jutul passes).
struct QoIContext{M, S, I, F}
    model::M
    states::S
    step_infos::I
    forces::F
end

function QoIContext(case::JutulCase, result)
    states, dt, step = Jutul.expand_to_ministeps(jutul_result(result))
    dt = Float64.(dt)
    if case.forces isa AbstractVector
        forces = [case.forces[i] for i in step]
    else
        forces = fill(case.forces, length(states))
    end
    return QoIContext(case.model, states, qoi_step_infos(dt, step), forces)
end

function objective_context(model, states, step_infos, forces)
    n = length(states)
    length(step_infos) == n || error("Number of step infos ($(length(step_infos))) does not match number of states ($n).")
    dt = Float64[value(si[:dt]) for si in step_infos]
    step = Int[si[:step] for si in step_infos]
    if forces isa AbstractVector
        length(forces) == n || error("Number of forces ($(length(forces))) does not match number of states ($n).")
        f = forces
    else
        f = fill(forces, n)
    end
    return QoIContext(model, states, qoi_step_infos(dt, step), f)
end

jutul_result(result::ReservoirSimResult) = result.result
jutul_result(result) = result

# Step infos in Jutul's format, with the time at the end of each step. The
# outputs cover the simulation from time zero.
function qoi_step_infos(dt, step)
    t = cumsum(dt)
    total = isempty(t) ? 0.0 : t[end]
    nstep = isempty(step) ? 0 : maximum(step)
    return [
        Jutul.optimization_step_info(
            step[i], t[i], dt[i];
            Nstep = nstep, total_time = total,
            substep_global = i, Nsubstep_global = length(dt)
        ) for i in eachindex(dt)
    ]
end

context_times(ctx::QoIContext) = Float64[si[:time] for si in ctx.step_infos]
context_step_lengths(ctx::QoIContext) = Float64[si[:dt] for si in ctx.step_infos]
context_report_steps(ctx::QoIContext) = Int[si[:step] for si in ctx.step_infos]

"""
    compute(q::GeothermalQoI, case, result)

Compute a QoI from a simulated case. `result` is the result of
`simulate_reservoir` (or the underlying Jutul result).
"""
compute(q::GeothermalQoI, case::JutulCase, result) = compute(q, QoIContext(case, result))

# Time series of a step QoI
function compute(q::StepQoI, ctx::QoIContext)
    v = map((state, si) -> step_value(q, ctx.model, state, si), ctx.states, ctx.step_infos)
    return promote_eltype(v)
end

"""
    qoi_times(case, result)

Times [s] of the step values of the QoIs (end of each output step).
"""
qoi_times(case::JutulCase, result) = context_times(QoIContext(case, result))

"""
    qoi_step_lengths(case, result)

Lengths [s] of the output steps of the QoIs.
"""
qoi_step_lengths(case::JutulCase, result) = context_step_lengths(QoIContext(case, result))

# Jutul objective interface

"""
    is_sum_qoi(q::GeothermalQoI)

True if the QoI is a sum over the simulation steps, and is passed to Jutul as a
sum objective.
"""
is_sum_qoi(q::GeothermalQoI) = false

function Jutul.adjoint_wrap_objective(q::GeothermalQoI, model)
    if is_sum_qoi(q)
        return Jutul.WrappedSumObjective(q)
    else
        return Jutul.WrappedGlobalObjective(q)
    end
end

# Global objective
function (q::GeothermalQoI)(model, state0, states, step_infos, forces, input_data)
    v = compute(q, objective_context(model, states, step_infos, forces))
    v isa Number || error("Only scalar QoIs can be used as objectives, $(nameof(typeof(q))) gives $(typeof(v)).")
    return v
end

# Linear combinations of step QoIs

"""
    LinearStepQoI(terms, weights)

Linear combination `sum(weights .* terms)` of step QoIs. Created by `a*q`,
`q1 + q2`, `q1 - q2` and `-q`.
"""
struct LinearStepQoI{T, W} <: StepQoI
    terms::T
    weights::W
end

linear_terms(q::StepQoI) = ((q,), (1.0,))
linear_terms(q::LinearStepQoI) = (q.terms, q.weights)

function step_value(q::LinearStepQoI, model, state, step_info)
    return sum(w * step_value(t, model, state, step_info) for (t, w) in zip(q.terms, q.weights))
end

function Base.:*(a::Real, q::StepQoI)
    t, w = linear_terms(q)
    return LinearStepQoI(t, map(x -> a * x, w))
end
Base.:*(q::StepQoI, a::Real) = a * q
Base.:/(q::StepQoI, a::Real) = (1 / a) * q
Base.:-(q::StepQoI) = -1.0 * q
function Base.:+(a::StepQoI, b::StepQoI)
    ta, wa = linear_terms(a)
    tb, wb = linear_terms(b)
    return LinearStepQoI((ta..., tb...), (wa..., wb...))
end
Base.:-(a::StepQoI, b::StepQoI) = a + (-b)

# Affine transformations of reduced QoIs

"""
    ScaledQoI(q, scale, offset = 0.0)

The QoI `scale*q + offset`. Created by `a*q`, `q/a`, `q + c`, `q - c` and `-q`
for QoIs that are not step QoIs. Use a scale to bring an objective to order
one (see [`normalized`](@ref)). A scaled sum QoI without offset is still a sum
objective.
"""
struct ScaledQoI{Q, T} <: GeothermalQoI
    qoi::Q
    scale::T
    offset::T
end

ScaledQoI(q, scale, offset = 0.0) = ScaledQoI(q, promote(float(scale), float(offset))...)

compute(q::ScaledQoI, ctx::QoIContext) = q.scale .* compute(q.qoi, ctx) .+ q.offset
is_sum_qoi(q::ScaledQoI) = is_sum_qoi(q.qoi) && iszero(q.offset)
function (q::ScaledQoI)(model, state, dt, step_info, forces)
    return q.scale * q.qoi(model, state, dt, step_info, forces)
end

Base.:*(a::Real, q::GeothermalQoI) = ScaledQoI(q, a)
Base.:*(a::Real, q::ScaledQoI) = ScaledQoI(q.qoi, a * q.scale, a * q.offset)
Base.:*(q::GeothermalQoI, a::Real) = a * q
Base.:/(q::GeothermalQoI, a::Real) = (1 / a) * q
Base.:-(q::GeothermalQoI) = -1.0 * q
Base.:+(q::GeothermalQoI, c::Real) = ScaledQoI(q, 1.0, c)
Base.:+(q::ScaledQoI, c::Real) = ScaledQoI(q.qoi, q.scale, q.offset + c)
Base.:+(c::Real, q::GeothermalQoI) = q + c
Base.:-(q::GeothermalQoI, c::Real) = q + (-c)

"""
    normalized(q, case, result)

The QoI scaled such that its value for the given simulation is one. Objectives
far from order one (e.g. a levelized cost in currency per joule) can give
inaccurate adjoint gradients because of the tolerances of the linear solver.
"""
function normalized(q::GeothermalQoI, case::JutulCase, result)
    v = value(compute(q, case, result))
    v isa Number || error("Only scalar QoIs can be normalized.")
    (isfinite(v) && !iszero(v)) || error("Cannot normalize a QoI with value $v.")
    return (1 / v) * q
end

# QoIs defined through another QoI (forward compute and objective type)
abstract type DerivedQoI <: GeothermalQoI end

compute(q::DerivedQoI, ctx::QoIContext) = compute(inner_qoi(q), ctx)
is_sum_qoi(q::DerivedQoI) = is_sum_qoi(inner_qoi(q))
function (q::DerivedQoI)(model, state, dt, step_info, forces)
    return inner_qoi(q)(model, state, dt, step_info, forces)
end

function Base.show(io::IO, q::GeothermalQoI)
    return print(io, nameof(typeof(q)))
end
