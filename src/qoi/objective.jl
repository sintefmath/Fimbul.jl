# Use QoI functions as objectives in the optimization and gradient framework of
# Jutul and JutulDarcy.

"""
    QoIObjective(qoi, case = missing; scale = 1.0, kwargs...)
    QoIObjective(qoi, case, result; kwargs...)

Global Jutul objective that evaluates the QoI function `qoi` (e.g.
[`produced_energy`](@ref) or [`levelized_cost_of_heat`](@ref)) with keyword
arguments `kwargs`, multiplied by `scale`. The objective can be used wherever
Jutul and JutulDarcy accept objectives, e.g. `Jutul.evaluate_objective`,
`Jutul.solve_adjoint_sensitivities` and the optimization interface.

The QoI must return a scalar. If `case` is given, its parameters and initial
state are used for constant reference data (the initial reservoir temperature
weighted by the well indices, see [`initial_reservoir_temperature`](@ref));
otherwise they are taken from the arguments of the objective.

```julia
obj = QoIObjective(produced_energy, case, wells = :Producer)
E = Jutul.evaluate_objective(obj, case, result.result)
dEdp = Jutul.solve_adjoint_sensitivities(case, result.result, obj)
```

With a `result`, the objective is normalized to one for that result (`scale =
1/|qoi(case, result)|`). Use this, or give a `scale`, for QoIs with very small
or large values (e.g. LCOH in currency/J is about 1e-8): the linear solver of
the adjoint uses tolerances that make gradients of objectives far from order
one inaccurate (2.9 % error for an unscaled LCOH, 3e-5 when normalized).

A global objective is evaluated once per step in an adjoint computation, so the
cost grows with the square of the number of steps.
"""
struct QoIObjective{F, P, S, K} <: Jutul.AbstractGlobalObjective
    qoi::F
    parameters::P
    state0::S
    kwargs::K
    scale::Float64
end

function QoIObjective(qoi, case = missing; scale = 1.0, kwargs...)
    prm = ismissing(case) ? missing : case.parameters
    state0 = ismissing(case) ? missing : case.state0
    return QoIObjective(qoi, prm, state0, NamedTuple(kwargs), Float64(scale))
end

function QoIObjective(qoi, case::JutulCase, result::ReservoirSimResult; kwargs...)
    v = qoi(case, result; kwargs...)
    (isfinite(v) && !iszero(v)) || error("Cannot normalize the objective: the QoI is $v for the given result.")
    return QoIObjective(qoi, case; scale = 1/abs(v), kwargs...)
end

function (F::QoIObjective)(model, state0, states, step_infos, forces, input_data)
    ismissing(F.state0) || (state0 = F.state0)
    ismissing(state0) && error("No initial state available. Give the case to QoIObjective.")
    data = QoIData(model, state0, states, step_infos, forces; parameters = F.parameters)
    return F.scale*F.qoi(data; F.kwargs...)
end
