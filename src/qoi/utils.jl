# Utilities for computing geothermal quantities of interest (QoIs) from a
# simulated case.
#
# Conventions:
# - All quantities are in strict SI units (s, kg, J, W, K, Pa).
# - Time series are given at the output times of the simulation (the end of
#   each report step, or of each ministep if substates are output). Integrals
#   over time use the step lengths.
# - Rates follow the JutulDarcy sign convention: positive for injection,
#   negative for production.
# - Wells are selected with the `wells` keyword: `:all`, a single well name, or
#   a collection of well names.
# - All QoIs are computed from the states only, and work with any number type.
#   They can therefore be evaluated after a simulation, `qoi(case, result)`, and
#   used as objectives for gradients and optimization (see `QoIObjective`).

"""
    QoIData(case, result)
    QoIData(model, state0, states, step_infos, forces; parameters = missing)

View of a simulation used by all QoI functions: the model, the initial state,
the states at the output times, the output times and step lengths [s], the
schedule step and forces of each output, and the parameters. Every QoI function
`qoi(case, result; kwargs...)` also has the method `qoi(data::QoIData; kwargs...)`.

The second constructor takes the arguments of a global Jutul objective, see
[`QoIObjective`](@ref).
"""
struct QoIData{M, S0, S, F, P}
    model::M
    state0::S0
    states::S
    time::Vector{Float64}
    dt::Vector{Float64}
    step::Vector{Int}
    forces::F
    parameters::P
end

function QoIData(case::JutulCase, result::ReservoirSimResult)
    states, dt, step = Jutul.expand_to_ministeps(result.result)
    dt = Float64.(dt)
    if case.forces isa AbstractVector
        forces = [case.forces[i] for i in step]
    else
        forces = fill(case.forces, length(states))
    end
    return QoIData(case.model, case.state0, states, cumsum(dt), dt, collect(Int, step), forces, case.parameters)
end

function QoIData(model, state0, states, step_infos, forces; parameters = missing)
    n = length(states)
    length(step_infos) == n || error("Number of step infos ($(length(step_infos))) does not match number of states ($n).")
    dt = Float64[value(si[:dt]) for si in step_infos]
    # Outputs cover the simulation from time zero. Jutul's convention for the
    # time in step infos (start or end of the step) is not relied on.
    time = cumsum(dt)
    step = Int[si[:step] for si in step_infos]
    if forces isa AbstractVector
        length(forces) == n || error("Number of forces ($(length(forces))) does not match number of states ($n).")
        f = forces
    else
        f = fill(forces, n)
    end
    return QoIData(model, state0, states, time, dt, step, f, parameters)
end

QoIData(data::QoIData) = data

"""
    qoi_well_names(case_or_data, wells = :all)

Return the names of the selected wells as a `Vector{Symbol}`. `wells` can be
`:all` (all wells in the model), a single well name, or a collection of well
names. Throws an error listing the available wells if a name is not found.
"""
function qoi_well_names(case_or_model, wells = :all)
    model = _qoi_model(case_or_model)
    available = JutulDarcy.well_symbols(model)
    if wells === :all
        selected = collect(Symbol, available)
    elseif wells isa Symbol
        selected = [wells]
    else
        selected = collect(Symbol, wells)
    end
    isempty(selected) && error("No wells selected.")
    for w in selected
        w in available || error("Well $w not found. Available wells: $(join(available, ", ")).")
    end
    return selected
end

"""
    qoi_report_times(data)

Times [s] at which the time series of the QoIs are given (end of each step).
"""
qoi_report_times(data::QoIData) = data.time
qoi_report_times(result::ReservoirSimResult) = result.time

"""
    qoi_report_steps(data)

Length [s] of each step of the QoI time series.
"""
qoi_report_steps(data::QoIData) = data.dt
function qoi_report_steps(result::ReservoirSimResult)
    t = qoi_report_times(result)
    return diff(vcat(zero(eltype(t)), t))
end

"""
    qoi_schedule_steps(data)

Index of the schedule step (entry in `case.dt` and `case.forces`) of each
output. This is the identity unless substates are output.
"""
qoi_schedule_steps(data::QoIData) = data.step

const WELL_QOI_QUANTITIES = (:mass_rate, :enthalpy, :temperature, :bhp, :power)

"""
    well_timeseries(data, well::Symbol, quantity::Symbol)

Time series of a well quantity. Supported quantities (SI units):

- `:mass_rate`: Total mass rate [kg/s] (positive for injection).
- `:enthalpy`: Specific enthalpy of the fluid at the top node of the well [J/kg].
- `:temperature`: Temperature at the top node of the well [K].
- `:bhp`: Bottom hole pressure, the pressure at the top node of the well [Pa].
- `:power`: Mass rate times specific enthalpy [W] (positive for injection).
  The value for a single well depends on the reference of the enthalpy, see
  [`well_relative_power`](@ref).

The values are the same as in the well results of JutulDarcy (`result.wells`),
but computed from the states.
"""
function well_timeseries(data::QoIData, well::Symbol, quantity::Symbol)
    model = data.model
    well = only(qoi_well_names(model, well))
    quantity in WELL_QOI_QUANTITIES || error(
        "Unknown well quantity $quantity. Supported: $(join(WELL_QOI_QUANTITIES, ", ")).")
    if quantity in (:bhp, :temperature)
        key, node = well_state_top_node(model, well)
        name = quantity == :bhp ? :Pressure : :Temperature
        return _promote(map(state -> state[key][name][node], data.states))
    end
    return _promote(map(state -> _well_value(model, state, well, quantity), data.states))
end

"""
    well_timeseries(data, quantity::Symbol; wells = :all)

Time series of a well quantity for the selected wells, as a `Dict` keyed by
well name.
"""
function well_timeseries(data::QoIData, quantity::Symbol; wells = :all)
    names = qoi_well_names(data, wells)
    return Dict(w => well_timeseries(data, w, quantity) for w in names)
end

"""
    combined_well_timeseries(data, quantity::Symbol;
        wells = :all,
        flow = :all,
        reference_temperature = nothing,
        reference_pressure = :mean
    )

Combine a well quantity over the selected wells into a single time series.

Rates (`:mass_rate`, `:power`) are summed. Intensive quantities (`:enthalpy`,
`:temperature`) are averaged with the absolute mass rate as weight, which for
`:enthalpy` gives the mixed enthalpy of the combined stream (and for
`:temperature` an approximation of the mixed temperature). Steps where all
selected wells have zero rate get the unweighted mean. `:bhp` cannot be
combined.

`flow` selects which wells count at each step based on the sign of their mass
rate: `:all` (all selected wells), `:production` (wells producing at that step)
or `:injection` (wells injecting at that step). Signs are kept as in the raw
time series, so produced rates are negative.

For `:power`, a `reference_temperature` can be given (see
[`well_relative_power`](@ref)) so that the result does not depend on the
reference of the enthalpy. The default `nothing` gives the raw mass rate times
enthalpy.
"""
function combined_well_timeseries(data::QoIData, quantity::Symbol;
        wells = :all,
        flow = :all,
        reference_temperature = nothing,
        reference_pressure = :mean
    )
    quantity == :bhp && error("Bottom hole pressure cannot be combined over wells.")
    flow in (:all, :production, :injection) || error(
        "flow must be :all, :production or :injection, was $flow.")
    isnothing(reference_temperature) || quantity == :power || error(
        "reference_temperature is only supported for :power.")
    names = qoi_well_names(data, wells)
    q = [well_timeseries(data, w, :mass_rate) for w in names]
    if quantity == :mass_rate
        v = q
    elseif quantity == :power && !isnothing(reference_temperature)
        v = [well_relative_power(data, w;
                reference_temperature = reference_temperature,
                reference_pressure = reference_pressure
            ) for w in names]
    else
        v = [well_timeseries(data, w, quantity) for w in names]
    end
    if quantity in (:mass_rate, :power)
        return _masked_sum(q, v, flow)
    else
        return _rate_weighted_mean(q, v, flow)
    end
end

"""
    well_top_pressure(data, well::Symbol)

Pressure [Pa] at the top node of the well. For a multisegment well, this
includes friction and gravity in the modelled part of the wellbore.
"""
well_top_pressure(data::QoIData, well::Symbol) = well_timeseries(data, well, :bhp)

"""
    qoi_reference_pressure(data; wells = :all)

Default reference pressure [Pa] for enthalpies: the mean of the top node
pressures of the selected wells at each output time. A common reference for all
wells makes the reference term cancel exactly for wells that inject and produce
the same mass.
"""
function qoi_reference_pressure(data::QoIData; wells = :all)
    p = [well_top_pressure(data, w) for w in qoi_well_names(data, wells)]
    return sum(p) ./ length(p)
end

"""
    initial_reservoir_temperature(case_or_data; wells = :all)

Initial (undisturbed) reservoir temperature [K] at the perforations of the
selected wells, averaged with the well indices as weights. This is the default
reference temperature of the QoIs.
"""
function initial_reservoir_temperature(data::Union{QoIData, JutulCase}; wells = :all)
    num = den = 0.0
    for w in qoi_well_names(data, wells)
        WI, T = _perforation_weights_and_temperature(data, w)
        num += sum(WI .* T)
        den += sum(WI)
    end
    return num/den
end

"""
    well_initial_temperature(case_or_data, well::Symbol)

Initial reservoir temperature [K] at the perforations of a single well, see
[`initial_reservoir_temperature`](@ref).
"""
function well_initial_temperature(data::Union{QoIData, JutulCase}, well::Symbol)
    return initial_reservoir_temperature(data, wells = well)
end

"""
    well_enthalpy_at_temperature(data, well::Symbol, temperature; pressure = :well)

Specific enthalpy [J/kg] of the well fluid at the given temperature [K] and
pressure. The enthalpy is evaluated in the same way as JutulDarcy evaluates the
enthalpy of injected fluid, so it is consistent with
[`well_timeseries`](@ref) for `:enthalpy`.

`pressure` is `:well` (the top node pressure of the well), `:mean` (see
[`qoi_reference_pressure`](@ref), over all wells), a value [Pa] or a vector
with one value per output time.

Only water systems (`SinglePhaseSystem` or `H2OSystem`) are supported.
"""
function well_enthalpy_at_temperature(data::QoIData, well::Symbol, temperature; pressure = :well)
    model = data.model
    well = only(qoi_well_names(model, well))
    _check_water_system(model)
    key, node = well_state_top_node(model, well)
    wmodel = model.models[key]
    evaluator = JutulDarcy.injection_enthalpy_evaluator(wmodel)
    ctrl = InjectorControl(TotalRateTarget(1.0), [1.0], density = 1.0, temperature = temperature)
    prm = ismissing(data.parameters) ? missing : data.parameters[key]
    p = _resolve_reference_pressure(data, well, pressure)
    H = map(eachindex(data.states)) do i
        st = _well_storage(data.states[i][key], prm)
        JutulDarcy.injected_fluid_enthalpy(ctrl, evaluator, wmodel, st, p[i], temperature, node)
    end
    return _promote(H)
end

"""
    well_relative_power(data, well::Symbol;
        reference_temperature = :initial,
        reference_pressure = :mean
    )

Thermal power [W] of a well relative to a reference state: mass rate times the
enthalpy above the enthalpy at the reference temperature and pressure (positive
for injection of fluid warmer than the reference).

- `reference_temperature`: `:initial` (see
  [`initial_reservoir_temperature`](@ref), over all wells) or a value [K].
- `reference_pressure`: `:mean` (see [`qoi_reference_pressure`](@ref), over
  all wells), `:well` (the top node pressure of each well), a value [Pa] or a
  vector with one value per output time.

The defaults use the same reference for all wells, so that the power of
different subsets of wells adds up.
"""
function well_relative_power(data::QoIData, well::Symbol;
        reference_temperature = :initial,
        reference_pressure = :mean
    )
    T_ref = _resolve_reference_temperature(data, reference_temperature)
    q = well_timeseries(data, well, :mass_rate)
    H = well_timeseries(data, well, :enthalpy)
    H_ref = well_enthalpy_at_temperature(data, well, T_ref, pressure = reference_pressure)
    return q .* (H .- H_ref)
end

"""
    well_tracer_timeseries(data, well::Symbol; tracer = 1)

Time series of the concentration of tracer number `tracer` at the top node of
the well. Requires a model with tracers.
"""
function well_tracer_timeseries(data::QoIData, well::Symbol; tracer = 1)
    model = data.model
    well = only(qoi_well_names(model, well))
    key, node = well_state_top_node(model, well)
    haskey(Jutul.get_variables(model.models[key]), :TracerConcentrations) || error(
        "No tracer concentrations found for well $well. Set up the model with tracers.")
    return _promote(map(state -> state[key][:TracerConcentrations][tracer, node], data.states))
end

"""
    combined_well_tracer_timeseries(data; wells = :all, flow = :all, tracer = 1)

Tracer concentration of the combined stream of the selected wells, averaged with
the absolute mass rate as weight (see [`combined_well_timeseries`](@ref) for
`flow`).
"""
function combined_well_tracer_timeseries(data::QoIData;
        wells = :all,
        flow = :all,
        tracer = 1
    )
    names = qoi_well_names(data, wells)
    q = [well_timeseries(data, w, :mass_rate) for w in names]
    c = [well_tracer_timeseries(data, w, tracer = tracer) for w in names]
    return _rate_weighted_mean(q, c, flow)
end

"""
    integrate_timeseries(data, values)

Integrate a time series given at the output times over the full simulation,
using the step lengths (e.g. power [W] to energy [J]).
"""
integrate_timeseries(data::QoIData, values) = sum(values .* qoi_report_steps(data))
integrate_timeseries(result::ReservoirSimResult, values) = sum(values .* qoi_report_steps(result))

"""
    cumulative_timeseries(data, values)

Cumulative time integral of a time series given at the output times.
"""
cumulative_timeseries(data::QoIData, values) = cumsum(values .* qoi_report_steps(data))
cumulative_timeseries(result::ReservoirSimResult, values) = cumsum(values .* qoi_report_steps(result))

"""
    first_crossing_time(times, values, level;
        direction = :below,
        initial = (0.0, first(values)),
        extrapolate = false
    )

First time at which `values` crosses `level`, interpolating linearly between
the points. `direction = :below` looks for the first time the values drop to or
below `level`, `:above` for the first time they rise to or above it. `initial`
is the `(time, value)` pair prepended to the series (use `nothing` to skip).

If the level is never reached, the time is extrapolated from the last interval
when `extrapolate = true` and it moves towards the level, otherwise `Inf` is
returned.
"""
function first_crossing_time(times, values, level;
        direction = :below,
        initial = (zero(eltype(times)), first(values)),
        extrapolate = false
    )
    direction in (:below, :above) || error("direction must be :below or :above, was $direction.")
    length(times) == length(values) || error("times and values must have the same length.")
    if isnothing(initial)
        t, v = times, values
    else
        t = vcat(initial[1], times)
        v = _promote(vcat(initial[2], values))
    end
    s = direction == :below ? 1.0 : -1.0
    # Crossing when s*(v - level) <= 0
    d = s .* (v .- level)
    d[1] <= 0 && return t[1] + zero(eltype(d))
    for i in 2:length(t)
        if d[i] <= 0
            θ = d[i-1]/(d[i-1] - d[i])
            return t[i-1] + θ*(t[i] - t[i-1])
        end
    end
    if extrapolate && length(t) > 1
        slope = (d[end] - d[end-1])/(t[end] - t[end-1])
        if slope < 0
            return t[end] - d[end]/slope
        end
    end
    return Inf + zero(eltype(d))
end

# Methods on (case, result) for QoI functions that take a QoIData as first
# argument
macro qoi_case_result_methods(names...)
    defs = map(names) do f
        :($(esc(f))(case::JutulCase, result::ReservoirSimResult, args...; kwargs...) =
            $(esc(f))(QoIData(case, result), args...; kwargs...))
    end
    return Expr(:block, defs...)
end

@qoi_case_result_methods(
    qoi_schedule_steps, well_timeseries, combined_well_timeseries,
    well_top_pressure, qoi_reference_pressure, well_enthalpy_at_temperature,
    well_relative_power, well_tracer_timeseries, combined_well_tracer_timeseries
)

# Internal helpers

_qoi_model(case::JutulCase) = case.model
_qoi_model(model::MultiModel) = model
_qoi_model(data::QoIData) = data.model

# Narrowest common element type, so that vectors with a mix of plain and AD
# values work in arithmetic
function _promote(v)
    isempty(v) && return Float64[]
    T = mapreduce(typeof, promote_type, v)
    return convert(Vector{T}, v)
end

function _masked_sum(q, v, flow)
    terms = [ifelse.(_flow_mask(qw, flow), vw, zero.(vw)) for (qw, vw) in zip(q, v)]
    return _promote(reduce((a, b) -> a .+ b, terms))
end

function _rate_weighted_mean(q, v, flow)
    n = length(first(q))
    active = [_flow_mask(qw, flow) for qw in q]
    out = map(1:n) do i
        num = den = s = 0.0
        m = 0
        for (qw, vw, aw) in zip(q, v, active)
            aw[i] || continue
            num += abs(qw[i])*vw[i]
            den += abs(qw[i])
            s += vw[i]
            m += 1
        end
        den > 0 ? num/den : (m > 0 ? s/m : NaN + zero(num))
    end
    return _promote(out)
end

function _flow_mask(q, flow)
    if flow == :all
        return trues(length(q))
    elseif flow == :production
        return q .< 0
    else
        return q .> 0
    end
end

function _facility_state(model, state, well)
    ctrl_grp = Symbol("$(well)_ctrl")
    if haskey(model.models, ctrl_grp)
        return (state[ctrl_grp], 1)
    end
    pos = JutulDarcy.get_well_position(model.models[:Facility].domain, well)
    return (state[:Facility], pos)
end

function _well_value(model, state, well, quantity)
    fstate, pos = _facility_state(model, state, well)
    q = fstate[:TotalSurfaceMassRate][pos]
    quantity == :mass_rate && return q
    H = fstate[:SurfaceEnthalpy][pos]
    if quantity == :enthalpy
        return H
    else # :power
        return q*H
    end
end

# State of a well model in the form JutulDarcy's enthalpy functions expect:
# stored states are dictionaries without parameters, states in an objective
# evaluation already contain the parameters
function _well_storage(state::AbstractDict, prm)
    d = Dict{Symbol, Any}(state)
    ismissing(prm) || (d = merge(Dict{Symbol, Any}(prm), d))
    return Jutul.convert_to_immutable_storage(d)
end
_well_storage(state, prm) = state

function _check_water_system(model)
    sys = JutulDarcy.reservoir_model(model).system
    sys isa Union{JutulDarcy.SinglePhaseSystem, H2OSystem} || error(
        "Reference enthalpies are only supported for water systems (SinglePhaseSystem or H2OSystem), got $(typeof(sys)).")
    return nothing
end

function _resolve_reference_temperature(data, T)
    if T === :initial
        return initial_reservoir_temperature(data)
    elseif T isa Real
        return T
    else
        error("reference_temperature must be :initial or a temperature [K], was $T.")
    end
end

function _resolve_reference_pressure(data, well, p)
    n = length(qoi_report_times(data))
    if p === :mean
        return qoi_reference_pressure(data)
    elseif p === :well
        return well_top_pressure(data, well)
    elseif p isa Real
        return fill(p, n)
    elseif p isa AbstractVector
        length(p) == n || error("reference_pressure must have one value per output time ($n), has $(length(p)).")
        return p
    else
        error("reference_pressure must be :mean, :well, a pressure [Pa] or a vector, was $p.")
    end
end

# Well indices as used by the simulator (the well index in the data domain may
# be NaN when computed during model setup) and initial temperature at the
# perforations of a well. Plain values: the reference temperature is a constant.
function _perforation_weights_and_temperature(data, well)
    model = _qoi_model(data)
    key = JutulDarcy.WellMerging.merged_well_key(model, well)
    if !ismissing(data.parameters)
        WI_all = data.parameters[key][:WellIndices]
    else
        # Objective evaluation: parameters are part of the states
        WI_all = data.states[1][key][:WellIndices]
    end
    WI_all = value.(vec(WI_all))
    wdomain = physical_representation(model.models[key])
    perf = JutulDarcy.WellMerging.well_perforations(wdomain, well)
    cells = vec(wdomain.perforations.reservoir)[perf]
    WI = WI_all[perf]
    WI = ifelse.(isfinite.(WI), WI, 0.0)
    sum(WI) > 0 || (WI = ones(length(cells)))
    T = value.(data.state0[:Reservoir][:Temperature][cells])
    return (WI, T)
end
