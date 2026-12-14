# Utilities for computing geothermal quantities of interest (QoIs) from a
# simulated case.
#
# Conventions:
# - All quantities are in strict SI units (s, kg, J, W, K, Pa).
# - Time series are given at the report times of the simulation result
#   (`result.time`), i.e. at the end of each report step. Integrals over time
#   use the report step lengths, which is consistent with the backward Euler
#   discretization of the simulator.
# - Rates follow the JutulDarcy sign convention: positive for injection,
#   negative for production.
# - Wells are selected with the `wells` keyword: `:all`, a single well name, or
#   a collection of well names.

"""
    qoi_well_names(case_or_model, wells = :all)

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
    qoi_report_times(result)

Times [s] at which the time series of the result are given (end of each report
step).
"""
qoi_report_times(result::ReservoirSimResult) = result.time

"""
    qoi_report_steps(result)

Length [s] of each report step of the result.
"""
function qoi_report_steps(result::ReservoirSimResult)
    t = qoi_report_times(result)
    return diff(vcat(zero(eltype(t)), t))
end

const WELL_QOI_QUANTITIES = (:mass_rate, :enthalpy, :temperature, :bhp, :power)

"""
    well_timeseries(case, result, well::Symbol, quantity::Symbol)

Time series of a well quantity at the report times of `result`. Supported
quantities (SI units):

- `:mass_rate`: Total mass rate [kg/s] (positive for injection).
- `:enthalpy`: Specific enthalpy of the fluid at the top node of the well [J/kg].
- `:temperature`: Temperature at the top node of the well [K].
- `:bhp`: Bottom hole pressure [Pa].
- `:power`: Thermal power, mass rate times specific enthalpy [W] (positive for
  injection). The value for a single well depends on the reference of the
  enthalpy; the net power of wells that inject and produce the same mass does
  not.
"""
function well_timeseries(case, result::ReservoirSimResult, well::Symbol, quantity::Symbol)
    model = _qoi_model(case)
    well = only(qoi_well_names(model, well))
    quantity in WELL_QOI_QUANTITIES || error(
        "Unknown well quantity $quantity. Supported: $(join(WELL_QOI_QUANTITIES, ", ")).")
    states = _qoi_states(result)
    return map(state -> _well_value(model, state, well, quantity), states)
end

"""
    well_timeseries(case, result, quantity::Symbol; wells = :all)

Time series of a well quantity for the selected wells, as a
`Dict{Symbol, Vector{Float64}}` keyed by well name.
"""
function well_timeseries(case, result::ReservoirSimResult, quantity::Symbol; wells = :all)
    names = qoi_well_names(case, wells)
    return Dict(w => well_timeseries(case, result, w, quantity) for w in names)
end

"""
    combined_well_timeseries(case, result, quantity::Symbol; wells = :all, flow = :all)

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
"""
function combined_well_timeseries(case, result::ReservoirSimResult, quantity::Symbol;
        wells = :all,
        flow = :all
    )
    quantity == :bhp && error("Bottom hole pressure cannot be combined over wells.")
    flow in (:all, :production, :injection) || error(
        "flow must be :all, :production or :injection, was $flow.")
    names = qoi_well_names(case, wells)
    q = [well_timeseries(case, result, w, :mass_rate) for w in names]
    v = quantity == :mass_rate ? q : [well_timeseries(case, result, w, quantity) for w in names]
    active = [_flow_mask(qw, flow) for qw in q]
    n = length(first(q))
    out = zeros(n)
    if quantity in (:mass_rate, :power)
        for (vw, aw) in zip(v, active)
            out .+= ifelse.(aw, vw, 0.0)
        end
    else
        for i in 1:n
            num = den = s = 0.0
            m = 0
            for (qw, vw, aw) in zip(q, v, active)
                aw[i] || continue
                num += abs(qw[i])*vw[i]
                den += abs(qw[i])
                s += vw[i]
                m += 1
            end
            out[i] = den > 0 ? num/den : (m > 0 ? s/m : NaN)
        end
    end
    return out
end

"""
    integrate_timeseries(result, values)

Integrate a time series given at the report times of `result` over the full
simulation, using the report step lengths (e.g. power [W] to energy [J]).
"""
integrate_timeseries(result::ReservoirSimResult, values) = sum(values .* qoi_report_steps(result))

"""
    cumulative_timeseries(result, values)

Cumulative time integral of a time series given at the report times of
`result`, at each report time.
"""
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
        v = vcat(initial[2], values)
    end
    s = direction == :below ? 1.0 : -1.0
    # Crossing when s*(v - level) <= 0
    d = s .* (v .- level)
    d[1] <= 0 && return float(t[1])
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
    return Inf
end

# Internal helpers

_qoi_model(case::JutulCase) = case.model
_qoi_model(model::MultiModel) = model

function _qoi_states(result::ReservoirSimResult)
    states = result.result.states
    length(states) == length(result.time) || error(
        "Number of states ($(length(states))) does not match number of report times ($(length(result.time))).")
    return states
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
    if haskey(state, ctrl_grp)
        return (state[ctrl_grp], 1)
    end
    pos = JutulDarcy.get_well_position(model.models[:Facility].domain, well)
    return (state[:Facility], pos)
end

function _well_value(model, state, well, quantity)
    fstate, pos = _facility_state(model, state, well)
    if quantity == :mass_rate
        return fstate[:TotalSurfaceMassRate][pos]
    elseif quantity == :bhp
        return fstate[:BottomHolePressure][pos]
    end
    haskey(fstate, :SurfaceEnthalpy) || error(
        "Well quantity $quantity requires a thermal model (no SurfaceEnthalpy in facility state).")
    if quantity == :enthalpy
        return fstate[:SurfaceEnthalpy][pos]
    elseif quantity == :temperature
        return fstate[:SurfaceTemperature][pos]
    else # :power
        return fstate[:TotalSurfaceMassRate][pos]*fstate[:SurfaceEnthalpy][pos]
    end
end
