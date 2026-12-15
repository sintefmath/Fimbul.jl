# Utilities for the geothermal QoIs: well selection, initial reservoir
# temperature, crossing times and internal helpers.

"""
    qoi_well_names(case_or_model, wells = :all)

Return the names of the selected wells as a `Vector{Symbol}`. `wells` can be
`:all` (all wells in the model), a single well name, or a collection of well
names. Throws an error listing the available wells if a name is not found.
"""
function qoi_well_names(case_or_model, wells = :all)
    model = qoi_model(case_or_model)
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
    initial_reservoir_temperature(case; wells = :all)

Initial (undisturbed) reservoir temperature [K] at the perforations of the
selected wells, averaged with the well indices as weights. This is the default
reference temperature of the QoIs.
"""
function initial_reservoir_temperature(case::JutulCase; wells = :all)
    num = den = 0.0
    for w in qoi_well_names(case, wells)
        WI, T = perforation_weights_and_temperature(case, w)
        num += sum(WI .* T)
        den += sum(WI)
    end
    return num/den
end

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
        v = promote_eltype(vcat(initial[2], values))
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

# Internal helpers

qoi_model(case::JutulCase) = case.model
qoi_model(model::MultiModel) = model

# Narrowest common element type, so that vectors with a mix of plain and AD
# values work in arithmetic
function promote_eltype(v)
    isempty(v) && return Float64[]
    T = mapreduce(typeof, promote_type, v)
    return convert(Vector{T}, v)
end

# Where the facility values of a well are stored: (model key, position)
function facility_position(model, well)
    ctrl_grp = Symbol("$(well)_ctrl")
    if haskey(model.models, ctrl_grp)
        return (ctrl_grp, 1)
    end
    pos = JutulDarcy.get_well_position(model.models[:Facility].domain, well)
    return (:Facility, pos)
end

# Control of a well in the forces of a step
function well_control(model, forces, well)
    ctrl_grp = Symbol("$(well)_ctrl")
    key = haskey(model.models, ctrl_grp) ? ctrl_grp : :Facility
    f = forces[key]
    (isnothing(f) || ismissing(f)) && return nothing
    ctrl = f.control
    return haskey(ctrl, well) ? ctrl[well] : nothing
end

# State of a well model in the form JutulDarcy's enthalpy functions expect:
# stored states are dictionaries without parameters, states in an adjoint
# evaluation already contain the parameters
function well_storage(state::AbstractDict, prm)
    d = Dict{Symbol, Any}(state)
    ismissing(prm) || (d = merge(Dict{Symbol, Any}(prm), d))
    return Jutul.convert_to_immutable_storage(d)
end
well_storage(state, prm) = state

function check_water_system(model)
    sys = JutulDarcy.reservoir_model(model).system
    sys isa Union{JutulDarcy.SinglePhaseSystem, H2OSystem} || error(
        "Reference enthalpies are only supported for water systems (SinglePhaseSystem or H2OSystem), got $(typeof(sys)).")
    return nothing
end

function resolve_reference_temperature(case, T)
    if T === :initial
        return initial_reservoir_temperature(case)
    elseif T isa Real
        return Float64(T)
    else
        error("reference_temperature must be :initial or a temperature [K], was $T.")
    end
end

# Well indices as used by the simulator (the well index in the data domain may
# be NaN when computed during model setup) and initial temperature at the
# perforations of a well. Plain values: the reference temperature is a constant.
function perforation_weights_and_temperature(case::JutulCase, well)
    model = case.model
    key = JutulDarcy.WellMerging.merged_well_key(model, well)
    WI_all = value.(vec(case.parameters[key][:WellIndices]))
    wdomain = physical_representation(model.models[key])
    perf = JutulDarcy.WellMerging.well_perforations(wdomain, well)
    cells = vec(wdomain.perforations.reservoir)[perf]
    WI = WI_all[perf]
    WI = ifelse.(isfinite.(WI), WI, 0.0)
    sum(WI) > 0 || (WI = ones(length(cells)))
    T = value.(case.state0[:Reservoir][:Temperature][cells])
    return (WI, T)
end

const QOI_ENERGY_UNITS = Dict(:J => 1.0, :kWh => 3.6e6, :MWh => 3.6e9, :GWh => 3.6e12)

function energy_unit_value(u)
    if u isa Symbol
        haskey(QOI_ENERGY_UNITS, u) || error(
            "Unknown energy unit $u. Use $(join(keys(QOI_ENERGY_UNITS), ", ")) or a value [J].")
        return QOI_ENERGY_UNITS[u]
    end
    return Float64(u)
end
