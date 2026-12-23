# Step quantities: one value per simulation step, computed from the state of
# that step. Computing a step QoI gives its time series.

# Wells selected for a QoI, with the positions of their values in the state
struct QoIWells
    names::Vector{Symbol}
    facility::Vector{Tuple{Symbol, Int}} # facility values: (model key, position)
    top::Vector{Tuple{Symbol, Int}}      # top node: (well model key, node)
end

function QoIWells(model, wells)
    names = qoi_well_names(model, wells)
    facility = [facility_position(model, w) for w in names]
    top = [well_state_top_node(model, w) for w in names]
    return QoIWells(names, facility, top)
end

well_mass_rate(state, pos) = state[pos[1]][:TotalSurfaceMassRate][pos[2]]
well_surface_enthalpy(state, pos) = state[pos[1]][:SurfaceEnthalpy][pos[2]]
top_node_value(state, top, name) = state[top[1]][name][top[2]]

function check_flow(flow)
    flow in (:all, :production, :injection) || error(
        "flow must be :all, :production or :injection, was $flow."
    )
    return flow
end

is_active_flow(q, flow) = flow == :all || (flow == :production ? q < 0 : q > 0)

# Mean of a well value over the wells that are active (see `flow`), weighted
# with the absolute mass rate. If all active wells have zero rate, the
# unweighted mean. NaN if no well is active.
function rate_weighted_mean(wells::QoIWells, state, flow, f)
    num = den = s = 0.0
    m = 0
    for i in eachindex(wells.names)
        q = well_mass_rate(state, wells.facility[i])
        is_active_flow(q, flow) || continue
        v = f(i)
        num += abs(q) * v
        den += abs(q)
        s += v
        m += 1
    end
    return den > 0 ? num / den : (m > 0 ? s / m : NaN + zero(num))
end

"""
    MassRateQoI(case; wells = :all, flow = :all)

Total mass rate [kg/s] of the selected wells (positive for injection).

`flow` selects which wells count at each step based on the sign of their rate:
`:all`, `:production` (wells producing at that step, the result is negative) or
`:injection` (wells injecting at that step).
"""
struct MassRateQoI <: StepQoI
    wells::QoIWells
    flow::Symbol
end

function MassRateQoI(case::JutulCase; wells = :all, flow = :all)
    return MassRateQoI(QoIWells(case.model, wells), check_flow(flow))
end

function step_value(q::MassRateQoI, model, state, step_info)
    v = 0.0
    for pos in q.wells.facility
        r = well_mass_rate(state, pos)
        v += ifelse(is_active_flow(r, q.flow), r, zero(r))
    end
    return v
end

"""
    TemperatureQoI(case; wells = :all, flow = :production)

Temperature [K] at the top node of the selected wells, averaged over the wells
with the absolute mass rate as weight (an approximation of the temperature of
the mixed stream). `flow` selects which wells count at each step (see
[`MassRateQoI`](@ref)); the default gives the production temperature. Use
`flow = :injection` for the injection temperature.
"""
struct TemperatureQoI <: StepQoI
    wells::QoIWells
    flow::Symbol
end

function TemperatureQoI(case::JutulCase; wells = :all, flow = :production)
    return TemperatureQoI(QoIWells(case.model, wells), check_flow(flow))
end

function step_value(q::TemperatureQoI, model, state, step_info)
    w = q.wells
    return rate_weighted_mean(w, state, q.flow, i -> top_node_value(state, w.top[i], :Temperature))
end

"""
    EnthalpyQoI(case; wells = :all, flow = :production)

Specific enthalpy [J/kg] of the mixed stream of the selected wells (mass rate
weighted mean of the surface enthalpies, see [`TemperatureQoI`](@ref) for
`flow`).
"""
struct EnthalpyQoI <: StepQoI
    wells::QoIWells
    flow::Symbol
end

function EnthalpyQoI(case::JutulCase; wells = :all, flow = :production)
    return EnthalpyQoI(QoIWells(case.model, wells), check_flow(flow))
end

function step_value(q::EnthalpyQoI, model, state, step_info)
    w = q.wells
    return rate_weighted_mean(w, state, q.flow, i -> well_surface_enthalpy(state, w.facility[i]))
end

"""
    PressureQoI(case; wells = :all)

Pressure [Pa] at the top node of the selected wells (the bottom hole pressure),
averaged over the wells.
"""
struct PressureQoI <: StepQoI
    wells::QoIWells
end

PressureQoI(case::JutulCase; wells = :all) = PressureQoI(QoIWells(case.model, wells))

function step_value(q::PressureQoI, model, state, step_info)
    top = q.wells.top
    return sum(top_node_value(state, t, :Pressure) for t in top) / length(top)
end

"""
    TracerQoI(case; wells = :all, flow = :production, tracer = 1)

Concentration of tracer number `tracer` at the top node of the selected wells,
averaged with the absolute mass rate as weight (see [`TemperatureQoI`](@ref)
for `flow`). Requires a model with tracers.
"""
struct TracerQoI <: StepQoI
    wells::QoIWells
    flow::Symbol
    tracer::Int
end

function TracerQoI(case::JutulCase; wells = :all, flow = :production, tracer = 1)
    w = QoIWells(case.model, wells)
    for (name, (key, _)) in zip(w.names, w.top)
        haskey(Jutul.get_variables(case.model.models[key]), :TracerConcentrations) || error(
            "No tracer concentrations found for well $name. Set up the model with tracers."
        )
    end
    return TracerQoI(w, check_flow(flow), tracer)
end

function step_value(q::TracerQoI, model, state, step_info)
    w = q.wells
    return rate_weighted_mean(
        w, state, q.flow,
        i -> state[w.top[i][1]][:TracerConcentrations][q.tracer, w.top[i][2]]
    )
end

"""
    ThermalPowerQoI(case;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        minimum_temperature = nothing
    )

Thermal power [W] into the reservoir through the selected wells. The sign
convention is that of the well rates: positive when heat is injected, negative
when it is extracted. The heat produced is `-ThermalPowerQoI(case)`.

By default, this is the net power relative to a common reference state: the
sum over the selected wells of mass rate times the enthalpy above the enthalpy
at the reference temperature and pressure. For wells that inject and produce
the same mass, the reference cancels and the result is the injected minus the
produced heat. Otherwise (e.g. fluid loss in an EGS, or an
unbalanced storage), the lost or gained fluid is counted relative to the
reference. Using the same reference for all wells makes the power of different
subsets of wells add up.

- `reference_temperature`: `:initial` (see
  [`initial_reservoir_temperature`](@ref), over all wells), a value [K], or
  `nothing` for the raw sum of mass rate times enthalpy (which depends on the
  reference of the enthalpy of the fluid model).
- `reference_pressure`: `:mean` (mean top node pressure of all wells at each
  step), `:well` (the top node pressure of each well) or a value [Pa].
- `minimum_temperature` [K]: only heat above this temperature counts as useful.
  The power is the sum over producing wells of the mass rate times the
  enthalpy above the enthalpy at the minimum temperature, where each well
  counts only if it produces above the minimum temperature (so the power is
  not positive).

The enthalpies at the reference state are evaluated in the same way as
JutulDarcy evaluates the enthalpy of injected fluid. Only water systems
(`SinglePhaseSystem` or `H2OSystem`) are supported for reference enthalpies.
"""
struct ThermalPowerQoI{P} <: StepQoI
    wells::QoIWells
    all_top::Vector{Tuple{Symbol, Int}}
    reference_temperature::Union{Nothing, Float64}
    reference_pressure::Union{Symbol, Float64}
    useful_only::Bool
    parameters::P
end

function ThermalPowerQoI(
        case::JutulCase;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        minimum_temperature = nothing
    )
    model = case.model
    w = QoIWells(model, wells)
    all_top = QoIWells(model, :all).top
    reference_pressure isa Real || reference_pressure in (:mean, :well) || error(
        "reference_pressure must be :mean, :well or a pressure [Pa], was $reference_pressure."
    )
    p_ref = reference_pressure isa Real ? Float64(reference_pressure) : reference_pressure
    useful_only = !isnothing(minimum_temperature)
    if useful_only
        T_ref = Float64(minimum_temperature)
    elseif isnothing(reference_temperature)
        T_ref = nothing
    else
        T_ref = resolve_reference_temperature(case, reference_temperature)
    end
    isnothing(T_ref) || check_water_system(model)
    prm = Dict(key => case.parameters[key] for (key, _) in w.top)
    return ThermalPowerQoI(w, all_top, T_ref, p_ref, useful_only, prm)
end

function reference_enthalpy(q::ThermalPowerQoI, model, state, i, p_mean)
    key, node = q.wells.top[i]
    wmodel = model.models[key]
    st = well_storage(state[key], q.parameters[key])
    if q.reference_pressure === :mean
        p = p_mean
    elseif q.reference_pressure === :well
        p = st[:Pressure][node]
    else
        p = q.reference_pressure
    end
    T = q.reference_temperature
    evaluator = JutulDarcy.injection_enthalpy_evaluator(wmodel)
    ctrl = InjectorControl(TotalRateTarget(1.0), [1.0], density = 1.0, temperature = T)
    return JutulDarcy.injected_fluid_enthalpy(ctrl, evaluator, wmodel, st, p, T, node)
end

function step_value(q::ThermalPowerQoI, model, state, step_info)
    w = q.wells
    if q.reference_pressure === :mean
        p_mean = sum(top_node_value(state, t, :Pressure) for t in q.all_top) / length(q.all_top)
    else
        p_mean = 0.0
    end
    v = 0.0
    for i in eachindex(w.names)
        r = well_mass_rate(state, w.facility[i])
        H = well_surface_enthalpy(state, w.facility[i])
        if isnothing(q.reference_temperature)
            v += r * H
            continue
        end
        if q.useful_only && !(r < 0)
            continue
        end
        P = r * (H - reference_enthalpy(q, model, state, i, p_mean))
        v += q.useful_only ? min(P, zero(P)) : P
    end
    return v
end

"""
    HydraulicPowerQoI(case;
        wells = :all,
        surface_pressure = si_unit(:atm),
        surface_depth = 0.0,
        net = true
    )

Pumping power [W] needed at the surface, before pump losses.

For each well, the wellhead pressure is the top node pressure minus the
hydrostatic pressure of the fluid column between the top node and
`surface_depth`. Friction and gravity below the top node are part of the well
model (multisegment wells); above the top node, only gravity is accounted for.
The pumping power of a well is its volumetric rate times the difference between
the wellhead pressure and `surface_pressure` (with the sign convention of the
rates). This is positive for an injector above surface pressure and for a
producer with wellhead pressure below surface pressure.

With `net = true`, the power is summed over the wells, as for a closed surface
loop with a single circulation pump: overpressure at a producer helps the
injector, and a negative value means that the circulation is driven by buoyancy
(thermosiphon). With `net = false`, each well has its own pump and negative
values are clipped at zero for each well.
"""
struct HydraulicPowerQoI <: StepQoI
    wells::QoIWells
    depth::Vector{Float64}
    saturation_weighted::Vector{Bool}
    surface_pressure::Float64
    surface_depth::Float64
    net::Bool
end

function HydraulicPowerQoI(
        case::JutulCase;
        wells = :all,
        surface_pressure = si_unit(:atm),
        surface_depth = 0.0,
        net = true
    )
    model = case.model
    w = QoIWells(model, wells)
    depth = Float64[]
    sat = Bool[]
    for (name, (key, node)) in zip(w.names, w.top)
        wmodel = model.models[key]
        vars = Jutul.get_variables(wmodel)
        haskey(vars, :PhaseMassDensities) || error(
            "Phase mass densities not found for well $name, needed for volumetric rates."
        )
        push!(sat, haskey(vars, :Saturations))
        push!(depth, wmodel.data_domain[:cell_centroids][3, node])
    end
    return HydraulicPowerQoI(w, depth, sat, Float64(surface_pressure), Float64(surface_depth), net)
end

function top_node_density(state, top, saturation_weighted)
    key, node = top
    ρ = state[key][:PhaseMassDensities]
    if saturation_weighted
        S = state[key][:Saturations]
        return sum(S[ph, node] * ρ[ph, node] for ph in axes(ρ, 1))
    end
    return ρ[1, node]
end

function step_value(q::HydraulicPowerQoI, model, state, step_info)
    g = Jutul.gravity_constant
    w = q.wells
    v = 0.0
    for i in eachindex(w.names)
        r = well_mass_rate(state, w.facility[i])
        p = top_node_value(state, w.top[i], :Pressure)
        ρ = top_node_density(state, w.top[i], q.saturation_weighted[i])
        p_wellhead = p - ρ * g * (q.depth[i] - q.surface_depth)
        P = r / ρ * (p_wellhead - q.surface_pressure)
        v += q.net ? P : max(P, zero(P))
    end
    return v
end

"""
    ParasiticPowerQoI(case; pump_efficiency = 1.0, kwargs...)

Electric power [W] consumed by the pumps: the positive part of the
[`HydraulicPowerQoI`](@ref) (which gets the remaining keyword arguments)
divided by `pump_efficiency`.
"""
struct ParasiticPowerQoI <: StepQoI
    hydraulic::HydraulicPowerQoI
    pump_efficiency::Float64
end

function ParasiticPowerQoI(case::JutulCase; pump_efficiency = 1.0, kwargs...)
    return ParasiticPowerQoI(HydraulicPowerQoI(case; kwargs...), Float64(pump_efficiency))
end

function step_value(q::ParasiticPowerQoI, model, state, step_info)
    P = step_value(q.hydraulic, model, state, step_info)
    return max(P, zero(P)) / q.pump_efficiency
end

"""
    DiscountedQoI(q::StepQoI, discount_rate; discount_unit = si_unit(:year))

Step QoI `q` discounted to time zero. The value of `q` holds over the whole
step, as in implicit time stepping, so each step is multiplied by the mean of
the discount factor `(1 + discount_rate)^(-s/discount_unit)` over the step
(see `Fimbul.QoIs.step_discount`). Discounting at the end of each step instead
would bias totals at first order in the step length.
"""
struct DiscountedQoI{Q} <: StepQoI
    qoi::Q
    discount_rate::Float64
    discount_unit::Float64
end

function DiscountedQoI(q::StepQoI, discount_rate; discount_unit = si_unit(:year))
    return DiscountedQoI(q, Float64(discount_rate), Float64(discount_unit))
end

"""
    step_discount(rate, unit, t, dt)

Mean of the discount factor `(1 + rate)^(-s/unit)` over the step from `t - dt`
to `t`: the exact discount of a value that is constant over the step.
"""
function step_discount(rate, unit, t, dt)
    d_end = (1.0 + rate)^(-t / unit)
    a = log1p(rate) * dt / unit
    return iszero(a) ? d_end : d_end * expm1(a) / a
end

function step_value(q::DiscountedQoI, model, state, step_info)
    d = step_discount(q.discount_rate, q.discount_unit, value(step_info[:time]), value(step_info[:dt]))
    return d * step_value(q.qoi, model, state, step_info)
end
