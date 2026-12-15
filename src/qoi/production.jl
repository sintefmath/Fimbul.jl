# Quantities of interest for geothermal production (e.g. doublets). All values
# in SI units. Unless stated otherwise, `wells = :all` and wells are classified
# as producers or injectors at each report step from the sign of their rate.

"""
    production_temperature(case, result; wells = :all)

Temperature [K] of the combined production stream of the selected wells at each
report time (mass rate weighted average over producing wells).
"""
function production_temperature(data::QoIData; wells = :all)
    return combined_well_timeseries(data, :temperature, wells = wells, flow = :production)
end

"""
    injection_temperature(case, result; wells = :all)

Temperature [K] of the combined injection stream of the selected wells at each
report time (mass rate weighted average over injecting wells).
"""
function injection_temperature(data::QoIData; wells = :all)
    return combined_well_timeseries(data, :temperature, wells = wells, flow = :injection)
end

"""
    thermal_power(case, result;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        minimum_temperature = nothing
    )

Thermal power [W] extracted by the selected wells at each report time, positive
for extraction.

By default, this is the net power relative to a common reference state: minus
the sum over the selected wells of mass rate times the enthalpy above the
reference enthalpy (see [`well_relative_power`](@ref) for the reference
keywords). For wells that inject and produce the same mass, the reference
cancels and the result is the produced minus the injected heat. Otherwise (e.g.
fluid loss in an EGS), the lost or gained fluid is counted relative to the
reference, by default the initial reservoir temperature. Use
`reference_temperature = nothing` for the raw sum of mass rate times enthalpy.

With `minimum_temperature` [K], only heat above that temperature counts as
useful: the power is the sum over producing wells of the absolute mass rate
times the enthalpy above the enthalpy at the minimum temperature, clipped at
zero for each well.
"""
function thermal_power(data::QoIData;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        minimum_temperature = nothing
    )
    if isnothing(minimum_temperature)
        return -combined_well_timeseries(data, :power;
            wells = wells,
            reference_temperature = reference_temperature,
            reference_pressure = reference_pressure
        )
    end
    terms = map(qoi_well_names(data, wells)) do w
        Pw = well_relative_power(data, w;
            reference_temperature = minimum_temperature,
            reference_pressure = reference_pressure
        )
        q = well_timeseries(data, w, :mass_rate)
        ifelse.(q .< 0, max.(-Pw, zero.(Pw)), zero.(Pw))
    end
    return _promote(reduce((a, b) -> a .+ b, terms))
end

"""
    produced_energy(case, result; wells = :all, kwargs...)

Thermal energy [J] extracted over the simulation, the time integral of
[`thermal_power`](@ref) (same keyword arguments).
"""
function produced_energy(data::QoIData; kwargs...)
    return integrate_timeseries(data, thermal_power(data; kwargs...))
end

"""
    lifetime(case, result;
        wells = :all,
        minimum_temperature = nothing,
        temperature_drop = nothing,
        initial_temperature = :peak,
        extrapolate = false
    )

Time [s] until the production temperature falls to `minimum_temperature` [K],
or by `temperature_drop` [K] below the initial production temperature. Give
exactly one of the two. Returns `Inf` if the temperature is not reached (or
extrapolates from the last report step with `extrapolate = true`).

`initial_temperature` is `:peak` (the highest production temperature, and the
search starts there, so that an initial warm-up of the wellbore is skipped),
`:first` (the production temperature at the first report time) or a value [K].
"""
function lifetime(data::QoIData;
        wells = :all,
        minimum_temperature = nothing,
        temperature_drop = nothing,
        initial_temperature = :peak,
        extrapolate = false
    )
    isnothing(minimum_temperature) == isnothing(temperature_drop) && error(
        "Give exactly one of minimum_temperature and temperature_drop.")
    t = qoi_report_times(data)
    T = production_temperature(data, wells = wells)
    T0, i0 = _initial_production_temperature(t, T, initial_temperature)
    T_min = isnothing(minimum_temperature) ? T0 - temperature_drop : minimum_temperature
    return first_crossing_time(t[i0:end], T[i0:end], T_min;
        direction = :below,
        initial = (i0 == 1 ? 0.0 : t[i0], T0),
        extrapolate = extrapolate
    )
end

"""
    thermal_breakthrough_time(case, result;
        wells = :all,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )

Time [s] until the normalized production temperature
`(T0 - T_prod)/(T0 - T_inj)` reaches `fraction`, where `T0` is the initial
production temperature (see [`lifetime`](@ref) for `initial_temperature`) and
`T_inj` the injection temperature. `fraction = 0.5` corresponds to the arrival
of the thermal front.
"""
function thermal_breakthrough_time(data::QoIData;
        wells = :all,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )
    t = qoi_report_times(data)
    T_prod = production_temperature(data, wells = wells)
    T_inj = injection_temperature(data, wells = wells)
    T0, i0 = _initial_production_temperature(t, T_prod, initial_temperature)
    θ = (T0 .- T_prod) ./ (T0 .- T_inj)
    return first_crossing_time(t[i0:end], θ[i0:end], fraction;
        direction = :above,
        initial = (i0 == 1 ? 0.0 : t[i0], 0.0),
        extrapolate = extrapolate
    )
end

"""
    tracer_breakthrough_time(case, result;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        extrapolate = false
    )

Time [s] until the normalized tracer concentration `C_prod/C_inj` of the
production stream reaches `fraction`. Requires a model with tracers and
injectors that inject the tracer.
"""
function tracer_breakthrough_time(data::QoIData;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        extrapolate = false
    )
    C_prod = combined_well_tracer_timeseries(data, wells = wells, flow = :production, tracer = tracer)
    C_inj = combined_well_tracer_timeseries(data, wells = wells, flow = :injection, tracer = tracer)
    c = ifelse.(C_inj .> 0, C_prod ./ C_inj, 0.0)
    return first_crossing_time(qoi_report_times(data), c, fraction;
        direction = :above,
        initial = (0.0, 0.0),
        extrapolate = extrapolate
    )
end

"""
    thermal_retardation(case, result; wells = :all, tracer = 1, fraction = 0.5, initial_temperature = :peak, extrapolate = false)

Thermal retardation factor: the velocity of the tracer front divided by the
velocity of the thermal front, both measured over the well distance. This
equals the thermal breakthrough time divided by the tracer breakthrough time,
using the same normalized `fraction` for both. Requires a model with tracers.
"""
function thermal_retardation(data::QoIData;
        wells = :all,
        tracer = 1,
        fraction = 0.5,
        initial_temperature = :peak,
        extrapolate = false
    )
    t_thermal = thermal_breakthrough_time(data;
        wells = wells, fraction = fraction,
        initial_temperature = initial_temperature, extrapolate = extrapolate)
    t_tracer = tracer_breakthrough_time(data;
        wells = wells, tracer = tracer, fraction = fraction, extrapolate = extrapolate)
    return t_thermal / t_tracer
end

"""
    hydraulic_power(case, result;
        wells = :all,
        surface_pressure = si_unit(:atm),
        surface_depth = 0.0,
        net = true
    )

Pumping power [W] needed at the surface at each report time, before pump
losses.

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
function hydraulic_power(data::QoIData;
        wells = :all,
        surface_pressure = si_unit(:atm),
        surface_depth = 0.0,
        net = true
    )
    model = data.model
    g = Jutul.gravity_constant
    terms = map(qoi_well_names(model, wells)) do w
        q = well_timeseries(data, w, :mass_rate)
        p = well_top_pressure(data, w)
        ρ = _well_top_node_density(model, data, w)
        z = _well_top_node_depth(model, w)
        p_wellhead = p .- ρ .* g .* (z - surface_depth)
        Pw = q ./ ρ .* (p_wellhead .- surface_pressure)
        net ? Pw : max.(Pw, zero.(Pw))
    end
    return _promote(reduce((a, b) -> a .+ b, terms))
end

"""
    parasitic_power(case, result; wells = :all, pump_efficiency = 1.0, kwargs...)

Electric power [W] consumed by the pumps at each report time: the positive part
of [`hydraulic_power`](@ref) (which gets `wells` and the remaining keyword
arguments) divided by `pump_efficiency`.
"""
function parasitic_power(data::QoIData; wells = :all, pump_efficiency = 1.0, kwargs...)
    return max.(hydraulic_power(data; wells = wells, kwargs...), 0.0) ./ pump_efficiency
end

"""
    parasitic_loss_fraction(case, result;
        wells = :all,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        timeseries = false,
        hydraulic = NamedTuple(),
        kwargs...
    )

Parasitic losses as a fraction of the gross output: pump electricity
([`parasitic_power`](@ref)) divided by the heat produced
([`thermal_power`](@ref), which gets `wells` and the remaining keyword
arguments), or by the gross electricity `conversion_efficiency` times the heat
if a conversion efficiency is given. Returns the ratio of the energies over the
simulation, or the ratio of the powers at each report time with
`timeseries = true`. `hydraulic` is passed on to [`hydraulic_power`](@ref).
"""
function parasitic_loss_fraction(data::QoIData;
        wells = :all,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        timeseries = false,
        hydraulic = NamedTuple(),
        kwargs...
    )
    pump = parasitic_power(data; wells = wells, pump_efficiency = pump_efficiency, hydraulic...)
    gross = thermal_power(data; wells = wells, kwargs...)
    isnothing(conversion_efficiency) || (gross = conversion_efficiency .* gross)
    if timeseries
        return pump ./ gross
    end
    return integrate_timeseries(data, pump) / integrate_timeseries(data, gross)
end

"""
    coefficient_of_performance(case, result; timeseries = false, kwargs...)

Coefficient of performance: heat produced divided by the electricity consumed by
the pumps, the inverse of [`parasitic_loss_fraction`](@ref) on heat basis (same
keyword arguments, except `conversion_efficiency`).
"""
function coefficient_of_performance(data::QoIData; kwargs...)
    haskey(kwargs, :conversion_efficiency) && error("conversion_efficiency is not used for the coefficient of performance.")
    return 1 ./ parasitic_loss_fraction(data; kwargs...)
end

"""
    levelized_cost_of_heat(case, result;
        capex,
        discount_rate,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        electricity_price = 0.0,
        pump_efficiency = 1.0,
        energy_unit = :J,
        wells = :all,
        kwargs...
    )

Levelized cost of heat [currency/`energy_unit`]: discounted costs divided by
discounted heat produced ([`thermal_power`](@ref), which gets `wells` and the
remaining keyword arguments).

- `capex`: Investment at the start of the simulation [currency].
- `discount_rate`: Discount rate per `discount_unit` (default one year), e.g.
  0.05. Values at report time `t` are discounted by
  `(1 + discount_rate)^(-t/discount_unit)`, as in `JutulDarcy.npv_objective`.
- `opex_rate`: Operational cost per time [currency/s].
- `electricity_price`: Price of electricity [currency/`energy_unit`]. If
  positive, the cost of pumping (see [`parasitic_power`](@ref)) is added.
- `energy_unit`: `:J`, `:kWh`, `:MWh`, `:GWh` or a value [J].
"""
function levelized_cost_of_heat(data::QoIData;
        capex,
        discount_rate,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        electricity_price = 0.0,
        pump_efficiency = 1.0,
        energy_unit = :J,
        wells = :all,
        kwargs...
    )
    E = _energy_unit(energy_unit)
    dt = qoi_report_steps(data)
    d = _discount_factors(data, discount_rate, discount_unit)
    heat = thermal_power(data; wells = wells, kwargs...)
    cost_rate = opex_rate .+ zero.(heat)
    if electricity_price > 0
        pump = parasitic_power(data, wells = wells, pump_efficiency = pump_efficiency)
        cost_rate = cost_rate .+ (electricity_price/E) .* pump
    end
    cost = capex + sum(cost_rate .* dt .* d)
    return E*cost / sum(heat .* dt .* d)
end

"""
    levelized_cost_of_energy(case, result;
        capex,
        discount_rate,
        conversion_efficiency,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        pump_efficiency = 1.0,
        energy_unit = :J,
        wells = :all,
        kwargs...
    )

Levelized cost of electric energy [currency/`energy_unit`]: discounted costs
divided by the discounted net electricity produced. The electricity is the heat
produced ([`thermal_power`](@ref)) times `conversion_efficiency` (heat to
power), minus the pumping power (positive part of the net
[`hydraulic_power`](@ref), divided by `pump_efficiency`). See
[`levelized_cost_of_heat`](@ref) for the other arguments.
"""
function levelized_cost_of_energy(data::QoIData;
        capex,
        discount_rate,
        conversion_efficiency,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        pump_efficiency = 1.0,
        energy_unit = :J,
        wells = :all,
        kwargs...
    )
    E = _energy_unit(energy_unit)
    dt = qoi_report_steps(data)
    d = _discount_factors(data, discount_rate, discount_unit)
    heat = thermal_power(data; wells = wells, kwargs...)
    pump = parasitic_power(data, wells = wells, pump_efficiency = pump_efficiency)
    electricity = conversion_efficiency .* heat .- pump
    cost = capex + sum(opex_rate .* dt .* d)
    return E*cost / sum(electricity .* dt .* d)
end

const QOI_ENERGY_UNITS = Dict(:J => 1.0, :kWh => 3.6e6, :MWh => 3.6e9, :GWh => 3.6e12)

function _energy_unit(u)
    if u isa Symbol
        haskey(QOI_ENERGY_UNITS, u) || error(
            "Unknown energy unit $u. Use $(join(keys(QOI_ENERGY_UNITS), ", ")) or a value [J].")
        return QOI_ENERGY_UNITS[u]
    end
    return Float64(u)
end

# Initial production temperature and the index of the report step to start the
# search from
function _initial_production_temperature(t, T, initial_temperature)
    if initial_temperature === :peak
        i0 = argmax(T)
        return (T[i0], i0)
    elseif initial_temperature === :first
        return (first(T), 1)
    elseif initial_temperature isa Real
        return (initial_temperature, 1)
    else
        error("initial_temperature must be :peak, :first or a temperature, was $initial_temperature.")
    end
end

# Same convention as JutulDarcy.npv_objective: values at the end of each report
# step are discounted by (1 + discount_rate)^(-t/discount_unit)
function _discount_factors(data, discount_rate, discount_unit)
    t = qoi_report_times(data)
    return (1.0 + discount_rate) .^ (-t ./ discount_unit)
end

function _well_top_node_depth(model, well)
    key, node = well_state_top_node(model, well)
    return model.models[key].data_domain[:cell_centroids][3, node]
end

function _well_top_node_density(model, data, well)
    key, node = well_state_top_node(model, well)
    vars = Jutul.get_variables(model.models[key])
    haskey(vars, :PhaseMassDensities) || error(
        "Phase mass densities not found for well $well, needed for volumetric rates.")
    has_sat = haskey(vars, :Saturations)
    ρ = map(data.states) do state
        ws = state[key]
        ρ = ws[:PhaseMassDensities]
        if has_sat
            S = ws[:Saturations]
            sum(S[ph, node]*ρ[ph, node] for ph in axes(ρ, 1))
        else
            ρ[1, node]
        end
    end
    return _promote(ρ)
end
