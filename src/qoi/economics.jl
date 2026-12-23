# Economic quantities of interest.

"""
    LevelizedCostQoI(case;
        capex,
        discount_rate,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        electricity_price = 0.0,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        energy_unit = si_unit(:joule),
        wells = :all,
        hydraulic = NamedTuple(),
        kwargs...
    )

Levelized cost [currency/`energy_unit`]: discounted costs divided by discounted
energy produced.

Without `conversion_efficiency`, this is the levelized cost of heat (LCOH): the
energy is the heat produced (minus the [`ThermalPowerQoI`](@ref), which gets
`wells` and the remaining keyword arguments), and pumping (see
[`ParasiticPowerQoI`](@ref)) costs `electricity_price` per `energy_unit`.

With `conversion_efficiency` (heat to power), this is the levelized cost of
electric energy (LCOE): the energy is the heat times `conversion_efficiency`
minus the pumping power, and `electricity_price` is not used.

- `capex`: Investment at the start of the simulation [currency].
- `discount_rate`: Discount rate per `discount_unit` (default one year), e.g.
  0.05. Values are discounted by `(1 + discount_rate)^(-t/discount_unit)`,
  averaged over each step, see [`DiscountedQoI`](@ref).
- `opex_rate`: Operational cost per time [currency/s].
- `energy_unit`: Energy unit of the cost [J], e.g.
  `si_unit("megawatt*hour")`.
- `hydraulic`: Keyword arguments for [`HydraulicPowerQoI`](@ref).

As an objective, the value is far from order one for `energy_unit = si_unit(:joule)`; use
[`normalized`](@ref) for accurate gradients.
"""
struct LevelizedCostQoI{C, E} <: GeothermalQoI
    capex::Float64
    energy_unit::Float64
    cost::C   # discounted operational cost [currency], a TotalQoI or nothing
    energy::E # discounted energy [J], a TotalQoI
end

function LevelizedCostQoI(
        case::JutulCase;
        capex,
        discount_rate,
        discount_unit = si_unit(:year),
        opex_rate = 0.0,
        electricity_price = 0.0,
        pump_efficiency = 1.0,
        conversion_efficiency = nothing,
        energy_unit = si_unit(:joule),
        wells = :all,
        hydraulic = NamedTuple(),
        kwargs...
    )
    E = Float64(energy_unit)
    disc(q) = TotalQoI(DiscountedQoI(q, discount_rate, discount_unit = discount_unit))
    heat = -ThermalPowerQoI(case; wells = wells, kwargs...)
    pump() = ParasiticPowerQoI(case; wells = wells, pump_efficiency = pump_efficiency, hydraulic...)
    if isnothing(conversion_efficiency)
        energy = disc(heat)
        cost_terms = electricity_price > 0 ? (electricity_price / E) * pump() : nothing
    else
        energy = disc(conversion_efficiency * heat - pump())
        cost_terms = nothing
    end
    cost = isnothing(cost_terms) ? nothing : disc(cost_terms)
    # The operational cost rate is constant: its discounted integral does not
    # depend on the states and is added when the QoI is computed
    opex = Float64(opex_rate)
    return LevelizedCostQoI(
        Float64(capex), E, (
            cost = cost, opex = opex,
            rate = Float64(discount_rate), unit = Float64(discount_unit),
        ), energy
    )
end

function compute(q::LevelizedCostQoI, ctx::QoIContext)
    c = q.cost
    t = context_times(ctx)
    dt = context_step_lengths(ctx)
    d = step_discount.(c.rate, c.unit, t, dt)
    cost = q.capex + c.opex * sum(dt .* d)
    isnothing(c.cost) || (cost = cost + compute(c.cost, ctx))
    return q.energy_unit * cost / compute(q.energy, ctx)
end
