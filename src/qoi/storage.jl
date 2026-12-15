# Quantities of interest for thermal energy storage (ATES, BTES, ...). Periods
# are inferred from the schedule of the case: consecutive report steps with the
# same forces form a segment, which is classified as charging, discharging or
# rest from the net energy the selected wells put into the reservoir.
# Consecutive segments of the same kind are merged into one period.

"""
    storage_periods(case, result;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        tolerance = 1e-3
    )

Charge, discharge and rest periods of a storage case. Returns a vector of named
tuples with fields

- `kind`: `:charge`, `:discharge` or `:rest`,
- `steps`: range of report steps in the period,
- `start`, `stop`: start and end time of the period [s],
- `energy`: net energy put into the reservoir by the selected wells during the
  period [J] (positive when charging),
- `injected_mass`, `produced_mass`: mass injected and produced by the selected
  wells during the period [kg] (both positive).

A segment is classified as rest if the absolute value of its energy is below
`tolerance` times the largest absolute energy of all segments.

The energy of each well is computed relative to a common reference state, by
default the initial reservoir temperature at the mean well pressure (see
[`well_relative_power`](@ref)). For a balanced storage, where the selected
wells inject and produce the same mass (all wells of an ATES doublet, or a
closed-loop BTES), the reference cancels. To get the heat stored above the
ambient temperature by the hot side only, select the hot well(s), e.g.
`wells = :Hot`.
"""
function storage_periods(data::QoIData;
        wells = :all,
        reference_temperature = :initial,
        reference_pressure = :mean,
        tolerance = 1e-3
    )
    t = qoi_report_times(data)
    dt = qoi_report_steps(data)
    n = length(t)
    P = combined_well_timeseries(data, :power;
        wells = wells,
        reference_temperature = reference_temperature,
        reference_pressure = reference_pressure
    )
    q_inj = combined_well_timeseries(data, :mass_rate, wells = wells, flow = :injection)
    q_prod = -combined_well_timeseries(data, :mass_rate, wells = wells, flow = :production)
    # Segments of outputs with the same forces (the forces of each output are
    # those of its schedule step)
    forces = data.forces
    bounds = [1]
    for i in 2:n
        forces[i] === forces[i-1] || push!(bounds, i)
    end
    push!(bounds, n + 1)
    segments = [bounds[k]:(bounds[k+1] - 1) for k in 1:(length(bounds) - 1)]
    energy = [sum(P[s] .* dt[s]) for s in segments]
    E_max = maximum(abs, energy)
    kinds = map(energy) do E
        abs(E) <= tolerance*E_max ? :rest : (E > 0 ? :charge : :discharge)
    end
    # Merge consecutive segments of the same kind
    periods = []
    for (s, k, E) in zip(segments, kinds, energy)
        m_inj = sum(q_inj[s] .* dt[s])
        m_prod = sum(q_prod[s] .* dt[s])
        if !isempty(periods) && periods[end].kind == k
            prev = periods[end]
            periods[end] = (kind = k, steps = first(prev.steps):last(s),
                start = prev.start, stop = t[last(s)], energy = prev.energy + E,
                injected_mass = prev.injected_mass + m_inj, produced_mass = prev.produced_mass + m_prod)
        else
            start = first(s) == 1 ? 0.0 : t[first(s) - 1]
            push!(periods, (kind = k, steps = s, start = start, stop = t[last(s)], energy = E,
                injected_mass = m_inj, produced_mass = m_prod))
        end
    end
    return [p for p in periods]
end

"""
    charged_heat(case, result; kwargs...)

Heat [J] put into the reservoir by the selected wells in each charge period (see
[`storage_periods`](@ref) for the keyword arguments). Use `sum` or `mean` on the
result for totals or averages.
"""
function charged_heat(data::QoIData; kwargs...)
    periods = storage_periods(data; kwargs...)
    return [p.energy for p in periods if p.kind == :charge]
end

"""
    discharged_heat(case, result; kwargs...)

Heat [J] taken out of the reservoir by the selected wells in each discharge
period (positive, see [`storage_periods`](@ref)).
"""
function discharged_heat(data::QoIData; kwargs...)
    periods = storage_periods(data; kwargs...)
    return [-p.energy for p in periods if p.kind == :discharge]
end

"""
    storage_cycles(case, result; kwargs...)

Storage cycles as pairs `(charge, discharge)` of periods from
[`storage_periods`](@ref), each charge period paired with the first discharge
period that follows it. A charge period without a following discharge period
is not included.
"""
function storage_cycles(data::QoIData; kwargs...)
    periods = storage_periods(data; kwargs...)
    cycles = []
    charge = nothing
    for p in periods
        if p.kind == :charge
            charge = p
        elseif p.kind == :discharge && !isnothing(charge)
            push!(cycles, (charge = charge, discharge = p))
            charge = nothing
        end
    end
    return cycles
end

"""
    recovery_efficiency(case, result; cumulative = false, kwargs...)

Recovery efficiency of each storage cycle (see [`storage_cycles`](@ref) and
[`storage_periods`](@ref) for the keyword arguments): heat discharged divided by
heat charged. With `cumulative = true`, the ratio of the cumulative discharged
and charged heat up to and including each cycle.

A value above one usually means that the storage is not balanced, i.e. that
more mass is produced than injected (see [`mass_recovery`](@ref)), or that the
reservoir is warmer than the reference. A warning is given in that case.
"""
function recovery_efficiency(data::QoIData; cumulative = false, kwargs...)
    cycles = storage_cycles(data; kwargs...)
    charged = [c.charge.energy for c in cycles]
    discharged = [-c.discharge.energy for c in cycles]
    η = cumulative ? cumsum(discharged) ./ cumsum(charged) : discharged ./ charged
    if any(η .> 1)
        m = _mass_recovery(cycles, cumulative)
        @warn "Recovery efficiency above one ($(round.(value.(η), digits = 3))). Check that the storage is balanced: mass recovery is $(round.(value.(m), digits = 3))."
    end
    return η
end

"""
    mass_recovery(case, result; cumulative = false, kwargs...)

Mass recovery of each storage cycle (see [`storage_cycles`](@ref) and
[`storage_periods`](@ref) for the keyword arguments): mass produced by the
selected wells during the discharge period divided by the mass injected during
the charge period. This is one for a balanced storage. With
`cumulative = true`, the ratio of the cumulative masses up to and including each
cycle.
"""
function mass_recovery(data::QoIData; cumulative = false, kwargs...)
    return _mass_recovery(storage_cycles(data; kwargs...), cumulative)
end

function _mass_recovery(cycles, cumulative)
    charged = [c.charge.injected_mass for c in cycles]
    discharged = [c.discharge.produced_mass for c in cycles]
    return cumulative ? cumsum(discharged) ./ cumsum(charged) : discharged ./ charged
end

@qoi_case_result_methods(
    production_temperature, injection_temperature, thermal_power,
    produced_energy, lifetime, thermal_breakthrough_time,
    tracer_breakthrough_time, thermal_retardation, hydraulic_power,
    parasitic_power, parasitic_loss_fraction, coefficient_of_performance,
    levelized_cost_of_heat, levelized_cost_of_energy,
    storage_periods, charged_heat, discharged_heat, storage_cycles,
    recovery_efficiency, mass_recovery
)
