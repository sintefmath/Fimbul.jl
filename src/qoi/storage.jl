# Quantities of interest for thermal energy storage (ATES, BTES, ...). Periods
# are taken from the schedule of the case, so that they do not depend on the
# simulated states: consecutive report steps with the same forces form a
# segment, which is classified as charging, discharging or rest from the well
# controls. Consecutive segments of the same kind are merged into one period.

"""
    storage_periods(case; charge_temperature = :auto)

Charge, discharge and rest periods of the schedule of a storage case. Returns a
vector of named tuples with fields

- `kind`: `:charge`, `:discharge` or `:rest`,
- `steps`: range of report steps in the period,
- `start`, `stop`: start and end time of the period [s].

A segment of report steps with the same forces is a rest period if no well is
operating: every well is disabled (`DisabledControl`, `ClosedLoopRestControl`
or no control), or has a rate target with zero rate. Otherwise, it is a charge
period if the highest injection temperature of the wells (`InjectorControl`
with a finite temperature) is above `charge_temperature` [K], and a discharge
period if not. A segment where the wells only produce, as in the discharge of
a single-well store, or only reinject (temperature `NaN`), is therefore a
discharge period. The default `:auto` uses the midpoint between the lowest and
highest injection temperature of all segments, or the initial reservoir
temperature (see [`initial_reservoir_temperature`](@ref)) if all segments
inject at the same temperature.
"""
function storage_periods(case::JutulCase; charge_temperature = :auto)
    model = case.model
    forces = case.forces
    nstep = length(case.dt)
    forces isa AbstractVector || (forces = fill(forces, nstep))
    wells = qoi_well_names(model)
    t = cumsum(Float64.(case.dt))
    # Segments of report steps with the same forces
    bounds = [1]
    for i in 2:nstep
        forces[i] === forces[i - 1] || push!(bounds, i)
    end
    push!(bounds, nstep + 1)
    segments = [bounds[k]:(bounds[k + 1] - 1) for k in 1:(length(bounds) - 1)]
    # Highest finite injection temperature of the operating wells in each
    # segment (-Inf if none injects at a given temperature, nothing for rest)
    T_inj = map(segments) do s
        f = forces[first(s)]
        T = -Inf
        operating = false
        for w in wells
            ctrl = well_control(model, f, w)
            is_operating_control(ctrl) || continue
            operating = true
            ctrl isa InjectorControl || continue
            Tw = ctrl.temperature
            isfinite(Tw) && (T = max(T, Tw))
        end
        operating ? T : nothing
    end
    injection_temperatures = filter(T -> !isnothing(T) && isfinite(T), T_inj)
    if charge_temperature === :auto
        T_lo, T_hi = isempty(injection_temperatures) ? (0.0, 0.0) : extrema(injection_temperatures)
        T_c = T_hi > T_lo ? (T_lo + T_hi) / 2 : initial_reservoir_temperature(case)
    elseif charge_temperature isa Real
        T_c = charge_temperature
    else
        error("charge_temperature must be :auto or a temperature [K], was $charge_temperature.")
    end
    kinds = map(T -> isnothing(T) ? :rest : (T > T_c ? :charge : :discharge), T_inj)
    # Merge consecutive segments of the same kind
    periods = NamedTuple{(:kind, :steps, :start, :stop), Tuple{Symbol, UnitRange{Int}, Float64, Float64}}[]
    for (s, k) in zip(segments, kinds)
        if !isempty(periods) && periods[end].kind == k
            prev = periods[end]
            periods[end] = (kind = k, steps = first(prev.steps):last(s), start = prev.start, stop = t[last(s)])
        else
            start = first(s) == 1 ? 0.0 : t[first(s) - 1]
            push!(periods, (kind = k, steps = s, start = start, stop = t[last(s)]))
        end
    end
    return periods
end

# Whether a well control makes the well exchange fluid with the surface
is_operating_control(::Nothing) = false
is_operating_control(::DisabledControl) = false
is_operating_control(::ClosedLoopRestControl) = false
function is_operating_control(ctrl::Union{InjectorControl, ProducerControl})
    target = ctrl.target
    target isa BottomHolePressureTarget && return true
    return !(hasproperty(target, :value) && iszero(target.value))
end
is_operating_control(ctrl) = true

"""
    storage_cycles(case; charge_temperature = :auto)

Storage cycles as pairs `(charge, discharge)` of periods from
[`storage_periods`](@ref), each charge period paired with the first discharge
period that follows it. A charge period without a following discharge period
is not included.
"""
function storage_cycles(case::JutulCase; kwargs...)
    return pair_cycles(storage_periods(case; kwargs...))
end

function pair_cycles(periods)
    cycles = NamedTuple{(:charge, :discharge), Tuple{Int, Int}}[]
    charge = 0
    for (i, p) in enumerate(periods)
        if p.kind == :charge
            charge = i
        elseif p.kind == :discharge && charge > 0
            push!(cycles, (charge = charge, discharge = i))
            charge = 0
        end
    end
    return cycles
end

"""
    PerPeriodQoI(q::StepQoI, case;
        kind = :charge,
        cycles = false,
        cumulative = false,
        charge_temperature = :auto
    )

Time integral of `q` over each storage period of the given `kind` (`:charge`,
`:discharge` or `:rest`, see [`storage_periods`](@ref)). With `cycles = true`,
only the charge and discharge periods of complete cycles are included (see
[`storage_cycles`](@ref)), so that charge and discharge values of the same
cycle line up. With `cumulative = true`, the cumulative sum over the periods.
"""
struct PerPeriodQoI{Q <: StepQoI} <: GeothermalQoI
    qoi::Q
    period_of_step::Vector{Int} # index of the counted period of each report step, 0 if not counted
    n::Int
    cumulative::Bool
end

function PerPeriodQoI(
        q::StepQoI, case::JutulCase;
        kind = :charge,
        cycles = false,
        cumulative = false,
        charge_temperature = :auto
    )
    kind in (:charge, :discharge, :rest) || error("kind must be :charge, :discharge or :rest, was $kind.")
    periods = storage_periods(case, charge_temperature = charge_temperature)
    if cycles
        kind == :rest && error("Rest periods are not part of cycles.")
        selected = [c[kind] for c in pair_cycles(periods)]
    else
        selected = findall(p -> p.kind == kind, periods)
    end
    period_of_step = zeros(Int, length(case.dt))
    for (k, i) in enumerate(selected)
        period_of_step[periods[i].steps] .= k
    end
    return PerPeriodQoI(q, period_of_step, length(selected), cumulative)
end

function compute(q::PerPeriodQoI, ctx::QoIContext)
    v = compute(q.qoi, ctx)
    dt = context_step_lengths(ctx)
    period = q.period_of_step[context_report_steps(ctx)]
    out = promote_eltype([sum(v[period .== k] .* dt[period .== k]) for k in 1:q.n])
    return q.cumulative ? cumsum(out) : out
end

"""
    ChargedHeatQoI(case; cycles = false, cumulative = false, charge_temperature = :auto, kwargs...)

Heat [J] put into the reservoir in each charge period: the time integral of
the [`ThermalPowerQoI`](@ref) (which gets the remaining keyword
arguments, e.g. `wells`). See [`PerPeriodQoI`](@ref) for the other keyword
arguments. Use `sum` on the result for the total.

The power of each well is relative to a common reference state, by default
the initial reservoir temperature at the mean well pressure. For a balanced
storage, where the selected wells inject and produce the same mass (all wells
of an ATES doublet, or a closed-loop BTES), the reference cancels. To get the
heat stored above the reference temperature by the hot side only, select the
hot well(s), e.g. `wells = :Hot`.
"""
struct ChargedHeatQoI{Q} <: DerivedQoI
    qoi::Q
end

inner_qoi(q::ChargedHeatQoI) = q.qoi

function ChargedHeatQoI(case::JutulCase; cycles = false, cumulative = false, charge_temperature = :auto, kwargs...)
    P = ThermalPowerQoI(case; kwargs...)
    return ChargedHeatQoI(
        PerPeriodQoI(
            P, case; kind = :charge, cycles = cycles,
            cumulative = cumulative, charge_temperature = charge_temperature
        )
    )
end

"""
    DischargedHeatQoI(case; cycles = false, cumulative = false, charge_temperature = :auto, kwargs...)

Heat [J] taken out of the reservoir in each discharge period (positive): the
time integral of minus the [`ThermalPowerQoI`](@ref), see
[`ChargedHeatQoI`](@ref).
"""
struct DischargedHeatQoI{Q} <: DerivedQoI
    qoi::Q
end

inner_qoi(q::DischargedHeatQoI) = q.qoi

function DischargedHeatQoI(case::JutulCase; cycles = false, cumulative = false, charge_temperature = :auto, kwargs...)
    P = -ThermalPowerQoI(case; kwargs...)
    return DischargedHeatQoI(
        PerPeriodQoI(
            P, case; kind = :discharge, cycles = cycles,
            cumulative = cumulative, charge_temperature = charge_temperature
        )
    )
end

"""
    MassRecoveryQoI(case; wells = :all, cumulative = false, charge_temperature = :auto)

Mass recovery of each storage cycle (see [`storage_cycles`](@ref)): mass
produced by the selected wells during the discharge period divided by the mass
injected during the charge period. This is one for a balanced storage. With
`cumulative = true`, the ratio of the cumulative masses up to and including
each cycle.
"""
struct MassRecoveryQoI{R} <: DerivedQoI
    ratio::R
end

inner_qoi(q::MassRecoveryQoI) = q.ratio

function MassRecoveryQoI(case::JutulCase; wells = :all, cumulative = false, charge_temperature = :auto)
    kw = (cycles = true, cumulative = cumulative, charge_temperature = charge_temperature)
    produced = PerPeriodQoI(-MassRateQoI(case, wells = wells, flow = :production), case; kind = :discharge, kw...)
    injected = PerPeriodQoI(MassRateQoI(case, wells = wells, flow = :injection), case; kind = :charge, kw...)
    return MassRecoveryQoI(RatioQoI(produced, injected))
end

"""
    RecoveryEfficiencyQoI(case;
        wells = :all,
        cumulative = false,
        time_series = false,
        total = false,
        charge_temperature = :auto,
        kwargs...
    )

Recovery efficiency of the storage cycles (see [`storage_cycles`](@ref)): heat
discharged divided by heat charged (see [`ChargedHeatQoI`](@ref), the remaining
keyword arguments go to [`ThermalPowerQoI`](@ref)). Only the charge and
discharge periods of complete cycles count.

- Default: one value per cycle, the heat discharged in its discharge period
  divided by the heat charged in its charge period.
- `cumulative = true`: one value per cycle, the ratio of the discharged and
  charged heat summed over the cycles up to and including it.
- `total = true`: a scalar, the heat discharged in all cycles divided by the
  heat charged in all cycles (the last value with `cumulative = true`).
- `time_series = true`: one value per output step (see [`qoi_times`](@ref)),
  the heat discharged so far divided by the heat charged so far. Within each
  cycle (the default), both are counted from the start of the cycle: the
  value is zero while charging and during the rest before the discharge,
  rises during the discharge, and ends at the value of the cycle. Steps that
  are not part of a cycle are `NaN`. With `cumulative = true`, both are counted
  from the start of the simulation, and the value at the end of each discharge
  period is the cumulative value of that cycle (`NaN` before the first charge
  period).

A value above one usually means that the storage is not balanced, i.e. that
more mass is produced than injected (see [`MassRecoveryQoI`](@ref)), or that
the reservoir is warmer than the reference. A warning is given in that case.
"""
struct RecoveryEfficiencyQoI{P, M} <: GeothermalQoI
    power::P
    charge_of_step::Vector{Int} # cycle whose charge period holds each report step, 0 if none
    discharge_of_step::Vector{Int} # cycle whose discharge period holds each report step, 0 if none
    cycle_of_step::Vector{Int} # cycle from whose charge start to discharge end each report step is, 0 if none
    n::Int
    cumulative::Bool
    time_series::Bool
    total::Bool
    mass_recovery::M
end

function RecoveryEfficiencyQoI(
        case::JutulCase;
        wells = :all,
        cumulative = false,
        time_series = false,
        total = false,
        charge_temperature = :auto,
        kwargs...
    )
    total && (cumulative || time_series) && error(
        "total = true gives a scalar and cannot be combined with cumulative or time_series. Use cumulative = true and time_series = true for the time series of the total recovery efficiency."
    )
    P = ThermalPowerQoI(case; wells = wells, kwargs...)
    periods = storage_periods(case, charge_temperature = charge_temperature)
    cycles = pair_cycles(periods)
    nstep = length(case.dt)
    charge_of_step, discharge_of_step, cycle_of_step = zeros(Int, nstep), zeros(Int, nstep), zeros(Int, nstep)
    for (k, c) in enumerate(cycles)
        ch, dis = periods[c.charge].steps, periods[c.discharge].steps
        charge_of_step[ch] .= k
        discharge_of_step[dis] .= k
        cycle_of_step[first(ch):last(dis)] .= k
    end
    m = MassRecoveryQoI(case; wells = wells, charge_temperature = charge_temperature)
    return RecoveryEfficiencyQoI(
        P, charge_of_step, discharge_of_step, cycle_of_step, length(cycles),
        cumulative, time_series, total, m
    )
end

function compute(q::RecoveryEfficiencyQoI, ctx::QoIContext)
    # Heat charged and discharged in each output step
    E = compute(q.power, ctx) .* context_step_lengths(ctx)
    steps = context_report_steps(ctx)
    charge, discharge, cycle = q.charge_of_step[steps], q.discharge_of_step[steps], q.cycle_of_step[steps]
    E_ch = ifelse.(charge .> 0, E, zero(eltype(E)))
    E_dis = ifelse.(discharge .> 0, -E, zero(eltype(E)))
    # Efficiency of each cycle, also used for the check below
    ch = promote_eltype([sum(E_ch[charge .== k]) for k in 1:q.n])
    dis = promote_eltype([sum(E_dis[discharge .== k]) for k in 1:q.n])
    η_cycle = dis ./ ch
    if any(value.(η_cycle) .> 1)
        m = compute(q.mass_recovery, ctx)
        @warn "Recovery efficiency above one ($(round.(value.(η_cycle), digits = 3))). Check that the storage is balanced: mass recovery is $(round.(value.(m), digits = 3))."
    end
    if q.total
        return sum(dis) / sum(ch)
    elseif !q.time_series
        return q.cumulative ? cumsum(dis) ./ cumsum(ch) : η_cycle
    elseif q.cumulative
        return cumsum(E_dis) ./ cumsum(E_ch)
    else
        # Running sums that restart at the first step of each cycle
        η = similar(E, promote_type(eltype(E), Float64))
        s_ch = s_dis = zero(eltype(E))
        for i in eachindex(E)
            k = cycle[i]
            if k == 0
                η[i] = NaN
                continue
            end
            if i == 1 || cycle[i - 1] != k
                s_ch = s_dis = zero(eltype(E))
            end
            s_ch += E_ch[i]
            s_dis += E_dis[i]
            η[i] = s_dis / s_ch
        end
        return η
    end
end
