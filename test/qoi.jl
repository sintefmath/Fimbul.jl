using Fimbul, Jutul, JutulDarcy, Test
using Fimbul.QoIs

@testset "QoI utilities" begin
    @testset "first_crossing_time" begin
        t = [1.0, 2.0, 3.0]
        @test first_crossing_time(t, [10.0, 8.0, 6.0], 9.0) ≈ 1.5
        @test first_crossing_time(t, [10.0, 8.0, 6.0], 9.0, initial = nothing) ≈ 1.5
        @test first_crossing_time(t, [10.0, 8.0, 6.0], 11.0, initial = (0.0, 12.0)) ≈ 0.5
        @test first_crossing_time(t, [10.0, 8.0, 6.0], 4.0) == Inf
        @test first_crossing_time(t, [10.0, 8.0, 6.0], 4.0, extrapolate = true) ≈ 4.0
        @test first_crossing_time(t, [1.0, 2.0, 3.0], 2.5, direction = :above) ≈ 2.5
        @test first_crossing_time(t, [1.0, 1.0, 1.0], 0.0, extrapolate = true) == Inf
    end
end

@testset "Production QoIs" begin
    case = geothermal_doublet(num_years = 10)
    res = simulate_reservoir(case, info_level = -1)
    @test qoi_well_names(case) == [:Injector, :Producer]
    @test qoi_well_names(case, :Producer) == [:Producer]
    @test_throws ErrorException qoi_well_names(case, :Nope)
    @test qoi_times(case, res) ≈ cumsum(case.dt)
    @test qoi_step_lengths(case, res) ≈ case.dt
    # Step quantities against the well results of JutulDarcy
    for w in (:Injector, :Producer)
        @test compute(MassRateQoI(case, wells = w), case, res) ≈ res.wells[w][:mass_rate]
        @test compute(TemperatureQoI(case, wells = w, flow = :all), case, res) ≈ res.wells[w][:temperature]
        @test compute(PressureQoI(case, wells = w), case, res) ≈ res.wells[w][:bhp]
    end
    Tp = compute(TemperatureQoI(case), case, res)
    Ti = compute(TemperatureQoI(case, flow = :injection), case, res)
    @test Tp ≈ res.wells[:Producer][:temperature]
    @test Ti ≈ res.wells[:Injector][:temperature]
    @test compute(TimeSeriesQoI(TemperatureQoI(case)), case, res) == Tp
    q_prod = compute(MassRateQoI(case, flow = :production), case, res)
    @test q_prod ≈ res.wells[:Producer][:mass_rate]
    P_qoi = ThermalPowerQoI(case)
    P = compute(P_qoi, case, res)
    # Heat is extracted, so the power has the sign of the production rate
    @test all(P .< 0)
    @test all(4000 .< P ./ (q_prod .* (Tp .- Ti)) .< 4400)
    # A common reference cancels for a balanced doublet
    @test compute(ThermalPowerQoI(case, reference_temperature = nothing), case, res) ≈ P rtol = 1.0e-6
    @test compute(ThermalPowerQoI(case, reference_temperature = 300.0), case, res) ≈ P rtol = 1.0e-6
    # Power of subsets of wells adds up, also as a linear combination
    P_w = [compute(ThermalPowerQoI(case, wells = w), case, res) for w in (:Injector, :Producer)]
    @test P_w[1] .+ P_w[2] ≈ P
    P_sum = ThermalPowerQoI(case, wells = :Injector) + ThermalPowerQoI(case, wells = :Producer)
    @test compute(P_sum, case, res) ≈ P
    @test compute(2.0 * P_qoi - P_qoi, case, res) ≈ P
    T0 = initial_reservoir_temperature(case)
    T0_w = [initial_reservoir_temperature(case, wells = w) for w in (:Injector, :Producer)]
    @test minimum(T0_w) - 1.0e-8 <= T0 <= maximum(T0_w) + 1.0e-8
    # Reductions
    dt = qoi_step_lengths(case, res)
    E_qoi = TotalQoI(P_qoi)
    E = compute(E_qoi, case, res)
    @test E ≈ sum(P .* dt)
    @test compute(CumulativeQoI(P_qoi), case, res) ≈ cumsum(P .* dt)
    @test compute(AverageQoI(P_qoi), case, res) ≈ E / sum(dt)
    E_year = compute(IntervalQoI(P_qoi), case, res)
    @test length(E_year) == 10
    @test sum(E_year) ≈ E
    @test compute(IntervalQoI(P_qoi, average = true), case, res)[1] ≈ E_year[1] / si_unit(:year) rtol = 1.0e-6
    T_min = convert_to_si(50.0, :Celsius)
    P_useful = compute(ThermalPowerQoI(case, minimum_temperature = T_min), case, res)
    @test all(P .< P_useful .< 0)
    @test compute(LifetimeQoI(case, temperature_drop = 100.0), case, res) == Inf
    @test_throws ErrorException LifetimeQoI(case)
    @test compute(CrossingQoI(TemperatureQoI(case), 0.0), case, res) == Inf
    # Hydraulic and parasitic power
    P_hyd = compute(HydraulicPowerQoI(case), case, res)
    @test P_hyd[end] > 0
    @test all(compute(HydraulicPowerQoI(case, net = false), case, res) .>= P_hyd .- 1.0e-8)
    P_par = compute(ParasiticPowerQoI(case, pump_efficiency = 0.5), case, res)
    @test P_par ≈ 2 .* max.(P_hyd, 0.0)
    f = compute(ParasiticLossFractionQoI(case, pump_efficiency = 0.5), case, res)
    @test f ≈ sum(P_par .* dt) / (-E)
    @test 0 < f < 1
    @test compute(CoefficientOfPerformanceQoI(case, pump_efficiency = 0.5), case, res) ≈ 1 / f
    @test compute(ParasiticLossFractionQoI(case, pump_efficiency = 0.5, conversion_efficiency = 0.1), case, res) ≈ 10f
    @test length(compute(ParasiticLossFractionQoI(case, timeseries = true), case, res)) == length(res.time)
    # Levelized cost
    @test compute(LevelizedCostQoI(case, capex = 1.0e6, discount_rate = 0.0), case, res) ≈ -1.0e6 / E
    lcoh = compute(LevelizedCostQoI(case, capex = 1.0e6, discount_rate = 0.05), case, res)
    @test lcoh > -1.0e6 / E
    @test compute(LevelizedCostQoI(case, capex = 1.0e6, discount_rate = 0.05, energy_unit = si_unit("megawatt*hour")), case, res) ≈ 3.6e9 * lcoh
    t = qoi_times(case, res)
    yr = si_unit(:year)
    d = 1.05 .^ (-t ./ yr) .* (1.05 .^ (dt ./ yr) .- 1) ./ (log(1.05) .* dt ./ yr)
    @test Fimbul.QoIs.step_discount(0.05, yr, 3yr, 2yr) ≈ (1.05^-1 - 1.05^-3) / (2log(1.05))
    @test Fimbul.QoIs.step_discount(0.0, yr, 3yr, 2yr) == 1.0
    lcoh_opex = compute(
        LevelizedCostQoI(
            case, capex = 1.0e6, discount_rate = 0.05, opex_rate = 1.0e-3,
            electricity_price = 1.0e-8, pump_efficiency = 0.5
        ), case, res
    )
    @test lcoh_opex ≈ (1.0e6 + sum((1.0e-3 .+ 1.0e-8 .* P_par) .* dt .* d)) / sum(-P .* dt .* d)
    lcoe = compute(LevelizedCostQoI(case, capex = 1.0e6, discount_rate = 0.05, conversion_efficiency = 0.1), case, res)
    @test lcoe ≈ 1.0e6 / sum((-0.1 .* P .- max.(P_hyd, 0.0)) .* dt .* d)
    # QoIs as Jutul objectives give the same values
    @test is_sum_qoi(E_qoi)
    @test is_sum_qoi(2.0 * E_qoi)
    @test is_sum_qoi(AverageQoI(P_qoi))
    @test !is_sum_qoi(E_qoi + 1.0)
    lcoh_qoi = LevelizedCostQoI(case, capex = 1.0e6, discount_rate = 0.05, electricity_price = 1.0e-8)
    @test !is_sum_qoi(lcoh_qoi)
    @test Jutul.adjoint_wrap_objective(E_qoi, case.model) isa Jutul.WrappedSumObjective
    @test Jutul.adjoint_wrap_objective(lcoh_qoi, case.model) isa Jutul.WrappedGlobalObjective
    for qoi in [
            E_qoi,
            AverageQoI(P_qoi),
            TotalQoI(DiscountedQoI(P_qoi, 0.05)),
            2.0 * E_qoi,
            E_qoi + 1.0,
            lcoh_qoi,
            ParasiticLossFractionQoI(case, pump_efficiency = 0.7),
        ]
        @test Jutul.evaluate_objective(qoi, case, res.result) ≈ compute(qoi, case, res) rtol = 1.0e-10
    end
    @test Jutul.evaluate_objective(normalized(lcoh_qoi, case, res), case, res.result) ≈ 1.0
    @test_throws ErrorException Jutul.evaluate_objective(TimeSeriesQoI(P_qoi), case, res.result)
end

@testset "Storage QoIs" begin
    case = btes(num_wells = 6, num_sectors = 2, num_years = 2)
    res = simulate_reservoir(case, info_level = -1)
    periods = storage_periods(case)
    kinds = [p.kind for p in periods]
    @test kinds == repeat([:charge, :rest, :discharge, :rest], 2)
    @test vcat([collect(p.steps) for p in periods]...) == collect(eachindex(case.dt))
    @test length(storage_cycles(case)) == 2
    P_qoi = ThermalPowerQoI(case)
    E_net = compute(TotalQoI(P_qoi), case, res)
    E_rest = compute(PerPeriodQoI(P_qoi, case, kind = :rest), case, res)
    ch = compute(ChargedHeatQoI(case), case, res)
    dis = compute(DischargedHeatQoI(case), case, res)
    @test sum(ch) - sum(dis) + sum(E_rest) ≈ E_net
    η = compute(RecoveryEfficiencyQoI(case), case, res)
    @test length(ch) == length(dis) == length(η) == 2
    @test all(ch .> 0) && all(dis .> 0)
    @test η ≈ dis ./ ch
    @test all(0 .< η .< 1)
    @test compute(RecoveryEfficiencyQoI(case, cumulative = true), case, res)[end] ≈ sum(dis) / sum(ch)
    @test compute(ChargedHeatQoI(case, cumulative = true), case, res) ≈ cumsum(ch)
    @test compute(RecoveryEfficiencyQoI(case, total = true), case, res) ≈ sum(dis) / sum(ch)
    @test_throws ErrorException RecoveryEfficiencyQoI(case, total = true, cumulative = true)
    # Time series within each cycle: zero while charging, ends at the cycle value
    η_t = compute(RecoveryEfficiencyQoI(case, time_series = true), case, res)
    @test length(η_t) == length(case.dt)
    for (k, c) in enumerate(storage_cycles(case))
        @test all(iszero, η_t[periods[c.charge].steps])
        @test η_t[last(periods[c.discharge].steps)] ≈ η[k]
    end
    # Rest after the last discharge is not part of a cycle
    @test isnan(η_t[end])
    # Cumulative time series: the cumulative value at the end of each cycle
    η_ct = compute(RecoveryEfficiencyQoI(case, time_series = true, cumulative = true), case, res)
    η_c = compute(RecoveryEfficiencyQoI(case, cumulative = true), case, res)
    @test η_ct[[last(periods[c.discharge].steps) for c in storage_cycles(case)]] ≈ η_c
    @test η_ct[end] ≈ sum(dis) / sum(ch)
    # Equal rates, but charge and discharge periods differ slightly in length
    @test all(0.9 .< compute(MassRecoveryQoI(case), case, res) .< 1.1)
end

@testset "Storage QoIs, single well" begin
    # ATES with only the hot well operating: it injects hot water when
    # charging and produces when discharging, so no well injects during
    # discharge
    case = ates(use_2d = true, utes_schedule_args = (num_years = 2,))
    model = case.model
    rate = 1.0e-3
    T_charge = convert_to_si(95, :Celsius)
    rho = reservoir_model(model).system.rho_ref[1]
    bc = case.forces[1][:Reservoir].bc
    ctrl_charge = Dict(
        :Hot => InjectorControl(
            TotalRateTarget(rate), [1.0],
            density = rho, temperature = T_charge
        ), :Cold => DisabledControl()
    )
    ctrl_discharge = Dict(:Hot => ProducerControl(TotalRateTarget(-rate)), :Cold => DisabledControl())
    f_charge = setup_reservoir_forces(model; bc = bc, control = ctrl_charge)
    f_discharge = setup_reservoir_forces(
        model; bc = bc, control = ctrl_discharge,
        limits = Dict(:Hot => (bhp = 1.0e4,))
    )
    f_rest = setup_reservoir_forces(model; bc = bc)
    forces = map(case.forces) do f
        ctrl = get(f[:Facility].control, :Hot, nothing)
        ctrl isa InjectorControl && return f_charge
        ctrl isa ProducerControl && return f_discharge
        return f_rest
    end
    case = JutulCase(model, case.dt, forces; state0 = case.state0, input_data = case.input_data)
    kinds = [p.kind for p in storage_periods(case)]
    @test kinds == repeat([:charge, :rest, :discharge, :rest], 2)
    @test length(storage_cycles(case)) == 2
    # Zero-rate producers do not count as operating
    f_zero = setup_reservoir_forces(
        model; bc = bc, control = Dict(
            :Hot => ProducerControl(TotalRateTarget(0.0)), :Cold => DisabledControl()
        )
    )
    case_zero = JutulCase(
        model, case.dt, [f === f_discharge ? f_zero : f for f in forces];
        state0 = case.state0
    )
    @test [p.kind for p in storage_periods(case_zero)] == repeat([:charge, :rest], 2)
    res = simulate_reservoir(case, info_level = -1)
    η = compute(RecoveryEfficiencyQoI(case), case, res)
    @test length(η) == 2
    @test all(0 .< η .< 1)
    # The producer is limited by bottom-hole pressure in this case, so check
    # the mass recovery against the mass rates rather than against one
    m = compute(TimeSeriesQoI(MassRateQoI(case)), case, res)
    dt = qoi_step_lengths(case, res)
    periods = storage_periods(case)
    mass(k) = sum(m[periods[k].steps] .* dt[periods[k].steps])
    expected = [-mass(c.discharge) / mass(c.charge) for c in storage_cycles(case)]
    @test compute(MassRecoveryQoI(case), case, res) ≈ expected
    @test all(0 .< expected .< 1)
end
