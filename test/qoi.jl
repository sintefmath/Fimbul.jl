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
    @test all(4000 .< P ./ (-q_prod .* (Tp .- Ti)) .< 4400)
    # A common reference cancels for a balanced doublet
    @test compute(ThermalPowerQoI(case, reference_temperature = nothing), case, res) ≈ P rtol = 1e-6
    @test compute(ThermalPowerQoI(case, reference_temperature = 300.0), case, res) ≈ P rtol = 1e-6
    # Power of subsets of wells adds up, also as a linear combination
    P_w = [compute(ThermalPowerQoI(case, wells = w), case, res) for w in (:Injector, :Producer)]
    @test P_w[1] .+ P_w[2] ≈ P
    P_sum = ThermalPowerQoI(case, wells = :Injector) + ThermalPowerQoI(case, wells = :Producer)
    @test compute(P_sum, case, res) ≈ P
    @test compute(2.0*P_qoi - P_qoi, case, res) ≈ P
    T0 = initial_reservoir_temperature(case)
    T0_w = [initial_reservoir_temperature(case, wells = w) for w in (:Injector, :Producer)]
    @test minimum(T0_w) - 1e-8 <= T0 <= maximum(T0_w) + 1e-8
    # Reductions
    dt = qoi_step_lengths(case, res)
    E_qoi = TotalQoI(P_qoi)
    E = compute(E_qoi, case, res)
    @test E ≈ sum(P .* dt)
    @test compute(CumulativeQoI(P_qoi), case, res) ≈ cumsum(P .* dt)
    @test compute(AverageQoI(P_qoi), case, res) ≈ E/sum(dt)
    E_year = compute(IntervalQoI(P_qoi), case, res)
    @test length(E_year) == 10
    @test sum(E_year) ≈ E
    @test compute(IntervalQoI(P_qoi, average = true), case, res)[1] ≈ E_year[1]/si_unit(:year) rtol = 1e-6
    T_min = convert_to_si(50.0, :Celsius)
    P_useful = compute(ThermalPowerQoI(case, minimum_temperature = T_min), case, res)
    @test all(0 .< P_useful .< P)
    @test compute(LifetimeQoI(case, temperature_drop = 100.0), case, res) == Inf
    @test_throws ErrorException LifetimeQoI(case)
    @test compute(CrossingQoI(TemperatureQoI(case), 0.0), case, res) == Inf
    # Hydraulic and parasitic power
    P_hyd = compute(HydraulicPowerQoI(case), case, res)
    @test P_hyd[end] > 0
    @test all(compute(HydraulicPowerQoI(case, net = false), case, res) .>= P_hyd .- 1e-8)
    P_par = compute(ParasiticPowerQoI(case, pump_efficiency = 0.5), case, res)
    @test P_par ≈ 2 .* max.(P_hyd, 0.0)
    f = compute(ParasiticLossFractionQoI(case, pump_efficiency = 0.5), case, res)
    @test f ≈ sum(P_par .* dt)/E
    @test 0 < f < 1
    @test compute(CoefficientOfPerformanceQoI(case, pump_efficiency = 0.5), case, res) ≈ 1/f
    @test compute(ParasiticLossFractionQoI(case, pump_efficiency = 0.5, conversion_efficiency = 0.1), case, res) ≈ 10f
    @test length(compute(ParasiticLossFractionQoI(case, timeseries = true), case, res)) == length(res.time)
    # Levelized cost
    @test compute(LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.0), case, res) ≈ 1e6/E
    lcoh = compute(LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.05), case, res)
    @test lcoh > 1e6/E
    @test compute(LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.05, energy_unit = :MWh), case, res) ≈ 3.6e9*lcoh
    t = qoi_times(case, res)
    d = 1.05 .^ (-t ./ si_unit(:year))
    lcoh_opex = compute(LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.05, opex_rate = 1e-3,
        electricity_price = 1e-8, pump_efficiency = 0.5), case, res)
    @test lcoh_opex ≈ (1e6 + sum((1e-3 .+ 1e-8 .* P_par) .* dt .* d))/sum(P .* dt .* d)
    lcoe = compute(LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.05, conversion_efficiency = 0.1), case, res)
    @test lcoe ≈ 1e6/sum((0.1 .* P .- max.(P_hyd, 0.0)) .* dt .* d)
    # QoIs as Jutul objectives give the same values
    @test is_sum_qoi(E_qoi)
    @test is_sum_qoi(2.0*E_qoi)
    @test is_sum_qoi(AverageQoI(P_qoi))
    @test !is_sum_qoi(E_qoi + 1.0)
    lcoh_qoi = LevelizedCostQoI(case, capex = 1e6, discount_rate = 0.05, electricity_price = 1e-8)
    @test !is_sum_qoi(lcoh_qoi)
    @test Jutul.adjoint_wrap_objective(E_qoi, case.model) isa Jutul.WrappedSumObjective
    @test Jutul.adjoint_wrap_objective(lcoh_qoi, case.model) isa Jutul.WrappedGlobalObjective
    for qoi in [
            E_qoi,
            AverageQoI(P_qoi),
            TotalQoI(DiscountedQoI(P_qoi, 0.05)),
            2.0*E_qoi,
            E_qoi + 1.0,
            lcoh_qoi,
            ParasiticLossFractionQoI(case, pump_efficiency = 0.7),
        ]
        @test Jutul.evaluate_objective(qoi, case, res.result) ≈ compute(qoi, case, res) rtol = 1e-10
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
    @test sum(dis) - sum(ch) + sum(E_rest) ≈ E_net
    η = compute(RecoveryEfficiencyQoI(case), case, res)
    @test length(ch) == length(dis) == length(η) == 2
    @test all(ch .> 0) && all(dis .> 0)
    @test η ≈ dis ./ ch
    @test all(0 .< η .< 1)
    @test compute(RecoveryEfficiencyQoI(case, cumulative = true), case, res)[end] ≈ sum(dis)/sum(ch)
    @test compute(ChargedHeatQoI(case, cumulative = true), case, res) ≈ cumsum(ch)
    # Equal rates, but charge and discharge periods differ slightly in length
    @test all(0.9 .< compute(MassRecoveryQoI(case), case, res) .< 1.1)
end
