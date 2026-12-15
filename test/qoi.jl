using Fimbul, Jutul, JutulDarcy, Test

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
    year = si_unit(:year)
    case = geothermal_doublet(num_years = 10)
    res = simulate_reservoir(case, info_level = -1)
    @test qoi_well_names(case) == [:Injector, :Producer]
    @test qoi_well_names(case, :Producer) == [:Producer]
    @test_throws ErrorException qoi_well_names(case, :Nope)
    @test qoi_report_times(res) ≈ cumsum(case.dt)
    @test qoi_report_steps(res) ≈ case.dt
    @test qoi_schedule_steps(case, res) == collect(eachindex(case.dt))
    for w in (:Injector, :Producer)
        q = well_timeseries(case, res, w, :mass_rate)
        H = well_timeseries(case, res, w, :enthalpy)
        T = well_timeseries(case, res, w, :temperature)
        @test q ≈ res.wells[w][:mass_rate]
        @test T ≈ res.wells[w][:temperature]
        @test well_timeseries(case, res, w, :power) ≈ q .* H
        # Enthalpy at the well temperature, evaluated as for injected fluid
        @test well_enthalpy_at_temperature(case, res, w, T[end])[end] ≈ H[end] rtol = 1e-6
    end
    Tp = production_temperature(case, res)
    Ti = injection_temperature(case, res)
    @test Tp ≈ res.wells[:Producer][:temperature]
    @test Ti ≈ res.wells[:Injector][:temperature]
    P = thermal_power(case, res)
    q = -well_timeseries(case, res, :Producer, :mass_rate)
    @test all(4000 .< P ./ (q .* (Tp .- Ti)) .< 4400)
    # A common reference cancels for a balanced doublet
    @test thermal_power(case, res, reference_temperature = nothing) ≈ P rtol = 1e-6
    @test thermal_power(case, res, reference_temperature = 300.0) ≈ P rtol = 1e-6
    # Power of subsets of wells adds up
    P_w = [well_relative_power(case, res, w) for w in (:Injector, :Producer)]
    @test -(P_w[1] .+ P_w[2]) ≈ P
    T0 = initial_reservoir_temperature(case)
    T0_w = [well_initial_temperature(case, w) for w in (:Injector, :Producer)]
    @test minimum(T0_w) - 1e-8 <= T0 <= maximum(T0_w) + 1e-8
    p_ref = qoi_reference_pressure(case, res)
    @test p_ref ≈ (well_top_pressure(case, res, :Injector) .+ well_top_pressure(case, res, :Producer)) ./ 2
    @test produced_energy(case, res) ≈ integrate_timeseries(res, P)
    T_min = convert_to_si(50.0, :Celsius)
    P_useful = thermal_power(case, res, minimum_temperature = T_min)
    @test all(0 .< P_useful .< P)
    @test lifetime(case, res, temperature_drop = 100.0) == Inf
    @test_throws ErrorException lifetime(case, res)
    P_hyd = hydraulic_power(case, res)
    @test P_hyd[end] > 0
    @test all(hydraulic_power(case, res, net = false) .>= P_hyd .- 1e-8)
    P_par = parasitic_power(case, res, pump_efficiency = 0.5)
    @test P_par ≈ 2 .* max.(P_hyd, 0.0)
    f = parasitic_loss_fraction(case, res, pump_efficiency = 0.5)
    @test f ≈ integrate_timeseries(res, P_par)/produced_energy(case, res)
    @test 0 < f < 1
    @test coefficient_of_performance(case, res, pump_efficiency = 0.5) ≈ 1/f
    @test parasitic_loss_fraction(case, res, pump_efficiency = 0.5, conversion_efficiency = 0.1) ≈ 10f
    @test length(parasitic_loss_fraction(case, res, timeseries = true)) == length(res.time)
    E = produced_energy(case, res)
    @test levelized_cost_of_heat(case, res, capex = 1e6, discount_rate = 0.0) ≈ 1e6/E
    lcoh = levelized_cost_of_heat(case, res, capex = 1e6, discount_rate = 0.05)
    @test lcoh > 1e6/E
    @test levelized_cost_of_heat(case, res, capex = 1e6, discount_rate = 0.05, energy_unit = :MWh) ≈ 3.6e9*lcoh
    # QoIs as Jutul objectives give the same values
    data = QoIData(case, res)
    @test produced_energy(data) ≈ E
    for (f, kw) in [
            (produced_energy, NamedTuple()),
            (levelized_cost_of_heat, (capex = 1e6, discount_rate = 0.05, electricity_price = 1e-8)),
            (parasitic_loss_fraction, (pump_efficiency = 0.7,)),
        ]
        obj = QoIObjective(f, case; kw...)
        @test Jutul.evaluate_objective(obj, case, res.result) ≈ f(case, res; kw...) rtol = 1e-10
    end
    @test Jutul.evaluate_objective(QoIObjective(produced_energy, case, scale = 2.0), case, res.result) ≈ 2E
    obj = QoIObjective(levelized_cost_of_heat, case, res, capex = 1e6, discount_rate = 0.05)
    @test Jutul.evaluate_objective(obj, case, res.result) ≈ 1.0
end

@testset "Storage QoIs" begin
    case = btes(num_wells = 6, num_sectors = 2, num_years = 2)
    res = simulate_reservoir(case, info_level = -1)
    periods = storage_periods(case, res)
    kinds = [p.kind for p in periods]
    @test kinds == repeat([:charge, :rest, :discharge, :rest], 2)
    @test vcat([collect(p.steps) for p in periods]...) == collect(eachindex(res.time))
    P = combined_well_timeseries(case, res, :power, reference_temperature = :initial)
    @test sum(p.energy for p in periods) ≈ integrate_timeseries(res, P)
    ch = charged_heat(case, res)
    dis = discharged_heat(case, res)
    η = recovery_efficiency(case, res)
    @test length(ch) == length(dis) == length(η) == 2
    @test all(ch .> 0) && all(dis .> 0)
    @test η ≈ dis ./ ch
    @test all(0 .< η .< 1)
    @test recovery_efficiency(case, res, cumulative = true)[end] ≈ sum(dis)/sum(ch)
    # Equal rates, but charge and discharge periods differ slightly in length
    @test all(0.9 .< mass_recovery(case, res) .< 1.1)
end
