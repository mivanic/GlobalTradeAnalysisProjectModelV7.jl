using GlobalTradeAnalysisProjectModelV7
using JuMP
using NamedArrays
using Test

@testset "Aggregated trade cleanup" begin
    (; hData, hParameters, hSets) = get_sample_data()
    identity_map(labels) = NamedArray(copy(labels), (labels,))
    comMap = identity_map(hSets["comm"])
    regMap = identity_map(hSets["reg"])
    endMap = identity_map(hSets["endw"])
    route = ("crops", "mena", "eu")
    trade_keys = ("vcif", "vxsb", "vmsb", "vfob")
    for key in trade_keys
        hData[key][route...] = 1.23456789
    end
    hData["vcif"][route...] = 0.0000004
    hData["vtwr"][:, route...] .= 0.123456789

    for aggregate in (aggregate_data, aggregate_data_legacy)
        args = (; hData, hParameters, hSets, comMap, regMap, endMap)
        rounded = aggregate(; args...).hData
        precise = aggregate(; args..., digits=8).hData
        @test all(key -> iszero(rounded[key][route...]), trade_keys)
        @test all(iszero, rounded["vtwr"][:, route...])
        @test precise["vcif"][route...] == 0.0000004
        @test precise["vxsb"][route...] == 1.23456789
        @test all(==(0.12345679), precise["vtwr"][:, route...])
    end
    @test hData["vcif"][route...] == 0.0000004
end

@testset "GTAP benchmark and tariff simulation" begin
    (; hSets, hData, hParameters) = get_sample_data()
    @test isfinite(sum(hParameters["eflg"][:, "sluggish"]))

    mc = generate_initial_model(; hSets, hData, hParameters, direct_benchmark=true)
    @test solver_name(mc.model) == "NewtonJuMP"
    @test termination_status(mc.model) == MOI.OPTIMIZE_NOT_CALLED
    @test is_fixed(mc.model[:pfactwld])
    @test !any(is_fixed, mc.model[:ppa])
    point = Dict(v => (is_fixed(v) ? fix_value(v) : start_value(v)::Float64)
                 for v in all_variables(mc.model))
    @test all(isfinite, values(point))
    # The source flows have small accounting discrepancies before solving.
    @test isempty(primal_feasibility_report(mc.model, point; atol=2e-5))

    baseline = deepcopy(mc.data)
    default_closure = mc.fixed
    calibration = generate_calibration_inputs(mc, baseline)
    @test !calibration.fixed_calibration["pfactwld"]
    mc.data = calibration.data_calibration
    mc.fixed = calibration.fixed_calibration
    run_model!(mc)
    @test is_solved_and_feasible(mc.model)
    mc.data = deepcopy(baseline)
    mc.fixed = default_closure

    route = ("crops", "mena", "eu")
    benchmark_trade = mc.data["qxs"][route...]
    benchmark_tariff = mc.data["tms"][route...]
    @test benchmark_trade > 0
    rebuild_model!(mc)
    @test solver_name(mc.model) == "NewtonJuMP"
    mc.data["tms"][route...] = 1.05 * benchmark_tariff
    run_model!(mc)

    @test is_solved_and_feasible(mc.model)
    @test mc.data["tms"][route...] ≈ 1.05 * benchmark_tariff
    @test mc.data["pfactwld"] ≈ baseline["pfactwld"]
    @test 0 < mc.data["qxs"][route...] < benchmark_trade
    @test mc.data["pmds"][route...] ≈
          mc.data["pcif"][route...] * mc.data["tm"][route[1], route[3]] * mc.data["tms"][route...]
    expenditure = calculate_expenditure(; sets=mc.sets, data0=baseline, data1=mc.data, parameters=mc.parameters)
    @test all(x -> isfinite(x) && x > 0, expenditure)
end
