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
    hParameters["esbg"]["eu"] = 0.5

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
    active_gov = isfinite.(mc.data["qga"][:, "eu"])
    gov_prices = mc.data["pga"][active_gov, "eu"]
    gov_quantities = mc.data["qga"][active_gov, "eu"]
    gov_weights = mc.data["α_qga"][active_gov, "eu"]
    expected_spending = sqrt.(gov_weights .* gov_prices)
    @test gov_prices .* gov_quantities ./ mc.data["yg"]["eu"] ≈
          expected_spending ./ sum(expected_spending)

    commodity, _, destination = route
    point = Dict(v => value(v) for v in all_variables(mc.model))
    shocked_point = copy(point)
    uniform_tariff = mc.model[:tm][commodity, destination]
    shocked_point[uniform_tariff] *= 1.05
    additional_revenue = 0.0
    for source in mc.sets["reg"]
        import_price = mc.model[:pmds][commodity, source, destination]
        is_valid(mc.model, import_price) || continue
        shocked_point[import_price] *= 1.05
        shipment = mc.model[:qxs][commodity, source, destination]
        additional_revenue += point[shipment] * (shocked_point[import_price] - point[import_price])
    end
    income_equation = constraint_object(mc.model[:e_y][destination]).func
    initial_residual = value(v -> point[v], income_equation)
    shocked_residual = value(v -> shocked_point[v], income_equation)
    @test additional_revenue > 0
    @test initial_residual - shocked_residual ≈ log1p(additional_revenue / mc.data["y"][destination]) atol=1e-8

    mc.data["tm"][commodity, destination] = shocked_point[uniform_tariff]
    run_model!(mc)
    @test is_solved_and_feasible(mc.model)
end
