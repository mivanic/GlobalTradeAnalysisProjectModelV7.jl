using GlobalTradeAnalysisProjectModelV7
using JuMP
using Test

@testset "GTAP benchmark and tariff simulation" begin
    (; hSets, hData, hParameters) = get_sample_data()
    @test isfinite(sum(hParameters["eflg"][:, "sluggish"]))

    mc = generate_initial_model(; hSets, hData, hParameters, direct_benchmark=true)
    @test termination_status(mc.model) == MOI.OPTIMIZE_NOT_CALLED
    point = Dict(v => (is_fixed(v) ? fix_value(v) : start_value(v)::Float64)
                 for v in all_variables(mc.model))
    @test all(isfinite, values(point))
    # The source flows have small accounting discrepancies before solving.
    @test isempty(primal_feasibility_report(mc.model, point; atol=2e-5))

    route = ("crops", "mena", "eu")
    benchmark_trade = mc.data["qxs"][route...]
    benchmark_tariff = mc.data["tms"][route...]
    @test benchmark_trade > 0
    rebuild_model!(mc)
    mc.data["tms"][route...] = 1.05 * benchmark_tariff
    run_model!(mc)

    @test is_solved_and_feasible(mc.model)
    @test mc.data["tms"][route...] ≈ 1.05 * benchmark_tariff
    @test 0 < mc.data["qxs"][route...] < benchmark_trade
    @test mc.data["pmds"][route...] ≈
          mc.data["pcif"][route...] * mc.data["tm"][route[1], route[3]] * mc.data["tms"][route...]
end
