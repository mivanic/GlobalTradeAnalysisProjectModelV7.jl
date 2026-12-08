# Introduction

This package runs the standard GTAP version 7 model in levels using JuMP and NewtonJuMP.


Install:

```julia
using Pkg
Pkg.add("GlobalTradeAnalysisProjectModelV7")
Pkg.add("JuMP")
```

Useful packages:

```julia
using Pkg
Pkg.add("HeaderArrayFile")
Pkg.add("NamedArrays")
```

## Simple example

This example will use a sample data set to do a simple tariff simulation.

```julia
# Load packages
using GlobalTradeAnalysisProjectModelV7, JuMP

# Get the sample data
(; hData, hParameters, hSets) = get_sample_data()

# Construct benchmark coefficients directly and print initial residuals
mc = generate_initial_model(; hSets, hData, hParameters,
    direct_benchmark=true, report_start=true)

# Save the benchmark for comparison and build the simulation equations
calibrated_data = deepcopy(mc.data)
rebuild_model!(mc)

### TARIFF SCENARIO
# Increase the tariff power on crops shipped from MENA to the EU by 5%
mc.data["tms"]["crops", "mena", "eu"] *= 1.05

# Run the model
run_model!(mc)
is_solved_and_feasible(mc.model) || error("Tariff simulation did not converge")

## View some of the solutions:
# See change in exports to the eu
round.((mc.data["qxs"][:,:,"eu"] ./ calibrated_data["qxs"][:,:,"eu"] .-1) .* 100,digits = 2)

# See the percentage change in qpa, for example:
round.((mc.data["qpa"] ./ calibrated_data["qpa"] .-1) .* 100, digits = 2)

# Calculate EV
ev = calculate_expenditure(sets = mc.sets, data0=calibrated_data, data1=mc.data, parameters=mc.parameters)  .- calibrated_data["y"]
```

Direct initialization preserves the default simulation closure and makes no
optimizer call. In the bundled sample, some benchmark equations have small
residuals from the source flows. If your application requires a tighter benchmark,
use `generate_calibration_inputs(mc, deepcopy(mc.data))` and load its
`data_calibration` and `fixed_calibration` before running `run_model!`. Save the
original `mc.fixed` before that step and restore it before `rebuild_model!`.
Check `is_solved_and_feasible(mc.model)` before using the result.

## Solver

NewtonJuMP is the default for model solves and expenditure calculation. It
solves systems with one equation per free variable, so keep that count balanced
when modifying a closure. Use `max_iter` to control iteration limits.
NewtonJuMP uses its own convergence and bound handling. The
`constr_viol_tol` and `bound_push` keywords still configure a supplied solver
that supports those attributes. `report_start` uses `constr_viol_tol` to filter
the initial residual report.

Pass a JuMP model with your chosen optimizer as `model` to
`generate_initial_model`, `rebuild_model!`, or `calculate_expenditure` to override
the default.

## Package version 1.0

Version 1.0 supports Julia 1.10 and later. The documented workflow uses
`get_sample_data`, `generate_initial_model`, `generate_calibration_inputs`,
`rebuild_model!`, and `run_model!`. Most callers can carry over their 0.1
workflow. Use `direct_benchmark=true` to opt into direct benchmark construction.
Version 1.0 removes `calibrate` and `solve_model`. Replace `calibrate` with
`generate_calibration_inputs` followed by `run_model!`, as described above.
For simulations, replace `solve_model` with `run_model!` on a model container.

For your own data, provide lowercase GTAP header keys and labelled arrays in the
order expected by each header. For example, `vcif` is indexed by commodity,
source region, and destination region. Elasticities and endowment flags belong
in `hParameters`. In the model container, modify `mc.data` for scenario values
and `mc.fixed` for the closure. A successful `run_model!` writes the solved
values back to `mc.data`. A failed solve leaves those values at the supplied
inputs and exposes the status on `mc.model`.

## Changes to the model


Because the model container contains an actual JuMP model, it is possible to make changes to the model without rewriting it. 


### Example

Let's modify the assumption of the standard model that land supply is exogenous by replacing this assumption with a constant elasticity supply equation:

``\mbox{qe}_{\mbox{land}}=\alpha_{\mbox{land}}\times\left(\frac{\mbox{pe}_{\mbox{land}}}{\mbox{ppriv}}\right)^{\sigma_{\mbox{land}}}``

Add new variables:

```julia
reg= mc.sets["reg"]
@variables(mc.model,
    begin
        land_scale[reg]
        land_elasticity[reg]
    end
)
```

Add the equation:

```julia 
@constraints(mc.model,
    begin
        e_qo_land[r=reg], log(mc.model[:qe]["land", r]) == 
            log(land_scale[r] * 
                    (mc.model[:pe]["land",r] / 
                       mc.model[:ppriv][r]) ^ land_elasticity[r])
    end
)
```

Calibrate the new  model (let me assume that the land supply elasticity is -1):

```julia
# Calibrate the new parameters
mc.data["land_elasticity"]= -1 .* NamedArray(ones(length(reg)), reg)
```

Calculate the calibrated value of the scaling factor:

```julia 
mc.data["land_scale"] = 
  mc.data["qe"]["land",:] ./ ((mc.data["pe"]["land",:] ./ 
                mc.data["ppriv"]).^mc.data["land_elasticity"])
```

Finally,  make `qe` of land endogenous, and the new parameters exogenous:

```julia
mc.fixed["land_elasticity"]=
  NamedArray(trues(size(mc.data["land_elasticity"])), reg)
mc.fixed["land_scale"]= NamedArray(trues(size(mc.data["land_scale"])), reg)
mc.fixed["qe"]["land",:].=false
```

You can run the modified model:

```julia
run_model!(mc)
```

