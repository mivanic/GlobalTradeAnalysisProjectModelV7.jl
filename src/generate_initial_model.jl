"""
    generate_initial_model(; hSets, hData, hParameters, direct_benchmark=false, report_start=false)

Produces an initial model container based on data, parameters and sets.

### Args:
- `hSet`: a dictionary of sets
- `hData`: a dictionary of data
- `hParameters`: a dictionary of parameters
- `direct_benchmark`: construct benchmark prices, quantities, and calibration
  coefficients directly from the input data
- `report_start`: print equation residuals at the initialized benchmark

## Returns:

A model container with the following elements:
- `model`: a JuMP model initialized with the benchmark data
- `data`: a dictionary of data (variables in the model)
- `parameters`: a dictionary of parameter values
- `sets`: a dictionary of sets
- `fixed`: a dictionary of Boolean arrays defining the closure of the model (exogenous/fixed variables)
- `lower`: a dictionary of lower bounds for model variables
- `upper`: a dictionary of upper bounds for model variables

### Example:

``julia
generate_initial_model(; hSets, hData, hParameters)
``

"""
function generate_initial_model(; hSets::AbstractDict{<:AbstractString}, hData::AbstractDict{<:AbstractString},
                                hParameters::AbstractDict{<:AbstractString}, model::JuMP.Model=JuMP.Model(NewtonJuMP.Optimizer),
                                direct_benchmark::Bool=false, report_start::Bool=false)
    (; sets, parameters, data, fixed, lower, upper) =
        generate_starting_values(; hSets, hData, hParameters, direct_benchmark)
    mc = model_container_struct(model, data, parameters, sets, fixed, lower, upper)
    if direct_benchmark
        calibration = generate_calibration_inputs(mc, data)
        mc.data = calibration.data_calibration
    end
    build_model!(mc)
    initialize_model!(mc)
    report_start && report_starting_violations(mc.model, 1e-8)
    return mc
end
