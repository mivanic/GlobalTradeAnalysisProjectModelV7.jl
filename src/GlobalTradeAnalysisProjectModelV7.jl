module GlobalTradeAnalysisProjectModelV7

export generate_starting_values, get_sample_data, calculate_ev, calculate_expenditure, calculate_gdp, aggregate_data, aggregate_data_legacy, model_container_struct, build_model!, initialize_model!, extract_model!, solve_model!, generate_calibration_inputs, generate_initial_model, run_model!, rebuild_model!

using NamedArrays, NewtonJuMP, JuMP, JLD2, PrecompileTools
import ComputableGeneralEquilibriumHelpers: cde

function ces(y, p, α, σ, γ, c)
   if σ == 1
      y / (γ * prod((α ./ p) .^ α)) * (α ./ p)
   elseif σ == 0
      y .* α ./ γ
   elseif σ > 0
      α = Vector(α)
      toRet = Vector((y / γ) .* ((α .* γ .* c) ./ (p)) .^ σ)
      toRet[α.==0] .= 0
      return (toRet)
   else
      σ_adj = fill(σ, length(p))
      σ_adj[Vector(α).==0] .= 1
      toret = (y / γ) .* ((α .* γ .* c) ./ (p)) .^ σ_adj
      return (toret)
   end
end

# function ces(y, p, α, σ, γ, ex)
#    if σ == 1
#       y / (γ * prod((α ./ p) .^ α)) * (α ./ p)
#    elseif σ == 0
#       y .* α ./ γ
#    elseif σ > 0
#       α = Vector(α)
#       c = 1 / γ * sum((α .^ σ) .* (p .^ (1.0 - σ)))^(1.0 / (1.0 - σ))
#       toRet = Vector((y / γ) .* ((α .* γ .* c) ./ (p)) .^ σ)
#       toRet[α.==0] .= 0
#       return (toRet)
#    else
#       σ_adj = fill(σ, length(p))
#       σ_adj[Vector(α).==0] .= 1
#       c = 1 / γ * sum((α .^ σ_adj) .* (p .^ (1 - σ)))^(1 / (1 - σ))
#       toret = (y / γ) .* ((α .* γ .* c) ./ (p)) .^ σ_adj
#       return (toret)
#    end
# end

"""
    mutable struct model_container_struct
        
A container of all data for a model
"""
mutable struct model_container_struct
    model::JuMP.Model
    data::Dict{String,Any}
    parameters::Dict{String,Any}
    sets::Dict{String,Vector{String}}
    fixed::Dict{String,Any}
    lower::Dict{String,Float64}
    upper::Dict{String,Float64}
end

# Numeric inputs become Float64 (HAR files hold Float32), so every data source
# runs the same precompiled code and sums keep full precision; labels pass through.
as_float64(x::AbstractArray{<:Real}) = Float64.(x)
as_float64(x::Real) = Float64(x)
as_float64(x) = x
as_float64(d::AbstractDict{<:AbstractString}) = Dict{String,Any}(k => as_float64(v) for (k, v) in d)

include("./helpers/aggComb.jl")
include("./helpers/agg.jl")

include("./helpers/prepare_sets.jl")
include("./helpers/prepare_parameters.jl")
include("./helpers/prepare_initial_values.jl")
include("./helpers/prepare_taxes.jl")
include("./helpers/prepare_quantities.jl")
include("./helpers/prepare_initial_calibrated_parameters.jl")

# The main model function
include("./calculate_ev.jl")
include("./calculate_expenditure.jl")
include("./calculate_gdp.jl")

# Function that aggregates data on the assumption that the standard GTAP data are provided (based on headers)
include("./aggregate_data.jl")
include("./aggregate_data_legacy.jl")

# Function that calculates starting values for data and parameters
include("./generate_starting_values.jl")

# Get sample data
include("./get_sample_data.jl")


include("./build_model!.jl")
include("./rebuild_model!.jl")
include("./extract_model!.jl")
include("./initialize_model!.jl")
include("./solve_model!.jl")

include("run_model!.jl")
include("generate_initial_model.jl")
include("generate_calibration_inputs.jl")

# Compile the documented workflow (build, calibrate, rebuild, simulate) into the package image
@setup_workload begin
   (; hData, hParameters, hSets) = get_sample_data()
   @compile_workload begin
      redirect_stdout(devnull) do
         identity_map(labels) = NamedArray(copy(labels), (labels,))
         aggregate_data(; hData, hParameters, hSets, comMap=identity_map(hSets["comm"]),
                        regMap=identity_map(hSets["reg"]), endMap=identity_map(hSets["endw"]))
         mc = generate_initial_model(; hSets, hData, hParameters, direct_benchmark=true)
         default_closure = mc.fixed
         calibration = generate_calibration_inputs(mc, deepcopy(mc.data))
         mc.data = calibration.data_calibration
         mc.fixed = calibration.fixed_calibration
         run_model!(mc)
         rebuild_model!(mc)
         mc.fixed = default_closure
         run_model!(mc)
      end
   end
end
end
