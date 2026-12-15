"""
    run_model!(model_container; max_iter=50, constr_viol_tol=1e-8, bound_push=1e-15, report_start=false)

Runs the model (model_container.model) by executing these steps: (1) set all starting 
values to those found in the data (model_container.data), (2) fix all variables that
are specified as exogenous (model_container.fixed), (3) solve the model, (4) load all
variable values to the data (model_container.data)

### Args:
- `model_container`: model container

### Optional args:
- `max_iter`: maximum number of iterations
- `constr_viol_tol`: threshold for reporting initial residuals and a solver
  tolerance for optimizers that accept this option
- `bound_push`: initial distance from bounds for optimizers that accept this option
- `report_start`: print the maximum initial violation per equation family and the worst variable bound violation

"""
function run_model!(model_container::model_container_struct; max_iter=50, constr_viol_tol=1e-8, bound_push=1e-15, report_start=false)

    # initialize the model
    initialize_model!(model_container)
    report_start && report_starting_violations(model_container.model, constr_viol_tol)

    solve_model!(model_container; max_iter=max_iter, constr_viol_tol=constr_viol_tol, bound_push=bound_push)

    if is_solved_and_feasible(model_container.model)
        extract_model!(model_container)
    end
    return nothing

end

function report_starting_violations(model, tolerance)
    point = Dict{VariableRef,Float64}()
    invalid = String[]
    for v in all_variables(model)
        value = is_fixed(v) ? fix_value(v) : start_value(v)
        if isnothing(value) || !isfinite(value)
            push!(invalid, JuMP.name(v))
        else
            point[v] = value
        end
    end
    if !isempty(invalid)
        println("Missing or nonfinite starts for ", length(invalid), " variables, including ",
                join(first(invalid, min(5, length(invalid))), ", "))
    end
    violations = primal_feasibility_report(model, point; atol=tolerance, skip_missing=!isempty(invalid))
    maxima = Dict{String,Float64}()
    for (constraint, residual) in violations
        label = if constraint_object(constraint).func isa VariableRef
            "variable bounds"
        else
            name = JuMP.name(constraint)
            isempty(name) ? "unnamed equations" : first(split(name, '['; limit=2))
        end
        maxima[label] = max(get(maxima, label, 0.0), residual)
    end
    for (label, residual) in sort!(collect(maxima); by=last, rev=true)
        println("Initial violation in ", label, " = ", residual)
    end
    isempty(maxima) && isempty(invalid) &&
        println("Initial point satisfies the feasibility tolerance of ", tolerance)
    return nothing
end
