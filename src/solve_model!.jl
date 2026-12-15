"""
    solve_model!(model_container; max_iter, constr_viol_tol, bound_push)
"""
function solve_model!(model_container::model_container_struct; max_iter, constr_viol_tol, bound_push)

    set_solver_options!(model_container.model; max_iter, constr_viol_tol, bound_push)

    # Solve the model
    optimize!(model_container.model)

    if !is_solved_and_feasible(model_container.model)
        printstyled("Solve failed with status ", termination_status(model_container.model),
                    ": ", raw_status(model_container.model), "\n"; color=:yellow)
    end
end

function set_solver_options!(model; max_iter, constr_viol_tol, bound_push)
    set_attribute(model, "max_iter", max_iter)
    if solver_name(model) != "NewtonJuMP"
        set_attribute(model, "constr_viol_tol", constr_viol_tol)
        set_attribute(model, "bound_push", bound_push)
    end
    return nothing
end
