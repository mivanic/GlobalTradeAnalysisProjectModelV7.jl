"""
    rebuild_model(mc; calibration = false)

Rebuilds the model, typically to create a slimmer model without calibration equations

### Args:
- `mc`: model container
- `calibration`: include calibration equations

## Returns:

An updated model container

### Example:

``julia
rebuild_model!(mc)
``

"""
function rebuild_model!(mc::model_container_struct; model::JuMP.Model=JuMP.Model(NewtonJuMP.Optimizer), calibration=false, tfun=log)
    mc.model = model
    build_model!(mc; calibration = calibration, tfun = tfun)
    return mc
end
