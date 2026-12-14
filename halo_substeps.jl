# [test] halo_substeps = true (with halo_steps): Oceananigans 0.118.3's split-explicit RK substep, unchanged except for
# hooks that save every stored field (halos_test.jl) at points inside each stage of the first time step, to find the
# first point where 1 and 2 GPUs differ. Included into Oceananigans.Models.HydrostaticFreeSurfaceModels by halos_test.jl.

substep_hook(model, label) = (isdefined(Main, :save_substep) && Base.invokelatest(Main.save_substep, model, label); nothing)

function TimeSteppers.rk_substep!(model, free_surface, grid, Δτ, callbacks)
    substep_hook(model, "start")
    @apply_regionally begin
        update_transport_velocities!(model.transport_velocities, model.velocities, free_surface)

        compute_momentum_flux_bcs!(model)
        rk_substep_velocities!(model.velocities, model, Δτ)
        mask_immersed_horizontal_velocities!(model.velocities)
    end
    substep_hook(model, "velocities")

    # Advance the free surface with the change the column actually underwent, boundary drain included
    compute_free_surface_tendency!(grid, model, free_surface, Δτ)
    step_free_surface!(free_surface, model, model.timestepper, Δτ)
    substep_hook(model, "free surface")

    @apply_regionally compute_transport_velocities!(model, free_surface)
    substep_hook(model, "transport velocities")

    u, v, _ = model.velocities
    fill_halo_regions!((u, v), model.clock, fields(model); async=true)

    @apply_regionally compute_tracer_tendencies!(model)
    execute_tracer_tendency_callbacks!(model, callbacks)

    @apply_regionally begin
        # The barotropic correction integrates over the column, so it must follow the grid update
        rk_substep_grid!(grid, model, model.vertical_coordinate, Δτ)

        correct_barotropic_mode!(model, Δτ)

        # Open boundaries see the corrected velocity, which the interior keeps
        step_boundary_conditions!((u, v), model.clock, fields(model), Δτ)

        # Bring the radiated boundary columns back onto the barotropic transport
        correct_radiating_boundary_columns!(model, free_surface)
        substep_hook(model, "barotropic correction and open sides")
        rk_substep_tracers!(model.tracers, model, Δτ)
    end
    substep_hook(model, "tracers")

    return nothing
end
