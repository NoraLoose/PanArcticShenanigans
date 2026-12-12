# The sea-ice dynamics (EVP) on a split grid, for ClimaSeaIce 0.7.4; included into ClimaSeaIce.SeaIceDynamics by
# panarctic.jl. To go to ClimaSeaIce.
#
# On a split grid ClimaSeaIce widens the halos of the ice velocities to 2 × substeps + 3 cells (303 for 150 substeps)
# and steps them locally between exchanges, once per time step. Compared with one GPU, the ice velocities then differ
# by ~7 % at the seams after one time step (and the concentration on the open sides); with 2 substeps (no widening)
# they agree to round-off. Here the halos keep the ocean's width and are exchanged after every substep instead, as
# on one GPU the neighbouring cells are simply there: two exchanges of a 2D field per substep.

maybe_extended_grid(solver::SplitExplicitSolver, grid::DistributedGrid) = grid

# As ClimaSeaIce 0.7.4's, with the halos exchanged (not only filled locally) after every substep
function time_step_momentum!(model, dynamics::SplitExplicitMomentumEquation, Δt)

    grid = model.velocities.u.grid
    arch = architecture(grid)

    # Unwrap variables
    rheology      = dynamics.rheology
    u, v          = model.velocities
    free_drift    = dynamics.free_drift
    clock         = model.clock
    coriolis      = dynamics.coriolis
    massmin       = dynamics.minimum_mass
    ℵmin          = dynamics.minimum_concentration
    u_forcing     = model.forcing.u
    v_forcing     = model.forcing.v
    Gu            = model.timestepper.Gⁿ.u
    Gv            = model.timestepper.Gⁿ.v
    u_immersed_bc = u.boundary_conditions.immersed
    v_immersed_bc = v.boundary_conditions.immersed
    top_stress    = dynamics.external_momentum_stresses.top
    basal_stress  = dynamics.basal_stress
    bottom_stress = dynamics.external_momentum_stresses.bottom
    model_fields  = merge(dynamics.auxiliaries.fields, model.velocities,
                       (; h = model.ice_thickness,
                          ℵ = model.ice_concentration,
                          ρ = model.sea_ice_density,
                          free_surface = dynamics.free_surface))

    reset_velocities!(u, v, model.timestepper)
    initialize_rheology!(model, dynamics.rheology)

    # Refresh the externally-provided stresses / velocities and fill their (extended) halos once per time step.
    update_external_stress!(top_stress, grid)
    update_external_stress!(bottom_stress, grid)
    update_free_surface!(dynamics.free_surface)

    params = dynamics.solver.kernel_parameters

    u_velocity_kernel!, _ = configure_kernel(arch, grid, params, _u_velocity_step!)
    v_velocity_kernel!, _ = configure_kernel(arch, grid, params, _v_velocity_step!)

    substeps = dynamics.solver.substeps

    u_args = (u, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis, massmin, ℵmin, u_immersed_bc, top_stress, bottom_stress, basal_stress, u_forcing)
    v_args = (v, grid, Δt, substeps, rheology, model_fields, free_drift, clock, coriolis, massmin, ℵmin, v_immersed_bc, top_stress, bottom_stress, basal_stress, v_forcing)

    u_fill_halo_args = fill_halo_arguments(u, grid, clock, fields(model))
    v_fill_halo_args = fill_halo_arguments(v, grid, clock, fields(model))
    stresses_args    = (model_fields, grid, rheology, Δt, u_immersed_bc, v_immersed_bc)

    GC.@preserve v_args u_args u_fill_halo_args v_fill_halo_args stresses_args begin
        # We need to timestep ~150 substeps, which means
        # launching ~1000 very small kernels: we are limited by
        # latency of argument conversion to GPU-compatible values.
        # To alleviate this penalty we convert first and then we substep!
        converted_u_args = convert_to_device(arch, u_args)
        converted_v_args = convert_to_device(arch, v_args)

        # Do not convert args for fill halo regions if we are in a distributed scenario
        # (We need to know that we are passing a `DistributedGrid`)
        if arch isa Distributed
            converted_u_halo = u_fill_halo_args
            converted_v_halo = v_fill_halo_args
        else
            converted_u_halo = convert_to_device(arch, u_fill_halo_args)
            converted_v_halo = convert_to_device(arch, v_fill_halo_args)
        end

        converted_stresses_args = convert_to_device(arch, stresses_args)

        fill_halo_regions!(converted_u_halo...)
        fill_halo_regions!(converted_v_halo...)

        for substep in 1 : substeps
            # Compute stresses! depending on the particular rheology implementation
            compute_stresses!(dynamics, converted_stresses_args...)

            # Alternating leap-frog.
            if iseven(substep)
                u_velocity_kernel!(converted_u_args...)
                fill_halo_regions!(converted_u_halo...)
                v_velocity_kernel!(converted_v_args...)
                fill_halo_regions!(converted_v_halo...)
            else
                v_velocity_kernel!(converted_v_args...)
                fill_halo_regions!(converted_v_halo...)
                u_velocity_kernel!(converted_u_args...)
                fill_halo_regions!(converted_u_halo...)
            end
        end
    end

    finalize_rheology!(model_fields, rheology)

    return nothing
end
