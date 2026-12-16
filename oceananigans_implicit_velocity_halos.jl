# CliMA/Oceananigans.jl#6182 (Enrique Curchitser, open), ported to Oceananigans 0.118.3: remove this file and its include
# in panarctic.jl once a release with #6182 reaches PanArctic.
#
# The implicit coefficient of the bottom drag on one velocity component reads the other component next to the column
# (NumericalEarth's semi-implicit quadratic drag, spᶠᶜᶜ / spᶜᶠᶜ). Both components are stepped explicitly before either is
# stepped implicitly, so at a rank edge that read comes from a halo still holding the value before the explicit step,
# while on one GPU the interior next to it already holds the value after it (2026-12-15, halosN: G.u, G.v agree to
# round-off at step 102, but u at (35, 14, 15) and v at (34, 14, 13), the bottom cells of those columns, differ by 1.5e-6).
# #6182 fills v's periodic and communicated halos before u's implicit step, and u's before v's, with a new
# only_connected_halos option of fill_halo_regions!. Here the same halos are filled through a copy of the velocity field
# whose boundary conditions keep only the communicated and periodic sides, so that fill_halo_regions! is not redefined.
# On one GPU (no such sides here) nothing is filled.

@eval Oceananigans.Models.HydrostaticFreeSurfaceModels begin
    function fill_halos_read_by_implicit_step!(velocity, velocities)
        needs_implicit = $(Oceananigans.BoundaryConditions.needs_implicit_solver)(velocities.u.boundary_conditions) |
                         $(Oceananigans.BoundaryConditions.needs_implicit_solver)(velocities.v.boundary_conditions)
        needs_implicit || return nothing
        bcs = velocity.boundary_conditions
        connected(bc) = bc isa Union{$(Oceananigans.BoundaryConditions.PBC), $(Oceananigans.BoundaryConditions.DCBC)} ? bc : nothing
        connected_bcs = $(Oceananigans.BoundaryConditions.FieldBoundaryConditions)(connected(bcs.west), connected(bcs.east),
                                                                                    connected(bcs.south), connected(bcs.north),
                                                                                    nothing, nothing, nothing)
        LX, LY, LZ = $(Oceananigans.Fields.location)(velocity)
        connected_velocity = $(Oceananigans.Fields.Field){LX, LY, LZ}(velocity.grid, velocity.data, connected_bcs, velocity.indices,
                                                                       velocity.operand, velocity.status, velocity.communication_buffers)
        $(Oceananigans.BoundaryConditions.fill_halo_regions!)(connected_velocity)
        return nothing
    end

    function rk_substep_velocities!(velocities, model, Δt)
        rk_substep_velocity!(velocities, model, Δt, Val(:u))
        rk_substep_velocity!(velocities, model, Δt, Val(:v))

        ηⁿ = get(model.timestepper.Ψ⁻, :η, nothing)
        add_barotropic_acceleration!(velocities, model.grid, model.free_surface, ηⁿ, Δt)
        fill_halos_read_by_implicit_step!(velocities.v, velocities)   # added (#6182)
        implicit_substep_velocity!(model, Δt, Val(:u))
        fill_halos_read_by_implicit_step!(velocities.u, velocities)   # added (#6182)
        implicit_substep_velocity!(model, Δt, Val(:v))
        add_barotropic_acceleration!(velocities, model.grid, model.free_surface, ηⁿ, -Δt)

        return nothing
    end
end
