# The hydrostatic pressure's halos after the buffer recompute on a split grid, for Oceananigans 0.118.3 (main the same,
# 2026-12-14). Included into Oceananigans.Models.HydrostaticFreeSurfaceModels by panarctic.jl, whose names it uses; to go
# to Oceananigans, with distributed_hydrostatic_pressure_halos.jl.
#
# update_state! computes pHY′ and fills its local halos; then, on an asynchronous split grid, the momentum buffer
# recompute integrates pHY′ again over the buffer strips (buffer_surface_kernel_parameters), whose y range includes the
# y halos, and does not fill the halos again. In the seam columns the halo rows beyond the south and north sides then hold
# the integral of the halo tracers instead of the boundary condition's copy that one GPU has (2026-12-14: pHY′ at j = 0
# and 69, global columns 29–40; G.v at the open-side faces (34–35, 1, k) differs by up to 8e-3 at step 0). As 0.118.3's
# complete_communication_and_compute_momentum_buffer!, with the local halos of pHY′ filled again after the recompute.

function complete_communication_and_compute_momentum_buffer!(model::HydrostaticFreeSurfaceModel, ::DistributedGrid, ::AsynchronousDistributed)
    grid = model.grid
    arch = architecture(grid)

    for tracer in model.tracers
        synchronize_communication!(tracer)
    end

    surface_params = buffer_surface_kernel_parameters(grid, arch)
    volume_params  = buffer_volume_kernel_parameters(grid, arch)

    κ_params = buffer_κ_kernel_parameters(grid, model.closure, arch)

    compute_buoyancy_gradients!(model.buoyancy, grid, model.tracers, parameters = volume_params)
    update_hydrostatic_pressure!(model.pressure.pHY′, arch, grid, model.buoyancy, model.tracers; parameters = surface_params)
    fill_halo_regions!(model.pressure.pHY′; only_local_halos=true)   # added
    compute_closure_fields!(model.closure_fields, model.closure, model; parameters = κ_params)

    fill_halo_regions!(model.closure_fields; only_local_halos=true)

    @apply_regionally compute_momentum_buffer_contributions!(grid, arch, model)

    return nothing
end
