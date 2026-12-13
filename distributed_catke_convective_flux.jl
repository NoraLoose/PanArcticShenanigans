# CATKE on a split grid, for Oceananigans 0.118.3 (main the same, 2026-12-13); included into
# Oceananigans.TurbulenceClosures.TKEBasedVerticalDiffusivities by panarctic.jl. To go to Oceananigans.
#
# The diffusivities κu, κc, κe are computed in the horizontal halos too (horizontally_extended_interior_kernel_parameters)
# and then only filled locally, so that the halo values are the rank's own. There they read the time-averaged surface
# buoyancy flux Jᵇ (and Jʳ) through the convective mixing length, but Jᵇ and Jʳ are updated over the interior only
# (step_closure_prognostics!, :xy) and their halos are never exchanged: they stay at zero. On the first u face east of
# a seam, the viscosity ℑx(κu) then reads a halo κu computed without convection, so where the surface cools (Jᵇ > 0)
# the surface u there differs from one GPU from the first time step on. Here Jᵇ and Jʳ are exchanged before the
# diffusivities are computed. As 0.118.3's compute_closure_fields!, with that exchange added.

function TurbulenceClosures.compute_closure_fields!(closure_fields, closure::FlavorOfCATKE, model; parameters = :xyz)
    fill_halo_regions!((closure_fields.Jᵇ, closure_fields.Jʳ))
    launch!(model.architecture, model.grid, parameters,
            compute_CATKE_closure_fields!,
            closure_fields, model.grid, closure, model.velocities, buoyancy_tracers(model), buoyancy_force(model))
    return nothing
end
