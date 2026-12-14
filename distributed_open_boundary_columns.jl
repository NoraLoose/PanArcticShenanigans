# The radiating open-boundary columns on a split grid, for Oceananigans 0.118.3. Included into
# Oceananigans.Models.HydrostaticFreeSurfaceModels (setup.jl), whose names it uses; to go to Oceananigans.
#
# After each step (and RK stage) the radiation schemes step the boundary-normal velocity on the open sides over the
# rank's columns and its halo along the side, then `radiating_boundary_split_explicit_corrector!` projects those boundary
# columns onto the barotropic transport, over the rank's own columns only. The halo copies stay stepped but uncorrected,
# and the next step reads them at the seam: 1 and 2 ranks then differ where the seam meets an open side
# (mwe_oblique_radiation_split.jl on oceananigans-hpc's temp branch reproduces it with Oceananigans alone). Exchanging the
# u and v halos after the correction gives the halos the owners' corrected columns: the MWE then agrees bit for bit
# (SRK3, z-star) or to round-off (QAB2). Done on one GPU too: the fill also rewrites the halos below the bottom
# (k = 0), above the top and beyond the open sides, and doing it on split grids only made 1 and 2 GPUs differ there
# (2026-12-13: u at k = 0 in the full-depth seam columns, j ≈ 41, v above the top on the open sides).


function correct_radiating_boundary_columns!(model, free_surface::SplitExplicitFreeSurface)
    u, v, _ = model.velocities
    radiating_boundary_split_explicit_corrector!(u, v, free_surface)
    fill_halo_regions!((u, v), model.clock, fields(model))
    return nothing
end
