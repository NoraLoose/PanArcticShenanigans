# The ocean's surface momentum flux at the seams of a split grid, for NumericalEarth; included into NumericalEarth.Oceans
# by panarctic.jl. To go to NumericalEarth.
#
# The atmosphere–ocean stress is computed at cell centres, over each rank's own cells, and interpolated onto the
# velocity faces when the ocean's net fluxes are assembled. The face on a seam then reads the centre across it, in the
# halo, which is never filled: after one time step the surface u at the seam differed by ~1e-3 m/s from one GPU. On one
# GPU the faces at the domain's edges are walls, where the halo does not matter. Here the halos of the stress are
# exchanged first.

using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.DistributedComputations: DistributedGrid

function update_net_ocean_fluxes!(coupled_model, ocean_model, grid::DistributedGrid)
    fluxes = atmos_ocean_flux(coupled_model)
    for name in (:x_momentum, :y_momentum)
        hasproperty(fluxes, name) || continue
        τ = getproperty(fluxes, name)
        τ isa Field && fill_halo_regions!(τ)
    end
    return invoke(update_net_ocean_fluxes!, Tuple{Any, Any, Any}, coupled_model, ocean_model, grid)
end
