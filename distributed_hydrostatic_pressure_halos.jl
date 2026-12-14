# The hydrostatic pressure's vertical halos in the horizontal halo columns, for Oceananigans 0.118.3 (main the same,
# 2026-12-14). Included into Oceananigans.Models.NonhydrostaticModels by panarctic.jl, whose names it uses; to go to
# Oceananigans.
#
# pHY′ is integrated over the horizontal halos too (surface_kernel_parameters, buffer_surface_kernel_parameters), and its
# halos are then filled locally only. The local fill of the bottom and top halos covers the interior columns (fill_halo_size
# is (Nx, Ny) for BottomAndTop), so in the halo columns pHY′[i, j, 0] and pHY′[i, j, Nz+1] are never set and stay 0. On
# one GPU nothing reads them. On a split grid with z-star, the u pressure gradient at the first face east of a seam
# (∂xᶠᶜᶜ on a mutable grid, chain-rule term ℑxzᶠᵃᶜ(∂zᶜᶜᶠ pHY′)) reads pHY′ at (0, j, 0) for k = 1: in the full-depth
# seam columns (rows 39–49 of the 100 km smoke test) the bottom u tendency then differs from one GPU from step 0 on.
# (The top, k = Nz + 1, is read the same way, with a much smaller error.)
#
# As 0.118.3's _update_hydrostatic_pressure!, plus the first halo below the bottom and above the top of every column the
# kernel computes, set as pHY′'s default (flux) boundary condition fills them: a copy of the nearest interior value.
# Interior columns get the values the fill gives them anyway, so one GPU is unchanged.

@kernel function _update_hydrostatic_pressure!(pHY′, grid, buoyancy, C)
    i, j = @index(Global, NTuple)

    pᵏ = - z_dot_g_bᶜᶜᶜ(i, j, grid.Nz, grid, buoyancy, C) * Δzᶜᶜᶜ(i, j, grid.Nz, grid) / 2
    @inbounds pHY′[i, j, grid.Nz] = pᵏ
    @inbounds pHY′[i, j, grid.Nz+1] = pᵏ   # added: top halo

    for k in grid.Nz-1 : -1 : 1
        pᵏ -= z_dot_g_bᶜᶜᶠ(i, j, k+1, grid, buoyancy, C) * Δzᶜᶜᶠ(i, j, k+1, grid)
        @inbounds pHY′[i, j, k] = pᵏ
    end

    @inbounds pHY′[i, j, 0] = pᵏ           # added: bottom halo
end
