# Ice volume carried across the edges of the regions of regions.jl, from the model's saved daily means of h, ℵ, uᵢ, vᵢ
# (analysis/sea_ice_regional_budget.jl). With the change of each region's volume, the rest is the thermodynamic term:
#
#   ΔV(region) = transport in across its edges + thermodynamics (growth − melt, and anything else that is not transport)
#
# The volume flux through a face between two ocean columns is u Δℓ (hℵ), u the ice velocity normal to the face (the
# grid's own directions; the faces of the saved velocities), Δℓ the face's length and hℵ the ice volume per unit area of
# the column upstream ("upwind") or the mean of the two columns ("centred"). Only faces between two columns are used:
# faces on the bathymetry carry nothing, and the domain's edges are not between two regions (the run's own budget,
# sea_ice_volume_budget.csv, has the transport through the open sides; it was 0 in the Sep–Oct 2005 runs).
#
# From daily means, the flux misses the part carried by the variations within a day (the covariance of u and hℵ, e.g.
# inertial oscillations at the ice edge); the remapping of the model is upwind-like. The upwind and centred fluxes bound
# what the choice of the face value does.

@isdefined(region_index) || include("diagnostic_files.jl")

using Oceananigans.Grids: immersed_peripheral_node, immersed_inactive_node, topology
using Oceananigans.Operators: Δyᶠᶜᶜ, Δxᶜᶠᶜ

@inline sea_ice_open_face(i, j, k, grid, ℓx, ℓy, ℓz) =
    !immersed_peripheral_node(i, j, k, grid, ℓx, ℓy, ℓz) & !immersed_inactive_node(i, j, k, grid, ℓx, ℓy, ℓz)

"""
    sea_ice_budget_faces(grid)

The lengths (m) of the x- and y-faces between neighbouring columns of `grid`, at the surface, 0 where a face is closed.
`Δy[p, j]` belongs to the x-face `i = x_faces[p]` between columns (i-1, j) and (i, j) (on a grid periodic in x, face 1
is between columns Nx and 1); `Δx[i, j-1]` to the y-face between (i, j-1) and (i, j), j = 2:Ny.
"""
function sea_ice_budget_faces(grid)
    grid = on_architecture(CPU(), grid)
    Nx, Ny, Nz = size(grid)
    x_faces = topology(grid, 1) === Periodic ? (1:Nx) : (2:Nx)
    Δy = [sea_ice_open_face(i, j, Nz, grid, Face(), Center(), Center()) ? Δyᶠᶜᶜ(i, j, Nz, grid) : 0.0
          for i in x_faces, j in 1:Ny]
    Δx = [sea_ice_open_face(i, j, Nz, grid, Center(), Face(), Center()) ? Δxᶜᶠᶜ(i, j, Nz, grid) : 0.0
          for i in 1:Nx, j in 2:Ny]
    return (; Δy = Float64.(Δy), Δx = Float64.(Δx), x_faces)
end

# The faces of a saved face field (u on x-faces: dim = 1, (Nx+1) × Ny; v on y-faces: dim = 2, Nx × (Ny+1)), with or
# without halos; not-a-number → 0
function sea_ice_saved_faces(a, Nx, Ny, dim)
    a = ndims(a) == 3 ? a[:, :, 1] : a
    hx, hy = (size(a, 1) - Nx) ÷ 2, (size(a, 2) - Ny) ÷ 2
    Fx, Fy = dim == 1 ? (Nx + 1, Ny) : (Nx, Ny + 1)
    (size(a, 1) ≥ hx + Fx && size(a, 2) ≥ hy + Fy) ||
        error("A saved ice velocity of size $(size(a)) does not have the $Fx × $Fy faces of a $Nx × $Ny grid")
    f = Float64.(a[hx+1:hx+Fx, hy+1:hy+Fy])
    f[.!isfinite.(f)] .= 0
    return f
end

# The ice volume per unit area hℵ (m) of each column: ℵ clamped to [0, 1], h ≥ 0, not-a-number → 0 (as sea_ice_statistics)
function sea_ice_volume_per_area(ℵ, h)
    number(x) = isfinite(x) ? Float64(x) : 0.0
    return clamp.(number.(ℵ), 0, 1) .* max.(number.(h), 0)
end

"""
    sea_ice_region_inflow(q, u, v, faces, region, R)

The ice volume carried into each of the `R` regions across its edges (m³/s), upwind and centred: `q` = hℵ at the
columns (Nx × Ny), `u`, `v` the ice velocity on the faces (`u[i, j]` on the x-face west of column i, `v[i, j]` on the y-face south of
it: sea_ice_saved_faces, glorys_ice_faces), `faces` from sea_ice_budget_faces,
`region` the region index of each column (region_index; 0 outside every region).
"""
function sea_ice_region_inflow(q, u, v, faces, region, R)
    Nx, Ny = size(q)
    upwind, centred = zeros(R + 1), zeros(R + 1)   # index 1: outside every region
    function across!(a, b, flow, qa, qb)            # `flow` (m²/s) from column a into column b
        F  = flow * (flow > 0 ? qa : qb)
        Fc = flow * (qa + qb) / 2
        upwind[b+1]  += F;  upwind[a+1]  -= F
        centred[b+1] += Fc; centred[a+1] -= Fc
    end
    for j in 1:Ny, (p, i) in enumerate(faces.x_faces)
        west = i == 1 ? Nx : i - 1
        a, b = region[west, j], region[i, j]
        (a == b || faces.Δy[p, j] == 0) && continue
        across!(a, b, u[i, j] * faces.Δy[p, j], q[west, j], q[i, j])
    end
    for j in 2:Ny, i in 1:Nx
        a, b = region[i, j-1], region[i, j]
        (a == b || faces.Δx[i, j-1] == 0) && continue
        across!(a, b, v[i, j] * faces.Δx[i, j-1], q[i, j-1], q[i, j])
    end
    return upwind[2:end], centred[2:end]
end
