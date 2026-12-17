# Helpers for the mean circulation in layers (analysis/circulation_maps.jl): layer weights, the directions of a
# curvilinear grid, and how well two velocity fields agree in direction.

# Thickness of the part of a cell (depths `upper` to `lower`, m below the surface) inside a layer (`top` to `bottom`)
layer_overlap(upper, lower, top, bottom) = max(0.0, min(lower, bottom) - max(upper, top))

# The angle (radians, anticlockwise) from east to the grid's i direction at cell (i, j), from the neighbouring cell
# centres on the sphere (longitudes λ and latitudes φ in degrees, matrices of the grid's size); one-sided at the edges.
# 0 on a longitude-latitude grid.
sphere_unit(λ, φ) = (cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ))
function grid_angle(λ, φ, i, j)
    Nx = size(λ, 1)
    a = sphere_unit(λ[max(i - 1, 1), j], φ[max(i - 1, 1), j])
    b = sphere_unit(λ[min(i + 1, Nx), j], φ[min(i + 1, Nx), j])
    t = b .- a
    east  = (-sind(λ[i, j]), cosd(λ[i, j]), 0.0)
    north = (-sind(φ[i, j]) * cosd(λ[i, j]), -sind(φ[i, j]) * sind(λ[i, j]), cosd(φ[i, j]))
    return atan(sum(t .* north), sum(t .* east))
end

# Eastward and northward components turned into the grid's (i, j) directions, the grid's i direction at angle θ
# anticlockwise from east (j at θ + 90°)
to_grid_directions(ue, vn, θ) = (ue .* cos.(θ) .+ vn .* sin.(θ), .-ue .* sin.(θ) .+ vn .* cos.(θ))

# How well two velocity fields agree in direction over some cells: the mean cos(angle between them), weighted by the
# reference's (second field's) speed times `area`. 1 same directions, 0 unrelated, −1 opposite.
function direction_agreement(u, v, u_reference, v_reference, area)
    speed, reference = sqrt.(u .^ 2 .+ v .^ 2), sqrt.(u_reference .^ 2 .+ v_reference .^ 2)
    cosine = (u .* u_reference .+ v .* v_reference) ./ max.(speed .* reference, eps())
    weight = reference .* area
    return sum(cosine .* weight) / sum(weight)
end
