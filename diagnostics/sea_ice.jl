# Sea-ice area, extent, volume, thickness and speed of the regions of regions.jl, for the model's daily averages
# (analysis/sea_ice_diagnostics.jl) and for the datasets: GLORYS on its own grid (validation/glorys.jl) and the
# NOAA/NSIDC passive-microwave concentration on the model's columns (validation/noaa_cdr.jl). It needs only the cells'
# areas, the regions and 2-D arrays of the concentration ℵ, the thickness h and the ice speed at cell centres, so it
# runs on any grid.
#
# For each region:
#   area        Σ A ℵ                                                      m²
#   extent      Σ A over the cells with ℵ > extent_threshold               m²
#   volume      Σ A ℵ h                                                    m³  (h: the thickness of the ice where there is
#                                                                                ice, as GLORYS's sithick)
#   thickness   volume / area: the mean thickness of the ice               m   (NaN without ice)
#   mean_speed  area-weighted mean of |uᵢ| over the cells with ℵ > extent_threshold    m/s (NaN without such cells)
#   p95_speed   95th percentile of |uᵢ| over those cells (unweighted)                  m/s
# ℵ is clamped to [0, 1] and h to h ≥ 0; a cell where ℵ, h or the speed is not a number counts as without ice, unless
# `valid` is given: then the cells outside `valid` are left out altogether (e.g. the satellite's pole hole and coasts,
# left out of the model and the observations alike). extent_threshold is validation.toml's [sea_ice] (validation_config.jl),
# the same for every run and dataset.

@isdefined(region_index) || include("diagnostic_files.jl")

using Statistics: quantile

# The horizontal area (m²) of each column of `grid`
cell_areas(grid) = [Azᶜᶜᶜ(i, j, 1, grid) for i in 1:size(grid, 1), j in 1:size(grid, 2)]

"""
    sea_ice_statistics(area, ℵ, h, speed, regions; extent_threshold, valid = nothing)

The statistics above for one time, on the CPU: `area` the columns' areas (cell_areas), `ℵ`, `h` and `speed` 2-D arrays of
the same size (`h` or `speed` may be `nothing`: then volume and thickness, or the speeds, are NaN), `regions` a set of
`region_masks`. Returns a `NamedTuple` of vectors (one value per region, in the order of `regions.codes`).
"""
function sea_ice_statistics(area, ℵ, h, speed, regions; extent_threshold, valid = nothing)
    R = length(regions.codes)
    stats = (area = zeros(R), extent = zeros(R), volume = zeros(R), thickness = fill(NaN, R),
             mean_speed = fill(NaN, R), p95_speed = fill(NaN, R))
    number(x) = isfinite(x) ? Float64(x) : 0.0
    for (r, code) in enumerate(regions.codes)
        cells = regions.masks[code]
        isnothing(valid) || (cells = cells .& valid)
        a  = area[cells]
        c  = clamp.(number.(ℵ[cells]), 0, 1)
        ice = c .> extent_threshold
        stats.area[r]   = sum(a .* c; init = 0.0)
        stats.extent[r] = sum(a[ice]; init = 0.0)
        if isnothing(h)
            stats.volume[r] = NaN
        else
            stats.volume[r] = sum(a .* c .* max.(number.(h[cells]), 0); init = 0.0)
            stats.area[r] > 0 && (stats.thickness[r] = stats.volume[r] / stats.area[r])
        end
        if !isnothing(speed) && any(ice)
            s = number.(speed[cells][ice])
            stats.mean_speed[r] = sum(a[ice] .* s) / sum(a[ice])
            stats.p95_speed[r]  = quantile(s, 0.95)
        end
    end
    return stats
end

# ## The model's saved sea ice (arctic_sea_ice.jld2), read as plain arrays
#
# The arrays may or may not carry halos; centre fields have Nx × Ny interior points, face fields one more along their
# direction on a bounded grid.

# The interior (Nx, Ny) of a saved centre field
function saved_centres(a, Nx, Ny)
    a = ndims(a) == 3 ? a[:, :, 1] : a
    hx, hy = (size(a, 1) - Nx) ÷ 2, (size(a, 2) - Ny) ÷ 2
    return Float64.(a[hx+1:hx+Nx, hy+1:hy+Ny])
end

# A saved face field (u on x-faces: dim = 1; v on y-faces: dim = 2) at the cell centres, the mean of the two faces of each
# cell; the west (south) face alone if the array holds no face beyond the last cell
function saved_faces_at_centres(a, Nx, Ny, dim)
    a = ndims(a) == 3 ? a[:, :, 1] : a
    hx, hy = (size(a, 1) - Nx) ÷ 2, (size(a, 2) - Ny) ÷ 2
    is, js = hx+1:hx+Nx, hy+1:hy+Ny
    first_faces = Float64.(a[is, js])
    next_is, next_js = dim == 1 ? (is .+ 1, js) : (is, js .+ 1)
    (last(next_is) ≤ size(a, 1) && last(next_js) ≤ size(a, 2)) || return first_faces
    return (first_faces .+ Float64.(a[next_is, next_js])) ./ 2
end

# The ice speed at the cell centres from the saved velocities
saved_ice_speed(uᵢ, vᵢ, Nx, Ny) = hypot.(saved_faces_at_centres(uᵢ, Nx, Ny, 1), saved_faces_at_centres(vᵢ, Nx, Ny, 2))

# The settings written with the statistics
sea_ice_file_settings(settings) = (; extent_threshold = settings.extent_threshold)
