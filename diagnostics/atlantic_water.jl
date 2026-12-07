# The Atlantic Water (AW) layer, computed in each water column and then by region of regions.jl, for the model's daily
# averages and for the gridded datasets (GLORYS, WOA23, each on its own grid): it needs only the grid (an
# ImmersedBoundaryGrid, whose cell thicknesses follow the free surface on the model's z-star grid), T and S, so it runs
# on any grid. Criterion 2 of issue #15.
#
# In each column (depths positive down, from the cells' thicknesses Δzᶜᶜᶜ, as in ocean_content.jl):
#   core_temperature, core_salinity, core_depth
#                 the temperature maximum among the cells whose centres lie between core_min_depth and core_max_depth
#                 (100 and 1500 m), refined by a parabola through the warmest cell and its neighbours when the fitted
#                 maximum lies inside the layer (between the bounds below); S interpolated linearly to that depth. NaN
#                 where the column has no cell in that range (shelves shallower than it)
#   upper_depth, lower_depth
#                 the aw_threshold (0 °C) crossings above and below the core, linear between cell centres: the AW
#                 layer's bounds; 0 where the column is warmer than the threshold up to the surface (Nordic Seas), the
#                 bottom where it is down to the sea floor
#   thickness     lower_depth − upper_depth                                                     m
#   heat          ρ₀ cₚ ∫ (T − aw_threshold) dz between the bounds, over the parts of the cells between them, warmer
#                 cells only: the heat of the AW layer alone, where ocean_content.jl's heat content covers the
#                 whole column, cold water included                                             J/m²
#   has_aw        the warmest cell in the range is warmer than aw_threshold. Bounds and thickness are NaN, heat 0, and
#                 the core that cell's values (not refined), in a column without AW
#   ocean         the column has at least one wet cell (shelves and the coast included)
#
# For each region (atlantic_water_statistics), over the ocean columns of its mask:
#   ocean_area    Σ A over all of them                                                          m²
#   aw_area       Σ A over those with AW (aw_area / ocean_area: the fraction of the region with AW; shelves count as
#                 without)                                                                      m²
#   heat          Σ A heat over all of them                                                     J
#   core_temperature, core_salinity, core_depth, upper_depth, lower_depth, thickness
#                 area-weighted means over the columns with AW (NaN without any)
#
# aw_threshold, core_min_depth and core_max_depth are keywords (defaults above); ρ₀ and cₚ are NumericalEarth's
# (transports.jl), as for ocean_content.jl. T is used as given: the model's and GLORYS's potential temperature, WOA23's
# in situ (a few hundredths of a degree apart above 1500 m in these cold waters).

@isdefined(region_index) || include("diagnostic_files.jl")
@isdefined(default_reference_density) || include("../transports.jl")   # default_reference_density, default_heat_capacity

const atlantic_water_column_names = (:core_temperature, :core_salinity, :core_depth, :upper_depth, :lower_depth,
                                     :thickness, :heat)
const atlantic_water_mean_names   = (:core_temperature, :core_salinity, :core_depth, :upper_depth, :lower_depth,
                                     :thickness)

"""
    atlantic_water_columns(grid, T, S; aw_threshold = 0, core_min_depth = 100, core_max_depth = 1500,
                           reference_density = default_reference_density, heat_capacity = default_heat_capacity)

The AW layer of each column of `grid` for one time, on the CPU: `T` and `S` are fields on `grid`. Cells where T or S is
not finite count as land. Returns a `NamedTuple` of (Nx, Ny) arrays: those of the header (`has_aw` and `ocean` Bool).
"""
function atlantic_water_columns(grid, T, S; aw_threshold = 0, core_min_depth = 100, core_max_depth = 1500,
                                reference_density = default_reference_density, heat_capacity = default_heat_capacity)
    Nx, Ny = size(grid)[1:2]
    columns = NamedTuple{atlantic_water_column_names}(ntuple(_ -> fill(NaN, Nx, Ny), length(atlantic_water_column_names)))
    has_aw, ocean = falses(Nx, Ny), falses(Nx, Ny)
    add_atlantic_water!(columns, has_aw, ocean, grid, Array(interior(T)), Array(interior(S)), Float64(aw_threshold),
                        Float64(core_min_depth), Float64(core_max_depth), Float64(reference_density * heat_capacity))
    return (; columns..., has_aw, ocean)
end

# Every column (a function of its own, so that it compiles for the concrete types)
function add_atlantic_water!(columns, has_aw, ocean, grid, θ, s, θ₀, min_depth, max_depth, ρ₀cₚ)
    Nx, Ny, Nz = size(grid)
    ccc = (Center(), Center(), Center())
    top, Δ, Tc, Sc = zeros(Nz), zeros(Nz), zeros(Nz), zeros(Nz)   # one column, from the surface down

    for j in 1:Ny, i in 1:Nx
        K, depth = 0, 0.0
        for k in Nz:-1:1
            (inactive_node(i, j, k, grid, ccc...) || !isfinite(θ[i, j, k]) || !isfinite(s[i, j, k])) && break
            K += 1
            top[K], Δ[K], Tc[K], Sc[K] = depth, Δzᶜᶜᶜ(i, j, k, grid), θ[i, j, k], s[i, j, k]
            depth += Δ[K]
        end
        K == 0 && continue
        ocean[i, j] = true
        columns.heat[i, j] = 0.0

        aw = column_atlantic_water(view(top, 1:K), view(Δ, 1:K), view(Tc, 1:K), view(Sc, 1:K), θ₀, min_depth, max_depth, ρ₀cₚ)
        isnothing(aw) && continue
        has_aw[i, j] = aw.has_aw
        for name in atlantic_water_column_names
            columns[name][i, j] = aw[name]
        end
    end
    return nothing
end

"""
    column_atlantic_water(top, Δ, T, S, θ₀, min_depth, max_depth, ρ₀cₚ)

The AW layer of one column: `top` the depths of the cells' tops and `Δ` their thicknesses (m, from the surface down), `T`
and `S` their values. `nothing` without a cell centre between `min_depth` and `max_depth`.
"""
function column_atlantic_water(top, Δ, T, S, θ₀, min_depth, max_depth, ρ₀cₚ)
    K = length(T)
    centre(k) = top[k] + Δ[k] / 2

    # The core: the warmest cell in the range ...
    kc = 0
    for k in 1:K
        min_depth ≤ centre(k) ≤ max_depth || continue
        (kc == 0 || T[k] > T[kc]) && (kc = k)
    end
    kc == 0 && return nothing
    core_depth, core_temperature = centre(kc), T[kc]

    T[kc] > θ₀ || return (; core_temperature, core_salinity = S[kc], core_depth, upper_depth = NaN, lower_depth = NaN,
                            thickness = NaN, heat = 0.0, has_aw = false)

    # The threshold's crossings above and below the core, between cell centres; the surface or the bottom without one
    upper_depth = 0.0
    for k in kc-1:-1:1
        if T[k] ≤ θ₀
            upper_depth = centre(k + 1) + (θ₀ - T[k + 1]) * (centre(k) - centre(k + 1)) / (T[k] - T[k + 1])
            break
        end
    end
    lower_depth = top[K] + Δ[K]
    for k in kc+1:K
        if T[k] ≤ θ₀
            lower_depth = centre(k - 1) + (θ₀ - T[k - 1]) * (centre(k) - centre(k - 1)) / (T[k] - T[k - 1])
            break
        end
    end

    # ... refined by the parabola through it and its neighbours, when that has its maximum between them, in the range
    # and inside the layer (with uneven cell thicknesses the fitted maximum can otherwise fall outside the bounds)
    if 1 < kc < K
        d₁, d₂, d₃ = centre(kc - 1), centre(kc), centre(kc + 1)
        T₁, T₂, T₃ = T[kc - 1], T[kc], T[kc + 1]
        D = (d₁ - d₂) * (d₁ - d₃) * (d₂ - d₃)
        a = (d₃ * (T₂ - T₁) + d₂ * (T₁ - T₃) + d₁ * (T₃ - T₂)) / D
        b = (d₃^2 * (T₁ - T₂) + d₂^2 * (T₃ - T₁) + d₁^2 * (T₂ - T₃)) / D
        if a < 0
            dᵥ = -b / 2a
            if max(d₁, min_depth, upper_depth) ≤ dᵥ ≤ min(d₃, max_depth, lower_depth)
                core_depth, core_temperature = dᵥ, T₂ + a * (dᵥ^2 - d₂^2) + b * (dᵥ - d₂)
            end
        end
    end
    core_salinity = interpolate_to_depth(top, Δ, S, core_depth)

    # Heat relative to θ₀ of the parts of the cells between the bounds
    heat = 0.0
    for k in 1:K
        h = min(top[k] + Δ[k], lower_depth) - max(top[k], upper_depth)
        h > 0 && T[k] > θ₀ && (heat += ρ₀cₚ * (T[k] - θ₀) * h)
    end

    return (; core_temperature, core_salinity, core_depth, upper_depth, lower_depth,
              thickness = lower_depth - upper_depth, heat, has_aw = true)
end

# `v` of the cells (tops `top`, thicknesses `Δ`, from the surface down) at `depth`, linear between cell centres (the
# nearest centre's value above the first or below the last)
function interpolate_to_depth(top, Δ, v, depth)
    K = length(v)
    centre(k) = top[k] + Δ[k] / 2
    depth ≤ centre(1) && return v[1]
    for k in 1:K-1
        if centre(k) ≤ depth ≤ centre(k + 1)
            w = (depth - centre(k)) / (centre(k + 1) - centre(k))
            return (1 - w) * v[k] + w * v[k + 1]
        end
    end
    return v[K]
end

"""
    atlantic_water_statistics(area, columns, regions)

The region statistics of the header from `columns` (atlantic_water_columns) and the columns' areas `area` (Nx, Ny), for
a set of `region_masks`. Returns a `NamedTuple` of vectors (one value per region, in the order of `regions.codes`).
"""
function atlantic_water_statistics(area, columns, regions)
    R = length(regions.codes)
    stats = (; ocean_area = zeros(R), aw_area = zeros(R), heat = zeros(R),
               NamedTuple{atlantic_water_mean_names}(ntuple(_ -> fill(NaN, R), length(atlantic_water_mean_names)))...)
    for (r, code) in enumerate(regions.codes)
        cells = regions.masks[code] .& columns.ocean
        a = area[cells]
        warm = columns.has_aw[cells]
        stats.ocean_area[r] = sum(a; init = 0.0)
        stats.aw_area[r]    = sum(a[warm]; init = 0.0)
        stats.heat[r]       = sum(a .* columns.heat[cells]; init = 0.0)
        any(warm) || continue
        for name in atlantic_water_mean_names
            stats[name][r] = sum(a[warm] .* columns[name][cells][warm]) / stats.aw_area[r]
        end
    end
    return stats
end

"""
    atlantic_water(grid, T, S, regions; settings...)

The region statistics of one time (atlantic_water_statistics), and the columns they come from (for maps).
"""
function atlantic_water(grid, T, S, regions; settings...)
    columns = atlantic_water_columns(grid, T, S; settings...)
    area = [Azᶜᶜᶜ(i, j, 1, grid) for i in 1:size(grid, 1), j in 1:size(grid, 2)]
    return atlantic_water_statistics(area, columns, regions), columns
end

# The settings written with the diagnostics (a file made with others is out of date); ρ₀ and cₚ scale the heat
atlantic_water_file_settings(; aw_threshold = 0, core_min_depth = 100, core_max_depth = 1500,
                             reference_density = default_reference_density, heat_capacity = default_heat_capacity, _...) =
    (; aw_threshold = Float64(aw_threshold), core_min_depth = Float64(core_min_depth), core_max_depth = Float64(core_max_depth),
       reference_density = Float64(reference_density), heat_capacity = Float64(heat_capacity))
