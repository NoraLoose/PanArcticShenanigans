# The sea ice's energy budget and the ocean's kinetic energy under it, by region (claude/sea-ice-investigation-plan.md,
# 19 Dec: the ice is ~1.2–1.4× too fast with winds like GLORYS's; where does the wind's energy go in each model?).
# For the model's daily means (analysis/sea_ice_energetics.jl) and GLORYS's (validation/glorys.jl
# glorys_sea_ice_energetics!), with the same code, on plain 2-D arrays at the cell centres.
#
# The ice momentum equation dotted with the ice velocity uᵢ, per unit area of a cell (both models have one ice velocity:
# LIM2's two layers and ClimaSeaIce's slab are layers of the thermodynamics only):
#
#   d/dt K_ice = Pₐ − P_io − D_int + P_tilt          K_ice = ½ ρᵢ ℵ h |uᵢ|²
#
#   wind_work         Pₐ   = ℵ τₐ · uᵢ                  the wind's work on the ice
#   ocean_work_ice    P_io = ℵ τ_io · uᵢ                the ice's work against the ocean, which splits exactly into
#   ocean_work        P_o  = ℵ τ_io · uₒ                  what reaches the ocean (kinetic energy of the ocean), and
#   interface_loss    D_bl = ℵ ρₒ C_w |uᵢ − uₒ|³          what the ice–ocean boundary layer dissipates (P_io = P_o + D_bl)
#   residual          R    = Pₐ − P_io                  internal stresses (D_int = σ : ε̇ ≥ 0, the rheology), the tilt's
#                                                       work P_tilt (small), d/dt K_ice (small over a day) and the error
#                                                       of daily means
# with τₐ = ρₐ Cₐ |U| U (10 m wind U, not relative to the ice), τ_io = ρₒ C_w |uᵢ − uₒ| (uᵢ − uₒ) (no turning angle),
# uₒ the ocean velocity of the level each model's ice drags against (the model's top cell; GLORYS's 0.5 m level).
# tilt_work (patch 314): Pₜ = −ρᵢ ℵ h g ∇η · uᵢ, the work of the sea-surface tilt, from the daily mean η (both models
# publish it: GLORYS's zos is constrained by altimetry), when ∂η∂x, ∂η∂y are given (in the same axes as uᵢ); NaN
# otherwise. With it the budget reads Pₐ + Pₜ = P_io + D_int (+ d/dt K_ice and the daily-mean error).
# Also ice_turning: the angle (degrees, positive clockwise) from the wind stress to the ice drift, from the area-weighted
# sums of τₐ × uᵢ and τₐ · uᵢ: ~20–40° to the right in free drift (Nansen), in both models. A check that the wind and the
# ice are in the same frame (the model's cells are rotated from east and north: reanalysis_to_grid_axes).
# W/m² (and J/m² for K_ice); area-weighted means over the region's cells with ice (ℵ > extent_threshold), so a power
# per m² of the region's ice-covered cells (each term carries ℵ: per m² of cell, not of ice).
#
# Daily means: τₐ is the mean of the wind's 8 three-hourly stresses, uᵢ and uₒ daily means, so Pₐ ≈ mean(τₐ) · mean(uᵢ),
# not mean(τₐ · uᵢ), and the cubic terms are smaller than the means of the instantaneous ones. The same for both models,
# but not by the same amount: read ratios between the terms and between the models, and only differences larger than
# that (to be measured by the online budget, step 2 of the plan).
#
# The ocean's kinetic energy ½ ρₒ ∫ |u|² dz in depth bins (sea_ice_energetics_settings.depth_bins, m below the surface),
# from the daily mean u, v at the cell centres, over the same cells with ice: J/m², a column shallower than a bin adds 0
# below its sea floor (energy per m² of the region's ice-covered cells, as above).

const sea_ice_energetics_settings = (; air_density = 1.225, ocean_density = 1026.0, ice_density = 900.0,
                                       depth_bins = [0.0, 10.0, 25.0, 50.0, 100.0, 200.0, 500.0])

function sea_ice_energetics(area, ℵ, h, uᵢ, vᵢ, uₒ, vₒ, τx, τy, regions; extent_threshold, drag,
                            ρₒ = sea_ice_energetics_settings.ocean_density, ρᵢ = sea_ice_energetics_settings.ice_density,
                            ∂η∂x = nothing, ∂η∂y = nothing, g = 9.81)
    R = length(regions.codes)
    stats = (ice_kinetic_energy = fill(NaN, R), wind_stress = fill(NaN, R), wind_work = fill(NaN, R),
             ocean_work_ice = fill(NaN, R), ocean_work = fill(NaN, R), interface_loss = fill(NaN, R),
             residual = fill(NaN, R), ice_turning = fill(NaN, R), tilt_work = fill(NaN, R), ice_area = zeros(R))
    number(x) = isfinite(x) ? Float64(x) : 0.0
    with_ice = number.(ℵ) .> extent_threshold
    for (r, code) in enumerate(regions.codes)
        cells = regions.masks[code] .& with_ice
        any(cells) || continue
        a  = area[cells]
        c  = clamp.(number.(ℵ[cells]), 0, 1)
        hi = max.(number.(h[cells]), 0)
        ui, vi = number.(uᵢ[cells]), number.(vᵢ[cells])
        uo, vo = number.(uₒ[cells]), number.(vₒ[cells])
        tx, ty = number.(τx[cells]), number.(τy[cells])
        su, sv = ui .- uo, vi .- vo
        slip   = hypot.(su, sv)
        τu, τv = ρₒ * drag .* slip .* su, ρₒ * drag .* slip .* sv   # the ice's stress on the ocean
        weighted(x) = sum(a .* x) / sum(a)
        stats.ice_kinetic_energy[r] = weighted(ρᵢ / 2 .* c .* hi .* (ui .^ 2 .+ vi .^ 2))
        stats.wind_stress[r]    = weighted(c .* hypot.(tx, ty))
        stats.wind_work[r]      = weighted(c .* (tx .* ui .+ ty .* vi))
        stats.ocean_work_ice[r] = weighted(c .* (τu .* ui .+ τv .* vi))
        stats.ocean_work[r]     = weighted(c .* (τu .* uo .+ τv .* vo))
        stats.interface_loss[r] = weighted(c .* ρₒ .* drag .* slip .^ 3)
        stats.residual[r]       = stats.wind_work[r] - stats.ocean_work_ice[r]
        stats.ice_turning[r]    = -rad2deg(atan(sum(a .* c .* (tx .* vi .- ty .* ui)), sum(a .* c .* (tx .* ui .+ ty .* vi))))
        if !isnothing(∂η∂x)
            gx, gy = number.(∂η∂x[cells]), number.(∂η∂y[cells])   # cells without a gradient (coasts) add 0
            stats.tilt_work[r] = weighted(-ρᵢ * g .* c .* hi .* (gx .* ui .+ gy .* vi))
        end
        stats.ice_area[r]       = sum(a)
    end
    return stats
end

"""
    ocean_kinetic_energy(area, with_ice, regions, Ncells, cell; bins = sea_ice_energetics_settings.depth_bins)

½ ρₒ ∫ |u|² dz in each depth bin, area-weighted mean over each region's columns where `with_ice`: a (bin, region) array,
J/m². `cell(i, j, n)` gives the `n`-th cell of column (i, j) from the surface down as (thickness in m, u² + v²), or
`nothing` where the column has ended (sea floor, land); `Ncells` the most cells a column has. One function for both
grids: the model's (its partial bottom cells, analysis/sea_ice_energetics.jl) and GLORYS's levels (validation/glorys.jl).
"""
function ocean_kinetic_energy(area, with_ice, regions, Ncells, cell; bins = sea_ice_energetics_settings.depth_bins,
                              ρₒ = sea_ice_energetics_settings.ocean_density)
    B, R = length(bins) - 1, length(regions.codes)
    energy = fill(NaN, B, R)
    deepest = last(bins)
    for (r, code) in enumerate(regions.codes)
        columns = findall(regions.masks[code] .& with_ice)
        isempty(columns) && continue
        sums = zeros(B)
        total_area = 0.0
        for c in columns
            i, j = Tuple(c)
            A = area[i, j]
            total_area += A
            top = 0.0
            for n in 1:Ncells
                top ≥ deepest && break
                this = cell(i, j, n)
                isnothing(this) && break
                Δz, speed² = this
                for b in 1:B
                    overlap = min(top + Δz, bins[b+1]) - max(top, bins[b])
                    overlap > 0 && (sums[b] += A * ρₒ / 2 * speed² * overlap)
                end
                top += Δz
            end
        end
        energy[:, r] .= sums ./ total_area
    end
    return energy
end

# The settings written with the diagnostics (the model's and GLORYS's must match to be compared)
sea_ice_energetics_file_settings(settings; drag, air_drag) =
    (; extent_threshold = settings.extent_threshold, depth_bins = sea_ice_energetics_settings.depth_bins,
       ice_ocean_drag = Float64(drag), air_ice_drag = Float64(air_drag))

# ## By concentration (patch 310)
#
# The same budget over classes of ice concentration instead of regions, within groups of PAN regions: does the share
# that leaves the ice other than to the ocean (R/Pₐ) rise with concentration, as internal stress should (rheology:
# strength ∝ exp(−C (1 − ℵ)), C = 20), or stay flat, as a different ice–ocean drag would? Classes change every day,
# so they are built per daily mean from ℵ: a regions-like (; set, codes, names, masks) for sea_ice_energetics.

using Printf

const sea_ice_energetics_concentration_edges  = [0.15, 0.7, 0.9, 0.97, 1.0]
const sea_ice_energetics_concentration_groups = ("BASINS"  => ("EUBA", "AMBA"),
                                                 "SHELVES" => ("BRTS", "KARA", "LPES", "CHSH"),
                                                 "CAA"     => ("CACH",))

function concentration_classes(pan, ℵ; groups = sea_ice_energetics_concentration_groups,
                               edges = sea_ice_energetics_concentration_edges)
    codes = String[]
    masks = Dict{String, BitMatrix}()
    B = length(edges) - 1
    for (group, members) in groups
        present = [pan.masks[c] for c in members if haskey(pan.masks, c)]
        isempty(present) && continue
        in_group = reduce(.|, present)
        for b in 1:B
            lo, hi = edges[b], b == B ? Inf : edges[b+1]   # the top class takes ℵ slightly above 1 too
            code = @sprintf("%s %.2f–%.2f", group, edges[b], edges[b+1])
            push!(codes, code)
            masks[code] = in_group .& map(x -> isfinite(x) && lo < x ≤ hi, ℵ)
        end
    end
    return (; set = "CONC", codes, names = codes, masks)
end

# ## By ice speed and the sea-surface slope (patch 314)

# Classes of ice speed (m/s) within the same groups: compares the two models' ice moving at the same speed, so that
# the ~1.3× faster ice of the model does not decide the comparison
const sea_ice_energetics_speed_edges = [0.0, 0.05, 0.10, 0.15, 0.20, Inf]

function speed_classes(pan, uᵢ, vᵢ; groups = sea_ice_energetics_concentration_groups,
                       edges = sea_ice_energetics_speed_edges)
    speed = hypot.(uᵢ, vᵢ)
    codes = String[]
    masks = Dict{String, BitMatrix}()
    for (group, members) in groups
        present = [pan.masks[c] for c in members if haskey(pan.masks, c)]
        isempty(present) && continue
        in_group = reduce(.|, present)
        for b in 1:length(edges)-1
            code = isinf(edges[b+1]) ? @sprintf("%s > %.0f cm/s", group, 100edges[b]) :
                                       @sprintf("%s %.0f–%.0f cm/s", group, 100edges[b], 100edges[b+1])
            push!(codes, code)
            masks[code] = in_group .& map(x -> isfinite(x) && edges[b] ≤ x < edges[b+1], speed)
        end
    end
    return (; set = "SPEED", codes, names = codes, masks)
end

"""
    centred_gradient(η, west, east, south, north)

∂η/∂x, ∂η/∂y at the cell centres by centred differences: (η[i+1] − η[i−1]) / (west[i, j] + east[i, j]), `west` and
`east` the distances from the centre of cell i to those of its neighbours (likewise in y). NaN at the edges and where
a neighbour has no value (land).
"""
function centred_gradient(η, west, east, south, north)
    Nx, Ny = size(η)
    gx, gy = fill(NaN, Nx, Ny), fill(NaN, Nx, Ny)
    for j in 1:Ny, i in 1:Nx
        1 < i < Nx && (gx[i, j] = (η[i+1, j] - η[i-1, j]) / (west[i, j] + east[i, j]))
        1 < j < Ny && (gy[i, j] = (η[i, j+1] - η[i, j-1]) / (south[i, j] + north[i, j]))
    end
    return gx, gy
end
