# The ice drift split into the ocean current under the ice and the slip, by region. Toy model of 15 Dec
# (claude/post-talk-notes-2026-12-15.md): ice speed ≈ ocean surface current + slip, the two about equal. This says, run by
# run and region by region, which of the two is large, so that the speed bias is looked for on the right side (ocean:
# Beaufort Gyre, open-water stress, top cell; ice: wind stress, ice–ocean drag, strength).
#
# For each region, over the cells with ℵ > extent_threshold (validation.toml [sea_ice], as sea_ice_statistics), area-
# weighted means of
#   ice_speed      |uᵢ|                                                        m/s
#   current_along  uₒ · ûᵢ          the ocean current under the ice, along the drift      m/s
#   slip_along     (uᵢ − uₒ) · ûᵢ   the slip, along the drift                              m/s
#                  current_along + slip_along = ice_speed exactly (ûᵢ = uᵢ / |uᵢ|; 0 where the ice does not move)
#   current_speed  |uₒ|                                                        m/s
#   slip_speed     |uᵢ − uₒ|                                                   m/s
#   ice_area       Σ A over those cells                                        m²
#   ocean_stress        |τ| = ρₒ Cw |uᵢ − uₒ|², the ice–ocean stress at the drag level   N/m² (NaN without `drag`)
#   ocean_stress_along  τ · ûᵢ, its part along the drift (what slows the ice)              N/m²
#                  with `drag` = Cw of the model (against the level given as uₒ); ρₒ = 1026 kg/m³. From daily means,
#                  so smaller than the mean of the instantaneous stress (|s|² of a mean slip); the same for GLORYS.
# uₒ is the ocean velocity of the level the ice drags against (the model's top cell), uᵢ the ice velocity, both at the cell
# centres and from the same daily means. Daily means of velocities are slower than the instantaneous ones; GLORYS's are
# daily means too, so the comparison is like for like. A value that is not a number counts as 0 (land, no ice).
# Plain 2-D arrays on any grid: the same function will serve GLORYS (its top level and usi, vsi).

function sea_ice_drift_split(area, ℵ, uᵢ, vᵢ, uₒ, vₒ, regions; extent_threshold, drag = nothing, ρₒ = 1026.0)
    R = length(regions.codes)
    stats = (ice_speed = fill(NaN, R), current_along = fill(NaN, R), slip_along = fill(NaN, R),
             current_speed = fill(NaN, R), slip_speed = fill(NaN, R), ice_area = zeros(R),
             ocean_stress = fill(NaN, R), ocean_stress_along = fill(NaN, R))
    number(x) = isfinite(x) ? Float64(x) : 0.0
    with_ice = number.(ℵ) .> extent_threshold
    for (r, code) in enumerate(regions.codes)
        cells = regions.masks[code] .& with_ice
        any(cells) || continue
        a  = area[cells]
        ui = number.(uᵢ[cells])
        vi = number.(vᵢ[cells])
        uo = number.(uₒ[cells])
        vo = number.(vₒ[cells])
        s  = hypot.(ui, vi)
        along(u, v) = [s[k] > 0 ? (u[k] * ui[k] + v[k] * vi[k]) / s[k] : 0.0 for k in eachindex(s)]
        weighted(x) = sum(a .* x) / sum(a)
        stats.ice_speed[r]     = weighted(s)
        stats.current_along[r] = weighted(along(uo, vo))
        stats.slip_along[r]    = weighted(along(ui .- uo, vi .- vo))
        stats.current_speed[r] = weighted(hypot.(uo, vo))
        stats.slip_speed[r]    = weighted(hypot.(ui .- uo, vi .- vo))
        stats.ice_area[r]      = sum(a)
        if !isnothing(drag)
            su, sv = ui .- uo, vi .- vo
            slip = hypot.(su, sv)
            stats.ocean_stress[r]       = weighted(ρₒ * drag .* slip .^ 2)
            stats.ocean_stress_along[r] = weighted(ρₒ * drag .* slip .* along(su, sv))
        end
    end
    return stats
end

# The top interior level of a saved 3-D ocean field (with or without halos), as a 2-D array (halos kept in x and y)
function saved_top_level(a, Nz)
    ndims(a) == 3 && size(a, 3) ≥ Nz || error("A saved ocean field of size $(size(a)) has no $Nz levels")
    hz = (size(a, 3) - Nz) ÷ 2
    return a[:, :, hz + Nz]
end
