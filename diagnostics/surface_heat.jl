# The heat the upper ocean must lose before it can freeze, and its temperature and salinity near the surface, by region:
# what sets the date of the freeze-up on the shelves (claude/sea-ice-investigation-plan.md, 18 Dec: `_ice_ref` ~5 days
# late in Kara and Laptev/ESS against the CDR). For the model's daily averages (analysis/surface_heat.jl) and GLORYS on
# its own grid (validation/glorys.jl glorys_surface_heat!); needs only the grid, T and S, as ocean_content.jl.
#
# For each region, means per unit area over its ocean columns:
#   heat_to_freeze   ρ₀ cₚ ∫ (T − T_f(S)) dz from the surface down to each depth of surface_heat_settings.depths, or to
#                    the sea floor where shallower: J/m², (depth, region)
#   T_top, S_top     thickness-weighted means over the top surface_heat_settings.top_depth metres: °C, g/kg, (region)
# T_f(S) is the freezing point at the surface pressure, UNESCO (Millero 1978), as NEMO's eos_fzp:
#   −0.0575 S + 1.710523e-3 S^1.5 − 2.154996e-4 S².
# A cell where T or S is not a number ends its column (land, below GLORYS's sea floor). ρ₀ and cₚ as ocean_content.jl.

@isdefined(add_content!) || include("ocean_content.jl")

const surface_heat_settings = (; depths = [10.0, 25.0, 50.0], top_depth = 10.0)

surface_freezing_temperature(S) = (s = max(S, zero(S)); -0.0575 * s + 1.710523e-3 * s^1.5 - 2.154996e-4 * s^2)

function surface_heat(grid, T, S, regions; depths = surface_heat_settings.depths, top_depth = surface_heat_settings.top_depth,
                      reference_density = default_reference_density, heat_capacity = default_heat_capacity)
    R, B = length(regions.codes), length(depths)
    sums = (heat = zeros(B, R), T = zeros(R), S = zeros(R), top = zeros(R), area = zeros(R))
    add_surface_heat!(sums, grid, Array(interior(T)), Array(interior(S)), region_index(grid, regions), Float64.(depths),
                      Float64(top_depth), Float64(reference_density), Float64(heat_capacity))
    heat_to_freeze = [sums.area[r] > 0 ? sums.heat[b, r] / sums.area[r] : NaN for b in 1:B, r in 1:R]
    T_top = [sums.top[r] > 0 ? sums.T[r] / sums.top[r] : NaN for r in 1:R]
    S_top = [sums.top[r] > 0 ? sums.S[r] / sums.top[r] : NaN for r in 1:R]
    return (; heat_to_freeze, T_top, S_top)
end

# The sums over every ocean column of every region (a function of its own, so that it compiles for the concrete types)
function add_surface_heat!(sums, grid, θ, s, region, depths, top_depth, ρ₀, cₚ)
    Nx, Ny, Nz = size(grid)
    ccc = (Center(), Center(), Center())
    deepest = max(maximum(depths), top_depth)
    for j in 1:Ny, i in 1:Nx
        r = region[i, j]
        r == 0 && continue
        (inactive_node(i, j, Nz, grid, ccc...) || !isfinite(θ[i, j, Nz]) || !isfinite(s[i, j, Nz])) && continue
        A = Azᶜᶜᶜ(i, j, 1, grid)
        sums.area[r] += A
        top = 0.0   # depth of the top of cell k below the surface
        for k in Nz:-1:1
            top ≥ deepest && break
            (inactive_node(i, j, k, grid, ccc...) || !isfinite(θ[i, j, k]) || !isfinite(s[i, j, k])) && break
            Δz = Δzᶜᶜᶜ(i, j, k, grid)
            Tᵏ, Sᵏ = θ[i, j, k], s[i, j, k]
            excess = Tᵏ - surface_freezing_temperature(Sᵏ)
            for (b, depth) in enumerate(depths)
                h = clamp(depth - top, zero(Δz), Δz)   # the part of the cell above `depth`
                sums.heat[b, r] += ρ₀ * cₚ * excess * A * h
            end
            h = clamp(top_depth - top, zero(Δz), Δz)
            sums.T[r]   += Tᵏ * A * h
            sums.S[r]   += Sᵏ * A * h
            sums.top[r] += A * h
            top += Δz
        end
    end
    return nothing
end
