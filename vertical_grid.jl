# The model's vertical levels, from [grid] of a config (patch 321). Used by setup.jl (the run's grid) and by
# ice_ocean_drag.jl (the top cell's thickness, for analyses that do not build the grid).
#
#   [grid] vertical = "exponential"   (default) Nz levels from `depth` to the surface, thinner toward the surface
#                                     (ExponentialDiscretization, scale depth/4): nz50 → a 7.77 m top cell
#   [grid] vertical = "glorys"        GLORYS12's 50 levels (NEMO's ORCA standard depths, as in the product's files): the
#                                     levels' centres at GLORYS's depths, each interface the mirror of the one above about
#                                     the level between them (as glorys_level_interfaces, validation/glorys.jl, and
#                                     NumericalEarth's native GLORYS grid): a 0.99 m top cell, 5957 m at the bottom.
#                                     Needs Nz = 50; `depth` is not used. Same levels as GLORYS, so profiles and the
#                                     top-level currents compare level by level, and the top cell is as Roy et al.'s (1 m)
# Both are mutable (z-star), as before.

using Oceananigans

# GLORYS12's level depths (m), as in its files' `depth` variable (GLOBAL_MULTIYEAR_PHY_001_030)
glorys12_level_depths() = [0.494025, 1.541375, 2.645669, 3.819495, 5.078224, 6.440614, 7.92956, 9.572997, 11.405,
                           13.46714, 15.81007, 18.49556, 21.59882, 25.21141, 29.44473, 34.43415, 40.34405, 47.37369,
                           55.76429, 65.80727, 77.85385, 92.32607, 109.7293, 130.666, 155.8507, 186.1256, 222.4752,
                           266.0403, 318.1274, 380.213, 453.9377, 541.0889, 643.5668, 763.3331, 902.3393, 1062.44,
                           1245.291, 1452.251, 1684.284, 1941.893, 2225.078, 2533.336, 2865.703, 3220.82, 3597.032,
                           3992.484, 4405.224, 4833.291, 5274.784, 5727.917]

# Interfaces below the surface (m, positive, from 0 down), each the mirror of the one above about the level between them
function mirrored_interfaces(depths)
    faces = accumulate((f, d) -> 2d - f, Float64.(depths); init = 0.0)
    issorted(vcat(0.0, faces); lt = ≤) || error("levels $depths give no increasing interfaces")
    return vcat(0.0, faces)
end

function vertical_discretization(grid_config)
    Nz = grid_config["Nz"]
    kind = get(grid_config, "vertical", "exponential")
    if kind == "exponential"
        depth = grid_config["depth"]
        return ExponentialDiscretization(Nz, -depth, 0; scale = depth / 4, mutable = true)
    elseif kind == "glorys"
        Nz == length(glorys12_level_depths()) ||
            error("[grid] vertical = \"glorys\" needs Nz = $(length(glorys12_level_depths())), not $Nz")
        return MutableVerticalDiscretization(reverse(-mirrored_interfaces(glorys12_level_depths())))
    else
        error("[grid] vertical must be \"exponential\" or \"glorys\", not \"$kind\"")
    end
end

# The top cell's thickness at rest (m)
function top_cell_thickness(grid_config)
    Nz = grid_config["Nz"]
    column = RectilinearGrid(CPU(); size = (1, 1, Nz), x = (0, 1), y = (0, 1), z = vertical_discretization(grid_config),
                             topology = (Periodic, Periodic, Bounded))
    return Float64(Oceananigans.Operators.Δzᶜᶜᶜ(1, 1, Nz, column))
end
