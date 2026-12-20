# The ice–ocean drag coefficient of a run, from its config (patch 321): used by panarctic.jl and by the analyses that
# recompute the ice–ocean stress (drift split, energetics, Ekman check), so that all use the run's value.
#
#   [sea_ice] ice_ocean_drag_coefficient = C   a constant C_w against the top cell (default 5.5e-3, NumericalEarth's)
#   [sea_ice] ice_ocean_roughness = z₀         C_w from the under-ice roughness z₀ (m) and the top cell's thickness H,
#                                              by the log law averaged over the cell (the model's velocity is the cell's
#                                              mean): C_w = [κ (H − z₀) / (H ln(H/z₀) − H + z₀)]², κ = 0.4.
# The second is Roy et al. (2015, JGR Oceans 120, eq. 6, their k² factor) and CICE/Icepack's `calc_dragio` (with
# `iceruf_ocn`, default 0.03 m, and `thickness_ocn_layer1`): Icepack computes the point value at H/2 and multiplies by
# λ², which is the same number. z₀: McPhee's under-ice roughness, 3 cm in Roy et al. and Icepack's default. Not both.

@isdefined(vertical_discretization) || include(joinpath(@__DIR__, "vertical_grid.jl"))

log_layer_drag(H, z₀; κ = 0.4) = (κ * (H - z₀) / (H * log(H / z₀) - H + z₀))^2

function ice_ocean_drag(config)
    sea_ice = get(config, "sea_ice", Dict{String, Any}())
    if haskey(sea_ice, "ice_ocean_roughness")
        haskey(sea_ice, "ice_ocean_drag_coefficient") &&
            error("[sea_ice]: give ice_ocean_roughness or ice_ocean_drag_coefficient, not both")
        z₀ = Float64(sea_ice["ice_ocean_roughness"])
        H = top_cell_thickness(config["grid"])
        0 < z₀ < H / 10 || error("[sea_ice] ice_ocean_roughness = $z₀ m: expected 0 < z₀ < H/10 (top cell $H m)")
        return log_layer_drag(H, z₀)
    end
    return Float64(get(sea_ice, "ice_ocean_drag_coefficient", 5.5e-3))
end

# A line for the log
function ice_ocean_drag_description(config)
    sea_ice = get(config, "sea_ice", Dict{String, Any}())
    C = ice_ocean_drag(config)
    haskey(sea_ice, "ice_ocean_roughness") || return "$C against the top cell"
    return string(round(C; sigdigits = 3), " from z₀ = ", sea_ice["ice_ocean_roughness"], " m over the ",
                  round(top_cell_thickness(config["grid"]); sigdigits = 3), " m top cell (log law, cell mean)")
end
