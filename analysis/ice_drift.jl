# Mean sea-ice drift in GLORYS: is the Transpolar Drift (and the Beaufort Gyre's ice circulation) there over a period,
# and where? A first look at GLORYS alone (its own NEMO–LIM2 drift: GLORYS assimilates ice concentration, not drift),
# before comparing with the model.
#
#   julia --project=. analysis/ice_drift.jl config.toml --from yyyy-mm-dd --to yyyy-mm-dd [--every 1] [--output-dir run folder]
#
# GLORYS's daily usi, vsi (sea-ice velocity, m/s, eastward and northward) and siconc from its domain-wide files
# (validation/glorys.jl; analysis/download_glorys.jl downloads them ahead), north of 65°N. In each GLORYS cell: the mean
# velocity over the days with ice (concentration ≥ 15 % and a velocity); shown where there was ice on at least 30 % of
# the days. Mapped on a north polar stereographic grid (nearest GLORYS point; Greenwich at the bottom): speed in
# colour (0–10 cm/s), arrows of length proportional to speed (~100 km for 10 cm/s), every ~100 km.
#
# Writes ice_drift_glorys_<from>_<to>.png to `figure_dir` and .jld2 (the polar-grid means) to `output_dir`. CPU.

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../domain.jl")              # φ_south: GLORYS's domain-wide files (validation/glorys.jl)
include("../validation/glorys.jl")   # read_glorys, glorys_domain_region, glorys_dir

using CairoMakie, Dates, JLD2, Printf

const icd_φmin = 65.0
const icd_minimum_concentration = 0.15
const icd_minimum_ice_days = 0.3
const icd_km_per_cm_s = 10.0   # arrow length: 10 cm/s → 100 km
const icd_names = (:sea_ice_u_velocity, :sea_ice_v_velocity, :sea_ice_concentration)

icd_from  = Date(command_line_option("from", ""))
icd_to    = Date(command_line_option("to", ""))
icd_every = parse(Int, command_line_option("every", "1"))
icd_days  = collect(icd_from:Day(icd_every):icd_to)

icd_file(name, day) = metadata_path(Metadatum(name; dataset = GLORYSDaily(), date = DateTime(day),
                                              region = glorys_domain_region(), dir = glorys_dir))
icd_missing = [(day, name) for day in icd_days for name in icd_names if !isfile(icd_file(name, day))]
isempty(icd_missing) || error("$(length(icd_missing)) GLORYS sea-ice files missing for $icd_from to $icd_to (first: " *
                              "$(first(icd_missing))): run analysis/download_glorys.jl --from $icd_from --to $icd_to " *
                              "--variables sea_ice_u_velocity,sea_ice_v_velocity,sea_ice_concentration first")

#####
##### Means over the days with ice, on GLORYS's grid north of 65°N
#####

icd_region = BoundingBox(longitude = (-180, 180), latitude = (icd_φmin, 90))
icd_sums = nothing
for (d, day) in enumerate(icd_days)
    u = read_glorys(:sea_ice_u_velocity,    GLORYSDaily(), icd_region; date = DateTime(day))
    v = read_glorys(:sea_ice_v_velocity,    GLORYSDaily(), icd_region; date = DateTime(day))
    a = read_glorys(:sea_ice_concentration, GLORYSDaily(), icd_region; date = DateTime(day))
    if isnothing(icd_sums)
        global icd_lon = u.lon
        global icd_lat = u.lat
        global icd_sums = (u = zeros(size(u.data)), v = zeros(size(u.data)), a = zeros(size(u.data)),
                           ice_days = zeros(Int, size(u.data)), ocean_days = zeros(Int, size(u.data)))
    end
    for I in eachindex(u.data)
        isfinite(a.data[I]) || continue   # land
        icd_sums.ocean_days[I] += 1
        icd_sums.a[I] += a.data[I]
        if a.data[I] ≥ icd_minimum_concentration && isfinite(u.data[I]) && isfinite(v.data[I])
            icd_sums.u[I] += u.data[I]; icd_sums.v[I] += v.data[I]; icd_sums.ice_days[I] += 1
        end
    end
    d % 30 == 0 && @info @sprintf("GLORYS: %d / %d days (%s)", d, length(icd_days), day)
end
icd_shown = (icd_sums.ocean_days .> 0) .& (icd_sums.ice_days .≥ icd_minimum_ice_days .* icd_sums.ocean_days) .& (icd_sums.ice_days .> 0)
icd_u = ifelse.(icd_shown, icd_sums.u ./ max.(icd_sums.ice_days, 1), NaN)
icd_v = ifelse.(icd_shown, icd_sums.v ./ max.(icd_sums.ice_days, 1), NaN)
icd_a = ifelse.(icd_sums.ocean_days .> 0, icd_sums.a ./ max.(icd_sums.ocean_days, 1), NaN)
icd_land = icd_sums.ocean_days .== 0

#####
##### North polar stereographic grid (km), nearest GLORYS point
#####

const icd_R = 6371.0
icd_r(φ) = 2icd_R * tand((90 - φ) / 2)
const icd_rmax = icd_r(icd_φmin)
const icd_n = 700
icd_x = range(-icd_rmax, icd_rmax; length = icd_n)
icd_Δλ, icd_Δφ = icd_lon[2] - icd_lon[1], icd_lat[2] - icd_lat[1]
# (λ, φ) of a polar-grid point, and the nearest GLORYS indices (nothing outside the 65°N circle)
function icd_lonlat(x, y)
    r = hypot(x, y)
    return atand(x, -y), 90 - 2atand(r / (2icd_R))
end
function icd_nearest(x, y)
    hypot(x, y) > icd_rmax && return nothing
    λ, φ = icd_lonlat(x, y)
    i = mod(round(Int, (λ - icd_lon[1]) / icd_Δλ), length(icd_lon)) + 1
    j = clamp(round(Int, (φ - icd_lat[1]) / icd_Δφ) + 1, 1, length(icd_lat))
    return i, j
end
icd_map = [icd_nearest(x, y) for x in icd_x, y in icd_x]
icd_on_map(field; outside = NaN) = [isnothing(p) ? outside : field[p...] for p in icd_map]

# East/north components to the map's x/y: east = (cos λ, sin λ), north = (−sin λ, cos λ)
icd_λ_map = [hypot(x, y) ≤ icd_rmax ? icd_lonlat(x, y)[1] : NaN for x in icd_x, y in icd_x]
icd_u_map, icd_v_map = icd_on_map(icd_u), icd_on_map(icd_v)
icd_vx = @. icd_u_map * cosd(icd_λ_map) - icd_v_map * sind(icd_λ_map)
icd_vy = @. icd_u_map * sind(icd_λ_map) + icd_v_map * cosd(icd_λ_map)
icd_speed = @. 100 * hypot(icd_vx, icd_vy)   # cm/s
icd_land_map = icd_on_map(Float64.(icd_land); outside = NaN)

#####
##### Figure and data
#####

icd_name = "ice_drift_glorys_$(icd_from)_$(icd_to)"
figure = Figure(size = (1000, 1050))
ax = Axis(figure[1, 1]; aspect = DataAspect(),
          title = "GLORYS mean sea-ice drift, $icd_from to $icd_to ($(length(icd_days)) days; where ice ≥ 15 % on ≥ 30 % of days)")
hidedecorations!(ax)
heatmap!(ax, icd_x, icd_x, ifelse.(icd_land_map .== 1, 1.0, NaN); colormap = [:grey60, :grey60], colorrange = (0, 2))
hm = heatmap!(ax, icd_x, icd_x, icd_speed; colormap = :viridis, colorrange = (0, 10), highclip = :yellow,
              nan_color = :transparent)
for φ in (70, 80)   # latitude circles
    lines!(ax, [icd_r(φ) * sind(λ) for λ in 0:2:360], [-icd_r(φ) * cosd(λ) for λ in 0:2:360]; color = :grey30, linewidth = 0.5)
end
icd_step = max(1, round(Int, 100 / step(icd_x)))   # ~100 km between arrows
icd_arrows = [(a, b) for a in 1:icd_step:icd_n, b in 1:icd_step:icd_n if isfinite(icd_speed[a, b]) && icd_speed[a, b] > 0.2]
if !isempty(icd_arrows)
    arrows2d!(ax, [icd_x[a] for (a, _) in icd_arrows], [icd_x[b] for (_, b) in icd_arrows],
              [icd_km_per_cm_s * 100 * icd_vx[a, b] for (a, b) in icd_arrows],
              [icd_km_per_cm_s * 100 * icd_vy[a, b] for (a, b) in icd_arrows];
              color = :black, shaftwidth = 1, tipwidth = 5, tiplength = 5)
end
Colorbar(figure[2, 1], hm; vertical = false, label = "ice speed (cm/s); arrows ∝ speed (10 cm/s ≈ 100 km)", flipaxis = false)
icd_figure_file = joinpath(figure_dir, "$icd_name.png")
save(icd_figure_file, figure)

jldopen(joinpath(output_dir, "$icd_name.jld2"), "w") do file
    file["from"], file["to"], file["days"] = string(icd_from), string(icd_to), length(icd_days)
    file["x_km"] = collect(icd_x)
    file["vx"], file["vy"], file["speed_cm_s"] = Float32.(icd_vx), Float32.(icd_vy), Float32.(icd_speed)
    file["concentration"] = Float32.(icd_on_map(icd_a))
end
@info "Wrote $icd_figure_file and $(joinpath(output_dir, "$icd_name.jld2"))"
