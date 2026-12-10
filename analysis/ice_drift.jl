# Mean sea-ice drift in GLORYS: is the Transpolar Drift (and the Beaufort Gyre's ice circulation) there over a period,
# and where? A first look at GLORYS alone (its own NEMO–LIM2 drift: GLORYS assimilates ice concentration, not drift),
# before comparing with the model.
#
#   julia --project=. analysis/ice_drift.jl config.toml --from yyyy-mm-dd --to yyyy-mm-dd [--every 1] [--output-dir run folder]
#                     [--model]
#
# --model: the run's own mean drift beside GLORYS's, on one colour scale (ice_drift_<from>_<to>.png). The model's daily
# averages of uᵢ, vᵢ and ℵ (arctic_sea_ice.jld2), with the same criteria; velocities moved to cell centres, turned
# from the grid's directions to east and north (the grid's angle from neighbouring cell centres), and averaged into
# the polar map's pixels (each ~9 km, so one or two model cells each at 7.5 km).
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

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode   # not exported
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
##### The model (--model): the same means from its daily averages, binned into the polar map's pixels
#####

const icd_model = "--model" in Base.ARGS
if icd_model
    icd_saved = Dict(name => FieldTimeSeries(sea_ice_output_file, name; backend = OnDisk()) for name in ("uᵢ", "vᵢ", "ℵ"))
    icd_times = icd_saved["ℵ"].times
    icd_start = DateTime(config["time"]["start_date"])
    icd_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
    icd_model_date(n) = Date(icd_start + Millisecond(round(Int, 1000 * icd_times[n])) - icd_window)
    icd_chosen = [n for n in findall(>(0), icd_times) if icd_from ≤ icd_model_date(n) ≤ icd_to][1:icd_every:end]
    isempty(icd_chosen) && error("No daily sea-ice average of $experiment between $icd_from and $icd_to")
end

# Cell centres and the angle of the grid's x direction (anticlockwise from east) from the neighbouring centres
function icd_model_geometry(grid)
    g = hasproperty(grid, :underlying_grid) ? grid.underlying_grid : grid
    Nx, Ny = size(g, 1), size(g, 2)
    c = (Center(), Center(), Center())
    λ = [λnode(i, j, 1, g, c...) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, g, c...) for i in 1:Nx, j in 1:Ny]
    θ = similar(λ)
    for j in 1:Ny, i in 1:Nx
        i₁, i₂ = max(i - 1, 1), min(i + 1, Nx)
        dλ = mod(λ[i₂, j] - λ[i₁, j] + 180, 360) - 180
        θ[i, j] = atan(φ[i₂, j] - φ[i₁, j], dλ * cosd(φ[i, j]))
    end
    return λ, φ, θ
end

# A face field (2D) at cell centres: the mean of the two faces around each centre
function icd_centred(a, N, dim)
    size(a, dim) == N + 1 || return dim == 1 ? (a .+ circshift(a, (-1, 0))) ./ 2 : (a .+ circshift(a, (0, -1))) ./ 2
    return dim == 1 ? (a[1:end-1, :] .+ a[2:end, :]) ./ 2 : (a[:, 1:end-1] .+ a[:, 2:end]) ./ 2
end

if icd_model
    icd_mλ, icd_mφ, icd_mθ = icd_model_geometry(icd_saved["ℵ"].grid)
    icd_Nx, icd_Ny = size(icd_mλ)
    icd_msum = (u = zeros(icd_Nx, icd_Ny), v = zeros(icd_Nx, icd_Ny), ice_days = zeros(Int, icd_Nx, icd_Ny))
    for (d, n) in enumerate(icd_chosen)
        model_u = icd_centred(Array(interior(icd_saved["uᵢ"][n]))[:, :, 1], icd_Nx, 1)
        model_v = icd_centred(Array(interior(icd_saved["vᵢ"][n]))[:, :, 1], icd_Ny, 2)
        model_a = Array(interior(icd_saved["ℵ"][n]))[:, :, 1]
        for I in CartesianIndices(model_a)
            (model_a[I] ≥ icd_minimum_concentration && isfinite(model_u[I]) && isfinite(model_v[I])) || continue
            icd_msum.u[I] += model_u[I]; icd_msum.v[I] += model_v[I]; icd_msum.ice_days[I] += 1
        end
        d % 30 == 0 && @info @sprintf("Model: %d / %d days (%s)", d, length(icd_chosen), icd_model_date(n))
    end
    # Mean in the grid's directions where ice on ≥ 30 % of the days; then east/north; then the map's x/y
    icd_mshown = icd_msum.ice_days .≥ max(1, icd_minimum_ice_days * length(icd_chosen))
    icd_mu = icd_msum.u ./ max.(icd_msum.ice_days, 1); icd_mv = icd_msum.v ./ max.(icd_msum.ice_days, 1)
    icd_east  = @. icd_mu * cos(icd_mθ) - icd_mv * sin(icd_mθ)
    icd_north = @. icd_mu * sin(icd_mθ) + icd_mv * cos(icd_mθ)
    icd_mvx = @. icd_east * cosd(icd_mλ) - icd_north * sind(icd_mλ)
    icd_mvy = @. icd_east * sind(icd_mλ) + icd_north * cosd(icd_mλ)
    # Average into the polar pixels
    icd_pix = (vx = zeros(icd_n, icd_n), vy = zeros(icd_n, icd_n), count = zeros(Int, icd_n, icd_n))
    icd_Δx = step(icd_x)
    for I in CartesianIndices(icd_mλ)
        icd_mshown[I] || continue
        r = icd_r(icd_mφ[I]); r > icd_rmax && continue
        x, y = r * sind(icd_mλ[I]), -r * cosd(icd_mλ[I])
        a, b = round(Int, (x - first(icd_x)) / icd_Δx) + 1, round(Int, (y - first(icd_x)) / icd_Δx) + 1
        (1 ≤ a ≤ icd_n && 1 ≤ b ≤ icd_n) || continue
        icd_pix.vx[a, b] += icd_mvx[I]; icd_pix.vy[a, b] += icd_mvy[I]; icd_pix.count[a, b] += 1
    end
    icd_model_vx = ifelse.(icd_pix.count .> 0, icd_pix.vx ./ max.(icd_pix.count, 1), NaN)
    icd_model_vy = ifelse.(icd_pix.count .> 0, icd_pix.vy ./ max.(icd_pix.count, 1), NaN)
    # Pixels that no model cell fell into (the grid's spacing varies, so some ~9 km pixels get none): the mean of the
    # filled pixels among their 8 neighbours, if at least 3 are filled (fills the speckle, not coastlines or ice edges)
    icd_holes = [(a, b) for a in 2:icd_n-1, b in 2:icd_n-1 if icd_pix.count[a, b] == 0]
    icd_fill_x, icd_fill_y = copy(icd_model_vx), copy(icd_model_vy)
    for (a, b) in icd_holes
        around = [(a + da, b + db) for da in -1:1, db in -1:1 if (da, db) != (0, 0) && icd_pix.count[a + da, b + db] > 0]
        length(around) ≥ 3 || continue
        icd_fill_x[a, b] = sum(icd_model_vx[p...] for p in around) / length(around)
        icd_fill_y[a, b] = sum(icd_model_vy[p...] for p in around) / length(around)
    end
    icd_model_vx, icd_model_vy = icd_fill_x, icd_fill_y
    icd_model_speed = @. 100 * hypot(icd_model_vx, icd_model_vy)
end

#####
##### Figure and data
#####

icd_name = icd_model ? "ice_drift_$(icd_from)_$(icd_to)" : "ice_drift_glorys_$(icd_from)_$(icd_to)"
icd_step = max(1, round(Int, 100 / step(icd_x)))   # ~100 km between arrows

# One map: land, speed in colour, latitude circles, arrows ∝ speed; returns the heatmap for the colour bar
function icd_panel!(ax, speed, vx, vy)
    hidedecorations!(ax)
    heatmap!(ax, icd_x, icd_x, ifelse.(icd_land_map .== 1, 1.0, NaN); colormap = [:grey60, :grey60], colorrange = (0, 2))
    hm = heatmap!(ax, icd_x, icd_x, speed; colormap = :viridis, colorrange = (0, 10), highclip = :yellow,
                  nan_color = :transparent)
    for φ in (70, 80)   # latitude circles
        lines!(ax, [icd_r(φ) * sind(λ) for λ in 0:2:360], [-icd_r(φ) * cosd(λ) for λ in 0:2:360]; color = :grey30, linewidth = 0.5)
    end
    arrows = [(a, b) for a in 1:icd_step:icd_n, b in 1:icd_step:icd_n if isfinite(speed[a, b]) && speed[a, b] > 0.2]
    isempty(arrows) || arrows2d!(ax, [icd_x[a] for (a, _) in arrows], [icd_x[b] for (_, b) in arrows],
                                 [icd_km_per_cm_s * 100 * vx[a, b] for (a, b) in arrows],
                                 [icd_km_per_cm_s * 100 * vy[a, b] for (a, b) in arrows];
                                 color = :black, shaftwidth = 1, tipwidth = 5, tiplength = 5)
    return hm
end

icd_criteria = "where ice ≥ 15 % on ≥ 30 % of days"
if icd_model
    figure = Figure(size = (1900, 1050))
    Label(figure[0, 1:2], "Mean sea-ice drift, $icd_from to $icd_to ($icd_criteria)"; fontsize = 18)
    icd_panel!(Axis(figure[1, 1]; aspect = DataAspect(), title = "model"), icd_model_speed, icd_model_vx, icd_model_vy)
    hm = icd_panel!(Axis(figure[1, 2]; aspect = DataAspect(), title = "GLORYS"), icd_speed, icd_vx, icd_vy)
    Colorbar(figure[2, 1:2], hm; vertical = false, label = "ice speed (cm/s); arrows ∝ speed (10 cm/s ≈ 100 km)", flipaxis = false)
else
    figure = Figure(size = (1000, 1050))
    hm = icd_panel!(Axis(figure[1, 1]; aspect = DataAspect(),
                         title = "GLORYS mean sea-ice drift, $icd_from to $icd_to ($(length(icd_days)) days; $icd_criteria)"),
                    icd_speed, icd_vx, icd_vy)
    Colorbar(figure[2, 1], hm; vertical = false, label = "ice speed (cm/s); arrows ∝ speed (10 cm/s ≈ 100 km)", flipaxis = false)
end
icd_figure_file = joinpath(figure_dir, "$icd_name.png")
save(icd_figure_file, figure)

jldopen(joinpath(output_dir, "$icd_name.jld2"), "w") do file
    file["from"], file["to"], file["days"] = string(icd_from), string(icd_to), length(icd_days)
    file["x_km"] = collect(icd_x)
    file["vx"], file["vy"], file["speed_cm_s"] = Float32.(icd_vx), Float32.(icd_vy), Float32.(icd_speed)
    file["concentration"] = Float32.(icd_on_map(icd_a))
    if icd_model
        file["model/vx"], file["model/vy"], file["model/speed_cm_s"] = Float32.(icd_model_vx), Float32.(icd_model_vy), Float32.(icd_model_speed)
    end
end
@info "Wrote $icd_figure_file and $(joinpath(output_dir, "$icd_name.jld2"))"
