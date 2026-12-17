# The mean circulation of a run against GLORYS's, in four layers, so that the pathways (not only the gateway
# transports) can be checked: the surface layer (0–50 m: the freshwater and the ice, the Beaufort Gyre and the
# Transpolar Drift), the Pacific Water layer (50–200 m: the halocline, where Pacific Winter Water spreads from Bering
# Strait along the Alaskan and Canadian slopes), the Atlantic Water layer (200–500 m: the boundary current along the
# slopes) and the deep layer (500 m to the bottom).
#
#   julia --project=. analysis/circulation_maps.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--zoom pacific] [--output-dir run folder]
#
# --zoom pacific: only the Pacific side, from Bering Strait through the Chukchi and Beaufort Seas and the Archipelago
# to Baffin Bay (longitudes 165°E to 55°W, 63–82°N): finer arrows there; files named ..._pacific_<layer>.png.
#
# Default period: the run's first calendar month. Per layer, the mean velocity over the period: the model's daily
# averages and GLORYS's daily means (the days of the model's averages), each averaged over the layer's depths
# (thickness-weighted over the wet levels), then over time. GLORYS is taken at the GLORYS point nearest each model cell
# centre and turned into the model grid's own directions, so both are drawn and compared on the model grid.
#
# Writes circulation_<from>_<to>.md (per PAN region and layer: mean speed, model / GLORYS, and how well the directions
# agree) and .jld2 (the layer means of both on the model grid) to `output_dir`, and circulation_<from>_<to>_<layer>.png
# (speed in colour, the direction as arrows; model and GLORYS side by side) to `figure_dir`.
#
# Direction agreement in a region: the mean over its columns of cos(angle between the model's and GLORYS's mean
# velocity), weighted by GLORYS's speed times the column's area: 1 = same directions, 0 = unrelated, −1 = opposite.
#
# GLORYS is read from its domain-wide daily files (validation/glorys.jl, analysis/download_glorys.jl); the script stops
# before reading if any of the days' u or v files is missing, rather than downloading them. CPU; reads two GLORYS files
# (~0.2 GB each) and the model's daily u, v per day: minutes per month.

include("../config.jl")
include("../validation_config.jl")   # command_line_option, data_dir
include("../domain.jl")              # φ_south
include("../diagnostics/regions.jl")
include("../diagnostics/circulation.jl")   # layer_overlap, grid_angle, to_grid_directions, direction_agreement
include("../validation/glorys.jl")   # read_glorys, glorys_domain_region, glorys_level_interfaces

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: rnodes
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
using Oceananigans.Operators: Azᶜᶜᶜ
using CairoMakie, Dates, JLD2, Printf

const circ_layers = [(name = "surface",  label = "0–50 m",         top = 0.0,   bottom = 50.0,  speed = 0.25),
                     (name = "pacific",  label = "50–200 m",       top = 50.0,  bottom = 200.0, speed = 0.15),
                     (name = "atlantic", label = "200–500 m",      top = 200.0, bottom = 500.0, speed = 0.10),
                     (name = "deep",     label = "500 m – bottom", top = 500.0, bottom = Inf,   speed = 0.05)]

circ_start = DateTime(config["time"]["start_date"])
circ_from  = Date(command_line_option("from", string(Date(circ_start))))
circ_to    = Date(command_line_option("to", string(lastdayofmonth(circ_from))))

circ_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v"))
circ_grid  = circ_saved["u"].grid
circ_times = circ_saved["u"].times
circ_Nx, circ_Ny, circ_Nz = size(circ_grid)

circ_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
circ_date(t) = Date(circ_start + Millisecond(round(Int, 1000 * t)) - circ_window)
circ_days = [(n, circ_date(circ_times[n])) for n in findall(>(0), circ_times) if circ_from ≤ circ_date(circ_times[n]) ≤ circ_to]
isempty(circ_days) && error("No daily average of $experiment between $circ_from and $circ_to")
circ_from, circ_to = first(circ_days)[2], last(circ_days)[2]

# GLORYS's files for these days must be on disk (no download from here)
circ_glorys_file(name, day) = metadata_path(Metadatum(name; dataset = GLORYSDaily(), date = DateTime(day),
                                                      region = glorys_domain_region(), dir = glorys_dir))
circ_missing = [(day, name) for (_, day) in circ_days for name in (:u_velocity, :v_velocity) if !isfile(circ_glorys_file(name, day))]
isempty(circ_missing) || error("$(length(circ_missing)) GLORYS u/v files missing for $circ_from to $circ_to (first: " *
                               "$(first(circ_missing))): run analysis/download_glorys.jl --from $circ_from --to $circ_to " *
                               "--variables u_velocity,v_velocity first")

#####
##### Geometry (as analysis/eddy_energy.jl): cell centres, sea floor, levels, the window north of 64°N
#####

circ_underlying = circ_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid the coordinate arrays carry
# two more halo points than the grid's halo, so λnodes(grid, Center(), Center(), Center()) returns cell (i-2, j-2)'s
# coordinates at (i, j) (Oceananigans, found 8 Dec 2026 with bathymetry_gridding.jl). λnode(i, j, k, ...) indexes
# the arrays correctly, as the model, the regridding and transports.jl's section_faces do.
circ_λ = [λnode(i, j, 1, circ_underlying, Center(), Center(), Center()) for i in 1:size(circ_underlying, 1), j in 1:size(circ_underlying, 2)]
circ_φ = [φnode(i, j, 1, circ_underlying, Center(), Center(), Center()) for i in 1:size(circ_underlying, 1), j in 1:size(circ_underlying, 2)]
if ndims(circ_λ) == 1
    circ_λ, circ_φ = [circ_λ[i] for i in 1:circ_Nx, j in 1:circ_Ny], [circ_φ[j] for i in 1:circ_Nx, j in 1:circ_Ny]
end
circ_λ = mod.(circ_λ .+ 180, 360) .- 180
circ_H = max.(-Array(circ_grid.immersed_boundary.bottom_height[1:circ_Nx, 1:circ_Ny, 1]), 0.0)
circ_A = [Azᶜᶜᶜ(i, j, 1, circ_underlying) for i in 1:circ_Nx, j in 1:circ_Ny]
circ_zf = Float64.(collect(rnodes(circ_underlying, Face())))   # Nz + 1 interfaces, bottom first
circ_zc = (circ_zf[1:end-1] .+ circ_zf[2:end]) ./ 2

circ_zoom = command_line_option("zoom", "")
circ_zoom in ("", "pacific") || error("--zoom $circ_zoom: only \"pacific\"")
circ_in_pacific_box(λ, φ) = (λ ≥ 165 || λ ≤ -55) && 63 ≤ φ ≤ 82
circ_north = circ_zoom == "pacific" ? findall(circ_in_pacific_box.(circ_λ, circ_φ)) : findall(circ_φ .≥ 64)
isempty(circ_north) && error("No model cell in the window of --zoom $circ_zoom")
circ_is = minimum(I[1] for I in circ_north):maximum(I[1] for I in circ_north)
circ_js = minimum(I[2] for I in circ_north):maximum(I[2] for I in circ_north)
circ_nx, circ_ny = length(circ_is), length(circ_js)
circ_wet = [circ_zc[k] > -circ_H[i, j] for i in circ_is, j in circ_js, k in 1:circ_Nz]
circ_land = [circ_H[i, j] ≤ 0 for i in circ_is, j in circ_js]

# Thickness of each model level inside a layer (depths `top` to `bottom`, m below the surface), and the layer mean of a
# 3-D field on the window; NaN where the column has no wet level in the layer
circ_overlap(upper, lower, layer) = layer_overlap(upper, lower, layer.top, layer.bottom)
circ_weights(layer) = [circ_overlap(-circ_zf[k+1], -circ_zf[k], layer) for k in 1:circ_Nz]
function circ_layer_mean(x, layer)
    w = reshape(circ_weights(layer), 1, 1, :) .* circ_wet
    total = dropdims(sum(w; dims = 3); dims = 3)
    mean = dropdims(sum(x .* w; dims = 3); dims = 3) ./ total
    mean[total .== 0] .= NaN
    return mean
end

# The angle from east to the grid's i direction at each cell centre of the window (diagnostics/circulation.jl)
circ_θ = [grid_angle(circ_λ, circ_φ, i, j) for i in circ_is, j in circ_js]

# A saved face field (interior) at the cell centres of the window, all levels (as eddy_energy.jl)
function circ_centres(a, dim)
    is = dim == 1 ? (circ_is, circ_is .+ 1) : (circ_is, circ_is)
    js = dim == 2 ? (circ_js, circ_js .+ 1) : (circ_js, circ_js)
    wrap(r, N) = mod1.(r, N)
    return (Float64.(a[is[1], js[1], :]) .+ Float64.(a[wrap(is[2], size(a, 1)), wrap(js[2], size(a, 2)), :])) ./ 2
end

#####
##### The model: mean u, v at the centres over the period, then per layer
#####

circ_u, circ_v = zeros(circ_nx, circ_ny, circ_Nz), zeros(circ_nx, circ_ny, circ_Nz)
for (d, (n, date)) in enumerate(circ_days)
    circ_u .+= circ_centres(Array(interior(circ_saved["u"][n])), 1)
    circ_v .+= circ_centres(Array(interior(circ_saved["v"][n])), 2)
    d % 10 == 0 && @info @sprintf("Model: read %d / %d days (%s)", d, length(circ_days), date)
end
circ_u ./= length(circ_days); circ_v ./= length(circ_days)
circ_model = Dict(l.name => (u = circ_layer_mean(circ_u, l), v = circ_layer_mean(circ_v, l)) for l in circ_layers)
circ_u = circ_v = nothing

#####
##### GLORYS: per day, each layer's mean east and north velocity at its points, sampled at the model's cell centres
#####

circ_φmin = max(φ_south, floor(minimum(circ_φ[circ_is, circ_js])) - 1)
circ_region = BoundingBox(longitude = (-180, 180), latitude = (circ_φmin, 90))

# Thickness of each GLORYS level inside a layer, from its interfaces (glorys_level_interfaces: cell centres at the levels)
circ_glorys_weights(depth, layer) = (zf = glorys_level_interfaces(depth); [circ_overlap(zf[k], zf[k+1], layer) for k in eachindex(depth)])

# The layer mean of one GLORYS column (thickness-weighted over its wet levels); NaN if none is wet in the layer
function circ_column_mean(data, i, j, w)
    s = t = 0.0
    for k in eachindex(w)
        x = data[i, j, k]
        (w[k] > 0 && isfinite(x)) || continue
        s += w[k] * x; t += w[k]
    end
    return t > 0 ? s / t : NaN
end

circ_nearest = nothing   # (i, j) of the GLORYS point nearest each model cell centre of the window, set on the first day
circ_glorys_sums = Dict(l.name => (u = zeros(circ_nx, circ_ny), v = zeros(circ_nx, circ_ny),
                                   n = zeros(Int, circ_nx, circ_ny)) for l in circ_layers)
for (d, (_, date)) in enumerate(circ_days)
    ue = read_glorys(:u_velocity, GLORYSDaily(), circ_region; date = DateTime(date))
    vn = read_glorys(:v_velocity, GLORYSDaily(), circ_region; date = DateTime(date))
    if isnothing(circ_nearest)
        Δλ, Δφ = ue.lon[2] - ue.lon[1], ue.lat[2] - ue.lat[1]
        global circ_nearest = [(clamp(round(Int, (circ_λ[i, j] - ue.lon[1]) / Δλ) + 1, 1, length(ue.lon)),
                                clamp(round(Int, (circ_φ[i, j] - ue.lat[1]) / Δφ) + 1, 1, length(ue.lat)))
                               for i in circ_is, j in circ_js]
    end
    for l in circ_layers
        w = circ_glorys_weights(ue.depth, l)
        s = circ_glorys_sums[l.name]
        for J in CartesianIndices(circ_nearest)
            circ_land[J] && continue
            gi, gj = circ_nearest[J]
            x, y = circ_column_mean(ue.data, gi, gj, w), circ_column_mean(vn.data, gi, gj, w)
            (isfinite(x) && isfinite(y)) || continue
            s.u[J] += x; s.v[J] += y; s.n[J] += 1
        end
    end
    @info @sprintf("GLORYS: read %d / %d days (%s)", d, length(circ_days), date)
end

# GLORYS's mean east/north velocity turned into the grid's directions; NaN where GLORYS has no water in the layer on
# every day, or the model has none
circ_glorys = Dict(map(circ_layers) do l
    s = circ_glorys_sums[l.name]
    complete = s.n .== length(circ_days)
    ue, vn = ifelse.(complete, s.u ./ max.(s.n, 1), NaN), ifelse.(complete, s.v ./ max.(s.n, 1), NaN)
    u, v = to_grid_directions(ue, vn, circ_θ)
    model = circ_model[l.name]
    u[isnan.(model.u)] .= NaN; v[isnan.(model.u)] .= NaN
    l.name => (; u, v)
end)

#####
##### Per PAN region and layer: mean speeds and direction agreement
#####

circ_regions = region_masks(circ_grid; set = "PAN")
circ_A_window = circ_A[circ_is, circ_js]
circ_speed(x) = sqrt.(x.u .^ 2 .+ x.v .^ 2)

function circ_region_numbers(mask, layer)
    m, g = circ_model[layer.name], circ_glorys[layer.name]
    sm, sg = circ_speed(m), circ_speed(g)
    cells = mask .& isfinite.(sm) .& isfinite.(sg)
    any(cells) || return (columns = 0, model = NaN, glorys = NaN, agreement = NaN)
    a = circ_A_window[cells]
    return (columns = count(cells), model = sum(sm[cells] .* a) / sum(a), glorys = sum(sg[cells] .* a) / sum(a),
            agreement = direction_agreement(m.u[cells], m.v[cells], g.u[cells], g.v[cells], a))
end

circ_names = Dict(zip(circ_regions.codes, circ_regions.names))
circ_codes = [code for code in circ_regions.codes if any(circ_regions.masks[code][circ_is, circ_js])]
circ_table = Dict((code, l.name) => circ_region_numbers(circ_regions.masks[code][circ_is, circ_js], l)
                  for code in circ_codes for l in circ_layers)

circ_name = "circulation_$(circ_from)_$(circ_to)" * (isempty(circ_zoom) ? "" : "_$circ_zoom")
circ_report = IOBuffer()
println(circ_report, "# Mean circulation: $experiment against GLORYS\n")
println(circ_report, "Mean over $circ_from to $circ_to ($(length(circ_days)) days): the model's daily averages and GLORYS's ",
        "daily means, averaged over each layer's depths (thickness-weighted over the wet levels). GLORYS at the point ",
        "nearest each model cell centre, turned into the grid's directions. Speeds in cm/s, area-weighted over the ",
        "region's columns that have water in the layer in both. Direction agreement: the mean cos(angle) between the two ",
        "mean velocities, weighted by GLORYS's speed and the area (1 same, 0 unrelated, −1 opposite).\n")
println(circ_report, "| Region | ", join(["$(l.label): speed model / GLORYS | agreement" for l in circ_layers], " | "), " |")
println(circ_report, "|---|", repeat("---|", 2length(circ_layers)))
for code in circ_codes
    cells = map(circ_layers) do l
        r = circ_table[(code, l.name)]
        r.columns == 0 ? "— | —" : @sprintf("%.1f / %.1f | %.2f", 100r.model, 100r.glorys, r.agreement)
    end
    println(circ_report, "| $code $(circ_names[code]) | ", join(cells, " | "), " |")
end
circ_report_file = joinpath(output_dir, "$circ_name.md")
write(circ_report_file, take!(circ_report))
print(read(circ_report_file, String))

jldopen(joinpath(output_dir, "$circ_name.jld2"), "w") do file
    file["experiment"] = experiment
    file["from"], file["to"] = string(circ_from), string(circ_to)
    file["days"] = length(circ_days)
    file["lon"], file["lat"] = Float32.(circ_λ[circ_is, circ_js]), Float32.(circ_φ[circ_is, circ_js])
    file["bottom_depth"] = Float32.(circ_H[circ_is, circ_js])
    file["angle"] = Float32.(circ_θ)   # from east to the grid's i direction (radians, anticlockwise)
    for l in circ_layers
        file["layers/$(l.name)/label"] = l.label
        file["layers/$(l.name)/depths"] = [l.top, l.bottom]
        for (source, x) in (("model", circ_model[l.name]), ("glorys", circ_glorys[l.name]))
            file["layers/$(l.name)/$source/u"], file["layers/$(l.name)/$source/v"] = Float32.(x.u), Float32.(x.v)
        end
    end
end
@info "Wrote $circ_report_file and $(joinpath(output_dir, "$circ_name.jld2"))"

#####
##### Figures: one per layer, model and GLORYS side by side on the grid's own cells
#####

# Arrows show the direction only (same length everywhere); the speed is the colour. About 45 arrows across.
circ_step = max(1, round(Int, max(circ_nx, circ_ny) / 45))
function circ_panel!(position, x, title, speed_max)
    ax = Axis(position[1, 1]; title, aspect = DataAspect())
    hidedecorations!(ax)
    speed = circ_speed(x)
    plotted = copy(speed); plotted[circ_land] .= NaN
    hm = heatmap!(ax, 1:circ_nx, 1:circ_ny, plotted; colorrange = (0, speed_max), colormap = :viridis,
                  nan_color = :grey80, highclip = :yellow)
    contour!(ax, 1:circ_nx, 1:circ_ny, circ_H[circ_is, circ_js]; levels = [500.0], color = :white, linewidth = 0.4)
    points = [(i, j) for i in 1:circ_step:circ_nx, j in 1:circ_step:circ_ny if isfinite(speed[i, j]) && speed[i, j] > 0]
    if !isempty(points)
        arrows2d!(ax, first.(points), last.(points), [x.u[p...] / speed[p...] for p in points],
                  [x.v[p...] / speed[p...] for p in points]; lengthscale = 0.8circ_step, color = :black,
                  shaftwidth = 1, tipwidth = 5, tiplength = 5)
    end
    Colorbar(position[2, 1], hm; vertical = false, label = "speed (m/s)", flipaxis = false)
    return ax
end

for l in circ_layers
    figure = Figure(size = isempty(circ_zoom) ? (1500, 850) : (1500, round(Int, 750 * circ_ny / circ_nx) + 150))
    Label(figure[0, 1:2], "$experiment: mean flow $(l.label), $circ_from to $circ_to (arrows: direction; 500 m isobath white)";
          fontsize = 18)
    circ_panel!(figure[1, 1], circ_model[l.name], "model", l.speed)
    circ_panel!(figure[1, 2], circ_glorys[l.name], "GLORYS", l.speed)
    file = joinpath(figure_dir, "$(circ_name)_$(l.name).png")
    save(file, figure)
    @info "Wrote $file"
end
