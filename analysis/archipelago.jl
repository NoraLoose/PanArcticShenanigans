# The Canadian Arctic Archipelago: why does too little water leave the Arctic through it (and so too much through Fram
# Strait)? Two checks, model against GLORYS on its own grid:
#
#   1. Geometry: the channels' cross-sections along Nares Strait (Kennedy Channel), Jones Sound and Lancaster Sound, from
#      the sea floor sampled every kilometre along each section (nearest cell centre): wet width, cross-sectional area,
#      deepest point. Narrower or shallower channels than GLORYS's point at the bathymetry or the resolution.
#   2. What drives the throughflow: the net transport through each channel (and Davis Strait), and the sea-level
#      difference across the Archipelago, from the Arctic side (Lincoln Sea for Nares; the eastern Beaufort Sea for
#      Jones and Lancaster) to northern Baffin Bay: area-weighted means of η over boxes. A head that is too small points
#      at the large scale (for example the Arctic's steric height, with its salinity); a right head with too little
#      transport points at the channels' resistance (geometry, bottom friction, ice).
#
#   julia +1.13 --project=. analysis/archipelago.jl config.toml [--every 5] [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--output-dir run folder]
#
# The sections are defined here, not in sections.toml (positive into the Arctic: northward through Nares, westward
# through Jones and Lancaster); each end should be on land on both grids (warned otherwise). The model from its daily
# averages (arctic_ocean.jld2: u, v, T, S, η) every `--every` days between `--from` and `--to`; GLORYS on those of the
# same days that have its gateway transports (analysis/validation_diagnostics.jl GLORYS --run), from small boxes around
# each section and over each sea-level box (downloaded once). Offline transports, from daily means, for both.
#
# Writes archipelago.md to `output_dir` and archipelago.png to `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")
include("../domain.jl")              # φ_south: GLORYS's domain-wide files (validation/glorys.jl)
include("../transports.jl")
include("../validation/glorys.jl")

using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_zstar_scaling!
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Operators: Azᶜᶜᶜ
using CairoMakie, Dates, Printf

# Positive transport flows to the right walking from the first waypoint to the last (transports.jl)
const caa_sections = [("nares_strait",    [-62.0, -72.0], [80.6, 80.3]),    # Kennedy Channel, Greenland to Ellesmere
                      ("jones_sound",     [-84.0, -84.0], [77.0, 75.7]),    # Ellesmere to Devon Island
                      ("lancaster_sound", [-88.0, -88.0], [75.3, 73.0])]    # Devon Island to Brodeur Peninsula (Baffin)
const caa_reference = ("davis_strait", Float64.(section_waypoints()["davis_strait"]["lon"]),
                       Float64.(section_waypoints()["davis_strait"]["lat"]))

# Sea-level boxes (longitude range, latitude range) and the heads across the Archipelago
const caa_boxes = Dict("lincoln_sea"    => ((-70.0, -45.0), (82.0, 84.0)),
                       "beaufort_east"  => ((-135.0, -122.0), (72.0, 75.0)),
                       "baffin_north"   => ((-78.0, -62.0), (74.5, 77.0)))
const caa_heads = [("nares", "lincoln_sea", "baffin_north"), ("jones_lancaster", "beaufort_east", "baffin_north")]

#####
##### 1. Geometry: the sea floor along each section
#####

# Points every `step` km along the great circles through the waypoints, and their distances from the first (km)
function caa_path(lons, lats; step = 1.0)
    points, distances, total = Tuple{Float64, Float64}[], Float64[], 0.0
    for s in 1:length(lons)-1
        a, b = unit_vector(lons[s], lats[s]), unit_vector(lons[s+1], lats[s+1])
        Ω = acos(clamp(dot3(a, b), -1, 1))
        L = 6371.0 * Ω
        n = max(1, ceil(Int, L / step))
        for m in (s == 1 ? 0 : 1):n
            t = m / n
            p = (sin((1 - t) * Ω) .* a .+ sin(t * Ω) .* b) ./ sin(Ω)
            push!(points, (atand(p[2], p[1]), asind(clamp(p[3], -1, 1))))
            push!(distances, total + t * L)
        end
        total += L
    end
    return points, distances
end

# Width (km, where the sea floor is below sea level on both sides of an interval), area (km²) and deepest point (m)
function caa_cross_section(depths, distances)
    width, area = 0.0, 0.0
    for m in 1:length(depths)-1
        Δd = distances[m+1] - distances[m]
        (depths[m] > 0 && depths[m+1] > 0) && (width += Δd)
        area += (depths[m] + depths[m+1]) / 2 * Δd / 1000
    end
    return (; width, area, deepest = maximum(depths))
end

# The model's column depth at each point: the nearest cell centre among those near the section
function caa_model_depths(points, λ, φ, H)
    λs, φs = first.(points), last.(points)
    near = [I for I in CartesianIndices(λ)
            if minimum(φs) - 1 ≤ φ[I] ≤ maximum(φs) + 1 && minimum(λs) - 3 ≤ λ[I] ≤ maximum(λs) + 3]
    x = [unit_vector(λ[I], φ[I]) for I in near]
    return [H[near[argmax([dot3(xᵢ, unit_vector(p...)) for xᵢ in x])]] for p in points]
end

# GLORYS's depth (deptho) at each point: the nearest of its cells in the box around the section
function caa_glorys_depths(points, lons, lats)
    region = BoundingBox(longitude = (minimum(lons) - 1, maximum(lons) + 1), latitude = (minimum(lats) - 1, maximum(lats) + 1))
    static = read_glorys(:depth, GLORYSStatic(), region)
    depth(p) = (d = static.data[argmin(abs.(static.lon .- p[1])), argmin(abs.(static.lat .- p[2]))]; isfinite(d) ? max(d, 0.0) : 0.0)
    return depth.(points)
end

#####
##### The model
#####

caa_every = parse(Int, command_line_option("every", "5"))
caa_start = DateTime(config["time"]["start_date"])
caa_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
caa_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))

caa_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v", "T", "S", "η"))
caa_grid  = caa_saved["u"].grid
caa_times = caa_saved["u"].times
caa_Nx, caa_Ny = size(caa_grid, 1), size(caa_grid, 2)

caa_underlying = caa_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid λnodes(grid, C, C, C)[i, j] is
# cell (i-2, j-2) (coordinate arrays with halo H+2, sliced with H; found 8 Dec 2026, patch 230).
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
caa_λ = [λnode(i, j, 1, caa_underlying, Center(), Center(), Center()) for i in 1:size(caa_underlying, 1), j in 1:size(caa_underlying, 2)]
caa_φ = [φnode(i, j, 1, caa_underlying, Center(), Center(), Center()) for i in 1:size(caa_underlying, 1), j in 1:size(caa_underlying, 2)]
if ndims(caa_λ) == 1   # a latitude-longitude grid: one longitude per i, one latitude per j
    caa_λ, caa_φ = [caa_λ[i] for i in 1:caa_Nx, j in 1:caa_Ny], [caa_φ[j] for i in 1:caa_Nx, j in 1:caa_Ny]
end
caa_λ = mod.(caa_λ .+ 180, 360) .- 180
caa_H = max.(-Array(caa_grid.immersed_boundary.bottom_height[1:caa_Nx, 1:caa_Ny, 1]), 0.0)
caa_A = [Azᶜᶜᶜ(i, j, 1, caa_underlying) for i in 1:caa_Nx, j in 1:caa_Ny]

caa_window   = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
caa_date(n)  = Date(caa_start + Millisecond(round(Int, 1000 * caa_times[n])) - caa_window)
caa_averages = [n for n in findall(>(0), caa_times) if caa_from ≤ caa_date(n) ≤ caa_to]
isempty(caa_averages) && error("No daily average of $experiment between $caa_from and $caa_to")
caa_chosen = caa_averages[1:caa_every:end]

# Geometry on both grids
caa_geometry = Dict{String, NamedTuple}()
for (section, lons, lats) in caa_sections
    points, distances = caa_path(lons, lats)
    model_depths  = caa_model_depths(points, caa_λ, caa_φ, caa_H)
    glorys_depths = caa_glorys_depths(points, lons, lats)
    for (source, depths) in (("model", model_depths), ("GLORYS", glorys_depths))
        (first(depths) > 0 || last(depths) > 0) &&
            @warn "Section $section: an end is in the water on the $source grid (depths $(first(depths)), $(last(depths)) m); widen it"
    end
    caa_geometry[section] = (; distances, model_depths, glorys_depths,
                               model = caa_cross_section(model_depths, distances),
                               glorys = caa_cross_section(glorys_depths, distances))
end

# Transports and sea levels, day by day
caa_box_masks = Dict(name => [(lon[1] ≤ caa_λ[i, j] ≤ lon[2]) & (lat[1] ≤ caa_φ[i, j] ≤ lat[2]) & (caa_H[i, j] > 0)
                              for i in 1:caa_Nx, j in 1:caa_Ny] for (name, (lon, lat)) in caa_boxes)
for (name, mask) in caa_box_masks
    any(mask) || error("Sea-level box $name has no ocean cell on the model grid")
end

caa_all_sections = vcat(caa_sections, [caa_reference])
caa_model_sections = [(section, section_faces(on_architecture(CPU(), caa_grid), lons, lats)...)
                      for (section, lons, lats) in caa_all_sections]
caa_u, caa_v = XFaceField(caa_grid), YFaceField(caa_grid)
caa_T, caa_S = CenterField(caa_grid), CenterField(caa_grid)
caa_model_transports = section_transports(caa_grid, caa_u, caa_v, caa_T, caa_S, caa_model_sections)

caa_series = Dict{Tuple{String, String}, Vector{Float64}}()   # (source, name) => values, on caa_dates[source]
caa_dates  = Dict("model" => Date[], "GLORYS" => Date[])

for (caa_k, n) in enumerate(caa_chosen)
    for (field, name) in ((caa_u, "u"), (caa_v, "v"), (caa_T, "T"), (caa_S, "S"))
        interior(field) .= interior(caa_saved[name][n])
    end
    fill_halo_regions!((caa_T, caa_S))
    η = Array(interior(caa_saved["η"][n]))[:, :, 1]
    update_zstar_scaling!(caa_grid, caa_saved["η"][n])
    push!(caa_dates["model"], caa_date(n))
    for (section, _, _) in caa_all_sections
        push!(get!(caa_series, ("model", section), Float64[]), compute!(caa_model_transports["$(section)_volume"])[1, 1, 1])
    end
    for (name, mask) in caa_box_masks
        push!(get!(caa_series, ("model", name), Float64[]), sum(η[mask] .* caa_A[mask]) / sum(caa_A[mask]))
    end
    caa_k % 20 == 0 && @info @sprintf("Model: %d / %d days (%s)", caa_k, length(caa_chosen), caa_date(n))
end

#####
##### GLORYS, on those days that have its gateway transports
#####

caa_glorys_dir = glorys_transport_dir(config)
caa_dates["GLORYS"] = filter(date -> isfile(joinpath(caa_glorys_dir, "$date.jld2")), caa_dates["model"])
@info "GLORYS: $(length(caa_dates["GLORYS"])) of the $(length(caa_chosen)) days (those with GLORYS transports in $caa_glorys_dir)"

if !isempty(caa_dates["GLORYS"])
    for (section, lons, lats) in caa_all_sections
        glorys_section, region, levels = glorys_section_grid(lons, lats, first(caa_dates["GLORYS"]))
        sᵘ, sᵛ = section_faces(glorys_section, lons, lats)
        caa_series[("GLORYS", section)] = map(caa_dates["GLORYS"]) do date
            u, v, T, S = glorys_section_fields(glorys_section, region, levels, date)
            compute!(section_transports(glorys_section, u, v, T, S, [(section, sᵘ, sᵛ)])["$(section)_volume"])[1, 1, 1]
        end
        @info "GLORYS: section $section done"
    end
    for (name, (lon, lat)) in caa_boxes
        region = BoundingBox(longitude = lon, latitude = lat)
        caa_series[("GLORYS", name)] = map(caa_dates["GLORYS"]) do date
            zos = read_glorys(:free_surface, GLORYSDaily(), region; date)
            weight = [isfinite(zos.data[i, j]) ? cosd(zos.lat[j]) : 0.0 for i in eachindex(zos.lon), j in eachindex(zos.lat)]
            sum(ifelse.(weight .> 0, zos.data, 0.0) .* weight) / sum(weight)
        end
        @info "GLORYS: sea-level box $name done"
    end
end

# The heads across the Archipelago (m)
for source in ("model", "GLORYS"), (head, upstream, downstream) in caa_heads
    haskey(caa_series, (source, upstream)) || continue
    caa_series[(source, "head_$head")] = caa_series[(source, upstream)] .- caa_series[(source, downstream)]
end
for source in ("model", "GLORYS")
    haskey(caa_series, (source, first(first(caa_sections)))) || continue
    caa_series[(source, "archipelago_sum")] = sum(caa_series[(source, section)] for (section, _, _) in caa_sections)
end

#####
##### Tables and figure
#####

caa_format(x, places) = isfinite(x) ? @sprintf("%.*f", places, x) : "–"
function caa_mean(source, name, dates)
    haskey(caa_series, (source, name)) || return NaN
    found = [v for (d, v) in zip(caa_dates[source], caa_series[(source, name)]) if d in dates]
    return isempty(found) ? NaN : sum(found) / length(found)
end
caa_pair(name, dates, places; scale = 1) =
    caa_format(scale * caa_mean("model", name, dates), places) * " / " * caa_format(scale * caa_mean("GLORYS", name, dates), places)

caa_rows = vcat([s for (s, _, _) in caa_sections], ["archipelago_sum", first(caa_reference)])
caa_head_rows = vcat(["head_$h" for (h, _, _) in caa_heads], sort(collect(keys(caa_boxes))))
caa_common = Set(caa_dates["GLORYS"])
caa_months = sort(unique(firstdayofmonth.(caa_dates["model"])))

caa_table = IOBuffer()
println(caa_table, "# Canadian Arctic Archipelago: $experiment\n")
println(caa_table, "Model every $caa_every days from $(first(caa_dates["model"])) to $(last(caa_dates["model"])); GLORYS on ",
        "$(length(caa_dates["GLORYS"])) of those days. Transports positive into the Arctic; heads from the Arctic side to ",
        "northern Baffin Bay (positive drives flow out of the Arctic).\n")

println(caa_table, "## 1. Cross-sections, model / GLORYS (sea floor sampled every km along the section)\n")
println(caa_table, "| Section | wet width (km) | area (km²) | deepest (m) |")
println(caa_table, "|---|---|---|---|")
for (section, _, _) in caa_sections
    g = caa_geometry[section]
    println(caa_table, "| $section | ", caa_format(g.model.width, 0), " / ", caa_format(g.glorys.width, 0), " | ",
            caa_format(g.model.area, 1), " / ", caa_format(g.glorys.area, 1), " | ",
            caa_format(g.model.deepest, 0), " / ", caa_format(g.glorys.deepest, 0), " |")
end

if !isempty(caa_common)
    println(caa_table, "\n## 2. Means over the $(length(caa_common)) days with both, model / GLORYS\n")
    println(caa_table, "| Transport | Sv |\n|---|---|")
    foreach(r -> println(caa_table, "| $r | ", caa_pair(r, caa_common, 2), " |"), caa_rows)
    println(caa_table, "\n| Sea level | cm |\n|---|---|")
    foreach(r -> println(caa_table, "| $r | ", caa_pair(r, caa_common, 1; scale = 100), " |"), caa_head_rows)
    println(caa_table, "\nThe box levels have different references in the model and GLORYS; compare the heads.")
end

println(caa_table, "\n## 3. By month, model / GLORYS\n")
println(caa_table, "| | ", join(Dates.format.(caa_months, "yyyy-mm"), " | "), " |")
println(caa_table, "|---|", repeat("---|", length(caa_months)))
for (r, caa_unit, caa_scale, caa_places) in vcat([(r, "Sv", 1, 2) for r in caa_rows], [("head_$h", "cm", 100, 1) for (h, _, _) in caa_heads])
    cells = map(caa_months) do caa_month
        caa_pair(r, Set(d for d in caa_dates["model"] if firstdayofmonth(d) == caa_month), caa_places; scale = caa_scale)
    end
    println(caa_table, "| $r ($caa_unit) | ", join(cells, " | "), " |")
end

caa_table_file = joinpath(output_dir, "archipelago.md")
write(caa_table_file, take!(caa_table))
print(read(caa_table_file, String))
@info "Wrote $caa_table_file"

caa_figure = Figure(size = (1500, 1000))
Label(caa_figure[0, 1:4], "$experiment: Canadian Arctic Archipelago, model (red) and GLORYS (black)")
caa_day(source) = [Dates.value(d - Date(caa_start)) for d in caa_dates[source]]
for (c, (section, _, _)) in enumerate(caa_sections)
    g = caa_geometry[section]
    ax = Axis(caa_figure[1, c]; title = section, xlabel = "distance along the section (km)", ylabel = "depth (m)",
              yreversed = true)
    lines!(ax, g.distances, g.model_depths; color = :red)
    lines!(ax, g.distances, g.glorys_depths; color = :black)
end
for (c, r) in enumerate(caa_rows)
    ax = Axis(caa_figure[2, c]; title = r, ylabel = "Sv")
    for (source, color) in (("model", :red), ("GLORYS", :black))
        haskey(caa_series, (source, r)) && lines!(ax, caa_day(source), caa_series[(source, r)]; color)
    end
end
for (c, (h, _, _)) in enumerate(caa_heads)
    ax = Axis(caa_figure[3, c]; title = "head $h", ylabel = "cm", xlabel = "days since $(Date(caa_start))")
    for (source, color) in (("model", :red), ("GLORYS", :black))
        haskey(caa_series, (source, "head_$h")) && lines!(ax, caa_day(source), 100 .* caa_series[(source, "head_$h")]; color)
    end
end
caa_figure_file = joinpath(figure_dir, "archipelago.png")
save(caa_figure_file, caa_figure)
@info "Wrote $caa_figure_file"
