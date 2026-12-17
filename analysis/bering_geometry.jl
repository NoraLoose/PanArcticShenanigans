# The sea floor in and around Bering Strait, model against GLORYS: is the model's passage smaller or shallower? With
# bering_head.md (a larger head than GLORYS's, a weaker inflow), a smaller or shallower passage would explain part of
# the deficit without more friction per unit area.
#
#   julia --project=. analysis/bering_geometry.jl config.toml [--output-dir run folder]
#
# Mass conservation fixes that what enters through the strait leaves the Chukchi Sea, not how much enters for a given
# head: that is set by what resists the flow. If the along-strait pressure gradient is balanced by quadratic bottom drag,
# g Δη / L = Cd u² / h, so u = √(g Δη h / (Cd L)) and the transport per unit width is u h ∝ h^(3/2): at the same head
# and Cd, the transport scales with ∫ h^(3/2) dy across the section, which weighs depth more than area does. Shallower
# water also feels the same drag more. The table gives, for each section, the wet width, the area ∫ h dy, ∫ h^(3/2) dy,
# the mean and deepest depth; for each box (those of bering_head.jl and the strait between them) the wet area, mean
# depth and volume.
#
# Model, two ways:
#   - sampled: the column depth of the nearest cell centre every km along the section (as for GLORYS), and
#   - faces: the u and v faces the section crosses (transports.jl's section_faces, as the model's transports use them),
#     with their wet areas from the grid (partial cells included): what the model's flow actually passes through. A
#     section at an angle to the grid crosses a staircase of faces longer than the section (by up to √2); widths, areas
#     and ∫ h^(3/2) dy are scaled by the section's length over the staircase's (the factor is in the table).
# GLORYS: its deptho (1/12°, nearest point every km). Each section's ends should be on land on both grids (warned
# otherwise; the waypoints are approximate).
#
# Only the model's grid is needed (from arctic_ocean.jld2): any run on the same grid gives the same answer. Writes
# bering_geometry.md to `output_dir` and bering_geometry.png to `figure_dir` (depth maps on one colour scale, the
# sections, and the depth along each section). CPU only.

include("../config.jl")
include("../validation_config.jl")   # command_line_option, data_dir
include("../domain.jl")              # φ_south (for glorys_domain_region)
include("../transports.jl")          # unit_vector, dot3, section_faces
include("../validation/glorys.jl")   # read_glorys

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Operators: Azᶜᶜᶜ, Axᶠᶜᶜ, Ayᶜᶠᶜ, Δyᶠᶜᶜ, Δxᶜᶠᶜ, Δzᶠᶜᶜ, Δzᶜᶠᶜ
using Oceananigans.Grids: inactive_node
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
using CairoMakie, Printf

# Sections (lon, lat waypoints; ends meant to be on land)
const bg_sections = [("bering_strait",    [-170.0, -167.8], [66.15, 65.60]),   # Chukotka (Cape Dezhnev) to Alaska (Cape Prince of Wales)
                     ("anadyr_strait",    [-172.5, -170.8], [64.60, 63.45]),   # Chukotka (Cape Chaplino) to St Lawrence Island
                     ("shpanberg_strait", [-169.5, -163.5], [63.30, 63.00])]   # St Lawrence Island to Alaska (Yukon delta)

# Boxes: those of bering_head.jl, and the strait between them
const bg_boxes = [("bering_north",  (-172.0, -167.5), (63.8, 65.4)),
                  ("strait",        (-171.0, -166.5), (65.4, 66.8)),
                  ("chukchi_south", (-170.5, -165.5), (66.8, 68.3))]

const bg_map = (longitude = (-176.0, -160.0), latitude = (62.0, 69.5))
const bg_radius = 6371.0e3

#####
##### Sampling the sea floor along a section
#####

# Points every `step` km along the great circles through the waypoints, and their distances from the first (km)
function bg_path(lons, lats; step = 1.0)
    points, distances, total = Tuple{Float64, Float64}[], Float64[], 0.0
    for s in 1:length(lons)-1
        a, b = unit_vector(lons[s], lats[s]), unit_vector(lons[s+1], lats[s+1])
        Ω = acos(clamp(dot3(a, b), -1, 1))
        L = bg_radius / 1e3 * Ω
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

# From depths h (m) every km: wet width (km), area ∫ h dy (km²), ∫ h^(3/2) dy (m^(3/2) km), mean depth over the wet
# width (m), deepest (m). Trapezoids; an interval counts as wet where both ends are.
function bg_profile_measures(h, distances)
    width, area, conductance = 0.0, 0.0, 0.0
    for m in 1:length(h)-1
        Δd = distances[m+1] - distances[m]
        (h[m] > 0 && h[m+1] > 0) && (width += Δd)
        area        += (h[m] + h[m+1]) / 2 * Δd / 1000
        conductance += (h[m]^1.5 + h[m+1]^1.5) / 2 * Δd
    end
    return (; width, area, conductance, mean = width > 0 ? 1000 * area / width : 0.0, deepest = maximum(h))
end

# Nearest model cell centre to each point (among cells near the section)
function bg_model_depths(points, λ, φ, H)
    λs, φs = first.(points), last.(points)
    near = [I for I in CartesianIndices(λ)
            if minimum(φs) - 1 ≤ φ[I] ≤ maximum(φs) + 1 && minimum(λs) - 3 ≤ λ[I] ≤ maximum(λs) + 3]
    x = [unit_vector(λ[I], φ[I]) for I in near]
    return [H[near[argmax([dot3(xᵢ, unit_vector(p...)) for xᵢ in x])]] for p in points]
end

# Nearest GLORYS point to each point (its grid is regular in longitude and latitude); land = 0
function bg_glorys_depths(points, glorys)
    depth(p) = (d = glorys.data[argmin(abs.(glorys.lon .- p[1])), argmin(abs.(glorys.lat .- p[2]))]; isfinite(d) ? max(d, 0.0) : 0.0)
    return depth.(points)
end

# The model's faces crossed by the section: wet width (km), wet area (km²), ∫ h^(3/2) dy over the faces with h each
# face's wet depth, mean and deepest face depth (m), number of wet faces; all scaled by `section_length` (km)
# over the staircase's length (all faces crossed, wet or not)
function bg_face_measures(grid, sᵘ, sᵛ, section_length)
    Nz = size(grid, 3)
    width, area, conductance, deepest, count, staircase = 0.0, 0.0, 0.0, 0.0, 0, 0.0
    faces = vcat([(i, j, :u) for I in findall(!=(0), sᵘ) for (i, j) in (Tuple(I),)],
                 [(i, j, :v) for I in findall(!=(0), sᵛ) for (i, j) in (Tuple(I),)])
    for (i, j, kind) in faces
        loc = kind == :u ? (Face(), Center(), Center()) : (Center(), Face(), Center())
        Δ = kind == :u ? Δyᶠᶜᶜ(i, j, 1, grid) : Δxᶜᶠᶜ(i, j, 1, grid)
        staircase += Δ / 1e3
        wet = [k for k in 1:Nz if !inactive_node(i, j, k, grid, loc...)]
        isempty(wet) && continue
        h = sum(kind == :u ? Δzᶠᶜᶜ(i, j, k, grid) : Δzᶜᶠᶜ(i, j, k, grid) for k in wet)
        width += Δ / 1e3
        area += Δ * h / 1e6
        conductance += h^1.5 * Δ / 1e3
        deepest = max(deepest, h)
        count += 1
    end
    f = section_length / staircase
    return (; width = f * width, area = f * area, conductance = f * conductance,
              mean = width > 0 ? 1000 * area / width : 0.0, deepest, count, factor = f)
end

#####
##### The model's grid
#####

bg_grid = on_architecture(CPU(), FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid)
bg_Nx, bg_Ny = size(bg_grid, 1), size(bg_grid, 2)
bg_underlying = bg_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid the coordinate arrays carry
# two more halo points than the grid's halo, so λnodes(grid, Center(), Center(), Center()) returns cell (i-2, j-2)'s
# coordinates at (i, j) (Oceananigans, found 8 Dec 2026 with bathymetry_gridding.jl). λnode(i, j, k, ...) indexes
# the arrays correctly, as the model, the regridding and transports.jl's section_faces do.
bg_λ = [λnode(i, j, 1, bg_underlying, Center(), Center(), Center()) for i in 1:size(bg_underlying, 1), j in 1:size(bg_underlying, 2)]
bg_φ = [φnode(i, j, 1, bg_underlying, Center(), Center(), Center()) for i in 1:size(bg_underlying, 1), j in 1:size(bg_underlying, 2)]
if ndims(bg_λ) == 1   # a latitude-longitude grid
    bg_λ, bg_φ = [bg_λ[i] for i in 1:bg_Nx, j in 1:bg_Ny], [bg_φ[j] for i in 1:bg_Nx, j in 1:bg_Ny]
end
bg_λ = mod.(bg_λ .+ 180, 360) .- 180
bg_H = max.(-Array(bg_grid.immersed_boundary.bottom_height[1:bg_Nx, 1:bg_Ny, 1]), 0.0)
bg_Δ = sqrt(sum(Azᶜᶜᶜ(I[1], I[2], 1, bg_underlying) for I in CartesianIndices(bg_H) if
                bg_map.longitude[1] ≤ bg_λ[I] ≤ bg_map.longitude[2] && bg_map.latitude[1] ≤ bg_φ[I] ≤ bg_map.latitude[2]) /
           count(I -> bg_map.longitude[1] ≤ bg_λ[I] ≤ bg_map.longitude[2] && bg_map.latitude[1] ≤ bg_φ[I] ≤ bg_map.latitude[2],
                 CartesianIndices(bg_H))) / 1e3
@info @sprintf("Model grid: %d × %d × %d, cells ~%.1f km across near Bering Strait", bg_Nx, bg_Ny, size(bg_grid, 3), bg_Δ)

#####
##### GLORYS's depth over the map region
#####

bg_glorys = read_glorys(:depth, GLORYSStatic(), BoundingBox(; bg_map...))
bg_glorys_H = ndims(bg_glorys.data) == 3 ? bg_glorys.data[:, :, 1] : bg_glorys.data
bg_glorys = (; lon = bg_glorys.lon, lat = bg_glorys.lat, data = bg_glorys_H)
@info @sprintf("GLORYS: %d × %d points (%.3f° × %.3f°)", length(bg_glorys.lon), length(bg_glorys.lat),
               bg_glorys.lon[2] - bg_glorys.lon[1], bg_glorys.lat[2] - bg_glorys.lat[1])

#####
##### Sections
#####

bg_results = map(bg_sections) do (section, lons, lats)
    points, distances = bg_path(lons, lats)
    model_depths  = bg_model_depths(points, bg_λ, bg_φ, bg_H)
    glorys_depths = bg_glorys_depths(points, bg_glorys)
    for (source, h) in (("model", model_depths), ("GLORYS", glorys_depths))
        (first(h) > 0 || last(h) > 0) &&
            @warn "Section $section: an end is in the water on the $source grid (depths $(first(h)), $(last(h)) m); move it onto land"
    end
    sᵘ, sᵛ = section_faces(bg_grid, lons, lats)
    (; section, lons, lats, distances, model_depths, glorys_depths,
       sampled = bg_profile_measures(model_depths, distances),
       faces   = bg_face_measures(bg_grid, sᵘ, sᵛ, last(distances)),
       glorys  = bg_profile_measures(glorys_depths, distances))
end

#####
##### Boxes: wet area, mean depth, volume
#####

function bg_box_measures(lon, lat)
    model = [I for I in CartesianIndices(bg_H) if bg_H[I] > 0 && lon[1] ≤ bg_λ[I] ≤ lon[2] && lat[1] ≤ bg_φ[I] ≤ lat[2]]
    A = [Azᶜᶜᶜ(I[1], I[2], 1, bg_underlying) for I in model]
    model_area, model_volume = sum(A), sum(A .* bg_H[model])
    Δλ, Δφ = deg2rad(bg_glorys.lon[2] - bg_glorys.lon[1]), deg2rad(bg_glorys.lat[2] - bg_glorys.lat[1])
    glorys_area, glorys_volume = 0.0, 0.0
    for (i, λ) in enumerate(bg_glorys.lon), (j, φ) in enumerate(bg_glorys.lat)
        h = bg_glorys.data[i, j]
        (lon[1] ≤ λ ≤ lon[2] && lat[1] ≤ φ ≤ lat[2] && isfinite(h) && h > 0) || continue
        a = bg_radius^2 * Δλ * Δφ * cosd(φ)
        glorys_area += a
        glorys_volume += a * h
    end
    return (model = (area = model_area / 1e9, mean = model_volume / model_area, volume = model_volume / 1e9, cells = length(model)),
            glorys = (area = glorys_area / 1e9, mean = glorys_volume / glorys_area, volume = glorys_volume / 1e9))
end
bg_box_results = [(name, bg_box_measures(lon, lat)) for (name, lon, lat) in bg_boxes]

#####
##### Report
#####

bg_ratio(a, b) = b > 0 ? @sprintf("%.2f", a / b) : "–"
bg_report = IOBuffer()
println(bg_report, "# The sea floor in and around Bering Strait: $experiment against GLORYS\n")
println(bg_report, @sprintf("Model grid cells ~%.1f km across here; GLORYS 1/12° (%.1f km × %.1f km at 65°N). ", bg_Δ,
                            111.2 * cosd(65) * (bg_glorys.lon[2] - bg_glorys.lon[1]), 111.2 * (bg_glorys.lat[2] - bg_glorys.lat[1])),
        "Model *sampled*: nearest cell centre every km; *faces*: the u and v faces the section crosses, with their wet ",
        "depths (what the model's transport passes through); GLORYS: deptho, nearest point every km.\n")
println(bg_report, "## Sections\n")
println(bg_report, "| Section | | wet width (km) | area ∫h dy (km²) | ∫h^(3/2) dy (m^(3/2) km) | mean depth (m) | deepest (m) |")
println(bg_report, "|---|---|---|---|---|---|---|")
for r in bg_results
    for (label, m) in (("model sampled", r.sampled), ("model faces ($(r.faces.count), ×$(@sprintf("%.2f", r.faces.factor)))", r.faces), ("GLORYS", r.glorys))
        println(bg_report, @sprintf("| %s | %s | %.0f | %.2f | %.0f | %.1f | %.0f |", r.section, label, m.width, m.area,
                                    m.conductance, m.mean, m.deepest))
    end
    println(bg_report, "| | faces / GLORYS | ", bg_ratio(r.faces.width, r.glorys.width), " | ", bg_ratio(r.faces.area, r.glorys.area),
            " | ", bg_ratio(r.faces.conductance, r.glorys.conductance), " | ", bg_ratio(r.faces.mean, r.glorys.mean), " | ",
            bg_ratio(r.faces.deepest, r.glorys.deepest), " |")
end
println(bg_report, "\nAt the same head and Cd, quadratic bottom drag gives transports in the ratio of ∫h^(3/2) dy ",
        "(faces / GLORYS). The Anadyr and Shpanberg straits feed Bering Strait from the south (around St Lawrence Island).\n")
println(bg_report, "## Boxes\n")
println(bg_report, "| Box | wet area model / GLORYS (10³ km²) | mean depth (m) | volume (km³) | volume model / GLORYS |")
println(bg_report, "|---|---|---|---|---|")
for ((name, lon, lat), (_, b)) in zip(bg_boxes, bg_box_results)
    println(bg_report, @sprintf("| %s (%.1f° to %.1f°E, %.1f–%.1f°N) | %.1f / %.1f | %.1f / %.1f | %.0f / %.0f | %s |", name,
                                lon[1], lon[2], lat[1], lat[2], b.model.area / 1e3, b.glorys.area / 1e3, b.model.mean,
                                b.glorys.mean, b.model.volume, b.glorys.volume, bg_ratio(b.model.volume, b.glorys.volume)))
end
bg_report_file = joinpath(output_dir, "bering_geometry.md")
write(bg_report_file, take!(bg_report))
print(read(bg_report_file, String))

#####
##### Figure: depth maps on one colour scale, and the depth along each section
#####

bg_colorrange = (0, 80)
bg_figure = Figure(size = (1500, 1000))
Label(bg_figure[0, 1:3], "$experiment: depth around Bering Strait, model and GLORYS (same colour scale)"; fontsize = 18)

bg_rows = findall(j -> any(i -> bg_map.latitude[1] - 1 ≤ bg_φ[i, j] ≤ bg_map.latitude[2] + 1 &&
                               bg_map.longitude[1] - 2 ≤ bg_λ[i, j] ≤ bg_map.longitude[2] + 2, 1:bg_Nx), 1:bg_Ny)
bg_cols = findall(i -> any(j -> bg_map.latitude[1] - 1 ≤ bg_φ[i, j] ≤ bg_map.latitude[2] + 1 &&
                               bg_map.longitude[1] - 2 ≤ bg_λ[i, j] ≤ bg_map.longitude[2] + 2, bg_rows), 1:bg_Nx)
bg_is, bg_js = minimum(bg_cols):maximum(bg_cols), minimum(bg_rows):maximum(bg_rows)
bg_mλ = [λ > 0 ? λ - 360 : λ for λ in bg_λ[bg_is, bg_js]]   # no jump at the date line
bg_mH = [h > 0 ? h : NaN for h in bg_H[bg_is, bg_js]]

bg_axes = [Axis(bg_figure[1, c]; title, xlabel = "longitude", ylabel = "latitude", aspect = 1 / cosd(65),
                limits = (bg_map.longitude, bg_map.latitude)) for (c, title) in enumerate(("model", "GLORYS"))]
surface!(bg_axes[1], bg_mλ, bg_φ[bg_is, bg_js], zeros(size(bg_mH)); color = bg_mH, colormap = :deep, colorrange = bg_colorrange,
         shading = NoShading, nan_color = :tan)
heatmap!(bg_axes[2], bg_glorys.lon, bg_glorys.lat, bg_glorys.data; colormap = :deep, colorrange = bg_colorrange, nan_color = :tan)
Colorbar(bg_figure[1, 3]; colormap = :deep, limits = bg_colorrange, label = "depth (m)", highclip = :black)
for ax in bg_axes
    for r in bg_results
        lines!(ax, r.lons, r.lats; color = :red, linewidth = 2)
    end
    for (name, lon, lat) in bg_boxes
        lines!(ax, [lon[1], lon[2], lon[2], lon[1], lon[1]], [lat[1], lat[1], lat[2], lat[2], lat[1]]; color = :orange, linestyle = :dash)
    end
end

bg_profiles = bg_figure[2, 1:3] = GridLayout()
for (c, r) in enumerate(bg_results)
    ax = Axis(bg_profiles[1, c]; title = r.section, xlabel = "distance along the section (km)", ylabel = "depth (m)", yreversed = true)
    lines!(ax, r.distances, r.model_depths; color = :firebrick, label = "model (nearest cell)")
    lines!(ax, r.distances, r.glorys_depths; color = :black, linestyle = :dash, label = "GLORYS")
    c == 1 && axislegend(ax; position = :cb)
end
bg_figure_file = joinpath(figure_dir, "bering_geometry.png")
save(bg_figure_file, bg_figure)
@info "Wrote $bg_report_file and $bg_figure_file"
