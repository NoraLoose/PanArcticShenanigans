# How the sea floor around Bering Strait comes out on each model grid, from GEBCO and from GLORYS's own deptho, against
# the two datasets on their native grids. No simulation: only grids and bathymetry.
#
#   julia --project=. analysis/bathymetry_gridding.jl config.toml [--output-dir run folder]
#                     [--grids 15:100,10:50,7.5:50,5:50,4:50] [--sources GEBCO2026,GLORYS] [--recompute]
#
# Questions:
#   1. Does gridding put features where they are? Gridding GLORYS's deptho onto a model grid must give back GLORYS's
#      coastline and channels (smoothed, deepened to the minimum depth); a shift of whole cells is a bug. The same for
#      GEBCO. Tested by the registration table: the land/water mask of each gridded field against the native dataset
#      sampled at the same cell centres, for index shifts of −3…3 cells in i and j; the best shift should be (0, 0).
#   2. Is the bathymetry stored with a run (its arctic_ocean.jld2, in the --output-dir folder) the same as gridding it
#      now, and are its cell coordinates the same? (A mismatch would shift every map and section an analysis draws.)
#   3. How do the Bering, Anadyr and Shpanberg sections compare across grids and sources (wet width, area,
#      ∫h^(3/2) dy, first and last wet point)?
#
# Each grid is built as setup.jl builds it (domain.jl's projection and extent, the config's depth, ConformalConicGrid,
# halo 7) with the spacing and Nz given in --grids (spacing_km:Nz; Nz only matters for the regridding cache, whose key
# includes it, and for the faces column: 15 km nz100, 10 km nz50/nz100 and 7.5 km nz50 are cached from the hindcasts).
# Bathymetry as setup.jl: regrid_bathymetry (GEBCO2026) or glorys_bottom_height (GLORYS) with minimum_depth = 15,
# interpolation_passes = 2, major_basins = 1 (keep in step with setup.jl). --recompute regrids GEBCO without the cache
# (the cache is keyed on the grid, the settings and the GEBCO file, not on NumericalEarth's version), and leaves the
# cache as it is. A grid not cached needs ~55 GB of memory and some minutes for GEBCO; GLORYS is always recomputed.
#
# Depths: "column" is the regridded sea floor at the nearest cell centre, every km along the section; "faces" is what
# the model's transports pass through (transports.jl's section_faces, wet depths with the config's bottom cells,
# scaled from the staircase to the section's length, as in bering_geometry.jl).
#
# Writes bathymetry_gridding.md to `output_dir`, bathymetry_gridding_maps.png and bathymetry_gridding_sections.png to
# `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../domain.jl")              # domain_x, domain_y, domain_projection, φ_south
include("../transports.jl")          # unit_vector, dot3, section_faces
include("../validation/glorys.jl")   # read_glorys
isfile(joinpath(@__DIR__, "..", "glorys_bathymetry.jl")) ||
    error("glorys_bathymetry.jl is not in this folder: run from a worktree that has it (main since #65)")
include("../glorys_bathymetry.jl")   # glorys_bottom_height

using NumericalEarth, Oceananigans
using NumericalEarth.DataWrangling: GEBCO2026, Metadatum, metadata_path
using NumericalEarth.DataWrangling.GLORYS: GLORYSStatic
using Oceananigans.OrthogonalSphericalShellGrids: ConformalConicGrid
using Oceananigans.Architectures: on_architecture
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Operators: Δyᶠᶜᶜ, Δxᶜᶠᶜ, Δzᶠᶜᶜ, Δzᶜᶠᶜ
using Oceananigans.Grids: inactive_node
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
using CairoMakie, Printf

#####
##### Settings
#####

const bgr_sections = [("bering_strait",    [-170.0, -167.8], [66.15, 65.60]),   # as bering_geometry.jl
                      ("anadyr_strait",    [-172.5, -170.8], [64.60, 63.45]),
                      ("shpanberg_strait", [-169.5, -163.5], [63.30, 63.00])]
const bgr_map = (longitude = (-176.0, -160.0), latitude = (62.0, 69.5))
const bgr_strait_point = (-168.8, 65.8)   # where the registration shift is converted to km east and north
const bgr_radius = 6371.0e3
const bgr_bathymetry_kw = (; minimum_depth = 15, interpolation_passes = 2, major_basins = 1)   # as setup.jl

bgr_grid_specs = [(parse(Float64, first(split(s, ":"))), parse(Int, last(split(s, ":"))))
                  for s in split(command_line_option("grids", "15:100,10:50,7.5:50,5:50,4:50"), ",")]
bgr_sources = String.(split(command_line_option("sources", "GEBCO2026,GLORYS"), ","))
all(in(("GEBCO2026", "GLORYS")), bgr_sources) || error("--sources: GEBCO2026 and/or GLORYS, not $bgr_sources")
bgr_recompute = "--recompute" in ARGS
bgr_depth = Float64(config["grid"]["depth"])
bgr_bottom = get(config["grid"], "bottom", "partial") == "full" ? GridFittedBottom : PartialCellBottom
bgr_label(spacing) = isinteger(spacing) ? @sprintf("%d km", spacing) : @sprintf("%.1f km", spacing)

#####
##### Helpers
#####

bgr_in_map(λ, φ) = bgr_map.longitude[1] ≤ λ ≤ bgr_map.longitude[2] && bgr_map.latitude[1] ≤ φ ≤ bgr_map.latitude[2]

function bgr_nearest(v, x)
    k = searchsortedfirst(v, x)
    k == 1 && return 1
    k > length(v) && return length(v)
    return abs(v[k] - x) < abs(v[k-1] - x) ? k : k - 1
end

# Depth (m, positive, 0 on land) of a regular native dataset (; lon, lat, data) at its point nearest to (λ, φ)
bgr_native_depth(native, λ, φ) = native.data[bgr_nearest(native.lon, λ), bgr_nearest(native.lat, φ)]

# Points every `step` km along the great circles through the waypoints, and their distances from the first (km)
function bgr_path(lons, lats; step = 1.0)
    points, distances, total = Tuple{Float64, Float64}[], Float64[], 0.0
    for s in 1:length(lons)-1
        a, b = unit_vector(lons[s], lats[s]), unit_vector(lons[s+1], lats[s+1])
        Ω = acos(clamp(dot3(a, b), -1, 1))
        L = bgr_radius / 1e3 * Ω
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

# Wet width (km), ∫h dy (km²), ∫h^(3/2) dy (m^(3/2) km), mean depth (m), deepest (m), first and last wet point (km)
function bgr_profile_measures(h, distances)
    width, area, conductance = 0.0, 0.0, 0.0
    for m in 1:length(h)-1
        Δd = distances[m+1] - distances[m]
        (h[m] > 0 && h[m+1] > 0) && (width += Δd)
        area        += (h[m] + h[m+1]) / 2 * Δd / 1000
        conductance += (h[m]^1.5 + h[m+1]^1.5) / 2 * Δd
    end
    wet = findall(>(0), h)
    first_wet = isempty(wet) ? NaN : distances[first(wet)]
    last_wet  = isempty(wet) ? NaN : distances[last(wet)]
    return (; width, area, conductance, mean = width > 0 ? 1000 * area / width : 0.0, deepest = maximum(h), first_wet, last_wet)
end

# Cell-centre longitudes (−180…180) and latitudes of a grid, as (Nx, Ny) matrices
function bgr_coordinates(grid)
    Nx, Ny = size(grid, 1), size(grid, 2)
    # λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid the coordinate arrays carry two more halo
    # points than the grid's halo, so λnodes(grid, Center(), Center(), Center()) gives cell (i-2, j-2)'s coordinates at
    # (i, j) (found with this script's registration table, 8 Dec 2026: best shift (-2, -2) on every grid).
    λ = [λnode(i, j, 1, grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
    if ndims(λ) == 1
        λ, φ = [λ[i] for i in 1:Nx, j in 1:Ny], [φ[j] for i in 1:Nx, j in 1:Ny]
    end
    return mod.(λ .+ 180, 360) .- 180, φ
end

# Depth at the nearest cell centre to each point (among cells near the points)
function bgr_cell_depths(points, λ, φ, H)
    λs, φs = first.(points), last.(points)
    near = [I for I in CartesianIndices(λ)
            if minimum(φs) - 1 ≤ φ[I] ≤ maximum(φs) + 1 && minimum(λs) - 3 ≤ λ[I] ≤ maximum(λs) + 3]
    x = [unit_vector(λ[I], φ[I]) for I in near]
    return [H[near[argmax([dot3(xᵢ, unit_vector(p...)) for xᵢ in x])]] for p in points]
end

# The faces a section crosses, with their wet depths (as bering_geometry.jl's bg_face_measures)
function bgr_face_measures(grid, sᵘ, sᵛ, section_length)
    Nz = size(grid, 3)
    width, area, conductance, staircase = 0.0, 0.0, 0.0, 0.0
    faces = vcat([(Tuple(I)..., :u) for I in findall(!=(0), sᵘ)], [(Tuple(I)..., :v) for I in findall(!=(0), sᵛ)])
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
    end
    f = staircase > 0 ? section_length / staircase : 1.0
    return (; width = f * width, area = f * area, conductance = f * conductance)
end

# Registration of a gridded depth H on (λ, φ) against `reference(λ, φ)` over the map region: for index shifts
# (di, dj) in −3…3, the fraction of cells whose land/water differs between H(i+di, j+dj) and the reference at (i, j),
# and the mean |depth difference| where both are wet. Returns the table at (0, 0) and at the best shift.
function bgr_registration(H, λ, φ, reference)
    Nx, Ny = size(H)
    window = [I for I in CartesianIndices(H) if bgr_in_map(λ[I], φ[I])]
    R = [reference(λ[I], φ[I]) for I in window]
    scores = Dict{Tuple{Int, Int}, Tuple{Float64, Float64}}()
    for di in -3:3, dj in -3:3
        mismatched, n, difference, nwet = 0, 0, 0.0, 0
        for (I, r) in zip(window, R)
            i, j = I[1] + di, I[2] + dj
            (1 ≤ i ≤ Nx && 1 ≤ j ≤ Ny) || continue
            h = H[i, j]
            n += 1
            mismatched += (h > 0) != (r > 0)
            (h > 0 && r > 0) && (difference += abs(h - r); nwet += 1)
        end
        scores[(di, dj)] = (mismatched / max(n, 1), difference / max(nwet, 1))
    end
    best = argmin(s -> (scores[s][1], abs(s[1]) + abs(s[2])), collect(keys(scores)))   # ties: the smallest shift
    return (; zero = scores[(0, 0)], best, at_best = scores[best], cells = length(window))
end

# A shift (di, dj) in km east and north near the strait: where the gridded features sit relative to the reference
function bgr_shift_km(λ, φ, shift)
    xs = unit_vector(bgr_strait_point...)
    I = argmax([dot3(unit_vector(λ[I], φ[I]), xs) for I in CartesianIndices(λ)])
    i, j = I[1], I[2]
    i₂, j₂ = clamp(i + shift[1], 1, size(λ, 1)), clamp(j + shift[2], 1, size(λ, 2))
    # H(i+di, j+dj) matches the reference at (i, j): the feature drawn at cell (i+di, j+dj) belongs at (i, j)
    east  = (λ[i₂, j₂] - λ[i, j]) * 111.2 * cosd(φ[i, j])
    north = (φ[i₂, j₂] - φ[i, j]) * 111.2
    return east, north
end

#####
##### Native datasets over the map region
#####

bgr_pad = 1.0
bgr_glorys_raw = read_glorys(:depth, GLORYSStatic(), BoundingBox(longitude = bgr_map.longitude .+ (-bgr_pad, bgr_pad),
                                                                 latitude  = bgr_map.latitude  .+ (-bgr_pad, bgr_pad)))
bgr_glorys_data = ndims(bgr_glorys_raw.data) == 3 ? bgr_glorys_raw.data[:, :, 1] : bgr_glorys_raw.data
bgr_glorys = (; lon = bgr_glorys_raw.lon, lat = bgr_glorys_raw.lat,
                data = [isfinite(d) && d > 0 ? d : 0.0 for d in bgr_glorys_data])
@info @sprintf("GLORYS deptho: %d × %d points (%.4f° × %.4f°)", length(bgr_glorys.lon), length(bgr_glorys.lat),
               bgr_glorys.lon[2] - bgr_glorys.lon[1], bgr_glorys.lat[2] - bgr_glorys.lat[1])

function bgr_read_gebco()
    path = metadata_path(Metadatum(:bottom_height; dataset = GEBCO2026(), dir_kw...))
    isfile(path) || error("GEBCO file not found at $path")
    ds = Dataset(path)
    lonname = haskey(ds, "lon") ? "lon" : "longitude"
    latname = haskey(ds, "lat") ? "lat" : "latitude"
    lon, lat = Float64.(ds[lonname][:]), Float64.(ds[latname][:])
    is = findall(l -> bgr_map.longitude[1] - bgr_pad ≤ l ≤ bgr_map.longitude[2] + bgr_pad, lon)
    js = findall(l -> bgr_map.latitude[1]  - bgr_pad ≤ l ≤ bgr_map.latitude[2]  + bgr_pad, lat)
    var = ds["elevation"]
    dimnames(var)[1] == lonname || error("unexpected dimensions $(dimnames(var)) in $path")
    z = Float64.(var[first(is):last(is), first(js):last(js)])
    close(ds)
    @info @sprintf("GEBCO from %s: %d × %d points", path, length(is), length(js))
    return (; lon = lon[is], lat = lat[js], data = max.(-z, 0.0))
end
# GEBCO (a 15″ global file) only when it is a --sources or the run's own sea floor; GLORYS is always the reference
bgr_native = Dict("GLORYS" => bgr_glorys)
if "GEBCO2026" in bgr_sources || get(config["grid"], "bathymetry", "GEBCO2026") == "GEBCO2026"
    bgr_native["GEBCO2026"] = bgr_read_gebco()
end

#####
##### Grids and their bathymetry
#####

function bgr_underlying_grid(spacing_km, Nz)
    z = ExponentialDiscretization(Nz, -bgr_depth, 0; scale = bgr_depth / 4, mutable = true)
    (x₁, x₂), (y₁, y₂) = domain_x, domain_y
    spacing = spacing_km * 1e3
    return ConformalConicGrid(CPU(); size = (round(Int, (x₂ - x₁) / spacing), round(Int, (y₂ - y₁) / spacing), Nz),
                              x = (x₁, x₂), y = (y₁, y₂), domain_projection..., z, halo = (7, 7, 7))
end

function bgr_bottom_height(grid, source)
    source == "GLORYS" && return glorys_bottom_height(grid; bgr_bathymetry_kw...)
    metadatum = Metadatum(:bottom_height; dataset = GEBCO2026(), dir_kw...)
    return bgr_recompute ? regrid_bathymetry(grid, metadatum; bgr_bathymetry_kw..., cache = false) :
                           regrid_bathymetry(grid, metadatum; bgr_bathymetry_kw...)
end

bgr_sections_paths = [(; section, lons, lats, points = bgr_path(lons, lats)[1], distances = bgr_path(lons, lats)[2])
                      for (section, lons, lats) in bgr_sections]
bgr_native_profiles = Dict(source => [[bgr_native_depth(bgr_native[source], p...) for p in s.points]
                                      for s in bgr_sections_paths] for source in keys(bgr_native))

bgr_results = []
for (spacing, Nz) in bgr_grid_specs
    underlying = bgr_underlying_grid(spacing, Nz)
    λ, φ = bgr_coordinates(underlying)
    for source in bgr_sources
        @info "Gridding $source on the $(bgr_label(spacing)) grid ($(size(underlying, 1)) × $(size(underlying, 2)), Nz = $Nz)"
        z_bottom = bgr_bottom_height(underlying, source)
        H = max.(-Array(interior(z_bottom, :, :, 1)), 0.0)
        ib_grid = ImmersedBoundaryGrid(underlying, bgr_bottom(Array(interior(z_bottom, :, :, 1))))
        sections = map(bgr_sections_paths) do s
            depths = bgr_cell_depths(s.points, λ, φ, H)
            sᵘ, sᵛ = section_faces(ib_grid, s.lons, s.lats)
            (; s.section, depths, column = bgr_profile_measures(depths, s.distances),
               faces = bgr_face_measures(ib_grid, sᵘ, sᵛ, last(s.distances)))
        end
        registration = bgr_registration(H, λ, φ, (l, p) -> bgr_native_depth(bgr_native[source], l, p))
        push!(bgr_results, (; spacing, Nz, source, size = (size(underlying, 1), size(underlying, 2)), λ, φ, H,
                              sections, registration, shift_km = bgr_shift_km(λ, φ, registration.best)))
        GC.gc()
    end
end

#####
##### The run's stored grid (if --output-dir has one)
#####

function bgr_check_run()
    isfile(ocean_output_file) || return nothing
    run_grid = on_architecture(CPU(), FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid)
    run_size = (size(run_grid, 1), size(run_grid, 2))
    run_λ, run_φ = bgr_coordinates(run_grid.underlying_grid)
    run_H = max.(-Array(run_grid.immersed_boundary.bottom_height[1:run_size[1], 1:run_size[2], 1]), 0.0)
    run_source = get(config["grid"], "bathymetry", "GEBCO2026")
    fresh = findfirst(r -> r.size == run_size && r.source == run_source, bgr_results)
    if isnothing(fresh)
        @warn "No grid in --grids has the run's size $run_size with $run_source: the run's grid is only registered against the native data"
    end
    coordinate_km = isnothing(fresh) ? NaN :
        maximum(acos(clamp(dot3(unit_vector(run_λ[I], run_φ[I]), unit_vector(bgr_results[fresh].λ[I], bgr_results[fresh].φ[I])), -1, 1))
                for I in CartesianIndices(run_λ)) * bgr_radius / 1e3
    depth_difference = isnothing(fresh) ? NaN : maximum(abs.(run_H .- bgr_results[fresh].H))
    cells_differing = isnothing(fresh) ? -1 : count(abs.(run_H .- bgr_results[fresh].H) .> 0.01)
    registration = bgr_registration(run_H, run_λ, run_φ, (l, p) -> bgr_native_depth(bgr_native[run_source], l, p))
    profiles = [bgr_cell_depths(s.points, run_λ, run_φ, run_H) for s in bgr_sections_paths]
    return (; size = run_size, source = run_source, fresh, coordinate_km, depth_difference, cells_differing,
              registration, shift_km = bgr_shift_km(run_λ, run_φ, registration.best), profiles)
end
bgr_run = bgr_check_run()

#####
##### Report
#####

bgr_report = IOBuffer()
println(bgr_report, "# Gridding the sea floor around Bering Strait: model grids, GEBCO and GLORYS\n")
println(bgr_report, "Config $(basename(config_file)) (depth $(bgr_depth) m, $(nameof(bgr_bottom)) for the faces); ",
        "bathymetry settings $(bgr_bathymetry_kw)$(bgr_recompute ? "; GEBCO regridded without the cache" : "").\n")

println(bgr_report, "## 1. Registration: does gridding put the coast where the dataset has it?\n")
println(bgr_report, "Land/water of each gridded field against the native dataset at the same cell centres, over ",
        "$(bgr_map.longitude)°E × $(bgr_map.latitude)°N. Best shift (di, dj) should be (0, 0); the shift in km says where ",
        "the gridded features sit relative to the dataset near $(bgr_strait_point).\n")
println(bgr_report, "| Grid | source | cells | land/water mismatch at (0, 0) | best shift | mismatch there | features sit (km east, north) | mean |Δh| wet, (0, 0) / best (m) |")
println(bgr_report, "|---|---|---|---|---|---|---|---|")
for r in bgr_results
    g = r.registration
    println(bgr_report, @sprintf("| %s (%d × %d, nz%d) | %s | %d | %.3f | (%d, %d) | %.3f | %+.0f, %+.0f | %.1f / %.1f |",
                                 bgr_label(r.spacing), r.size..., r.Nz, r.source, g.cells, g.zero[1], g.best..., g.at_best[1],
                                 r.shift_km..., g.zero[2], g.at_best[2]))
end

if !isnothing(bgr_run)
    println(bgr_report, "\n## 2. The run's stored grid ($(experiment), $(bgr_run.size[1]) × $(bgr_run.size[2]), $(bgr_run.source))\n")
    g = bgr_run.registration
    if isnothing(bgr_run.fresh)
        println(bgr_report, "- No freshly gridded field of the same size and source to compare with.")
    else
        println(bgr_report, @sprintf("- Cell centres, run file against the grid built now: largest distance %.3f km.", bgr_run.coordinate_km))
        println(bgr_report, @sprintf("- Sea floor, run file against gridding now: largest |difference| %.2f m; %d cells differ by more than 1 cm (the run file holds the immersed boundary's bottom: partial cells adjusted, the sea floor cut at the grid's depth).",
                                     bgr_run.depth_difference, bgr_run.cells_differing))
    end
    println(bgr_report, @sprintf("- Registration against native %s: mismatch %.3f at (0, 0); best shift (%d, %d), mismatch %.3f; features sit %+.0f km east, %+.0f km north.",
                                 bgr_run.source, g.zero[1], g.best..., g.at_best[1], bgr_run.shift_km...))
else
    println(bgr_report, "\n## 2. The run's stored grid\n\nNo $(ocean_output_file): pass --output-dir with a run folder to check it.")
end

println(bgr_report, "\n## 3. Sections\n")
println(bgr_report, "Column: nearest cell centre every km. Faces: what the transports pass through (staircase-scaled). ",
        "Ratio: ∫h^(3/2) dy (faces) over native GLORYS's; under quadratic drag, the transport ratio at the same head and Cd.\n")
for (n, s) in enumerate(bgr_sections_paths)
    println(bgr_report, "### $(s.section) ($(@sprintf("%.0f", last(s.distances))) km)\n")
    println(bgr_report, "| | wet width (km) | ∫h dy (km²) | ∫h^(3/2) dy | mean (m) | deepest (m) | first wet (km) | last wet (km) | faces: width, ∫h dy, ∫h^(3/2) dy | faces / GLORYS ∫h^(3/2) |")
    println(bgr_report, "|---|---|---|---|---|---|---|---|---|---|")
    glorys_conductance = bgr_profile_measures(bgr_native_profiles["GLORYS"][n], s.distances).conductance
    for source in filter(in(keys(bgr_native)), ("GEBCO2026", "GLORYS"))
        m = bgr_profile_measures(bgr_native_profiles[source][n], s.distances)
        println(bgr_report, @sprintf("| native %s | %.0f | %.2f | %.0f | %.1f | %.0f | %.0f | %.0f | | |", source,
                                     m.width, m.area, m.conductance, m.mean, m.deepest, m.first_wet, m.last_wet))
    end
    for r in bgr_results
        m, f = r.sections[n].column, r.sections[n].faces
        println(bgr_report, @sprintf("| %s nz%d, %s | %.0f | %.2f | %.0f | %.1f | %.0f | %.0f | %.0f | %.0f, %.2f, %.0f | %.2f |",
                                     bgr_label(r.spacing), r.Nz, r.source, m.width, m.area, m.conductance, m.mean, m.deepest,
                                     m.first_wet, m.last_wet, f.width, f.area, f.conductance, f.conductance / glorys_conductance))
    end
    if !isnothing(bgr_run)
        m = bgr_profile_measures(bgr_run.profiles[n], s.distances)
        println(bgr_report, @sprintf("| run file (%s) | %.0f | %.2f | %.0f | %.1f | %.0f | %.0f | %.0f | | |", experiment,
                                     m.width, m.area, m.conductance, m.mean, m.deepest, m.first_wet, m.last_wet))
    end
    println(bgr_report)
end
bgr_report_file = joinpath(output_dir, "bathymetry_gridding.md")
write(bgr_report_file, take!(bgr_report))
print(read(bgr_report_file, String))

#####
##### Figures
#####

bgr_colorrange = (0, 80)
bgr_colors = Makie.wong_colors()
bgr_wet(native) = Float64.(native.data .> 0)

# Maps: one row per source; native dataset first, then each grid; the native coastline in red on every panel
function bgr_map_panel!(ax, r)
    rows = findall(j -> any(i -> bgr_in_map(r.λ[i, j], r.φ[i, j]), axes(r.λ, 1)), axes(r.λ, 2))
    cols = findall(i -> any(j -> bgr_in_map(r.λ[i, j], r.φ[i, j]), rows), axes(r.λ, 1))
    is, js = max(1, minimum(cols) - 3):min(size(r.λ, 1), maximum(cols) + 3), max(1, minimum(rows) - 3):min(size(r.λ, 2), maximum(rows) + 3)
    mλ = [l > 0 ? l - 360 : l for l in r.λ[is, js]]
    mH = [h > 0 ? h : NaN for h in r.H[is, js]]
    surface!(ax, mλ, r.φ[is, js], zeros(size(mH)); color = mH, colormap = :deep, colorrange = bgr_colorrange,
             shading = NoShading, nan_color = :tan)
end

bgr_ncols = 1 + length(bgr_grid_specs)
bgr_maps = Figure(size = (330 * bgr_ncols + 120, 330 * length(bgr_sources) + 80))
Label(bgr_maps[0, 1:bgr_ncols], "Sea floor around Bering Strait on each grid; red: the source's own coastline (native)"; fontsize = 16)
for (row, source) in enumerate(bgr_sources)
    native = bgr_native[source]
    thin = source == "GEBCO2026" ? 4 : 1   # GEBCO's 15″ thinned for the map (not for the numbers)
    for col in 1:bgr_ncols
        panel_title = col == 1 ? "$source native" : "$source on $(bgr_label(bgr_grid_specs[col-1][1]))"
        ax = Axis(bgr_maps[row, col]; title = panel_title, aspect = 1 / cosd(65), limits = (bgr_map.longitude, bgr_map.latitude),
                  xticklabelsize = 9, yticklabelsize = 9)
        if col == 1
            heatmap!(ax, native.lon[1:thin:end], native.lat[1:thin:end],
                     [d > 0 ? d : NaN for d in native.data[1:thin:end, 1:thin:end]];
                     colormap = :deep, colorrange = bgr_colorrange, nan_color = :tan)
        else
            r = bgr_results[findfirst(r -> r.spacing == bgr_grid_specs[col-1][1] && r.source == source, bgr_results)]
            bgr_map_panel!(ax, r)
        end
        contour!(ax, native.lon, native.lat, bgr_wet(native); levels = [0.5], color = :red, linewidth = 0.8)
        for s in bgr_sections
            lines!(ax, s[2], s[3]; color = :orange, linewidth = 1.5)
        end
    end
end
Colorbar(bgr_maps[1:length(bgr_sources), bgr_ncols + 1]; colormap = :deep, limits = bgr_colorrange, label = "depth (m)",
         highclip = :black)
bgr_maps_file = joinpath(figure_dir, "bathymetry_gridding_maps.png")
save(bgr_maps_file, bgr_maps)

# Sections: one row per section, one column per source; native GEBCO (grey) and GLORYS (black dashed) on every panel
bgr_profiles = Figure(size = (650 * length(bgr_sources), 300 * length(bgr_sections) + 60))
Label(bgr_profiles[0, 1:length(bgr_sources)], "Depth along the sections: gridded (colours) against native GEBCO (grey) and GLORYS (black dashed)"; fontsize = 16)
for (n, s) in enumerate(bgr_sections_paths), (c, source) in enumerate(bgr_sources)
    ax = Axis(bgr_profiles[n, c]; title = "$(s.section): $source on the model grids", xlabel = "distance along the section (km)",
              ylabel = "depth (m)", yreversed = true)
    haskey(bgr_native_profiles, "GEBCO2026") &&
        lines!(ax, s.distances, bgr_native_profiles["GEBCO2026"][n]; color = (:grey, 0.7), linewidth = 1, label = "GEBCO native")
    lines!(ax, s.distances, bgr_native_profiles["GLORYS"][n]; color = :black, linestyle = :dash, label = "GLORYS native")
    for (k, r) in enumerate(filter(r -> r.source == source, bgr_results))
        lines!(ax, s.distances, r.sections[n].depths; color = bgr_colors[mod1(k, length(bgr_colors))], linewidth = 1.5,
               label = bgr_label(r.spacing))
    end
    if !isnothing(bgr_run) && bgr_run.source == source
        lines!(ax, s.distances, bgr_run.profiles[n]; color = :red, linestyle = :dot, linewidth = 2, label = "run file")
    end
    n == 1 && axislegend(ax; position = :rb, labelsize = 9, framevisible = false)
end
bgr_profiles_file = joinpath(figure_dir, "bathymetry_gridding_sections.png")
save(bgr_profiles_file, bgr_profiles)
@info "Wrote $bgr_report_file, $bgr_maps_file and $bgr_profiles_file"
