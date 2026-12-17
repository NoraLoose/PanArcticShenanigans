# Unit tests of the shared code (test/runtests.jl runs this as a script, like the others):
#
#   julia --project=. test/unit.jl test/configs/ci.toml
#
# Configuration and paths, the domain, the transport sections and formulas, the regions, the content, profile, sea-ice
# and Atlantic Water diagnostics, the validation datasets' own formulas (UDASH's levels, the CDR's projection, the tide
# gauges' windows and pressure), the tide-gauge statistics, and the validation
# settings. The numbers are checked on a small latitude-longitude box with a flat bottom, or on hand-made arrays, where
# they are known exactly.

include("../config.jl")
include("../domain.jl")
include("../transports.jl")
include("../validation_config.jl")
include("../diagnostics/regions.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/atlantic_water.jl")
include("../diagnostics/circulation.jl")
include("../validation/glorys.jl")   # level_interfaces
include("../validation/udash.jl")
include("../validation/noaa_cdr.jl")
include("../validation/kartverket.jl")
include("../diagnostics/tide_gauges.jl")

using Test, Dates
using NumericalEarth.DataWrangling.NCDatasets: NCDataset, defVar   # a small pressure file for the tide gauges
using Oceananigans.Operators: Δyᶠᶜᶜ, Δxᶜᶠᶜ

@testset "Unit tests" begin

@testset "Config and folders" begin
    @test config["experiment"] == "ci"
    @test isdir(output_dir) && basename(output_dir) == "ci"
    @test isdir(figure_dir) && basename(figure_dir) == "ci"
    @test paths_file == abspath(ENV["PANARCTIC_PATHS"])
    @test ocean_content_file("PAN") == joinpath(run_diagnostics_dir, "ocean_content_pan.jld2")
    @test ts_profiles_file("TSAR") == joinpath(run_diagnostics_dir, "ts_profiles_tsar.jld2")

    # A config of an earlier run, with a [paths] section, which is no longer read
    old = joinpath(mktempdir(), "old.toml")
    write(old, read(config_file, String) * "\n[paths]\ndata_dir = \"elsewhere\"\n")
    arguments = copy(ARGS)
    empty!(ARGS); push!(ARGS, old)
    old_run = Module(:OldRun)
    Core.eval(old_run, :(include(path) = Base.include($old_run, path)))
    @test_logs (:warn, r"no longer read") match_mode = :any Base.include(old_run, joinpath(@__DIR__, "..", "config.jl"))
    empty!(ARGS); append!(ARGS, arguments)
end

@testset "Domain" begin
    @test in_model_domain(0, 89.9)                # the pole
    @test in_model_domain(-40, 56)                # the Atlantic, on the projection's central meridian
    @test !in_model_domain(-40, 50)               # south of the Atlantic edge (43.6°N only at the corners)
    @test in_model_domain(-170, 60)               # the Bering Sea
    @test !in_model_domain(-40, 30)               # south of the Atlantic edge
    @test !in_model_domain(100, 30)               # Asia
    box = LatitudeLongitudeGrid(size = (36, 10, 1), longitude = (-180, 180), latitude = (40, 90), z = (-1, 0))
    within = within_model_domain(box)
    @test size(within) == (36, 10)
    @test all(within[:, end])                     # everything north of 85°N
    @test !all(within[:, 1])                      # but not all of 40–45°N
end

@testset "Transport sections" begin
    all_sections = transport_sections(config)
    names = first.(all_sections)
    @test issorted(names)
    @test issubset(["fram_strait", "barents_sea_opening", "bering_strait", "davis_strait"], names)
    @test all(length(lons) == length(lats) ≥ 2 for (_, lons, lats) in all_sections)

    chosen = Dict("transports" => Dict("sections" => ["fram_strait", "bering_strait"]))
    @test first.(transport_sections(chosen)) == ["bering_strait", "fram_strait"]
    @test_throws ErrorException transport_sections(Dict("transports" => Dict("sections" => ["nowhere"])))

    own = Dict("transports" => Dict("sections" => Dict("mine" => Dict("lon" => [1, 2], "lat" => [70, 71]))))
    @test transport_sections(own) == [("mine", [1.0, 2.0], [70.0, 71.0])]

    @test reference_values(Dict()) == (reference_temperature = 0.0, reference_salinity = 34.8)
    @test reference_values(config) == (reference_temperature = 0.0, reference_salinity = 34.8)
end

# A flat-bottomed box: 1° cells from 70°N to 85°N, 1000 m deep in 4 levels, ocean everywhere
H = 1000
underlying = LatitudeLongitudeGrid(size = (30, 15, 4), longitude = (-15, 15), latitude = (70, 85), z = (-H, 0),
                                   halo = (4, 4, 4), topology = (Bounded, Bounded, Bounded))
grid = ImmersedBoundaryGrid(underlying, GridFittedBottom(-H))
T₀, S₀ = 0.0, 34.8
ρc = default_reference_density * default_heat_capacity

@testset "Transports through a section" begin
    # Southward along 0°E from 72°N to 83°N, with a uniform eastward flow of 0.1 m/s
    section = Dict("transports" => Dict("sections" => Dict("meridian" => Dict("lon" => [0, 0], "lat" => [72, 83]))))
    sections = @test_logs (:warn, r"ends in the ocean") (:warn, r"ends in the ocean") match_mode = :any gateway_sections(grid, section)
    name, sᵘ, sᵛ = only(sections)
    @test name == "meridian"
    @test all(==(0), sᵛ) && count(!=(0), sᵘ) ≥ 10
    @test length(unique(filter(!=(0), sᵘ))) == 1  # every face the same way round

    u, v = XFaceField(grid), YFaceField(grid)
    T, S = CenterField(grid), CenterField(grid)
    set!(u, 0.1); set!(T, T₀ + 2); set!(S, S₀)
    transports = section_transports(grid, u, v, T, S, sections; reference_temperature = T₀, reference_salinity = S₀)
    value(key) = (compute!(transports[key]); transports[key][1, 1, 1])

    faces = findall(!=(0), sᵘ)
    expected = 0.1 * H * sum(Δyᶠᶜᶜ(I[1], I[2], 1, grid) for I in faces) * sᵘ[first(faces)] * 1e-6   # Sv
    @test value("meridian_volume") ≈ expected rtol = 1e-5
    @test value("meridian_heat") ≈ ρc * 2 * expected * 1e-6 rtol = 1e-5   # TW
    @test value("meridian_salt") ≈ default_reference_density / 1000 * S₀ * expected * 1e6 rtol = 1e-5
    @test abs(value("meridian_freshwater")) < 1e-6 * abs(expected)          # S = S_ref: no freshwater

    # The open boundaries: a uniform northward flow enters through the south and leaves through the north (no boundary
    # conditions, so that the faces on the edges keep the flow, as on the model's open sides)
    v = YFaceField(grid; boundary_conditions = nothing)
    set!(u, 0); set!(v, 0.1)
    boundaries = section_transports(grid, u, v, T, S, boundary_sections(grid))
    boundary(key) = (compute!(boundaries[key]); boundaries[key][1, 1, 1])
    south = 0.1 * H * sum(Δxᶜᶠᶜ(i, 1, 1, grid) for i in 1:30) * 1e-6
    north = 0.1 * H * sum(Δxᶜᶠᶜ(i, 16, 1, grid) for i in 1:30) * 1e-6
    @test boundary("atlantic_boundary_volume") ≈ south rtol = 1e-5
    @test boundary("pacific_boundary_volume") ≈ -north rtol = 1e-5

    # The metadata saved with the transports
    file = joinpath(mktempdir(), "transports.jld2")
    jldopen(file, "w") do f
        save_transport_metadata!(f, section, sections; reference_density = 1000.0, heat_capacity = 4000.0)
    end
    jldopen(file) do f
        @test f["metadata/units"]["heat"] == "TW"
        @test f["metadata/reference_salinity"] == 34.8
        @test f["sections/meridian/lat"] == [72.0, 83.0]
        @test size(f["sections/meridian/u_faces"]) == (length(faces), 3)
    end
end

@testset "Regions" begin
    for set in region_set_names(validation)
        regions = region_masks(grid; set)
        @test regions.set == set
        @test length(regions.codes) == length(regions.names) == length(regions.masks)
        overlap = sum(Int.(regions.masks[code]) for code in regions.codes)
        @test maximum(overlap) ≤ 1                # no column in two regions
    end
    pan = region_masks(grid; set = "PAN")
    @test count(sum(Int.(pan.masks[code]) for code in pan.codes) .== 1) > 0
    none = region_masks(grid; set = "PAN", within = falses(30, 15))
    @test all(!any(mask) for mask in values(none.masks))
    @test_throws ErrorException region_masks(grid; set = "NOWHERE")
end

@testset "Content and profiles" begin
    T, S = CenterField(grid), CenterField(grid)
    set!(T, T₀ + 2); set!(S, S₀ - 1)
    regions  = region_masks(grid; set = "PAN")
    settings = content_settings(validation)
    content  = ocean_content(grid, T, S, regions; settings...)
    profiles = ts_profiles(grid, T, S, regions)

    volume = vec(sum(profiles.volume, dims = 1))             # of each region
    whole  = length(settings.depth_bounds)                   # the whole water column
    @test content.heat[whole, :] ≈ ρc * 2 .* volume
    @test content.salt[whole, :] ≈ default_reference_density * (S₀ - 1) / 1000 .* volume
    @test content.freshwater[whole, :] ≈ volume ./ S₀
    @test content.freshwater_isohaline ≈ volume ./ S₀        # fresher than S_ref all the way down

    b = findfirst(==(100), settings.depth_bounds)            # the top 100 m: a tenth of the column
    @test content.heat[b, :] ≈ content.heat[whole, :] ./ 10
    @test all(content.heat[b, :] .≤ content.heat[b + 1, :])  # more with depth

    occupied = volume .> 0
    @test all(profiles.temperature[:, occupied] .≈ T₀ + 2)
    @test all(profiles.salinity[:, occupied] .≈ S₀ - 1)
    @test all(isnan, profiles.temperature[:, .!occupied])
end

@testset "Sea ice" begin
    # Four columns of 1 m² in one region, a fifth outside it; ice of 0.5 (below the threshold) and 0.8
    area    = ones(5, 1)
    regions = (; codes = ["R", "EMPTY"], masks = Dict("R" => BitMatrix(reshape([1, 1, 1, 1, 0], 5, 1)),
                                                       "EMPTY" => falses(5, 1)))
    ℵ     = reshape([0.0, 0.1, 0.5, 0.8, 1.0], 5, 1)
    h     = reshape([0.0, 1.0, 2.0, 3.0, 9.0], 5, 1)
    speed = reshape([0.0, 0.2, 0.2, 0.4, 9.0], 5, 1)
    stats = sea_ice_statistics(area, ℵ, h, speed, regions; extent_threshold = 0.15)
    @test stats.area[1]       ≈ 0.1 + 0.5 + 0.8
    @test stats.extent[1]     ≈ 2                          # the cells of 0.5 and 0.8
    @test stats.volume[1]     ≈ 0.1 * 1 + 0.5 * 2 + 0.8 * 3
    @test stats.thickness[1]  ≈ stats.volume[1] / stats.area[1]
    @test stats.mean_speed[1] ≈ 0.3                        # over the two cells of the extent
    @test stats.area[2] == 0 && isnan(stats.thickness[2]) && isnan(stats.mean_speed[2])

    # Without thickness and speed (the CDR), and only where the observation is valid
    valid = BitMatrix(reshape([1, 1, 0, 1, 1], 5, 1))
    stats = sea_ice_statistics(area, ℵ, nothing, nothing, regions; extent_threshold = 0.15, valid)
    @test stats.area[1] ≈ 0.1 + 0.8 && stats.extent[1] ≈ 1
    @test isnan(stats.volume[1]) && isnan(stats.mean_speed[1])

    # Not a number, or out of range: no ice
    stats = sea_ice_statistics(area, reshape([NaN, -1, 2, 0, 0], 5, 1), h, speed, regions; extent_threshold = 0.15)
    @test stats.area[1] ≈ 1 && stats.extent[1] ≈ 1

    # Saved arrays, with and without halos: centres, and faces at the centres
    a = reshape(Float32.(1:20), 4, 5, 1)                   # 2 × 3 interior with a halo of 1
    @test saved_centres(a, 2, 3) == [6 10 14; 7 11 15]
    @test saved_centres(a[2:3, 2:4, :], 2, 3) == saved_centres(a, 2, 3)
    u = reshape(Float64.(1:12), 3, 4)                      # the 3 x-faces of 2 cells, in 4 rows
    @test saved_faces_at_centres(u, 2, 4, 1) == (u[1:2, :] .+ u[2:3, :]) ./ 2
    @test saved_faces_at_centres(u[1:2, :], 2, 4, 1) == u[1:2, :]   # no face beyond the last cell
    @test saved_ice_speed(fill(3.0, 2, 2), fill(4.0, 2, 2), 2, 2) == fill(5.0, 2, 2)
end

@testset "Atlantic Water" begin
    # One column of 100 m cells: a warm layer between cold water above and below. ρ₀cₚ = 1, so the heat is in K m
    top, Δ = collect(0.0:100:900), fill(100.0, 10)
    T = [-1, -0.5, 1, 3, 2, 0.5, -0.5, -1, -1, -1]
    S = 34 .+ 0.001 .* (top .+ 50)                         # linear in depth
    aw = column_atlantic_water(top, Δ, T, S, 0.0, 100.0, 1500.0, 1.0)
    @test aw.has_aw
    @test aw.core_depth ≈ 350 + 100 / 6                    # the parabola through 1, 3 and 2 °C at 250, 350 and 450 m
    @test aw.core_temperature ≈ 3 + 1 / 24
    @test aw.core_salinity ≈ 34 + 0.001 * aw.core_depth
    @test aw.upper_depth ≈ 250 - 200 / 3                   # 0 °C between −0.5 at 150 m and 1 at 250 m
    @test aw.lower_depth ≈ 600                             # between 0.5 at 550 m and −0.5 at 650 m
    @test aw.thickness ≈ aw.lower_depth - aw.upper_depth
    @test aw.heat ≈ 100 * (1 + 3 + 2 + 0.5)                # the warm cells, all inside the layer

    # Warm from the surface to the sea floor: the bounds are those; a flat maximum is not refined
    aw = column_atlantic_water(top, Δ, fill(2.0, 10), S, 0.0, 100.0, 1500.0, 1.0)
    @test (aw.upper_depth, aw.lower_depth, aw.heat) == (0, 1000, 2000)
    @test aw.core_depth == 150                             # the first warmest cell in the range

    # No AW: the warmest cell in the range, no bounds, no heat
    aw = column_atlantic_water(top, Δ, fill(-1.0, 10), S, 0.0, 100.0, 1500.0, 1.0)
    @test !aw.has_aw && aw.heat == 0 && isnan(aw.thickness) && aw.core_temperature == -1
    # A shelf shallower than the core's range
    @test isnothing(column_atlantic_water([0.0], [50.0], [2.0], [34.0], 0.0, 100.0, 1500.0, 1.0))

    @test interpolate_to_depth(top, Δ, S, 10.0) == S[1]   # above the first centre, and below the last
    @test interpolate_to_depth(top, Δ, S, 990.0) == S[end]

    # On the grid (250 m cells): 1 °C down to 500 m, −1 °C below, in every column
    θ, s = CenterField(grid), CenterField(grid)
    set!(θ, (λ, φ, z) -> z > -H / 2 ? 1.0 : -1.0); set!(s, S₀)
    everywhere = (; codes = ["ALL", "NONE"], masks = Dict("ALL" => trues(30, 15), "NONE" => falses(30, 15)))
    stats, columns = atlantic_water(grid, θ, s, everywhere)
    area = sum(Azᶜᶜᶜ(i, j, 1, grid) for i in 1:30, j in 1:15)
    @test all(columns.ocean) && all(columns.has_aw)
    @test all(columns.lower_depth .≈ H / 2) && all(columns.upper_depth .== 0)
    @test stats.ocean_area[1] ≈ area && stats.aw_area[1] ≈ area
    @test stats.heat[1] ≈ ρc * 1 * (H / 2) * area
    @test stats.thickness[1] ≈ H / 2 && stats.core_temperature[1] ≈ 1 && stats.core_salinity[1] ≈ S₀
    @test stats.ocean_area[2] == 0 && isnan(stats.thickness[2])
    @test atlantic_water_file_settings(reference_density = 1000).reference_density == 1000.0
    @test atmosphere_forcing == "jra55"
    @test basename(free_surface_output_file) == "arctic_free_surface.jld2"
end

@testset "Circulation in layers" begin
    # A cell from 40 to 60 m: 10 m of it in 0–50 m, 10 m in 50–200 m, none below 500 m, all of it in 0–∞
    @test layer_overlap(40, 60, 0, 50) == 10 && layer_overlap(40, 60, 50, 200) == 10
    @test layer_overlap(40, 60, 500, Inf) == 0 && layer_overlap(40, 60, 0, Inf) == 20

    # A longitude-latitude grid: i points east (inside; at the first and last columns the one-sided difference is off
    # by a fraction of a degree, less than a cell)
    λ = [lon for lon in -10.0:1.0:10.0, lat in 60.0:1.0:70.0]
    φ = [lat for lon in -10.0:1.0:10.0, lat in 60.0:1.0:70.0]
    @test all(abs(grid_angle(λ, φ, i, j)) < 1e-12 for i in 2:size(λ, 1)-1, j in axes(λ, 2))
    @test abs(grid_angle(λ, φ, 1, 1)) < deg2rad(1)
    # The same points with i and j swapped: i points north (90°), so j points west
    θ = grid_angle(permutedims(λ), permutedims(φ), 5, 3)
    @test θ ≈ π / 2
    u, v = to_grid_directions(1.0, 0.0, θ)   # an eastward flow: along −j
    @test abs(u) < 1e-12 && v ≈ -1
    u, v = to_grid_directions(0.0, 2.0, θ)   # a northward flow: along +i
    @test u ≈ 2 && abs(v) < 1e-12

    # Direction agreement: the same directions (any speeds) 1, opposite −1, at right angles 0
    a = [1.0, 2.0]
    @test direction_agreement([1.0, 0.0], [0.0, 3.0], [2.0, 0.0], [0.0, 1.0], a) ≈ 1
    @test direction_agreement([-1.0, 0.0], [0.0, -3.0], [2.0, 0.0], [0.0, 1.0], a) ≈ -1
    @test abs(direction_agreement([0.0, 1.0], [1.0, 0.0], [1.0, 0.0], [0.0, 1.0], a)) < 1e-12
end

@testset "UDASH levels" begin
    levels = [0.0, 5, 10, 20, 50, 100]
    # Linear between observations close enough, and the shallowest value up to the surface
    @test udash_levels([2.0, 20.0], [1.0, 2.0], levels)[1:4] ≈ [1, 1 + 3/18, 1 + 8/18, 2]
    @test isnan(udash_levels([2.0, 20.0], [1.0, 2.0], levels)[5])          # below the deepest observation
    @test all(isnan, udash_levels([2.0, 30.0], [1.0, 2.0], levels)[2:4])   # 28 m apart: more than 20 m
    @test all(isnan, udash_levels([30.0, 200.0], [1.0, 2.0], levels)[[1, 5, 6]])   # too deep for the surface; 170 m apart
    @test udash_levels([20.0], [3.0], levels)[4] == 3                       # one observation, on a level
    @test all(isnan, udash_levels([NaN], [1.0], levels))
    @test udash_levels([10.0, 10.0, 20.0], [1.0, 9.0, 2.0], levels)[3] == 1 # one value per depth, the first
end

@testset "NOAA/NSIDC CDR projection" begin
    @test all(abs.(cdr_projection(0.0, 90.0)) .< 1e-6)                     # the pole at the origin
    x, y = cdr_projection(-45.0, 70.0)                                      # the central meridian: straight down in y
    @test abs(x) < 1e-6 && y < 0
    x, y = cdr_projection(45.0, 70.0)                                       # 90° east of it: along x
    @test x > 0 && abs(y) < 1e-6
    observed = (; concentration = [0.1 0.2; 0.3 0.4], x = [-25000.0, 0.0], y = [0.0, -25000.0], latitude = nothing)
    cell_x, cell_y = cdr_columns(observed, fill(0.0, 1, 1), fill(90.0, 1, 1), trues(1, 1))
    @test (cell_x[1], cell_y[1]) == (2, 1)                                  # the pole: x = 0, y = 0
    @test cdr_on_columns(observed, cell_x, cell_y) == fill(0.3, 1, 1)
end

@testset "Tide gauges" begin
    @test great_circle_km(10.0, 60.0, 10.0, 61.0) ≈ 6371 * π / 180
    @test great_circle_km(0.0, 89.0, 180.0, 89.0) ≈ 2 * 6371 * π / 180   # over the pole

    # The nearest wet cell: land (bottom ≥ 0) is skipped, however close
    λ = [10.0 * i for i in 1:3, j in 1:3]
    φ = [60.0 + j for i in 1:3, j in 1:3]
    bottom = [-100.0 -50 0; -200 0 0; -300 -20 -10]
    cell = only(nearest_wet_cells([(; lon = 20.0, lat = 62.0)], λ, φ, bottom))   # on the land cell (2, 2)
    @test (cell.i, cell.j) == (2, 1) && cell.depth == 200 && cell.distance_km ≈ great_circle_km(20, 62, 20, 61)
    @test only(nearest_wet_cells([(; lon = 30.0, lat = 63.0)], λ, φ, bottom)).distance_km ≈ 0
    @test_throws ErrorException nearest_wet_cells([(; lon = 0.0, lat = 60.0)], λ, φ, zeros(3, 3))

    # Statistics without the means, over the values both have
    o = [0.1, -0.2, 0.3, 0.0, -0.1]
    s = tide_gauge_statistics(o .+ 5, o)                          # an offset only
    @test s.n == 5 && s.r ≈ 1 && s.rms < 1e-12 && s.σ_model ≈ s.σ_observed
    @test tide_gauge_statistics(-o, o).r ≈ -1
    @test tide_gauge_statistics(2o, o).rms ≈ std(o; corrected = false)
    @test tide_gauge_statistics([NaN; o[2:end]], o).n == 4
    @test isnan(tide_gauge_statistics([1.0, 2.0, NaN], [1.0, 2.0, 3.0]).r)   # fewer than 3

    # Daily means of 6-hour windows, for days with at least 3 of their 4
    ends = [DateTime(2005, 9, 5) + Hour(6k) for k in 1:8]
    model, observed = collect(1.0:8), collect(11.0:18)
    observed[2] = NaN                                             # 3 of 4 on the 5th
    model[6] = model[7] = NaN                                     # 2 of 4 on the 6th
    days, m, obs = daily_means(model, observed, ends, Hour(6))
    @test days == [Date(2005, 9, 5), Date(2005, 9, 6)]
    @test m[1] ≈ (1 + 3 + 4) / 3 && obs[1] ≈ (11 + 13 + 14) / 3
    @test isnan(m[2]) && isnan(obs[2])

    # Kartverket: the synthetic stations and series (test/synthetic_data.jl)
    vardø = only(kartverket_stations(["VAW"]))
    @test vardø.name == "Vardø" && 31 < vardø.lon < 32
    @test_throws ErrorException kartverket_stations(["NOWHERE"])
    times, observation, prediction = kartverket_series("VAW", DateTime(2005, 9, 5), DateTime(2005, 9, 6))
    @test length(times) == 144 && first(times) == DateTime(2005, 9, 5) && all(isfinite, observation)
    window = Hour(3)
    window_ends = [DateTime(2005, 9, 6, 3), DateTime(2005, 9, 6, 9), DateTime(2005, 9, 6, 12), DateTime(2005, 9, 6, 15)]
    residual = kartverket_window_residuals("VAW", window_ends, window)
    @test isnan(residual[2]) && isnan(residual[3])                # no observations from 6 to 12
    t, o, p = kartverket_series("VAW", DateTime(2005, 9, 6, 0, 10), DateTime(2005, 9, 6, 3, 10))
    @test residual[1] ≈ mean(o .- p)                              # the samples in (end − window, end]
    @test isfinite(residual[4])

    # The pressure at the stations: bilinear, across the date line too, and linear in time
    file = joinpath(mktempdir(), "psl.nc")
    lon, lat = [0.0, 90, 180, 270], [60.0, 70, 80]
    f(λ, φ, n) = 100_000 + λ + 10φ + 100n
    NCDataset(file, "c") do ds
        defVar(ds, "lon", lon, ("lon",))
        defVar(ds, "lat", lat, ("lat",))
        defVar(ds, "time", [DateTime(2005, 9, 5) + Hour(3n) for n in 0:2], ("time",))
        defVar(ds, "psl", [f(λ, φ, n) for λ in lon, φ in lat, n in 0:2], ("lon", "lat", "time"))
    end
    stations = [(; lon = 45.0, lat = 65.0), (; lon = -45.0, lat = 75.0)]   # -45° = 315°, between 270° and 0°
    times, p = jra55_station_pressure(file, stations; to = DateTime(2005, 9, 5, 3))
    @test times == [DateTime(2005, 9, 5), DateTime(2005, 9, 5, 3)]
    @test p[:, 1] ≈ [f(45, 65, n) for n in 0:1]
    @test p[:, 2] ≈ [(f(270, 75, n) + f(0, 75, n)) / 2 for n in 0:1]
    @test interpolate_in_time(times, p, DateTime(2005, 9, 5, 1)) ≈ p[1, :] .+ (p[2, :] .- p[1, :]) ./ 3
    @test_throws ErrorException interpolate_in_time(times, p, DateTime(2005, 9, 6))
end

@testset "Validation settings" begin
    settings = content_settings(validation)
    @test last(settings.depth_bounds) == Inf
    @test issorted(settings.depth_bounds)
    @test region_set_names(validation) == ["PAN", "TSAR"]
    @test "GLORYS" in dataset_names && "WOA23" in dataset_names
    @test_throws ErrorException dataset_options("NOWHERE")

    days = Date(2005, 9, 29):Day(1):Date(2005, 10, 2)
    if glorys_means() == "daily"
        @test glorys_folder() == "GLORYS" && glorys_period_length() == Day(1)
        @test glorys_periods(days) == collect(days)
        @test glorys_period_name(Date(2005, 9, 5)) == "2005-09-05"
    end

    dir = glorys_transport_dir(config)
    @test dir == glorys_transport_dir(config)                # the same sections and references, the same folder
    @test isfile(joinpath(dir, "sections.toml"))
    other = Dict("transports" => Dict("sections" => ["fram_strait"]))
    @test glorys_transport_dir(other) != dir
    @test isnothing(read_glorys_transports(config, [Date(1990, 1, 1)]))

    @test level_interfaces([5.0, 15.0, 25.0]) == [0.0, 10.0, 20.0, 30.0]

    # A region cut out of GLORYS's domain-wide files: the points inside its bounds, bounds included
    @test glorys_index_range(0.5:1:9.5, (2, 5)) == 3:5
    @test glorys_index_range(0.5:1:9.5, (0.5, 9.5)) == 1:10
    @test_throws ErrorException glorys_index_range(0.5:1:9.5, (20, 30))
    @test glorys_domain_region().longitude == (-180, 180) && glorys_domain_region().latitude == (φ_south, 90)

    arguments = copy(ARGS)
    append!(ARGS, ["--from", "2005-09-05"])
    @test command_line_option("from") == "2005-09-05"
    @test isnothing(command_line_option("to"))
    @test command_line_option("to", "default") == "default"
    empty!(ARGS); append!(ARGS, arguments)
end

end
