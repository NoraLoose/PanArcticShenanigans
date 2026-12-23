# A run's sea-ice energy budget by ice-concentration class (diagnostics/sea_ice_energetics.jl, concentration_classes),
# within groups of PAN regions (basins: EUBA + AMBA; shelves: BRTS, KARA, LPES, CHSH; CAA), beside GLORYS's when
# analysis/glorys_sea_ice_energetics_concentration.jl has computed it. The question (claude/sea-ice-investigation-plan.md,
# 19 Dec): GLORYS loses 30–45 % of the wind's work to something other than the ocean drag (R/Pₐ), ours 2–17 %. If that
# is GLORYS's ice being stiffer, its R/Pₐ rises with concentration (low in loose ice, ≥ 0.5 in the compact pack); if it
# is GLORYS's ice–ocean drag being stronger than the coefficients assumed here, its R/Pₐ is about flat.
#
#   julia --project=. analysis/sea_ice_energetics_concentration.jl config.toml
#
# As analysis/sea_ice_energetics.jl (same winds, rotation, coefficients) but with the ocean's top level only (no
# kinetic energy by depth), so lighter. Patch 314: also classes of ice speed (the same speed in both models), and the
# sea-surface tilt's work from the daily mean η (GLORYS's zos). Writes sea_ice_energetics_concentration.md (figure
# folder). CPU.

include("../config.jl")
include("../ice_ocean_drag.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/sea_ice_energetics.jl")
include("../diagnostics/reanalysis_winds.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode, inactive_node
using Oceananigans.Operators: Δxᶠᶜᶜ, Δyᶜᶠᶜ
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")
isfile(ocean_output_file)   || error("No ocean output $ocean_output_file: run panarctic.jl $config_file first")
config["output"]["average_hours"] == 24 || error("sea_ice_energetics_concentration.jl expects daily averages")

classes_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
classes_Nx, classes_Ny = size(classes_grid)[1:2]
classes_Nz   = Int(config["grid"]["Nz"])
classes_area = cell_areas(classes_grid)
classes_pan  = region_masks(classes_grid; set = "PAN")
classes_settings = sea_ice_settings(validation)
classes_ice_config = get(config, "sea_ice", Dict{String, Any}())
classes_drag = ice_ocean_drag(config)   # the run's C_w (ice_ocean_drag.jl: constant, or from z₀)
classes_air_drag = Float64(get(classes_ice_config, "air_ice_momentum_transfer_coefficient",
                               get(classes_ice_config, "air_ice_transfer_coefficient", 1.63e-3)))
classes_wind_dir = atmosphere_wind_dir()
classes_wind = isempty(classes_wind_dir) ? "JRA55-do" : "ERA5 in JRA55-do files ($classes_wind_dir)"
@info "Wind: $classes_wind; air–ice drag $classes_air_drag, ice–ocean drag $classes_drag (top cell)"

classes_ccc = (Center(), Center(), Center())
classes_λ = [λnode(i, j, 1, classes_grid, classes_ccc...) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_φ = [φnode(i, j, 1, classes_grid, classes_ccc...) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_maps = Dict{Any, Any}()
# Distances between neighbouring cell centres (for ∇η, in the cells' own axes like uᵢ, vᵢ) and the wet columns
classes_west  = [Δxᶠᶜᶜ(i,     j, 1, classes_grid) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_east  = [Δxᶠᶜᶜ(i + 1, j, 1, classes_grid) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_south = [Δyᶜᶠᶜ(i, j,     1, classes_grid) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_north = [Δyᶜᶠᶜ(i, j + 1, 1, classes_grid) for i in 1:classes_Nx, j in 1:classes_Ny]
classes_wet   = [!inactive_node(i, j, classes_Nz, classes_grid, classes_ccc...) for i in 1:classes_Nx, j in 1:classes_Ny]

function classes_saved_times(path)
    jldopen(path) do file
        keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
        keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
    end
end
classes_ice_keys, classes_ice_times = classes_saved_times(sea_ice_output_file)
classes_ocean_keys, classes_ocean_times = classes_saved_times(ocean_output_file)
classes_ocean_key = Dict(zip(classes_ocean_times, classes_ocean_keys))
classes_averages = [n for n in eachindex(classes_ice_times)
                    if classes_ice_times[n] > 0 && haskey(classes_ocean_key, classes_ice_times[n])]
isempty(classes_averages) && error("No sea-ice average with an ocean average at the same time")
classes_start = DateTime(config["time"]["start_date"])
classes_dates = [classes_start + Millisecond(round(Int, 1000 * classes_ice_times[n])) - Day(1) for n in classes_averages]

# ## Every average

classes_families = ("CONC" => "concentration", "SPEED" => "ice speed")
classes_results = (Any[], Any[])
classes_codes = (String[], String[])
jldopen(sea_ice_output_file) do ice_file
    jldopen(ocean_output_file) do ocean_file
        for (t, n) in enumerate(classes_averages)
            ice(name)   = ice_file["timeseries/$name/$(classes_ice_keys[n])"]
            ocean(name) = ocean_file["timeseries/$name/$(classes_ocean_key[classes_ice_times[n]])"]
            Nx, Ny, Nz = classes_Nx, classes_Ny, classes_Nz
            ℵ  = saved_centres(ice("ℵ"), Nx, Ny)
            h  = saved_centres(ice("h"), Nx, Ny)
            uᵢ = saved_faces_at_centres(ice("uᵢ"), Nx, Ny, 1)
            vᵢ = saved_faces_at_centres(ice("vᵢ"), Nx, Ny, 2)
            uₒ = saved_faces_at_centres(saved_top_level(ocean("u"), Nz), Nx, Ny, 1)
            vₒ = saved_faces_at_centres(saved_top_level(ocean("v"), Nz), Nx, Ny, 2)
            wind_kw = isempty(classes_wind_dir) ? dir_kw : (; dir = classes_wind_dir)
            τe, τn, _ = reanalysis_daily_wind_stress(MultiYearJRA55(), classes_dates[t], classes_λ, classes_φ;
                                                     maps = classes_maps, drag = classes_air_drag,
                                                     air_density = sea_ice_energetics_settings.air_density, wind_kw...)
            τx, τy = reanalysis_to_grid_axes(τe, τn, classes_grid)
            η = saved_centres(ocean("η"), Nx, Ny)
            η[.!classes_wet] .= NaN
            ∂η∂x, ∂η∂y = centred_gradient(η, classes_west, classes_east, classes_south, classes_north)
            for (f, classes) in enumerate((concentration_classes(classes_pan, ℵ), speed_classes(classes_pan, uᵢ, vᵢ)))
                isempty(classes_codes[f]) && append!(classes_codes[f], classes.codes)
                push!(classes_results[f], sea_ice_energetics(classes_area, ℵ, h, uᵢ, vᵢ, uₒ, vₒ, τx, τy, classes;
                                                             classes_settings..., drag = classes_drag, ∂η∂x, ∂η∂y))
            end
            @info "Sea-ice energetics by concentration: $(Date(classes_dates[t]))"
        end
    end
end

# ## GLORYS's days and the table

classes_glorys = (Dict{Date, Any}(), Dict{Date, Any}())
for (f, (set, _)) in enumerate(classes_families), d in Date.(classes_dates)
    path = period_file("GLORYS", "sea_ice_energetics_concentration", set, string(d))
    isfile(path) || continue
    file_values = jldopen(file -> Dict(k => file[k] for k in keys(file)), path)
    get(file_values, "with_tilt", false) && (classes_glorys[f][d] = file_values)   # older files (310) have no tilt
end
classes_with_glorys = all(length(g) == length(classes_dates) for g in classes_glorys)
classes_with_glorys ||
    @info "GLORYS by class (with tilt) covers $(length.(classes_glorys)) of the run's $(length(classes_dates)) days: " *
          "left out. analysis/glorys_sea_ice_energetics_concentration.jl --run $config_file"
for f in eachindex(classes_families)
    classes_with_glorys && (classes_glorys[f][Date(first(classes_dates))]["codes"] == classes_codes[f] ||
        error("GLORYS's classes ($(classes_glorys[f][Date(first(classes_dates))]["codes"])) are not the run's"))
end

classes_month(d) = Date(year(d), month(d))
classes_spans = [(Dates.format(m, "yyyy-mm"), findall(d -> classes_month(d) == m, classes_dates))
                 for m in unique(classes_month.(classes_dates))]
length(classes_spans) > 1 && push!(classes_spans, ("Whole run", collect(eachindex(classes_dates))))

# Means over the days of a span, each day weighted by the class's ice area that day (days without the class left out)
function classes_weighted(values, areas)
    keep = isfinite.(values) .& (areas .> 0)
    any(keep) || return NaN
    return sum(values[keep] .* areas[keep]) / sum(areas[keep])
end
classes_run(f, q, c, span) = classes_weighted([getfield(classes_results[f][t], q)[c] for t in span],
                                              [classes_results[f][t].ice_area[c] for t in span])
classes_gl(f, q, c, span)  = classes_weighted([classes_glorys[f][Date(classes_dates[t])][string(q)][c, 1] for t in span],
                                              [classes_glorys[f][Date(classes_dates[t])]["ice_area"][c, 1] for t in span])
classes_area_km2(get_area, c, span) = sum(get_area(t, c) for t in span) / length(span) / 1e6   # mean, km²

classes_io = IOBuffer()
println(classes_io, "# Sea-ice energy budget by ice concentration and by ice speed: $experiment\n")
println(classes_io, "As sea_ice_energetics_pan.md, over classes of ice concentration ℵ and of ice speed within groups of PAN ",
        "regions (BASINS = EUBA + AMBA; SHELVES = BRTS, KARA, LPES, CHSH; CAA = CACH), each day's class from its own ",
        "fields. Means over the days weighted by the class's ice area. Internal stress (strength ∝ exp(−20 (1 − ℵ))) ",
        "should make R/Pₐ rise with ℵ; a different ice–ocean drag would leave it about flat. Speed classes compare ",
        "the two models' ice moving at the same speed. Pₜ: the sea-surface tilt's work −ρᵢℵh g∇η·uᵢ from the daily ",
        "mean η (GLORYS: zos); (R + Pₜ)/Pₐ: the share left for internal stresses once the tilt is counted.\n")
println(classes_io, "Run: wind $classes_wind, Cₐ $classes_air_drag, C_w $classes_drag against its top cell. ",
        classes_with_glorys ? "GLORYS: ERA5 winds, Cₐ 1.63e-3, C_w 5e-3 against its 0.5 m level (assumed: its namelist is not published).\n" :
                              "GLORYS: not computed for these days.\n")
for (f, (set, family)) in enumerate(classes_families)
    println(classes_io, "# By $family\n")
    for (label, span) in classes_spans
        @printf(classes_io, "## %s (%s to %s)\n\n", label, Date(classes_dates[first(span)]), Date(classes_dates[last(span)]) + Day(1))
        println(classes_io, "| Class | Model | Mean area (10³ km²) | Turning | Pₐ (mW/m²) | P_o/Pₐ | D_bl/Pₐ | R/Pₐ | Pₜ/Pₐ | (R + Pₜ)/Pₐ |")
        println(classes_io, "|---|---|---|---|---|---|---|---|---|---|")
        for (c, code) in enumerate(classes_codes[f])
            rows = Tuple{String, Function, Function}[("run", q -> classes_run(f, q, c, span),
                                                      (t, k) -> classes_results[f][t].ice_area[k])]
            classes_with_glorys && push!(rows, ("GLORYS", q -> classes_gl(f, q, c, span),
                                                (t, k) -> classes_glorys[f][Date(classes_dates[t])]["ice_area"][k, 1]))
            for (name, m, get_area) in rows
                Pa = m(:wind_work)
                @printf(classes_io, "| %s | %s | %.0f | %.0f° | %.2f | %.2f | %.2f | %.2f | %.3f | %.2f |\n", code, name,
                        classes_area_km2(get_area, c, span) / 1e3, m(:ice_turning), 1e3 * Pa,
                        m(:ocean_work) / Pa, m(:interface_loss) / Pa, m(:residual) / Pa,
                        m(:tilt_work) / Pa, (m(:residual) + m(:tilt_work)) / Pa)
            end
        end
        println(classes_io)
    end
end
classes_table = String(take!(classes_io))
print(classes_table)
classes_file = joinpath(figure_dir, "sea_ice_energetics_concentration.md")
write(classes_file, classes_table)
@info "Wrote $classes_file"
