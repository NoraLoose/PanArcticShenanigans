# Where the landfast basal stress acts in a run, and what the ice does there, against GLORYS (which has none: LIM2),
# by region (claude/sea-ice-investigation-plan.md, 18 Dec: NumericalEarth's sea_ice_dynamics switches on Lemieux's basal
# stress by default, so all our runs have it).
#
#   julia --project=. analysis/landfast_diagnostics.jl [config.toml]
#
# For every daily mean, over the cells with ice (ℵ > extent_threshold):
#   grounded     (model) the basal stress is on: H < 30 m and h > H ℵ / k₁ (ClimaSeaIce's LandfastBasalStress with
#                NumericalEarth's defaults k₁ = 8, k₂ = 15, C = 20; from the daily means of h and ℵ, so approximate)
#   shallow      water shallower than 30 m (each model's own sea floor): where grounding is possible at all
#   stationary   daily mean ice speed below 0.5 cm/s
# and, per region, the areas (10³ km²) and area-weighted mean speeds (cm/s) of the model in grounded, shallow and deep
# ice, and of GLORYS in shallow and deep ice. GLORYS from its daily siconc, usi, vsi over the domain-wide box (as the
# drift split), on its own cells and sea floor.
# Writes landfast_<set>.md (figure folder): by month and over the run, means of the daily values. CPU.

include("../config.jl")
include("../validation_config.jl")
include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/surface_heat.jl")
include("../validation/glorys.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")

const landfast_k₁ = 8.0
const landfast_k₂ = 15.0
const landfast_C  = 20.0
const landfast_H  = 30.0      # m: no grounding in deeper water
const landfast_still = 0.005  # m/s

landfast_threshold = sea_ice_settings(validation).extent_threshold
landfast_basal = get(get(config, "sea_ice", Dict()), "basal_stress", "lemieux")
@info "Run's basal stress: $landfast_basal"

# The model's grid, cells and sea floor
landfast_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
landfast_Nx, landfast_Ny = size(landfast_grid)[1:2]
landfast_area = cell_areas(landfast_grid)
landfast_depth = Float64.(-Array(landfast_grid.immersed_boundary.bottom_height[1:landfast_Nx, 1:landfast_Ny, 1]))
landfast_sets = [region_masks(landfast_grid; set) for set in region_set_names(validation)]

# GLORYS's cells and sea floor over the domain-wide box, its regions inside the model domain
landfast_keys, landfast_times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
config["output"]["average_hours"] == 24 || error("landfast_diagnostics.jl expects daily averages")
landfast_start = DateTime(config["time"]["start_date"])
landfast_average_of_day = Dict(Date(landfast_start + Millisecond(round(Int, 1000 * t)) - Day(1)) => n
                               for (n, t) in enumerate(landfast_times) if t > 0)
landfast_days = sort(collect(keys(landfast_average_of_day)))

landfast_region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
landfast_glorys_grid, _, _ = glorys_grid(landfast_region, first(landfast_days); dataset = GLORYSDaily())
landfast_gNx, landfast_gNy = size(landfast_glorys_grid)[1:2]
landfast_glorys_area = cell_areas(landfast_glorys_grid)
landfast_glorys_depth = Float64.(-Array(landfast_glorys_grid.immersed_boundary.bottom_height[1:landfast_gNx, 1:landfast_gNy, 1]))
landfast_glorys_within = within_model_domain(landfast_glorys_grid)
landfast_glorys_sets = [region_masks(landfast_glorys_grid; set, within = landfast_glorys_within)
                        for set in region_set_names(validation)]

# Sums of one day for one region set: areas (m²) and area × speed (m³/s), per region
const landfast_quantities = (:ice, :grounded, :shallow, :deep, :still,
                             :glorys_ice, :glorys_shallow, :glorys_deep, :glorys_still)

function landfast_day(regions, glorys_regions, h, ℵ, speed, gℵ, gspeed)
    R = length(regions.codes)
    areas  = Dict(q => zeros(R) for q in landfast_quantities)
    speeds = Dict(q => zeros(R) for q in landfast_quantities)
    finite(x) = isfinite(x) ? x : 0.0
    ice = (finite.(ℵ) .> landfast_threshold) .& isfinite.(speed)
    δh = max.(0, finite.(h) .- landfast_depth .* finite.(ℵ) ./ landfast_k₁)
    grounded = ice .& (landfast_depth .< landfast_H) .& (δh .> 0)
    shallow = ice .& (landfast_depth .< landfast_H)
    gice = (finite.(gℵ) .> landfast_threshold) .& isfinite.(gspeed)
    masks = (; ice, grounded, shallow, deep = ice .& .!shallow, still = ice .& (finite.(speed) .< landfast_still),
               glorys_ice = gice, glorys_shallow = gice .& (landfast_glorys_depth .< landfast_H),
               glorys_deep = gice .& (landfast_glorys_depth .≥ landfast_H),
               glorys_still = gice .& (finite.(gspeed) .< landfast_still))
    for (r, code) in enumerate(regions.codes)
        for q in landfast_quantities
            glorys = startswith(string(q), "glorys")
            cells = getfield(masks, q) .& (glorys ? glorys_regions.masks[code] : regions.masks[code])
            a = glorys ? landfast_glorys_area : landfast_area
            s = glorys ? gspeed : speed
            areas[q][r]  = sum(a[cells]; init = 0.0)
            speeds[q][r] = sum(a[cells] .* s[cells]; init = 0.0)
        end
    end
    return areas, speeds
end

# ## Every day

landfast_results = [Any[] for _ in landfast_sets]
jldopen(sea_ice_output_file) do file
    for day in landfast_days
        n = landfast_average_of_day[day]
        saved(name) = file["timeseries/$name/$(landfast_keys[n])"]
        h = saved_centres(saved("h"), landfast_Nx, landfast_Ny)
        ℵ = saved_centres(saved("ℵ"), landfast_Nx, landfast_Ny)
        speed = saved_ice_speed(saved("uᵢ"), saved("vᵢ"), landfast_Nx, landfast_Ny)
        glorys(name) = (v = read_glorys(name, GLORYSDaily(), landfast_region; date = day);
                        size(v.data) == (landfast_gNx, landfast_gNy) || error("GLORYS's $name is not on its deptho grid");
                        v.data)
        gℵ = glorys(:sea_ice_concentration)
        gspeed = hypot.(glorys(:sea_ice_u_velocity), glorys(:sea_ice_v_velocity))
        for (s, regions) in enumerate(landfast_sets)
            push!(landfast_results[s], landfast_day(regions, landfast_glorys_sets[s], h, ℵ, speed, gℵ, gspeed))
        end
        @info "Landfast diagnostics: $day"
    end
end

# ## Tables

landfast_month(d) = Date(year(d), month(d))
for (s, regions) in enumerate(landfast_sets)
    results = landfast_results[s]
    T = length(results)
    months = unique(landfast_month.(landfast_days))
    spans = [(Dates.format(m, "yyyy-mm"), findall(d -> landfast_month(d) == m, landfast_days)) for m in months]
    length(spans) > 1 && push!(spans, ("Whole run", collect(1:T)))

    io = IOBuffer()
    println(io, "# Landfast basal stress: where it acts and what the ice does, $experiment (basal stress: $landfast_basal), ",
            "$(regions.set) regions\n")
    println(io, "Means of the daily values. Areas in 10³ km² over the cells with ice; grounded: H < $(Int(landfast_H)) m ",
            "and h > H ℵ / $(Int(landfast_k₁)) (the model's daily means); shallow: H < $(Int(landfast_H)) m; still: daily ",
            "mean speed < $(100 * landfast_still) cm/s. Speeds: area-weighted means, cm/s. Model / GLORYS.\n")
    for (label, span) in spans
        @printf(io, "## %s (%s to %s)\n\n", label, first(landfast_days[span]), last(landfast_days[span]) + Day(1))
        println(io, "| Region | Ice area | Shallow ice area | Grounded (model) | Still ice area | Speed shallow | Speed deep | Speed grounded (model) |")
        println(io, "|---|---|---|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            area(q) = sum(results[t][1][q][r] for t in span) / length(span) / 1e9
            speed(q) = (a = sum(results[t][1][q][r] for t in span); a > 0 ? 100 * sum(results[t][2][q][r] for t in span) / a : NaN)
            (area(:ice) > 0 || area(:glorys_ice) > 0) || continue
            grounded_share = area(:ice) > 0 ? 100 * area(:grounded) / area(:ice) : 0.0
            @printf(io, "| %s %s | %.0f / %.0f | %.0f / %.0f | %.0f (%.0f %%) | %.0f / %.0f | %.1f / %.1f | %.1f / %.1f | %.1f |\n",
                    code, regions.names[r], area(:ice), area(:glorys_ice), area(:shallow), area(:glorys_shallow),
                    area(:grounded), grounded_share, area(:still), area(:glorys_still), speed(:shallow),
                    speed(:glorys_shallow), speed(:deep), speed(:glorys_deep), speed(:grounded))
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "landfast_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
