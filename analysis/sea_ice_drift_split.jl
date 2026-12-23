# A run's ice drift split into the ocean current under the ice and the slip, by region, for every daily mean
# (diagnostics/sea_ice_drift_split.jl). Says whether the ice is too fast because the ocean under it moves too fast or
# because it slips too fast over the ocean, before any new twin is run (claude/sea-ice-investigation-plan.md, step 2).
#
#   julia --project=. analysis/sea_ice_drift_split.jl [config.toml]
#
# Reads arctic_sea_ice.jld2 (ℵ, uᵢ, vᵢ) and arctic_ocean.jld2 (u, v of the top level, and the grid) from `output_dir`;
# the two files' averages are matched by their times. Writes, for each region set of validation.toml (e.g. _pan, _tsar):
#   sea_ice_drift_split_<set>.jld2 (diagnostics folder, as sea_ice_<set>.jld2): (region, average) ice_speed,
#       current_along, slip_along, current_speed, slip_speed (m/s), ice_area (m²), ocean_stress, ocean_stress_along
#       (N/m², with the run's ice_ocean_drag_coefficient against its top cell), with "dates" (each average's start),
#       "times" and "average_hours"
#   sea_ice_drift_split_<set>.md (figure folder): by month and over the run, per region, means of the daily values, cm/s
# plotting/sea_ice_drift_split.jl puts several runs side by side.
#
# Runs on the CPU, after the run. Reads the whole 3-D u and v of each day (~60 MB each at 15 km nz50).

include("../config.jl")
include("../ice_ocean_drag.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_drift_split.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")
isfile(ocean_output_file)   || error("No ocean output $ocean_output_file: run panarctic.jl $config_file first")

drift_split_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
drift_split_Nx, drift_split_Ny = size(drift_split_grid)[1:2]
drift_split_Nz   = Int(config["grid"]["Nz"])
drift_split_area = cell_areas(drift_split_grid)
drift_split_sets = [region_masks(drift_split_grid; set) for set in region_set_names(validation)]
drift_split_settings = sea_ice_settings(validation)
drift_split_drag = ice_ocean_drag(config)   # the run's C_w (ice_ocean_drag.jl: constant, or from z₀)

# The saved averages of a file: their iterations (keys) and times (s, the end of each window)
function drift_split_saved_times(path)
    jldopen(path) do file
        keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
        keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
    end
end
drift_split_ice_keys, drift_split_ice_times = drift_split_saved_times(sea_ice_output_file)
drift_split_ocean_keys, drift_split_ocean_times = drift_split_saved_times(ocean_output_file)
drift_split_ocean_key = Dict(zip(drift_split_ocean_times, drift_split_ocean_keys))

# The averages after the initial state, with an ocean average at the same time
drift_split_averages = [n for n in eachindex(drift_split_ice_times)
                        if drift_split_ice_times[n] > 0 && haskey(drift_split_ocean_key, drift_split_ice_times[n])]
isempty(drift_split_averages) && error("No sea-ice average with an ocean average at the same time")
length(drift_split_averages) < count(>(0), drift_split_ice_times) &&
    @warn "Some sea-ice averages have no ocean average at the same time: left out"

drift_split_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
drift_split_start  = DateTime(config["time"]["start_date"])
drift_split_dates  = [drift_split_start + Millisecond(round(Int, 1000 * drift_split_ice_times[n])) - drift_split_window
                      for n in drift_split_averages]

# ## Every average

drift_split_results = [Any[] for _ in drift_split_sets]
jldopen(sea_ice_output_file) do ice_file
    jldopen(ocean_output_file) do ocean_file
        for n in drift_split_averages
            ice(name)   = ice_file["timeseries/$name/$(drift_split_ice_keys[n])"]
            ocean(name) = saved_top_level(ocean_file["timeseries/$name/$(drift_split_ocean_key[drift_split_ice_times[n]])"],
                                          drift_split_Nz)
            Nx, Ny = drift_split_Nx, drift_split_Ny
            ℵ  = saved_centres(ice("ℵ"), Nx, Ny)
            uᵢ = saved_faces_at_centres(ice("uᵢ"), Nx, Ny, 1)
            vᵢ = saved_faces_at_centres(ice("vᵢ"), Nx, Ny, 2)
            uₒ = saved_faces_at_centres(ocean("u"), Nx, Ny, 1)
            vₒ = saved_faces_at_centres(ocean("v"), Nx, Ny, 2)
            for (s, regions) in enumerate(drift_split_sets)
                push!(drift_split_results[s], sea_ice_drift_split(drift_split_area, ℵ, uᵢ, vᵢ, uₒ, vₒ, regions;
                                                                  drift_split_settings..., drag = drift_split_drag))
            end
        end
    end
end
@info @sprintf("Ice drift split of %d averages, %s to %s", length(drift_split_averages), Date(first(drift_split_dates)),
               Date(last(drift_split_dates) + drift_split_window))

# ## Files and tables

sea_ice_drift_split_file(set) = joinpath(run_diagnostics_dir, "sea_ice_drift_split_$(lowercase(set)).jld2")

# The mean over averages a:b of a quantity, leaving out the days without ice in the region (NaN)
function drift_split_mean(results, q, r, span)
    x = filter(isfinite, [getfield(results[t], q)[r] for t in span])
    return isempty(x) ? NaN : sum(x) / length(x)
end

drift_split_month(t) = (d = drift_split_dates[t] + drift_split_window ÷ 2; Date(year(d), month(d)))

for (s, regions) in enumerate(drift_split_sets)
    results = [r for r in drift_split_results[s]]
    save_diagnostics(sea_ice_drift_split_file(regions.set), results, regions, drift_split_grid;
                     dates = drift_split_dates, times = drift_split_ice_times[drift_split_averages],
                     average_hours = config["output"]["average_hours"])

    T = length(results)
    months = unique(drift_split_month.(1:T))
    spans  = [(Dates.format(m, "yyyy-mm"), findall(t -> drift_split_month(t) == m, 1:T)) for m in months]
    length(spans) > 1 && push!(spans, ("Whole run", collect(1:T)))

    io = IOBuffer()
    println(io, "# Ice drift: ocean current under the ice + slip, $experiment, $(regions.set) regions\n")
    println(io, "cm/s, means of the daily values over the cells with ice (ℵ > $(drift_split_settings.extent_threshold)). ",
            "Ice speed = current along the drift + slip along the drift (exactly); |current| and |slip| are the speeds ",
            "of each. Current: the model's top cell ($drift_split_Nz levels). Ice–ocean stress ρₒ Cw |slip|² against ",
            "the top cell, Cw = $drift_split_drag, N/m² (mean and along the drift).\n")
    for (label, span) in spans
        @printf(io, "## %s (%s to %s)\n\n", label, Date(drift_split_dates[first(span)]),
                Date(drift_split_dates[last(span)] + drift_split_window))
        println(io, "| Region | Ice speed | Current along | Slip along | Current share | abs(current) | abs(slip) | Stress | Stress along |")
        println(io, "|---|---|---|---|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            m(q) = 100 * drift_split_mean(results, q, r, span)
            isfinite(m(:ice_speed)) || continue
            @printf(io, "| %s %s | %.1f | %.1f | %.1f | %.0f %% | %.1f | %.1f | %.3f | %.3f |\n", code, regions.names[r],
                    m(:ice_speed), m(:current_along), m(:slip_along), 100 * m(:current_along) / m(:ice_speed),
                    m(:current_speed), m(:slip_speed), m(:ocean_stress) / 100, m(:ocean_stress_along) / 100)
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "sea_ice_drift_split_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
