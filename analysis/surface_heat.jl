# A run's heat to lose before freezing, near-surface T and S, by region (diagnostics/surface_heat.jl), for every daily
# average: whether the shelves freeze up late (`_ice_ref`: ~5 days in Kara and Laptev/ESS) because the upper ocean holds
# too much heat, against GLORYS (analysis/glorys_surface_heat.jl; plotting/surface_heat.jl draws both).
#
#   julia --project=. analysis/surface_heat.jl [config.toml]
#
# Reads arctic_ocean.jld2 (T, S, η) from `output_dir`; the cell thicknesses follow the averaged free surface, as in
# analysis/ocean_diagnostics.jl. Writes surface_heat_<set>.jld2 (diagnostics folder): heat_to_freeze (depth, region,
# average) in J/m² for the depths of surface_heat_settings, T_top and S_top (region, average), with "dates" (each
# average's start). CPU.

include("../config.jl")
include("../validation_config.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/surface_heat.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_zstar_scaling!
using Dates, Printf

surface_heat_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("T", "S", "η"))
surface_heat_grid  = surface_heat_saved["T"].grid
surface_heat_times = surface_heat_saved["T"].times
surface_heat_averages = findall(>(0), surface_heat_times)   # the output at time 0 is the initial state
surface_heat_sets  = [region_masks(surface_heat_grid; set) for set in region_set_names(validation)]

surface_heat_results = map(surface_heat_averages) do n
    update_zstar_scaling!(surface_heat_grid, surface_heat_saved["η"][n])
    T, S = surface_heat_saved["T"][n], surface_heat_saved["S"][n]
    result = [surface_heat(surface_heat_grid, T, S, regions) for regions in surface_heat_sets]
    @info @sprintf("Surface heat %d / %d", n, last(surface_heat_averages))
    result
end

surface_heat_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
surface_heat_dates  = [DateTime(config["time"]["start_date"]) + Millisecond(round(Int, 1000t)) - surface_heat_window
                       for t in surface_heat_times[surface_heat_averages]]

surface_heat_file(set) = joinpath(run_diagnostics_dir, "surface_heat_$(lowercase(set)).jld2")
for (s, regions) in enumerate(surface_heat_sets)
    save_diagnostics(surface_heat_file(regions.set), [r[s] for r in surface_heat_results], regions, surface_heat_grid;
                     dates = surface_heat_dates, settings = surface_heat_settings,
                     times = surface_heat_times[surface_heat_averages],
                     average_hours = config["output"]["average_hours"])
end
