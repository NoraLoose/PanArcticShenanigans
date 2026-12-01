# A run's sea ice by region (diagnostics/sea_ice.jl): area, extent, volume, thickness and speed of every saved average,
# and, with [datasets.NOAA_CDR] in validation.toml, its concentration against the NOAA/NSIDC CDR's on the same columns.
#
#   julia +1.13 --project=. analysis/sea_ice_diagnostics.jl [config.toml]
#
# Reads arctic_sea_ice.jld2 (h, ℵ, uᵢ, vᵢ) and the grid saved with arctic_ocean.jld2 from `output_dir`, and writes, for
# each region set of validation.toml (e.g. _pan, _tsar), to `diagnostics_dir` (paths.toml; by default output_dir):
#   sea_ice_<set>.jld2      every average (the first output, the initial state, is left out), with "dates", the start of
#                           each averaging window
#   sea_ice_cdr_<set>.jld2  (written first) the model's and the observed area and extent on the days of validation.toml [sea_ice]
#                           every_days, over the columns where the observation is valid (outside the pole hole and the
#                           coasts); only for daily averages, and for the days the record has. Downloads the observed days
#                           that are missing (validation/noaa_cdr.jl).
# Runs on the CPU. The ice velocity is saved on cell faces and taken at the centres (the mean of each cell's two faces);
# the speed is the same on the model's curvilinear grid as in geographic directions.

include("../config.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../validation/noaa_cdr.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")

settings = sea_ice_settings(validation)
grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid   # the sea ice is on the same horizontal grid
Nx, Ny = size(grid)[1:2]
area = cell_areas(grid)
sets = [region_masks(grid; set) for set in region_set_names(validation)]

# The saved averages: their iterations (keys) and times (s); each covers the `average_hours` before its time, and model
# time 0 is 00:00 on start_date
iterations, times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
averages = findall(>(0), times)
isempty(averages) && error("No averages in $sea_ice_output_file yet")
average_hours = config["output"]["average_hours"]
window = Millisecond(round(Int, average_hours * 3600_000))
start  = DateTime(config["time"]["start_date"])
sea_ice_window_start(n) = start + Millisecond(round(Int, 1000 * times[n])) - window
dates = sea_ice_window_start.(averages)

saved_sea_ice(file, name, n) = file["timeseries/$name/$(iterations[n])"]

# ## The run's statistics, every average

results = jldopen(sea_ice_output_file) do file
    map(averages) do n
        ℵ = saved_centres(saved_sea_ice(file, "ℵ", n), Nx, Ny)
        h = saved_centres(saved_sea_ice(file, "h", n), Nx, Ny)
        speed = saved_ice_speed(saved_sea_ice(file, "uᵢ", n), saved_sea_ice(file, "vᵢ", n), Nx, Ny)
        [sea_ice_statistics(area, ℵ, h, speed, regions; settings...) for regions in sets]
    end
end
@info @sprintf("Sea ice of %d averages, %s to %s", length(averages), Date(first(dates)), Date(last(dates) + window))

# ## Against the NOAA/NSIDC CDR, on the days of [sea_ice] every_days

function compare_sea_ice_with_cdr()
    average_hours == 24 || return @info "Averages of $average_hours h, not daily: no comparison with the NOAA/NSIDC CDR"
    averaged_days = Date.(dates)
    compared = [n for (n, day) in zip(averages, averaged_days) if day in sea_ice_days([day])]
    isempty(compared) && return @info "No day of [sea_ice] every_days in the run: no comparison with the NOAA/NSIDC CDR"

    ccc = (Center(), Center(), Center())
    λ = [λnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    ocean = reduce((a, b) -> a .| b, (regions.masks[code] for regions in sets for code in regions.codes))
    cell_x, cell_y = nothing, nothing

    kept, model, observed = Int[], [], []
    jldopen(sea_ice_output_file) do file
        for n in compared
            day = Date(sea_ice_window_start(n))
            path = cdr_file(day)
            if isnothing(path)
                @warn "No NOAA/NSIDC CDR file for $day: left out"
                continue
            end
            observation = read_cdr(path; report = isnothing(cell_x))
            if isnothing(cell_x)
                cell_x, cell_y = cdr_columns(observation, λ, φ, ocean)
            end
            ℵᵒ = cdr_on_columns(observation, cell_x, cell_y)
            ℵ  = saved_centres(saved_sea_ice(file, "ℵ", n), Nx, Ny)
            valid = isfinite.(ℵᵒ)
            push!(model,    [sea_ice_statistics(area, ℵ,  nothing, nothing, regions; valid, settings...) for regions in sets])
            push!(observed, [sea_ice_statistics(area, ℵᵒ, nothing, nothing, regions; valid, settings...) for regions in sets])
            push!(kept, n)
        end
    end
    isempty(kept) && return @warn "No NOAA/NSIDC CDR file for any compared day"
    @info "Compared with the NOAA/NSIDC CDR on $(length(kept)) days"

    for (s, regions) in enumerate(sets)
        both = [(; model_area = m[s].area, model_extent = m[s].extent, observed_area = o[s].area,
                   observed_extent = o[s].extent) for (m, o) in zip(model, observed)]
        save_diagnostics(sea_ice_cdr_file(regions.set), both, regions, grid; dates = sea_ice_window_start.(kept),
                         settings = sea_ice_file_settings(settings), times = times[kept], average_hours)
    end
end

# Earlier results are not kept: the comparison may have other days or another threshold, and without the run's files
# an unfinished run of this script (e.g. a failed download) is done again by analysis/compare_with_validation.jl
foreach(regions -> rm(sea_ice_cdr_file(regions.set); force = true), sets)
foreach(regions -> rm(sea_ice_file(regions.set); force = true), sets)
haskey(validation["datasets"], "NOAA_CDR") ? compare_sea_ice_with_cdr() :
                                             @info "No [datasets.NOAA_CDR] in validation.toml: no comparison with it"

# ## The run's statistics, written last: analysis/compare_with_validation.jl takes them as the sign that this script
# finished, so a comparison that failed (an error in a download) is done again next time

extra = (; times = times[averages], average_hours)
for (s, regions) in enumerate(sets)
    save_diagnostics(sea_ice_file(regions.set), [r[s] for r in results], regions, grid; dates,
                     settings = sea_ice_file_settings(settings), extra...)
end
