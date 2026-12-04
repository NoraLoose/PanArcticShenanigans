# The run's free surface against Kartverket's Norwegian tide gauges (validation/kartverket.jl): sea level on time scales
# of hours to weeks, the barotropic response to the wind, at the stations of validation.toml [datasets.Kartverket].
#
#   julia +1.13 --project=. analysis/tide_gauges.jl [config.toml]
#
# Reads the hourly (or [output] free_surface_hours) means of η in arctic_free_surface.jld2 from `output_dir`, written
# by panarctic.jl with [output] free_surface_hours > 0. Downloads what is missing of the observations (Kartverket) and
# of JRA55's sea-level pressure (NumericalEarth's cache, as the run's forcing), so on a cluster run it where there is
# internet (a login node) the first time.
#
# For each station, the model's η in the nearest wet cell is compared with the observed residual, observation − tidal
# prediction (the astronomical tide only), averaged over the same windows. The run's ocean feels no air pressure
# ([atmosphere] pressure = false), so the inverse barometer is subtracted from that residual, computed from the pressure
# of the atmosphere that forces the run (JRA55 for now); with pressure = true it is kept. The mean of each series over
# the windows both have is removed: the model's η and the gauges' datum are not comparable. Statistics: correlation,
# standard deviations and rms difference, of the window means and of their daily means.
#
# Writes tide_gauges.jld2 and tide_gauges.md (the table, markdown) to `diagnostics_dir` (paths.toml; by default
# output_dir); plotting/tide_gauges.jl draws them.

include("../config.jl")
include("../validation_config.jl")

using NumericalEarth
using NumericalEarth.DataWrangling: Metadatum
using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode
using Dates, JLD2, Printf, Statistics

include("../validation/kartverket.jl")

isfile(free_surface_output_file) ||
    error("No hourly free surface $free_surface_output_file: run panarctic.jl with [output] free_surface_hours = 1")

options  = dataset_options("Kartverket")
stations = kartverket_stations(String.(options["stations"]))

# ## The model: its grid, the stations' cells and the saved means

grid = FieldTimeSeries(free_surface_output_file, "η"; backend = OnDisk()).grid
Nx, Ny = size(grid)[1:2]
grid isa ImmersedBoundaryGrid || error("The grid saved with $free_surface_output_file has no sea floor")
bottom_height = grid.immersed_boundary.bottom_height   # a Field, or an offset array with halos as read back
bottom = [Float64(bottom_height[i, j, 1]) for i in 1:Nx, j in 1:Ny]
λ = [λnode(i, j, 1, grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]
φ = [φnode(i, j, 1, grid, Center(), Center(), Center()) for i in 1:Nx, j in 1:Ny]

great_circle_km(λ₁, φ₁, λ₂, φ₂) =
    2 * 6371 * asin(sqrt(sind((φ₂ - φ₁) / 2)^2 + cosd(φ₁) * cosd(φ₂) * sind((λ₂ - λ₁) / 2)^2))

# The nearest wet cell of each station, its distance and depth. Inside a fjord the model can't resolve, the nearest wet
# cell is out on the coast, kilometres away: see the distance in the table.
cells = map(stations) do s
    distance = [bottom[i, j] < 0 ? great_circle_km(s.lon, s.lat, λ[i, j], φ[i, j]) : Inf for i in 1:Nx, j in 1:Ny]
    k = argmin(distance)
    (; i = k[1], j = k[2], lon = λ[k], lat = φ[k], depth = -bottom[k], distance_km = distance[k])
end
far = [s.code for (s, c) in zip(stations, cells) if c.distance_km > 20]
isempty(far) || @warn "Stations more than 20 km from the nearest wet cell: $(join(far, ", "))"

# The saved means: their iterations and times (s); each covers the `free_surface_hours` before its time, model time 0
# being 00:00 on start_date. The first output (t = 0) is the initial state, not a mean: left out.
iterations, times = jldopen(free_surface_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
averages = findall(>(0), times)
isempty(averages) && error("No means in $free_surface_output_file yet")
hours_per_mean = config["output"]["free_surface_hours"]
window = Millisecond(round(Int, hours_per_mean * 3600_000))
start  = DateTime(config["time"]["start_date"])
ends   = [start + Millisecond(round(Int, 1000 * times[n])) for n in averages]   # the end of each mean's window

# η of every saved mean at the stations' cells (with or without halos)
η_model = jldopen(free_surface_output_file) do file
    reduce(vcat, map(averages) do n
        a = file["timeseries/η/$(iterations[n])"]
        a = ndims(a) == 3 ? a[:, :, 1] : a
        hx, hy = (size(a, 1) - Nx) ÷ 2, (size(a, 2) - Ny) ÷ 2
        [Float64(a[c.i + hx, c.j + hy]) for c in cells]'
    end)
end

# ## The observations over the same windows

@info "Kartverket: $(length(stations)) stations, $(length(ends)) means of $hours_per_mean h, $(first(ends) - window) to $(last(ends))"
residual = reduce(hcat, [kartverket_window_residuals(s.code, ends, window) for s in stations])

pressure_on_ocean = get(config["atmosphere"], "pressure", false)
jra55 = config["atmosphere"]["jra55"]
inverse_barometer = if pressure_on_ocean
    zeros(size(residual))
elseif jra55 == "multi_year"
    kartverket_inverse_barometer(stations, ends, window; atmosphere = "JRA55", dir_kw)   # the run's forcing
else
    @warn "JRA55 \"$jra55\": its pressure is not that of the observed days, so the inverse barometer is not removed"
    zeros(size(residual))
end
η_observed = residual .- inverse_barometer

# ## Statistics, over the windows both have

function statistics(model, observed)
    both = isfinite.(model) .& isfinite.(observed)
    count(both) < 3 && return (; n = count(both), r = NaN, σ_model = NaN, σ_observed = NaN, rms = NaN)
    m, o = model[both] .- mean(model[both]), observed[both] .- mean(observed[both])
    return (; n = count(both), r = cor(m, o), σ_model = std(m), σ_observed = std(o), rms = sqrt(mean((m .- o) .^ 2)))
end

# Daily means (by the window's start day) of the windows that have both, for days with at least 3/4 of their windows
function daily_means(model, observed)
    days = Date.(ends .- window)
    unique_days = unique(days)
    per_day = round(Int, Day(1) / window)
    means = map(unique_days) do d
        k = (days .== d) .& isfinite.(model) .& isfinite.(observed)
        count(k) ≥ 0.75 * per_day ? (mean(model[k]), mean(observed[k])) : (NaN, NaN)
    end
    return unique_days, first.(means), last.(means)
end

hourly = [statistics(η_model[:, k], η_observed[:, k]) for k in eachindex(stations)]
daily  = [statistics(daily_means(η_model[:, k], η_observed[:, k])[2:3]...) for k in eachindex(stations)]

# ## Saved: the series and the statistics

file = joinpath(run_diagnostics_dir, "tide_gauges.jld2")
jldsave(file; codes = [s.code for s in stations], names = [s.name for s in stations],
        station_lon = [s.lon for s in stations], station_lat = [s.lat for s in stations],
        cell_i = [c.i for c in cells], cell_j = [c.j for c in cells], cell_lon = [c.lon for c in cells],
        cell_lat = [c.lat for c in cells], cell_depth = [c.depth for c in cells],
        cell_distance_km = [c.distance_km for c in cells],
        window_ends = ends, window_hours = hours_per_mean, η_model, residual, inverse_barometer, η_observed,
        hourly = collect(hourly), daily = collect(daily), inverse_barometer_removed = !pressure_on_ocean && jra55 == "multi_year",
        experiment)

ib_note = !pressure_on_ocean && jra55 == "multi_year" ? "inverse barometer (JRA55) removed from the observations" :
          "inverse barometer not removed"
table = IOBuffer()
println(table, "# $experiment against Kartverket's tide gauges\n")
println(table, "$(first(ends) - window) to $(last(ends)), means of $hours_per_mean h; observation − tidal prediction, ",
        "$ib_note; each series' mean removed. © Kartverket, CC BY 4.0.\n")
println(table, "| Station | Cell distance (km) | Cell depth (m) | n | r | σ model (cm) | σ obs (cm) | rms diff (cm) | ",
        "r daily | rms daily (cm) |")
println(table, "|---|---|---|---|---|---|---|---|---|---|")
for (s, c, h, d) in zip(stations, cells, hourly, daily)
    @printf(table, "| %s %s | %.1f | %.0f | %d | %.2f | %.1f | %.1f | %.1f | %.2f | %.1f |\n", s.code, s.name,
            c.distance_km, c.depth, h.n, h.r, 100h.σ_model, 100h.σ_observed, 100h.rms, d.r, 100d.rms)
end
markdown = String(take!(table))
write(joinpath(run_diagnostics_dir, "tide_gauges.md"), markdown)
println(markdown)
@info "Saved $file and tide_gauges.md"
