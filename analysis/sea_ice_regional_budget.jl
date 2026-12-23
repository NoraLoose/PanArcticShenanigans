# A run's ice volume budget by region, from its saved daily means: for each region of each region set of validation.toml
# (e.g. _pan, _tsar), the change of the ice volume, the volume carried in across the region's edges, and the rest, the
# thermodynamic term (diagnostics/sea_ice_transport.jl). Tells export of ice from growth and melt, e.g. in the Amerasian
# Basin in October.
#
#   julia --project=. analysis/sea_ice_regional_budget.jl [config.toml]
#
# Reads arctic_sea_ice.jld2 (h, ℵ, uᵢ, vᵢ) and the grid saved with arctic_ocean.jld2 from `output_dir`, and writes:
#   sea_ice_budget_<set>.jld2 (diagnostics folder, as sea_ice_<set>.jld2), cumulative from the first daily mean, m³,
#       (region, average): volume, delta_volume, transport_in (upwind), transport_in_centred, thermodynamics
#       (= delta_volume − transport_in), with "dates" (each average's start) and "times"
#   sea_ice_budget_<set>.md (figure folder): by month and over the run, per region: ΔV, transport in (upwind and
#       centred), thermodynamics, km³
# The values are at the middle of the averages; the transport between two of them is the mean of their two fluxes.
#
# Check against the run's own budget (sea_ice_volume_budget.csv, if [output] sea_ice_budget = true): the domain's volume
# from the daily means against the budget's at the middle of each day (they differ because the mean of hℵ is not the
# product of the means of h and ℵ), and the domain's thermodynamic term over the same span. The transports cancel in the
# sum over the regions, so this checks the volumes, not the transport across each region's edges: the upwind–centred
# difference is the measure of that.
#
# Runs on the CPU, after the run (any length; daily averages expected).

include("../config.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")

sea_ice_budget_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
Nx, Ny = size(sea_ice_budget_grid)[1:2]
sea_ice_budget_area  = cell_areas(sea_ice_budget_grid)
sea_ice_budget_faces_ = sea_ice_budget_faces(sea_ice_budget_grid)
sea_ice_budget_sets  = [region_masks(sea_ice_budget_grid; set) for set in region_set_names(validation)]
sea_ice_budget_index = [region_index(sea_ice_budget_grid, regions) for regions in sea_ice_budget_sets]

# The saved averages: their iterations (keys) and times (s, the end of each window; model time 0 is 00:00 on start_date)
sea_ice_budget_iterations, sea_ice_budget_times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
sea_ice_budget_averages = findall(>(0), sea_ice_budget_times)
length(sea_ice_budget_averages) ≥ 2 || error("Fewer than two averages in $sea_ice_output_file")
sea_ice_budget_window_s = config["output"]["average_hours"] * 3600.0
sea_ice_budget_middles  = sea_ice_budget_times[sea_ice_budget_averages] .- sea_ice_budget_window_s / 2   # s
sea_ice_budget_start    = DateTime(config["time"]["start_date"])
sea_ice_budget_moment(s) = sea_ice_budget_start + Millisecond(round(Int, 1000 * s))
sea_ice_budget_dates    = sea_ice_budget_moment.(sea_ice_budget_middles .- sea_ice_budget_window_s / 2)   # starts

# ## Every average: volume and flux into each region, and the domain's volume

sea_ice_budget_T = length(sea_ice_budget_averages)
sea_ice_budget_R = [length(regions.codes) for regions in sea_ice_budget_sets]
sea_ice_budget_V  = [zeros(R, sea_ice_budget_T) for R in sea_ice_budget_R]   # m³
sea_ice_budget_Fu = [zeros(R, sea_ice_budget_T) for R in sea_ice_budget_R]   # m³/s, upwind
sea_ice_budget_Fc = [zeros(R, sea_ice_budget_T) for R in sea_ice_budget_R]   # m³/s, centred
sea_ice_budget_domain = zeros(sea_ice_budget_T)

jldopen(sea_ice_output_file) do file
    saved(name, n) = file["timeseries/$name/$(sea_ice_budget_iterations[n])"]
    for (t, n) in enumerate(sea_ice_budget_averages)
        q = sea_ice_volume_per_area(saved_centres(saved("ℵ", n), Nx, Ny), saved_centres(saved("h", n), Nx, Ny))
        u = sea_ice_saved_faces(saved("uᵢ", n), Nx, Ny, 1)
        v = sea_ice_saved_faces(saved("vᵢ", n), Nx, Ny, 2)
        sea_ice_budget_domain[t] = sum(sea_ice_budget_area .* q)
        for (s, regions) in enumerate(sea_ice_budget_sets)
            for (r, code) in enumerate(regions.codes)
                sea_ice_budget_V[s][r, t] = sum(sea_ice_budget_area[regions.masks[code]] .* q[regions.masks[code]];
                                                init = 0.0)
            end
            up, centred = sea_ice_region_inflow(q, u, v, sea_ice_budget_faces_, sea_ice_budget_index[s],
                                                sea_ice_budget_R[s])
            sea_ice_budget_Fu[s][:, t] .= up
            sea_ice_budget_Fc[s][:, t] .= centred
        end
    end
end
@info @sprintf("Ice budget by region from %d averages, %s to %s", sea_ice_budget_T, Date(first(sea_ice_budget_dates)),
               Date(sea_ice_budget_moment(last(sea_ice_budget_middles) + sea_ice_budget_window_s / 2)))

# Cumulative from the first average: the flux between two averages is the mean of theirs (trapezoids)
function sea_ice_budget_cumulative(F)
    C = zeros(size(F))
    for t in 2:size(F, 2)
        C[:, t] .= C[:, t-1] .+ (F[:, t-1] .+ F[:, t]) ./ 2 .* (sea_ice_budget_middles[t] - sea_ice_budget_middles[t-1])
    end
    return C
end

sea_ice_budget_results = map(eachindex(sea_ice_budget_sets)) do s
    V = sea_ice_budget_V[s]
    ΔV = V .- V[:, 1]
    transport, transport_c = sea_ice_budget_cumulative(sea_ice_budget_Fu[s]), sea_ice_budget_cumulative(sea_ice_budget_Fc[s])
    [(; volume = V[:, t], delta_volume = ΔV[:, t], transport_in = transport[:, t], transport_in_centred = transport_c[:, t],
        thermodynamics = ΔV[:, t] .- transport[:, t]) for t in 1:sea_ice_budget_T]
end

# ## Check against the run's own budget (whole domain)

function sea_ice_budget_check()
    csv = joinpath(output_dir, "sea_ice_volume_budget.csv")
    isfile(csv) || return @info "No $csv ([output] sea_ice_budget = false): no check against the run's budget"
    rows = Dict{Float64, Vector{Float64}}()   # one row per day (a restarted run may repeat some)
    for line in eachline(csv)
        (startswith(line, "#") || startswith(line, "time_days")) && continue
        x = parse.(Float64, split(line, ","))
        haskey(rows, x[1]) || (rows[x[1]] = x)
    end
    days = sort(collect(keys(rows)))
    V0 = rows[first(days)][2] - rows[first(days)][3]   # the volume at the start of the segment (km³)
    t_ = [0.0; days]
    volume_ = [V0; [rows[d][2] for d in days]]
    thermo_ = [0.0; [rows[d][4] + rows[d][5] for d in days]]   # thermodynamics + open boundaries, km³
    at(x, day) = (k = searchsortedlast(t_, day); k ≥ length(t_) ? (day == last(t_) ? x[end] : NaN) :
                  x[k] + (x[k+1] - x[k]) * (day - t_[k]) / (t_[k+1] - t_[k]))
    middle_days = sea_ice_budget_middles ./ 86400
    budget_volume = [at(volume_, d) for d in middle_days]
    kept = findall(isfinite, budget_volume)
    isempty(kept) && return @warn "The run's budget does not cover the averages: no check"
    difference = sea_ice_budget_domain[kept] ./ 1e9 .- budget_volume[kept]
    @info @sprintf("Check, whole domain: volume of the daily means − the budget's at mid-day: %+.1f km³ at the first, %+.1f at the last, largest |%.1f| (volume %.0f km³)",
                   first(difference), last(difference), maximum(abs, difference), last(budget_volume[kept]))
    a, b = first(kept), last(kept)
    @info @sprintf("Check, whole domain, days %.1f–%.1f: ΔV of the daily means %+.1f km³; the budget's thermodynamics + boundary %+.1f km³ (its residual is not in it)",
                   middle_days[a], middle_days[b], (sea_ice_budget_domain[b] - sea_ice_budget_domain[a]) / 1e9,
                   at(thermo_, middle_days[b]) - at(thermo_, middle_days[a]))
    for (s, regions) in enumerate(sea_ice_budget_sets)
        in_regions = sum(sea_ice_budget_results[s][b].thermodynamics .- sea_ice_budget_results[s][a].thermodynamics)
        @info @sprintf("Check, %s: thermodynamics summed over the regions %+.1f km³, of the domain's %+.1f (the rest is outside every region)",
                       regions.set, in_regions / 1e9, (sea_ice_budget_domain[b] - sea_ice_budget_domain[a]) / 1e9)
    end
end
sea_ice_budget_check()

# ## Files and tables

sea_ice_budget_file(set) = joinpath(run_diagnostics_dir, "sea_ice_budget_$(lowercase(set)).jld2")

# The averages that end each month (and the last), for the table
sea_ice_budget_month(t) = (d = sea_ice_budget_moment(sea_ice_budget_middles[t]); Date(year(d), month(d)))
sea_ice_budget_ends = [t for t in 1:sea_ice_budget_T if t == sea_ice_budget_T || sea_ice_budget_month(t + 1) != sea_ice_budget_month(t)]

for (s, regions) in enumerate(sea_ice_budget_sets)
    results = sea_ice_budget_results[s]
    save_diagnostics(sea_ice_budget_file(regions.set), results, regions, sea_ice_budget_grid;
                     dates = sea_ice_budget_dates, times = sea_ice_budget_times[sea_ice_budget_averages],
                     average_hours = config["output"]["average_hours"])

    io = IOBuffer()
    println(io, "# Ice volume budget by region: $experiment, $(regions.set) regions\n")
    println(io, "km³, between the middles of the daily means. ΔV = transport in + thermodynamics; transport across the ",
            "region's edges from the daily means, upwind (centred in brackets); thermodynamics = ΔV − transport (upwind).\n")
    spans = [(1, first(sea_ice_budget_ends))]
    for k in 2:length(sea_ice_budget_ends)
        push!(spans, (sea_ice_budget_ends[k-1], sea_ice_budget_ends[k]))
    end
    length(spans) > 1 && push!(spans, (1, sea_ice_budget_T))
    for (a, b) in spans
        label = (a, b) == (1, sea_ice_budget_T) && length(spans) > 1 ? "Whole run" : Dates.format(sea_ice_budget_month(b), "yyyy-mm")
        @printf(io, "## %s (%s to %s)\n\n", label, Date(sea_ice_budget_moment(sea_ice_budget_middles[a])),
                Date(sea_ice_budget_moment(sea_ice_budget_middles[b])))
        println(io, "| Region | Volume at the end | ΔV | Transport in | Thermodynamics |")
        println(io, "|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            maximum(results[t].volume[r] for t in a:b) > 0 || continue
            change_of(q) = (getfield(results[b], q)[r] - getfield(results[a], q)[r]) / 1e9
            @printf(io, "| %s %s | %.0f | %+.0f | %+.0f (%+.0f) | %+.0f |\n", code, regions.names[r],
                    results[b].volume[r] / 1e9, change_of(:delta_volume), change_of(:transport_in), change_of(:transport_in_centred),
                    change_of(:thermodynamics))
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "sea_ice_budget_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
