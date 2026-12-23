# The sea ice's energy budget computed in the run (sea_ice_energetics_online.jl, [output] sea_ice_energetics = true),
# by region, and whether it closes: next to 309's estimate from the daily means of the same run when
# analysis/sea_ice_energetics.jl has been run on it (its sea_ice_energetics_<set>.jld2).
#
#   julia --project=. analysis/sea_ice_energetics_online.jl config.toml
#
# Means of the averaged fields over each region's cells with ice (ℵ > extent_threshold of the same average), per m²
# of those cells, as 309. Terms (mW/m²): Pₐ = wind_work; P_io = −ocean_drag_work; P_o = ocean_work; D_bl = P_io − P_o;
# D_int = −internal_work (the rheology's dissipation net of the work at coasts and open sides); tilt, Coriolis, basal
# work; acceleration = m u·(u − uⁿ)/Δt. Closure = acceleration − (Pₐ − P_io + internal + tilt + Coriolis + basal):
# the mEVP's non-convergence, ~0 if the budget is right. Writes sea_ice_energetics_online_<set>.md (figure folder).

include("../config.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Dates, JLD2, Printf

isfile(sea_ice_energetics_output_file) ||
    error("No $sea_ice_energetics_output_file: run panarctic.jl with [output] sea_ice_energetics = true")
config["output"]["average_hours"] == 24 || error("sea_ice_energetics_online.jl expects daily averages")

online_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
online_Nx, online_Ny = size(online_grid)[1:2]
online_area = cell_areas(online_grid)
online_sets = [region_masks(online_grid; set) for set in region_set_names(validation)]
online_settings = sea_ice_settings(validation)
online_names = ("wind_work", "ocean_drag_work", "ocean_work", "internal_work", "tilt_work", "coriolis_work",
                "basal_work", "acceleration_work", "kinetic_energy")

function online_saved_times(path)
    jldopen(path) do file
        keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
        keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
    end
end
online_keys, online_times = online_saved_times(sea_ice_energetics_output_file)
online_ice_keys, online_ice_times = online_saved_times(sea_ice_output_file)
online_ice_key = Dict(zip(online_ice_times, online_ice_keys))
online_averages = [n for n in eachindex(online_times) if online_times[n] > 0 && haskey(online_ice_key, online_times[n])]
isempty(online_averages) && error("No energetics average with a sea-ice average at the same time")
online_start = DateTime(config["time"]["start_date"])
online_dates = [online_start + Millisecond(round(Int, 1000 * online_times[n])) - Day(1) for n in online_averages]

# Region means of each term, every average: (term, region, average)
online_values = [fill(NaN, length(online_names), length(s.codes), length(online_averages)) for s in online_sets]
jldopen(sea_ice_energetics_output_file) do file
    jldopen(sea_ice_output_file) do ice_file
        for (t, n) in enumerate(online_averages)
            ℵ = saved_centres(ice_file["timeseries/ℵ/$(online_ice_key[online_times[n]])"], online_Nx, online_Ny)
            with_ice = map(x -> isfinite(x) && x > online_settings.extent_threshold, ℵ)
            terms = [saved_centres(file["timeseries/$name/$(online_keys[n])"], online_Nx, online_Ny) for name in online_names]
            for (s, regions) in enumerate(online_sets), (r, code) in enumerate(regions.codes)
                cells = regions.masks[code] .& with_ice
                any(cells) || continue
                a = online_area[cells]
                for q in eachindex(online_names)
                    x = Float64.(terms[q][cells])
                    online_values[s][q, r, t] = sum(a .* ifelse.(isfinite.(x), x, 0.0)) / sum(a)
                end
            end
        end
    end
end

online_month(d) = Date(year(d), month(d))
online_spans = [(Dates.format(m, "yyyy-mm"), findall(d -> online_month(d) == m, online_dates))
                for m in unique(online_month.(online_dates))]
length(online_spans) > 1 && push!(online_spans, ("Whole run", collect(eachindex(online_dates))))
online_mean(x) = (x = filter(isfinite, x); isempty(x) ? NaN : sum(x) / length(x))

for (s, regions) in enumerate(online_sets)
    online_region_values = online_values[s]
    online_term(name, r, span) = online_mean(online_region_values[findfirst(==(name), online_names), r, span])
    # 309's daily-mean estimate of the same run, if computed: R/Pₐ on the same days
    online_offline_path = joinpath(run_diagnostics_dir, "sea_ice_energetics_$(lowercase(regions.set)).jld2")
    online_offline = isfile(online_offline_path) ? jldopen(f -> (; dates = Date.(DateTime.(f["dates"])), wind_work = f["wind_work"],
                                                     residual = f["residual"]), online_offline_path) : nothing
    function online_offline_ratio(r, span)
        isnothing(online_offline) && return NaN
        ratio_days = Date.(online_dates[span])
        k = [findfirst(==(d), online_offline.dates) for d in ratio_days]
        any(isnothing, k) && return NaN
        return online_mean(online_offline.residual[r, k]) / online_mean(online_offline.wind_work[r, k])
    end

    io = IOBuffer()
    println(io, "# Sea-ice energy budget computed in the run: $experiment, $(regions.set) regions\n")
    println(io, "Every time step, each force of the ice momentum equation dotted with the ice velocity, averaged daily ",
            "(sea_ice_energetics_online.jl); region means over cells with ice (ℵ > $(online_settings.extent_threshold)), ",
            "per m² of those cells. mW/m², K J/m². D_int = −internal work (net of coastal work). Closure = ",
            "acceleration − Σ forces' work: the mEVP's non-convergence, ~0 if the budget is right. ",
            "R/Pₐ (309): the daily-mean estimate of the same run's residual share",
            isnothing(online_offline) ? " (not computed: run analysis/sea_ice_energetics.jl on this config)" : "", ".\n")
    for (label, span) in online_spans
        @printf(io, "## %s (%s to %s)\n\n", label, Date(online_dates[first(span)]), Date(online_dates[last(span)]) + Day(1))
        println(io, "| Region | K | Pₐ | P_io | P_o | D_bl | D_int | Tilt | Coriolis | Basal | Accel. | Closure | D_int/Pₐ | Closure/Pₐ | R/Pₐ (309) |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            Pa = online_term("wind_work", r, span)
            isfinite(Pa) || continue
            Pio  = -online_term("ocean_drag_work", r, span)
            Po   = online_term("ocean_work", r, span)
            Dint = -online_term("internal_work", r, span)
            tilt, cor, bas = online_term("tilt_work", r, span), online_term("coriolis_work", r, span), online_term("basal_work", r, span)
            acc  = online_term("acceleration_work", r, span)
            closure = acc - (Pa - Pio - Dint + tilt + cor + bas)
            @printf(io, "| %s %s | %.1f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.3f | %.2f | %.3f | %.3f | %.2f | %.3f | %.2f |\n",
                    code, regions.names[r], online_term("kinetic_energy", r, span), 1e3 * Pa, 1e3 * Pio, 1e3 * Po,
                    1e3 * (Pio - Po), 1e3 * Dint, 1e3 * tilt, 1e3 * cor, 1e3 * bas, 1e3 * acc, 1e3 * closure,
                    Dint / Pa, closure / Pa, online_offline_ratio(r, span))
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "sea_ice_energetics_online_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
