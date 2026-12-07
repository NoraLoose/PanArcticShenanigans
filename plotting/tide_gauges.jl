# One or more runs' free surface against Kartverket's tide gauges (tide_gauges.jld2, from analysis/tide_gauges.jl): one
# panel per station, each series without its mean. Black: the observed residual, observation − tidal prediction, which
# a run whose ocean feels the air pressure should follow; grey: that minus the inverse barometer of the run's forcing,
# which a run without pressure should follow; in colour each run's η in its nearest wet cell. The statistics in the
# panel titles are each run's own (analysis/tide_gauges.jl, over all its windows), against the line it should follow;
# the lines are drawn over the windows all the runs have. Writes tide_gauges.png
# (and for several runs tide_gauges.md, the statistics side by side) to `figure_dir` (for several runs, to a folder
# compare_<experiment>_<experiment>... in the figure folder); with --from and --to (dates), only that period (e.g. a
# storm), as tide_gauges_<from>_<to>.png.
#
#   julia +1.13 --project=. analysis/tide_gauges.jl [config.toml]
#   julia +1.13 --project=. plotting/tide_gauges.jl [config.toml] [--from 2005-10-01 --to 2005-11-01]
#   julia +1.13 --project=. plotting/tide_gauges.jl config_a.toml config_b.toml ...   (several runs; --colors as in runs.jl)

include("runs.jl")        # the runs, their colours, the figure folder, heading!, legend_below!
include("date_ticks.jl")  # absolute dates on the time axes

using Printf, Statistics

function read_tide_gauges(c, experiment)
    base = isempty(get(paths, "diagnostics_dir", "")) ? paths["output_dir"] : paths["diagnostics_dir"]   # as config.jl
    file = joinpath(base, get(c, "experiment", ""), "tide_gauges.jld2")
    isfile(file) || error("No $file: run analysis/tide_gauges.jl for $experiment first")
    return load(file)
end

runs = [read_tide_gauges(c, e) for (c, e) in zip(configs, experiments)]
d = first(runs)
all(r -> r["codes"] == d["codes"] && r["window_hours"] == d["window_hours"], runs) ||
    error("The runs have different stations or free_surface_hours: their tide gauges can't be drawn together")
# The windows all the runs have, and where each run has them
ends = sort(reduce(intersect, [r["window_ends"] for r in runs]))
isempty(ends) && error("The runs have no window in common")
rows_of(r) = indexin(ends, r["window_ends"])
pressure(r) = !r["inverse_barometer_removed"]
run_label(r) = "$(r["experiment"]) (" * (pressure(r) ? "pressure on the ocean" : "no pressure") * ")"

window = Millisecond(round(Int, d["window_hours"] * 3600_000))
middles = ends .- window ÷ 2
from = command_line_option("from")
to   = command_line_option("to")
shown = (isnothing(from) ? trues(length(middles)) : middles .≥ DateTime(from)) .&
        (isnothing(to) ? trues(length(middles)) : middles .< DateTime(to))
any(shown) || error("No means between $from and $to")

origin = Date(first(middles[shown]))
days_since(t) = (t - DateTime(origin)) / Millisecond(86400_000)
x = days_since.(middles[shown])
time_axis = date_axis(origin, first(x), last(x))

# Each series of a station without its mean over the windows all of them have
function demeaned(series...)
    both = reduce(.&, (isfinite.(s) for s in series))
    return [(s = copy(s); s[.!both] .= NaN; s .- mean(s[both])) for s in series]
end

codes = d["codes"]
S = length(codes)
n_columns = S > 6 ? 2 : 1
n_rows = cld(S, n_columns)
fig = Figure(size = (900 * n_columns, 170 * n_rows + 140), figure_padding = date_figure_padding)

stats(r, k) = @sprintf("r = %.2f, rms = %.1f cm", r["hourly"][k].r, 100r["hourly"][k].rms)
first_ax = nothing
for k in 1:S
    row, column = fldmod1(k, n_columns)
    panel_title = length(runs) == 1 ?
            @sprintf("%s %s: %s, σ model / obs = %.1f / %.1f cm (cell %.0f km away)", codes[k], d["names"][k],
                     stats(d, k), 100d["hourly"][k].σ_model, 100d["hourly"][k].σ_observed, d["cell_distance_km"][k]) :
            @sprintf("%s %s (cell %.0f km away): ", codes[k], d["names"][k], d["cell_distance_km"][k]) *
            join([stats(r, k) for r in runs], " · ")
    ax = Axis(fig[row, column]; ylabel = "cm", title = panel_title, titlesize = 11, titlealign = :left,
              xticks = time_axis.xticks, xlabel = row == n_rows ? time_axis.xlabel : "",
              xticklabelsvisible = row == n_rows || k + n_columns > S)
    residual = d["residual"][rows_of(d)[shown], k]
    without_ib = residual .- d["inverse_barometer"][rows_of(d)[shown], k]
    series = demeaned(residual, without_ib, (r["η_model"][rows_of(r)[shown], k] for r in runs)...)
    lines!(ax, x, 100 .* series[1]; color = :black, linewidth = 1.2, label = "observed − tide")
    lines!(ax, x, 100 .* series[2]; color = :gray60, linewidth = 1.2,
           label = "observed − tide − inverse barometer ($(uppercase(atmosphere_forcing)))")
    for (j, r) in enumerate(runs)
        lines!(ax, x, 100 .* series[2 + j]; color = run_colors[j], linewidth = 1, label = "η " * run_label(r))
    end
    k == 1 && (global first_ax = ax)
end
for column in 1:n_columns
    linkxaxes!(contents(fig[1:n_rows, column])...)
end
legend_below!(fig, first_ax, n_rows)
heading!(fig, "Sea level at Kartverket's tide gauges",
         "$title · $(d["window_hours"]) h means, each without its mean · statistics against black for runs with " *
         "pressure on the ocean, against grey without · © Kartverket, CC BY 4.0")

name = isnothing(from) && isnothing(to) ? "tide_gauges.png" :
       "tide_gauges_$(something(from, "start"))_$(something(to, "end")).png"
save(joinpath(figures, name), fig)
@info "Saved $(joinpath(figures, name))"

# For several runs, their statistics side by side
if length(runs) > 1
    table = IOBuffer()
    println(table, "# $title against Kartverket's tide gauges\n")
    println(table, "$(first(d["window_ends"]) - window) to $(last(d["window_ends"])), means of $(d["window_hours"]) h, ",
            "each series' mean removed; each run against observation − tide, minus the inverse barometer when its ",
            "ocean feels no pressure. r, then rms difference (cm). © Kartverket, CC BY 4.0.\n")
    println(table, "| Station | ", join([run_label(r) for r in runs], " | "), " |")
    println(table, "|---|", repeat("---|", length(runs)))
    for k in 1:S
        println(table, "| $(codes[k]) $(d["names"][k]) | ",
                join([@sprintf("%.2f, %.1f", r["hourly"][k].r, 100r["hourly"][k].rms) for r in runs], " | "), " |")
    end
    write(joinpath(figures, "tide_gauges.md"), take!(table))
    @info "Saved $(joinpath(figures, "tide_gauges.md"))"
end
