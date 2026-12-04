# A run's free surface against Kartverket's tide gauges (tide_gauges.jld2, from analysis/tide_gauges.jl): one panel per
# station, the observed residual (observation − tidal prediction, minus the inverse barometer when the run feels no
# air pressure) in black and the model's η in its nearest wet cell in red, each without its mean. Writes tide_gauges.png to `figure_dir`;
# with --from and --to (dates), only that period (e.g. a storm), as tide_gauges_<from>_<to>.png.
#
#   julia +1.13 --project=. analysis/tide_gauges.jl [config.toml]
#   julia +1.13 --project=. plotting/tide_gauges.jl [config.toml] [--from 2005-10-01 --to 2005-11-01]

include("../config.jl")
include("../validation_config.jl")   # command_line_option

using CairoMakie, Dates, JLD2, Printf, Statistics

file = joinpath(run_diagnostics_dir, "tide_gauges.jld2")
isfile(file) || error("No $file: run analysis/tide_gauges.jl $config_file first")
d = load(file)

window = Millisecond(round(Int, d["window_hours"] * 3600_000))
middles = d["window_ends"] .- window ÷ 2
from = command_line_option("from")
to   = command_line_option("to")
shown = (isnothing(from) ? trues(length(middles)) : middles .≥ DateTime(from)) .&
        (isnothing(to) ? trues(length(middles)) : middles .< DateTime(to))
any(shown) || error("No means between $from and $to")

# Days since the first shown window, for the axis
origin = Date(first(middles[shown]))
days_since(t) = (t - DateTime(origin)) / Millisecond(86400_000)

function demeaned(model, observed)
    both = isfinite.(model) .& isfinite.(observed)
    m, o = copy(model), copy(observed)
    m[.!both] .= NaN; o[.!both] .= NaN
    return m .- mean(m[both]), o .- mean(o[both])
end

codes = d["codes"]
S = length(codes)
columns = S > 6 ? 2 : 1
rows = cld(S, columns)
fig = Figure(size = (900 * columns, 170 * rows + 80))
ib = d["inverse_barometer_removed"] ? "inverse barometer removed" : "inverse barometer kept"
Label(fig[0, 1:columns], "$(d["experiment"]): sea level at Kartverket's tide gauges, $(d["window_hours"]) h means " *
      "(black: observed − tide, $ib; red: model η), each without its mean", fontsize = 14)

for k in 1:S
    row, column = fldmod1(k, columns)
    m, o = demeaned(d["η_model"][shown, k], d["η_observed"][shown, k])
    h = d["hourly"][k]
    ax = Axis(fig[row, column]; ylabel = "cm",
              title = @sprintf("%s %s: r = %.2f, rms = %.1f cm, σ model / obs = %.1f / %.1f cm (cell %.0f km away)",
                               codes[k], d["names"][k], h.r, 100h.rms, 100h.σ_model, 100h.σ_observed,
                               d["cell_distance_km"][k]),
              titlesize = 11, titlealign = :left,
              xlabel = row == rows ? "days since $origin" : "", xticklabelsvisible = row == rows || k + columns > S)
    x = days_since.(middles[shown])
    lines!(ax, x, 100 .* o; color = :black, linewidth = 1)
    lines!(ax, x, 100 .* m; color = :red, linewidth = 1)
end
for column in 1:columns
    linkxaxes!(contents(fig[1:rows, column])...)
end

name = isnothing(from) && isnothing(to) ? "tide_gauges.png" :
       "tide_gauges_$(something(from, "start"))_$(something(to, "end")).png"
save(joinpath(figure_dir, name), fig)
@info "Saved $(joinpath(figure_dir, name))"
