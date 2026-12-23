# Is the ice speed excess over GLORYS the winds' doing? Day by day and region by region, the run's ice speed / GLORYS's
# (sea_ice_drift_split_<set>.jld2 and GLORYS's, analysis/sea_ice_drift_split.jl, analysis/glorys_sea_ice_drift_split.jl)
# against the wind stress over the run's ice from JRA55-do / ERA5 (wind_stress_over_ice_<set>.jld2,
# analysis/wind_stress_over_ice.jl). If the speed ratio follows the wind ratio, the winds set the excess; if it rises in
# strong wind while the wind ratio stays flat, it is how the ice responds (claude/sea-ice-investigation-plan.md, 18 Dec).
#
#   julia --project=. plotting/speed_wind_ratio.jl config.toml
#
# Per region: the correlation of log(speed ratio) with log(wind-stress ratio) over the days, the slope of that fit, and
# both ratios in terciles of ERA5's wind speed (calm / middle / windy). Writes speed_wind_ratio_<set>.md and
# speed_wind_ratio_<set>.png (one panel per region: daily speed ratio against wind-stress ratio, coloured and marked by
# tercile) to the run's figure folder.

include("runs.jl")

using Printf, Statistics

for set in region_set_names(validation)
    drift = only(read_runs("sea_ice_drift_split", set))
    wind  = only(read_runs("wind_stress_over_ice", set))
    glorys_days = something(read_dataset("GLORYS", "sea_ice_drift_split", set), [])
    isempty(glorys_days) && (@warn "No GLORYS drift split ($set): analysis/glorys_sea_ice_drift_split.jl first"; continue)
    glorys_of = Dict(DateTime(only(p.dates)) => p for p in glorys_days)
    drift.regions_codes == wind.regions_codes || error("The drift split and the wind stress have different regions ($set)")
    codes, names_ = drift.regions_codes, drift.regions_names

    io = IOBuffer()
    println(io, "# Ice speed / GLORYS's against wind stress JRA55 / ERA5, day by day: $(first(experiments)), $set regions\n")
    println(io, "Daily values over the run's ice. Correlation and slope of log(speed ratio) on log(wind-stress ratio); ",
            "the toy model's exponent for speed on stress is ~0.6 (measured with `_cd1p4`, 18 Dec). Terciles of ERA5's ",
            "mean wind speed over the region's ice: mean speed ratio / mean wind-stress ratio.\n")
    println(io, "| Region | Days | Correlation | Slope | Calm | Middle | Windy |")
    println(io, "|---|---|---|---|---|---|---|")
    panels = []
    for r in eachindex(codes)
        rows = NamedTuple[]
        for (t, day) in enumerate(drift.dates)
            g = get(glorys_of, day, nothing)
            w = findfirst(==(day), wind.dates)
            (isnothing(g) || isnothing(w)) && continue
            ms, gs = drift.ice_speed[r, t], g.ice_speed[r, 1]
            jτ, eτ, eU = wind.jra55_stress[r, w], wind.era5_stress[r, w], wind.era5_speed[r, w]
            all(isfinite, (ms, gs, jτ, eτ, eU)) && gs > 0.01 && eτ > 0 || continue
            push!(rows, (; speed = ms / gs, stress = jτ / eτ, wind = eU))
        end
        length(rows) < 15 && continue
        x = log.(getfield.(rows, :stress)); y = log.(getfield.(rows, :speed))
        c = cor(x, y)
        slope = cov(x, y) / var(x)
        winds = getfield.(rows, :wind)
        edges = quantile(winds, [1 / 3, 2 / 3])
        tercile(u) = u ≤ edges[1] ? 1 : u ≤ edges[2] ? 2 : 3
        cells = map(1:3) do k
            sel = filter(row -> tercile(row.wind) == k, rows)
            isempty(sel) ? "—" : @sprintf("%.2f / %.2f", mean(getfield.(sel, :speed)), mean(getfield.(sel, :stress)))
        end
        @printf(io, "| %s %s | %d | %.2f | %.2f | %s |\n", codes[r], names_[r], length(rows), c, slope, join(cells, " | "))
        push!(panels, (; code = codes[r], name = names_[r], rows, tercile))
    end
    table = String(take!(io))
    print(table)
    write(joinpath(figures, "speed_wind_ratio_$(lowercase(set)).md"), table)

    isempty(panels) && continue
    n = length(panels)
    fig = Figure(size = figure_size(n) .+ (0, 90))
    first_ax = nothing
    styles = [(:steelblue, :circle, "calm"), (:darkgoldenrod, :utriangle, "middle"), (:firebrick, :rect, "windy")]
    for (p, panel_) in enumerate(panels)
        ax = Axis(panel(fig, p, n); title = "$(panel_.code)  $(panel_.name)", xlabel = "wind stress JRA55 / ERA5",
                  ylabel = "ice speed run / GLORYS")
        hlines!(ax, 1; color = :gray70, linewidth = 0.5); vlines!(ax, 1; color = :gray70, linewidth = 0.5)
        for (k, (color, marker, label)) in enumerate(styles)
            sel = filter(row -> panel_.tercile(row.wind) == k, panel_.rows)
            isempty(sel) && continue
            scatter!(ax, getfield.(sel, :stress), getfield.(sel, :speed); color, marker, markersize = 7, label = "$label (ERA5 wind tercile)")
        end
        p == 1 && (first_ax = ax)
    end
    legend_below!(fig, first_ax, cld(n, columns(n)))
    heading!(fig, "Daily ice speed ratio against wind-stress ratio", "$(first(experiments)) · $set regions · run / GLORYS against JRA55 / ERA5 over the run's ice")
    file = joinpath(figures, "speed_wind_ratio_$(lowercase(set)).png")
    save(file, fig)
    @info "Wrote $file"
end
