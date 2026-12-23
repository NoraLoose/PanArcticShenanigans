# One or more runs' heat to lose before freezing over the top 50 m (surface_heat_<set>.jld2, analysis/surface_heat.jl)
# with GLORYS's (analysis/glorys_surface_heat.jl), one panel per region, MJ/m², daily; and a table, per region, of that
# heat and of T and S of the top 10 m on four days (the first common day, 1 and 15 October if in the runs, the last).
# Tells whether the shelves freeze up late because the upper ocean starts too warm, loses its heat too slowly, or gets
# heat from below. Writes surface_heat_<set>.png and surface_heat_runs_<set>.md to the figure folder (for several runs,
# compare_<experiment>_<experiment>...).
#
#   julia --project=. plotting/surface_heat.jl config_a.toml [config_b.toml ...]   (--colors as in runs.jl)

include("runs.jl")
include("date_ticks.jl")

using Printf

surface_heat_styles = [:solid, :dash, :dot, :dashdot, :dashdotdot, (:dot, :loose)]

for set in region_set_names(validation)
    heat_runs = read_runs("surface_heat", set)
    first_run = first(heat_runs)
    all(d.regions_codes == first_run.regions_codes for d in heat_runs) ||
        error("The runs' surface heat ($set) was computed with different regions")
    codes, region_names = first_run.regions_codes, first_run.regions_names
    b50 = findfirst(==(50.0), first_run.depths)
    isnothing(b50) && error("No 50 m depth in the runs' surface heat ($set)")

    start = minimum(d.start for d in heat_runs)
    day_axis(dates) = Dates.value.(dates .- start) ./ 86400_000
    first_day = minimum(first(d.dates) for d in heat_runs)
    last_day  = maximum(last(d.dates) for d in heat_runs) + Day(1)

    glorys_days = filter(p -> first_day ≤ DateTime(only(p.dates)) < last_day,
                         something(read_dataset("GLORYS", "surface_heat", set), []))
    isempty(glorys_days) && @info "No GLORYS surface heat ($set) for the runs' days: analysis/glorys_surface_heat.jl --run <config>"
    glorys_dates = [DateTime(only(p.dates)) for p in glorys_days]

    shown = filter(r -> any(isfinite, first_run.heat_to_freeze[b50, r, :]), eachindex(codes))
    n = length(shown)
    fig = Figure(size = figure_size(n) .+ (0, 90), figure_padding = date_figure_padding)
    first_ax = nothing
    for (p, r) in enumerate(shown)
        ax = Axis(panel(fig, p, n); title = "$(codes[r])  $(region_names[r])",
                  date_axis(start, day_axis(first_day), day_axis(last_day))...)
        for (k, d) in enumerate(heat_runs)
            lines!(ax, day_axis(d.dates .+ Hour(12)), d.heat_to_freeze[b50, r, :] ./ 1e6; color = run_colors[k],
                   linestyle = surface_heat_styles[mod1(k, length(surface_heat_styles))], label = d.experiment)
        end
        if !isempty(glorys_days)
            scatterlines!(ax, day_axis(glorys_dates .+ Hour(12)), [p.heat_to_freeze[b50, r, 1] for p in glorys_days] ./ 1e6;
                          color = :black, marker = :circle, markersize = 4, label = "GLORYS")
        end
        p == 1 && (first_ax = ax)
    end
    legend_below!(fig, first_ax, cld(n, columns(n)))
    heading!(fig, "Heat to lose before freezing, top 50 m (MJ/m²)",
             "$title · $set regions · ρ₀ cₚ ∫ (T − T_f(S)) dz over the top 50 m (or to the sea floor), mean over each region's ocean columns")
    file = joinpath(figures, "surface_heat_$(lowercase(set)).png")
    save(file, fig)
    @info "Wrote $file"

    # ## Table on four days common to all runs
    common = sort(reduce(intersect, [d.dates for d in heat_runs]))
    isempty(common) && continue
    candidates = [first(common), DateTime(year(first(common)), 10, 1), DateTime(year(first(common)), 10, 15), last(common)]
    table_days = unique(filter(in(common), candidates))
    io = IOBuffer()
    println(io, "# Heat to lose before freezing: $title, $set regions\n")
    println(io, "Each cell: heat over the top 50 m (MJ/m²) / T, S of the top 10 m (°C, g/kg), the daily mean of that day; ",
            "mean over each region's ocean columns. GLORYS from its daily means.\n")
    for day in table_days
        g = findfirst(==(day), glorys_dates)
        println(io, "## ", Date(day), "\n")
        println(io, "| Region | ", join(experiments, " | "), isnothing(g) ? " |" : " | GLORYS |")
        println(io, "|---|", repeat("---|", length(heat_runs) + !isnothing(g)))
        for r in shown
            cells = map(heat_runs) do d
                t = findfirst(==(day), d.dates)
                @sprintf("%.0f / %.2f, %.2f", d.heat_to_freeze[b50, r, t] / 1e6, d.T_top[r, t], d.S_top[r, t])
            end
            isnothing(g) || push!(cells, @sprintf("%.0f / %.2f, %.2f", glorys_days[g].heat_to_freeze[b50, r, 1] / 1e6,
                                                  glorys_days[g].T_top[r, 1], glorys_days[g].S_top[r, 1]))
            println(io, "| $(codes[r]) $(region_names[r]) | ", join(cells, " | "), " |")
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figures, "surface_heat_runs_$(lowercase(set)).md")
    write(file, table)
    @info "Wrote $file"
end
