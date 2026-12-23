# One or more runs' ice volume budget by region (sea_ice_budget_<set>.jld2, from analysis/sea_ice_regional_budget.jl),
# with GLORYS's change of volume (analysis/validation_diagnostics.jl GLORYS), one panel per region with ice, for each
# region set of validation.toml. Cumulative from each run's first daily mean, km³:
#   thermodynamics (solid)   ΔV − transport in: growth − melt
#   transport in (dashed)    across the region's edges, from the daily means (upwind)
#   ΔV (dotted)              the run's change of volume
# GLORYS in black, the same three from its daily means (analysis/glorys_sea_ice_budget.jl): its "thermodynamics" is the
# rest of its change, growth − melt and its assimilation increments; without that file only its ΔV (every
# [sea_ice] every_days, analysis/validation_diagnostics.jl GLORYS).
# Writes sea_ice_budget_<set>.png to `figure_dir` (for several runs, compare_<experiment>_<experiment>...), and
# sea_ice_budget_runs_<set>.md: each run's terms over the span common to all runs, by region.
#
#   julia --project=. plotting/sea_ice_budget.jl config_a.toml [config_b.toml ...]   (--colors as in runs.jl)

include("runs.jl")
include("date_ticks.jl")

using Printf

for set in region_set_names(validation)
    runs = read_runs("sea_ice_budget", set)
    first_run = first(runs)
    all(r.regions_codes == first_run.regions_codes for r in runs) ||
        error("The runs' ice budgets ($set) were computed with different regions")
    codes, region_names = first_run.regions_codes, first_run.regions_names

    start = minimum(r.start for r in runs)   # the time axis: days since the earliest start
    day_axis(dates) = Dates.value.(dates .- start) ./ 86400_000
    spans = run_spans(runs)
    first_day, last_day = minimum(first.(spans)), maximum(last.(spans))
    middles(d) = d.dates .+ d.window / 2

    # GLORYS's volume on its days within the runs' span, its change from the first of them
    glorys_days = filter(p -> first_day ≤ DateTime(only(p.dates)) < last_day,
                         something(read_dataset("GLORYS", "sea_ice", set), []))
    glorys = isempty(glorys_days) ? nothing :
             (; dates = [DateTime(only(p.dates)) for p in glorys_days],
                volume = stack(p.volume[:, 1] for p in glorys_days))

    # GLORYS's budget (analysis/glorys_sea_ice_budget.jl), every day: cumulative from its first day, at noon, as the runs'
    budget_days = filter(p -> first_day ≤ DateTime(only(p.dates)) < last_day,
                         something(read_dataset("GLORYS", "sea_ice_budget", set), []))
    glorys_budget = nothing
    if !isempty(budget_days)
        noons = [DateTime(only(p.dates)) + Hour(12) for p in budget_days]
        V = stack(p.volume[:, 1] for p in budget_days)
        inflow_rates = [stack(getfield(p, q)[:, 1] for p in budget_days) for q in (:inflow, :inflow_centred)]
        seconds = Dates.value.(noons .- first(noons)) ./ 1000
        all(diff(seconds) .== 86400) || @warn "GLORYS's sea-ice budget ($set) has missing days: the transport is " *
                                              "integrated over the gaps"
        cumulative(F) = cumsum(hcat(zeros(size(F, 1)), (F[:, 1:end-1] .+ F[:, 2:end]) ./ 2 .* diff(seconds)'); dims = 2)
        transport_in, transport_in_centred = cumulative.(inflow_rates)
        delta_volume = V .- V[:, 1]
        glorys_budget = (; noons, volume = V, delta_volume, transport_in, transport_in_centred,
                           thermodynamics = delta_volume .- transport_in)
    end
    isnothing(glorys) && isnothing(glorys_budget) &&
        @warn "No GLORYS sea ice ($set) for the runs' days: analysis/glorys_sea_ice_budget.jl --run <config>"
    isnothing(glorys_budget) && @info "No GLORYS sea-ice budget ($set): only its ΔV. analysis/glorys_sea_ice_budget.jl --run <config>"

    shown = filter(r -> any(maximum(d.volume[r, :]; init = 0.0) > 0 for d in runs) ||
                        (!isnothing(glorys_budget) && maximum(glorys_budget.volume[r, :]; init = 0.0) > 0), eachindex(codes))
    isempty(shown) && (@warn "No sea ice in any region of $set"; continue)
    n = length(shown)

    fig = Figure(size = figure_size(n) .+ (0, 90), figure_padding = date_figure_padding)
    first_ax = nothing
    for (p, r) in enumerate(shown)
        ax = Axis(panel(fig, p, n); title = "$(codes[r])  $(region_names[r])",
                  date_axis(start, day_axis(first_day), day_axis(last_day))...)
        hlines!(ax, 0; color = :gray70, linewidth = 0.5)
        for (k, d) in enumerate(runs)
            t = day_axis(middles(d))
            lines!(ax, t, d.thermodynamics[r, :] ./ 1e9; color = run_colors[k],
                   label = length(runs) == 1 ? "model" : d.experiment)
            lines!(ax, t, d.transport_in[r, :] ./ 1e9; color = run_colors[k], linestyle = :dash)
            lines!(ax, t, d.delta_volume[r, :] ./ 1e9; color = run_colors[k], linestyle = :dot, linewidth = 1)
        end
        if !isnothing(glorys_budget)
            t = day_axis(glorys_budget.noons)
            lines!(ax, t, glorys_budget.thermodynamics[r, :] ./ 1e9; color = :black,
                   label = "GLORYS (solid: thermodynamics + assimilation)")
            lines!(ax, t, glorys_budget.transport_in[r, :] ./ 1e9; color = :black, linestyle = :dash)
            lines!(ax, t, glorys_budget.delta_volume[r, :] ./ 1e9; color = :black, linestyle = :dot, linewidth = 1)
        elseif !isnothing(glorys)
            g = glorys.volume[r, :]
            scatterlines!(ax, day_axis(glorys.dates .+ Hour(12)), (g .- first(g)) ./ 1e9; color = :black, markersize = 5,
                          label = "GLORYS ΔV")
        end
        p == 1 && (first_ax = ax)
    end
    legend_below!(fig, first_ax, cld(n, columns(n)))
    heading!(fig, "Ice volume budget by region (km³, cumulative)",
             "$title · $set regions · solid: thermodynamics (ΔV − transport) · dashed: transport in across the edges · " *
             "dotted: ΔV")
    file = joinpath(figures, "sea_ice_budget_$(lowercase(set)).png")
    save(file, fig)
    @info "Wrote $file"

    # ## Table: each run's terms between the first and last middle common to all runs
    common_first = maximum(first(middles(d)) for d in runs)
    common_last  = minimum(last(middles(d)) for d in runs)
    io = IOBuffer()
    println(io, "# Ice volume budget by region: $title, $set regions\n")
    println(io, "km³, $(Date(common_first)) to $(Date(common_last)) (middles of the daily means). ΔV / transport in ",
            "(upwind; centred) / thermodynamics.\n")
    with_glorys = !isnothing(glorys_budget) && common_first in glorys_budget.noons && common_last in glorys_budget.noons
    println(io, "| Region | ", join(experiments, " | "), with_glorys ? " | GLORYS (rest = thermodynamics + assimilation) |" : " |")
    println(io, "|---|", repeat("---|", length(runs) + with_glorys))
    for r in shown
        cells = map(runs) do d
            a = findfirst(==(common_first), middles(d))
            b = findfirst(==(common_last), middles(d))
            (isnothing(a) || isnothing(b)) && return "—"
            change_of(q) = (getfield(d, q)[r, b] - getfield(d, q)[r, a]) / 1e9
            @sprintf("%+.0f / %+.0f (%+.0f) / %+.0f", change_of(:delta_volume), change_of(:transport_in),
                     change_of(:transport_in_centred), change_of(:thermodynamics))
        end
        if with_glorys
            a = findfirst(==(common_first), glorys_budget.noons)
            b = findfirst(==(common_last), glorys_budget.noons)
            glorys_change(q) = (getfield(glorys_budget, q)[r, b] - getfield(glorys_budget, q)[r, a]) / 1e9
            push!(cells, @sprintf("%+.0f / %+.0f (%+.0f) / %+.0f", glorys_change(:delta_volume),
                                  glorys_change(:transport_in), glorys_change(:transport_in_centred),
                                  glorys_change(:thermodynamics)))
        end
        println(io, "| $(codes[r]) $(region_names[r]) | ", join(cells, " | "), " |")
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figures, "sea_ice_budget_runs_$(lowercase(set)).md")
    write(file, table)
    @info "Wrote $file"
end
