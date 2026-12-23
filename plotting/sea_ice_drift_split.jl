# Several runs' ice drift split (sea_ice_drift_split_<set>.jld2, from analysis/sea_ice_drift_split.jl) side by side: for
# each region, each run's ice speed = current along the drift + slip along the drift, and its current share, as means of
# the daily values over the days all runs have, and GLORYS's (analysis/glorys_sea_ice_drift_split.jl) on the same days:
# with the current of its top level (0.5 m, what its ice drags against) and averaged over the model's top cell
# (--top-depth there); then the ice–ocean stress at each one's drag level and its ratio to GLORYS's. Tables, no figure.
# Writes sea_ice_drift_split_runs_<set>.md to the figure folder (for several runs, compare_<experiment>_<experiment>...).
#
#   julia --project=. plotting/sea_ice_drift_split.jl config_a.toml [config_b.toml ...]

include("runs.jl")

using Printf

for set in region_set_names(validation)
    drift_runs = read_runs("sea_ice_drift_split", set)
    first_run = first(drift_runs)
    all(d.regions_codes == first_run.regions_codes for d in drift_runs) ||
        error("The runs' drift splits ($set) were computed with different regions")
    codes, region_names = first_run.regions_codes, first_run.regions_names

    # The days all runs have (each average's start)
    common_dates = reduce(intersect, [d.dates for d in drift_runs])
    isempty(common_dates) && (@warn "The runs have no day in common ($set)"; continue)
    common_dates = sort(common_dates)

    io = IOBuffer()
    println(io, "# Ice drift: ocean current under the ice + slip, $title, $set regions\n")
    println(io, "cm/s, means of the daily values over the cells with ice, $(Date(first(common_dates))) to ",
            "$(Date(last(common_dates)) + Day(1)) ($(length(common_dates)) daily means). Each cell: ice speed = current ",
            "along + slip along (current share). Current: each run's top cell.\n")
    # GLORYS on the same days (its daily mean of day d is the runs' average that starts on d)
    glorys_days = filter(p -> DateTime(only(p.dates)) in common_dates,
                         something(read_dataset("GLORYS", "sea_ice_drift_split", set), []))
    with_glorys = length(glorys_days) == length(common_dates)
    !with_glorys && @info "GLORYS's drift split ($set) covers $(length(glorys_days)) of the $(length(common_dates)) days: " *
                          "not shown. analysis/glorys_sea_ice_drift_split.jl --run <config> --top-depth <m>"
    with_glorys && println(io, "GLORYS: current of its top level (0.5 m) | of the top $(first(glorys_days).top_depth) m ",
                           "(the model's top cell).\n")

    println(io, "| Region | ", join(experiments, " | "), with_glorys ? " | GLORYS 0.5 m | GLORYS top cell |" : " |")
    println(io, "|---|", repeat("---|", length(drift_runs) + 2 * with_glorys))
    for r in eachindex(codes)
        cells = map(drift_runs) do d
            kept = [t for (t, day) in enumerate(d.dates) if day in common_dates]
            mean_of(q) = (x = filter(isfinite, getfield(d, q)[r, kept]); isempty(x) ? NaN : 100 * sum(x) / length(x))
            speed = mean_of(:ice_speed)
            isfinite(speed) || return "—"
            @sprintf("%.1f = %.1f + %.1f (%.0f %%)", speed, mean_of(:current_along), mean_of(:slip_along),
                     100 * mean_of(:current_along) / speed)
        end
        if with_glorys
            glorys_mean(q) = (x = filter(isfinite, [getfield(p, q)[r, 1] for p in glorys_days]);
                              isempty(x) ? NaN : 100 * sum(x) / length(x))
            speed = glorys_mean(:ice_speed)
            for (current, slip) in ((:current_along, :slip_along), (:current_along_top_cell, :slip_along_top_cell))
                push!(cells, isfinite(speed) ? @sprintf("%.1f = %.1f + %.1f (%.0f %%)", speed, glorys_mean(current),
                                                        glorys_mean(slip), 100 * glorys_mean(current) / speed) : "—")
            end
        end
        all(==("—"), cells) && continue
        println(io, "| $(codes[r]) $(region_names[r]) | ", join(cells, " | "), " |")
    end

    # The ice–ocean stress at each model's drag level (runs: their top cell and Cw; GLORYS: 0.5 m, 5e-3), and its ratio
    # to GLORYS's: what the toy model says sets both the current under the ice (∝ τ) and the slip (∝ √τ)
    stress_mean(d, q, r, kept) = (x = filter(isfinite, getfield(d, q)[r, kept]); isempty(x) ? NaN : sum(x) / length(x))
    has_stress(d) = hasproperty(d, :ocean_stress)
    if all(has_stress, drift_runs)
        glorys_stress = with_glorys && all(p -> hasproperty(p, :ocean_stress), glorys_days)
        println(io, "\n## Ice–ocean stress at the drag level\n")
        println(io, "N/m², means of the daily values over the cells with ice: mean |τ| / along the drift",
                glorys_stress ? "; [ratio of |τ| to GLORYS's]" : "", ". Runs: ρₒ Cw |slip|² against their top cell; ",
                "GLORYS: against its 0.5 m level, Cw $(glorys_stress ? first(glorys_days).ice_ocean_drag : "—").\n")
        println(io, "| Region | ", join(experiments, " | "), glorys_stress ? " | GLORYS |" : " |")
        println(io, "|---|", repeat("---|", length(drift_runs) + glorys_stress))
        for r in eachindex(codes)
            g = glorys_stress ? (x = filter(isfinite, [p.ocean_stress[r, 1] for p in glorys_days]);
                                 isempty(x) ? NaN : sum(x) / length(x)) : NaN
            ga = glorys_stress ? (x = filter(isfinite, [p.ocean_stress_along[r, 1] for p in glorys_days]);
                                  isempty(x) ? NaN : sum(x) / length(x)) : NaN
            cells = map(drift_runs) do d
                kept = [t for (t, day) in enumerate(d.dates) if day in common_dates]
                τ, τa = stress_mean(d, :ocean_stress, r, kept), stress_mean(d, :ocean_stress_along, r, kept)
                isfinite(τ) || return "—"
                isfinite(g) && g > 0 ? @sprintf("%.3f / %.3f [%.2f]", τ, τa, τ / g) : @sprintf("%.3f / %.3f", τ, τa)
            end
            glorys_stress && push!(cells, isfinite(g) ? @sprintf("%.3f / %.3f", g, ga) : "—")
            all(==("—"), cells) && continue
            println(io, "| $(codes[r]) $(region_names[r]) | ", join(cells, " | "), " |")
        end
    else
        @info "Some runs' drift splits have no stress (computed before patch 291): run analysis/sea_ice_drift_split.jl again"
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figures, "sea_ice_drift_split_runs_$(lowercase(set)).md")
    write(file, table)
    @info "Wrote $file"
end
