# One or more runs' sea ice (sea_ice_<set>.jld2, from analysis/sea_ice_diagnostics.jl) against GLORYS's
# (analysis/validation_diagnostics.jl GLORYS) and the NOAA/NSIDC CDR's (sea_ice_cdr_<set>.jld2, on each run's own
# columns), one panel per region with ice, for each region set of validation.toml. Writes to `figure_dir` (for several
# runs, to a folder compare_<experiment>_<experiment>... in the figure folder), for each set (e.g. _pan, _tsar):
#   sea_ice_extent_<set>.png, sea_ice_area_<set>.png
#       the run(s) (solid), GLORYS (black) and the NOAA/NSIDC CDR (grey), with each run also on the CDR's columns
#       (dashed): the satellite's pole hole and the coasts are left out of both, so the dashed line is the one to compare
#       with the CDR. Runs on different columns or days each have their own CDR series (in the run's colour, dash-dot)
#   sea_ice_volume_<set>.png, sea_ice_thickness_<set>.png
#       the run(s) and GLORYS (the CDR has no thickness)
#   sea_ice_speed_<set>.png
#       mean (solid) and 95th-percentile (dotted) ice speed over the cells with more concentration than the threshold
#   sea_ice_<set>.md (one run only)
#       means over the run by region, and by month over all the regions of the set: run / GLORYS (/ CDR)
# Each run's averages are drawn at the middle of their windows, GLORYS's and the CDR's days at noon. GLORYS's regions
# follow its own coasts, so its values differ from the run's by a small offset as well.
#
#   julia +1.13 --project=. analysis/sea_ice_diagnostics.jl [config.toml]
#   julia +1.13 --project=. plotting/sea_ice.jl [config.toml]
#   julia +1.13 --project=. plotting/sea_ice.jl config_a.toml config_b.toml ...   (several runs; --colors as in runs.jl)

include("runs.jl")
include("date_ticks.jl")   # absolute dates on the time axes

using Printf

# A run's file `name`_<set>.jld2 in its diagnostics folder (as read_run), which may be missing
sea_ice_run_file(c, name, set) = joinpath(isempty(get(paths, "diagnostics_dir", "")) ? paths["output_dir"] : paths["diagnostics_dir"],
                                  get(c, "experiment", ""), "$(name)_$(lowercase(set)).jld2")

sea_ice_mean(x) = (f = filter(isfinite, x); isempty(f) ? NaN : sum(f) / length(f))

for set in region_set_names(validation)
    runs = read_runs("sea_ice", set)
    first_run = first(runs)
    all(r.extent_threshold == first_run.extent_threshold && r.regions_codes == first_run.regions_codes for r in runs) ||
        error("The runs' sea ice ($set) was computed with different settings or regions")
    codes, region_names = first_run.regions_codes, first_run.regions_names
    R = length(codes)

    start = minimum(r.start for r in runs)   # the time axis: days since the earliest start
    day_axis(dates) = Dates.value.(dates .- start) ./ 86400_000
    spans = run_spans(runs)
    first_day, last_day = minimum(first.(spans)), maximum(last.(spans))

    # GLORYS's days within the runs' span, joined along time: (; dates, area, extent, ...) with (region, day) arrays
    same_settings(d) = d.extent_threshold == first_run.extent_threshold
    glorys_days = filter(p -> first_day ≤ DateTime(only(p.dates)) < last_day,
                         something(read_dataset("GLORYS", "sea_ice", set; same_settings), []))
    glorys = isempty(glorys_days) ? nothing :
             (; dates = [DateTime(only(p.dates)) for p in glorys_days],
                (q => stack(getfield(p, q)[:, 1] for p in glorys_days)
                 for q in (:area, :extent, :volume, :thickness, :mean_speed, :p95_speed))...)
    isnothing(glorys) && @warn "No GLORYS sea ice ($set) for the runs' days: analysis/validation_diagnostics.jl GLORYS --run <config>"

    # Each run's comparison with the NOAA/NSIDC CDR, if it has one
    cdrs = [isfile(sea_ice_run_file(c, "sea_ice_cdr", set)) ? read_run(c, e, "sea_ice_cdr", set) : nothing
            for (c, e) in zip(configs, experiments)]
    all(isnothing, cdrs) && @warn "No comparison with the NOAA/NSIDC CDR ($set): analysis/sea_ice_diagnostics.jl <config>"

    # Each run's observed series, once: runs on the same columns and days have the same one
    same_cdr(a, b) = a.dates == b.dates && isequal(a.observed_area, b.observed_area) &&
                     isequal(a.observed_extent, b.observed_extent)
    cdr_shown = [k for k in eachindex(cdrs) if !isnothing(cdrs[k]) &&
                 !any(!isnothing(cdrs[j]) && same_cdr(cdrs[j], cdrs[k]) for j in 1:k-1)]

    # The regions with ice in a run, in GLORYS or in the NOAA/NSIDC CDR
    has_ice(r) = any(maximum(d.area[r, :]; init = 0.0) > 0 for d in runs) ||
                 (!isnothing(glorys) && maximum(glorys.area[r, :]; init = 0.0) > 0) ||
                 any(maximum(cdrs[k].observed_area[r, :]; init = 0.0) > 0 for k in cdr_shown)
    shown = filter(has_ice, 1:R)
    isempty(shown) && (@warn "No sea ice in any region of $set"; continue)
    n = length(shown)

    function draw(name, label, value; cdr = false, upper = nothing)
        fig = Figure(size = figure_size(n) .+ (0, 90), figure_padding = date_figure_padding)
        first_ax = nothing
        for (p, r) in enumerate(shown)
            ax = Axis(panel(fig, p, n); title = "$(codes[r])  $(region_names[r])",
                      date_axis(start, day_axis(first_day), day_axis(last_day))...)
            for (k, d) in enumerate(runs)
                label_k = length(runs) == 1 ? "model" : d.experiment
                lines!(ax, day_axis(d.dates .+ d.window / 2), value(d)[r, :]; color = run_colors[k], label = label_k)
                isnothing(upper) || lines!(ax, day_axis(d.dates .+ d.window / 2), upper(d)[r, :]; color = run_colors[k],
                                           linestyle = :dot)
                if cdr && !isnothing(cdrs[k])
                    c = cdrs[k]
                    lines!(ax, day_axis(c.dates .+ Hour(12)), value((; area = c.model_area, extent = c.model_extent))[r, :];
                           color = run_colors[k], linestyle = :dash, label = "$label_k on the CDR's columns")
                end
            end
            if cdr
                for k in cdr_shown   # grey if one series; in the run's colour, on its columns, if they differ
                    c = cdrs[k]
                    one_series = length(cdr_shown) == 1
                    scatterlines!(ax, day_axis(c.dates .+ Hour(12)),
                                  value((; area = c.observed_area, extent = c.observed_extent))[r, :];
                                  color = one_series ? :gray50 : run_colors[k], marker = one_series ? :circle : :diamond,
                                  linestyle = one_series ? :solid : :dashdot, markersize = 5,
                                  label = one_series ? "NOAA/NSIDC CDR" : "NOAA/NSIDC CDR on $(runs[k].experiment)'s columns")
                end
            end
            if !isnothing(glorys)
                scatterlines!(ax, day_axis(glorys.dates .+ Hour(12)), value(glorys)[r, :]; color = :black, markersize = 5,
                              label = "GLORYS")
                isnothing(upper) || scatter!(ax, day_axis(glorys.dates .+ Hour(12)), upper(glorys)[r, :]; color = :black,
                                             marker = :utriangle, markersize = 6)
            end
            # A region shown for its ice area whose values here are all NaN (e.g. speeds where no cell is above the
            # threshold, or a thickness where GLORYS has no ice): say so instead of an empty 0–10 axis
            drawn = [value(d)[r, :] for d in runs]
            isnothing(glorys) || push!(drawn, value(glorys)[r, :])
            cdr && foreach(k -> push!(drawn, value((; area = cdrs[k].observed_area, extent = cdrs[k].observed_extent))[r, :]),
                           cdr_shown)
            if !any(any(isfinite, v) for v in drawn)
                xlims!(ax, day_axis([first_day, last_day])...)
                hideydecorations!(ax; grid = false)
                text!(ax, 0.5, 0.5; text = "no ice", space = :relative, align = (:center, :center), color = :gray40)
            end
            p == 1 && (first_ax = ax)
        end
        legend_below!(fig, first_ax, cld(n, columns(n)))
        heading!(fig, uppercasefirst(label), "$title · $set regions")
        file = joinpath(figures, "sea_ice_$(name)_$(lowercase(set)).png")
        save(file, fig)
        @info "Wrote $file"
    end

    draw("extent", "sea-ice extent, concentration > $(first_run.extent_threshold) (10⁶ km²)", d -> d.extent ./ 1e12; cdr = true)
    draw("area", "sea-ice area Σ A ℵ (10⁶ km²)", d -> d.area ./ 1e12; cdr = true)
    draw("volume", "sea-ice volume (10³ km³)", d -> d.volume ./ 1e12)
    draw("thickness", "mean thickness of the ice, volume / area (m)", d -> d.thickness)
    draw("speed", "ice speed (m/s): mean, and 95th percentile (dotted; GLORYS ▲)", d -> d.mean_speed;
         upper = d -> d.p95_speed)

    # ## Table, for one run: means over the run by region, and by month over all the regions of the set
    length(runs) == 1 || continue
    cdr = only(cdrs)
    io = IOBuffer()
    println(io, "# Sea ice: $title, $set regions\n")
    println(io, "Run / GLORYS", isnothing(cdr) ? "" : " (/ NOAA/NSIDC CDR, with the run on the CDR's columns)",
            ". Extent (concentration > $(first_run.extent_threshold)) and area in 10⁶ km², volume in 10³ km³, thickness ",
            "(volume / area) in m, speeds in m/s over the cells with ice. GLORYS on the days of [sea_ice] every_days. ",
            "Means over $(Date(first_day)) to $(Date(last_day)).\n")
    # "—" where there is no value (no GLORYS) or it is NaN (no ice in the region, or none above the threshold)
    table_cell(x, format) = isnothing(x) || !isfinite(x) ? "—" : Printf.format(Printf.Format(format), x)
    pair(a, b; format = "%.2f") = table_cell(a, format) * " / " * table_cell(b, format)
    g(q, r) = isnothing(glorys) ? nothing : sea_ice_mean(getfield(glorys, q)[r, :])
    m(q, r) = sea_ice_mean(getfield(first_run, q)[r, :])
    println(io, "| Region | Extent | Area | Volume | Thickness | Mean speed | 95 % speed |",
            isnothing(cdr) ? "" : " Extent: run on CDR columns / CDR |")
    println(io, "|---|---|---|---|---|---|---|", isnothing(cdr) ? "" : "---|")
    for r in shown
        cells = [pair(m(:extent, r) / 1e12, (x = g(:extent, r); isnothing(x) ? x : x / 1e12)),
                 pair(m(:area, r) / 1e12,   (x = g(:area, r);   isnothing(x) ? x : x / 1e12)),
                 pair(m(:volume, r) / 1e12, (x = g(:volume, r); isnothing(x) ? x : x / 1e12)),
                 pair(m(:thickness, r), g(:thickness, r)),
                 pair(m(:mean_speed, r), g(:mean_speed, r); format = "%.3f"),
                 pair(m(:p95_speed, r),  g(:p95_speed, r);  format = "%.3f")]
        isnothing(cdr) || push!(cells, pair(sea_ice_mean(cdr.model_extent[r, :]) / 1e12, sea_ice_mean(cdr.observed_extent[r, :]) / 1e12))
        println(io, "| $(codes[r]) $(region_names[r]) | ", join(cells, " | "), " |")
    end

    # By month, summed over the regions of the set (for PAN, the whole domain)
    month_of(dates) = Date.(year.(dates), month.(dates))
    run_middles = first_run.dates .+ first_run.window / 2
    total(x) = vec(sum(x; dims = 1))
    println(io, "\n## By month, all $set regions together\n")
    println(io, "| Month | Extent | Area | Volume |", isnothing(cdr) ? "" : " Extent: run on CDR columns / CDR |")
    println(io, "|---|---|---|---|", isnothing(cdr) ? "" : "---|")
    for month_start in unique(month_of(run_middles))
        in_month(dates) = month_of(dates) .== month_start
        mean_in(x, dates) = (sel = x[in_month(dates)]; isempty(sel) ? nothing : sea_ice_mean(sel))
        gm(q) = isnothing(glorys) ? nothing : mean_in(total(getfield(glorys, q)), glorys.dates .+ Hour(12))
        scaled(x) = isnothing(x) ? x : x / 1e12
        cells = [pair(mean_in(total(first_run.extent), run_middles) / 1e12, scaled(gm(:extent))),
                 pair(mean_in(total(first_run.area), run_middles) / 1e12,   scaled(gm(:area))),
                 pair(mean_in(total(first_run.volume), run_middles) / 1e12, scaled(gm(:volume)))]
        if !isnothing(cdr)
            cdr_days = cdr.dates .+ Hour(12)
            a, b = mean_in(total(cdr.model_extent), cdr_days), mean_in(total(cdr.observed_extent), cdr_days)
            push!(cells, pair(scaled(a), scaled(b)))
        end
        println(io, "| $(Dates.format(month_start, "yyyy-mm")) | ", join(cells, " | "), " |")
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figures, "sea_ice_$(lowercase(set)).md")
    write(file, table)
    @info "Wrote $file"
end
