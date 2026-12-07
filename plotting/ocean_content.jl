# One or more runs' heat, freshwater and salt content (ocean_content_<set>.jld2, from analysis/ocean_diagnostics.jl)
# against those of the validation datasets in <validation_dir> (analysis/validation_diagnostics.jl), one panel per
# region, for each region set of validation.toml. Writes to `figure_dir` (for several runs, to a folder
# compare_<experiment>_<experiment>... in the figure folder), for each set (e.g. _pan, _tsar):
#   heat_content_<set>.png, freshwater_content_<set>.png, salt_content_<set>.png
#       heat and salt content over the whole water column, or down to `content_depth`, and freshwater content down to
#       the isohaline: totals, which differ between grids by an offset (below)
#   mean_temperature_<set>.png, mean_salinity_<set>.png, freshwater_height_<set>.png
#       the same as means, which compare across grids: the regions' mean temperature and salinity over the same depths
#       (contents / volume), and the freshwater content per unit area (m). The volume is that of the contents
#       themselves: freshwater + 1000 salt / (ρ₀ S_ref) = ∫ (S_ref − S) / S_ref dV + ∫ S / S_ref dV = V. Each run's averages are drawn at the middle of their windows, GLORYS's daily means at noon of
#       their day (a black line; its monthly means, with means = "monthly" in validation.toml, as a step over each
#       month), and each WOA23 decade's monthly climatology as a step over every month of the years it stands for
#       (seasonal for the decades without monthly ones). The regions of the different grids differ slightly in volume
#       (coasts, sea floor), so their contents differ by an offset as well.
# A dataset without contents for the set, or for the runs' days, is left out (with a warning).
# With --anomaly: each run and GLORYS as the change from its first value (the run's first average, GLORYS's first day),
# which removes the offsets between grids; WOA23 is left out. Files <name>_anomaly_<set>.png.
#
#   julia +1.13 --project=. analysis/ocean_diagnostics.jl [config.toml]
#   julia +1.13 --project=. plotting/ocean_content.jl [config.toml]
#   julia +1.13 --project=. plotting/ocean_content.jl config_a.toml config_b.toml ...   (several runs)
#   julia +1.13 --project=. plotting/ocean_content.jl config_a.toml config_b.toml --colors red,royalblue
#   julia +1.13 --project=. plotting/ocean_content.jl config_a.toml config_b.toml --anomaly
#
# The time axis is drawn in days since the earliest start and labelled with dates (see plotting/runs.jl for the runs
# and colours, plotting/date_ticks.jl for the dates).

include("runs.jl")
include("date_ticks.jl")   # absolute dates on the time axes

content_depth = Inf   # heat and salt content from the surface down to this depth (m): one of validation.toml's
                      # depth_bounds, or Inf for the whole water column

content_anomaly = "--anomaly" in ARGS
content_from_first(v) = content_anomaly ? v .- v[:, 1] : v   # (region, time)

settings_of(d) = (d.reference_temperature, d.reference_salinity, d.depth_bounds)

# The regions' volume above each depth bound (m³) from their salt and freshwater contents, and their mean temperature
# (°C) and salinity (g/kg) there: (depth bound, region, time)
content_volume(d) = d.freshwater .+ 1000 .* d.salt ./ (d.reference_density * d.reference_salinity)
content_mean_temperature(d) = d.reference_temperature .+ d.heat ./ (d.reference_density * d.heat_capacity .* content_volume(d))
content_mean_salinity(d) = 1000 .* d.salt ./ (d.reference_density .* content_volume(d))

for set in region_set_names(validation)
    runs = read_runs("ocean_content", set)
    run  = first(runs)
    all(settings_of(r) == settings_of(run) && r.regions_codes == run.regions_codes for r in runs) ||
        error("The runs' contents ($set) were computed with different settings or regions")
    codes, names = run.regions_codes, run.regions_names
    R = length(codes)

    start = minimum(r.start for r in runs)   # the time axis: days since the earliest start
    days(dates) = Dates.value.(dates .- start) ./ 86400_000
    spans = run_spans(runs)
    first_day, last_day = minimum(first.(spans)), maximum(last.(spans))

    same_settings(d) = settings_of(d) == settings_of(run)
    glorys_periods = read_dataset("GLORYS", "ocean_content", set; same_settings)
    glorys = isnothing(glorys_periods) ? nothing :
             join_glorys(glorys_periods, first_day, last_day, (:heat, :salt, :freshwater, :freshwater_isohaline))
    # with the settings and areas the means need (the same in every period)
    isnothing(glorys) || (glorys = merge(glorys, (; (name => getfield(first(glorys_periods), name)
        for name in (:reference_temperature, :reference_salinity, :reference_density, :heat_capacity, :regions_area))...)))
    isnothing(glorys) && @warn "No GLORYS contents ($set) for the runs' days: analysis/validation_diagnostics.jl GLORYS --run <config>"
    woa = content_anomaly ? [] : something(read_dataset("WOA23", "ocean_content", set; same_settings), [])
    content_anomaly || isempty(woa) && @warn "No WOA23 contents ($set): analysis/validation_diagnostics.jl WOA23"

    bound(d) = findfirst(==(content_depth), d.depth_bounds)
    isnothing(bound(run)) && error("content_depth = $content_depth is not one of the depth bounds $(run.depth_bounds)")
    depth_label = isinf(content_depth) ? "whole water column" : "0–$(round(Int, content_depth)) m"
    contents = [("heat_content",       "heat content, $depth_label (ZJ)", d -> d.heat[bound(run), :, :] ./ 1e21),
                ("freshwater_content", "freshwater content down to $(run.reference_salinity) g/kg (km³)",
                                                                           d -> d.freshwater_isohaline ./ 1e9),
                ("salt_content",       "salt content, $depth_label (Gt)",  d -> d.salt[bound(run), :, :] ./ 1e12),
                ("mean_temperature",   "mean temperature, $depth_label (°C)",
                                       d -> content_mean_temperature(d)[bound(run), :, :]),
                ("mean_salinity",      "mean salinity, $depth_label (g/kg)", d -> content_mean_salinity(d)[bound(run), :, :]),
                ("freshwater_height",  "freshwater content per unit area, down to $(run.reference_salinity) g/kg (m)",
                                       d -> d.freshwater_isohaline ./ d.regions_area)]

    # A WOA decade's months through the years it stands for, within each run: (segment ends in days, month)
    function woa_steps(d)
        steps = Tuple{Float64, Float64, Int}[]
        for (from, to) in spans, year in first(d.years):last(d.years), month in 1:12
            a, b = max(DateTime(year, month), from), min(DateTime(year, month) + Month(1), to)
            a < b && push!(steps, (days(a), days(b), month))
        end
        return steps
    end

    for (name, label, value) in contents
        fig = Figure(size = figure_size(R) .+ (0, 90), figure_padding = date_figure_padding)
        first_ax = nothing
        for (r, code) in enumerate(codes)
            ax = Axis(panel(fig, r, R); title = "$code  $(names[r])",
                      date_axis(start, days(first_day), days(last_day))...)
            for (k, d) in enumerate(woa)
                steps = woa_steps(d)
                isempty(steps) && continue
                vw = value(d)
                linesegments!(ax, [Point2f(t, vw[r, m]) for (a, b, m) in steps for t in (a, b)];
                              color = woa_colors[k], linewidth = 3, label = woa_label(d))
            end
            for (k, run) in enumerate(runs)
                lines!(ax, days(run.dates .+ run.window / 2), content_from_first(value(run))[r, :]; color = run_colors[k],
                       label = length(runs) == 1 ? "model" : run.experiment)
            end
            if !isnothing(glorys) && glorys_means() == "monthly"   # a step over each month, within the runs' days
                linesegments!(ax, [Point2f(days(t), v) for (d, v) in zip(glorys.dates, content_from_first(value(glorys))[r, :])
                                   for t in (max(d, first_day), min(d + Month(1), last_day))];
                              color = :black, linewidth = 2, label = "GLORYS (monthly)")
            elseif !isnothing(glorys)
                scatterlines!(ax, days(glorys.dates .+ Hour(12)), content_from_first(value(glorys))[r, :]; color = :black, markersize = 5,
                              label = "GLORYS")
            end
            r == 1 && (first_ax = ax)
        end
        legend_below!(fig, first_ax, cld(R, columns(R)))
        heading!(fig, uppercasefirst(content_anomaly ? "change in $label from the first day" : label), "$title · $set regions")
        file = joinpath(figures, "$(name)$(content_anomaly ? "_anomaly" : "")_$(lowercase(set)).png")
        save(file, fig)
        @info "Wrote $file"
    end
end
