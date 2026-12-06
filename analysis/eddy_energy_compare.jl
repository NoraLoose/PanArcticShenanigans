# Compares the kinetic energy of several runs (analysis/eddy_energy.jl's eddy_energy_<from>_<to>.jld2), for example a
# resolution scan over the same months: deep-basin MKE, EKE and TKE and their change from the first run (Wang et al.
# 2020: from 4 to 1 km, EKE +40 %, TKE +15 %), EKE profiles in their four regions, the daily deep-basin EKE, and maps
# of the upper-200 m EKE and of ζ/f side by side.
#
#   julia --project=. analysis/eddy_energy_compare.jl --out <folder> [--name <name>] <file 1> <file 2> ...
#
# The first file is the reference (put the coarsest run first). Runs over different months are compared as they are:
# say so when they differ. No config needed. Writes <name>.md and <name>.png, <name>_maps.png to <folder> (default
# name eddy_energy_compare).

using Pkg
Pkg.activate(dirname(@__DIR__))
using JLD2, CairoMakie, Dates, Printf

function ekc_option(name, default)
    i = findfirst(==("--$name"), ARGS)
    return isnothing(i) ? default : ARGS[i + 1]
end
ekc_out  = ekc_option("out", nothing)
isnothing(ekc_out) && error("--out <folder> is needed")
ekc_out  = mkpath(abspath(ekc_out))
ekc_name = ekc_option("name", "eddy_energy_compare")
ekc_option_positions = [i for (i, a) in enumerate(ARGS) if a in ("--out", "--name")]
ekc_files = [a for (i, a) in enumerate(ARGS) if !(i in ekc_option_positions) && !(i - 1 in ekc_option_positions)]
length(ekc_files) ≥ 1 || error("No eddy_energy_*.jld2 files given")
for f in ekc_files
    isfile(f) || error("No file $f")
end

ekc_runs = map(ekc_files) do f
    jldopen(f) do file
        maps = Dict(k => file["maps/$k"] for k in keys(file["maps"]))
        profiles = Dict(code => (eke = file["profiles/$code/eke"], mke = file["profiles/$code/mke"])
                        for code in keys(file["profiles"]))
        (experiment = file["experiment"], spacing = file["spacing_km"], mean_spacing = file["mean_spacing_km"],
         from = Date(file["from"]), to = Date(file["to"]),
         labels = file["basin/labels"], days = file["basin/days"],
         mke_upper = file["basin/mke_upper"], eke_upper = file["basin/eke_upper"],
         mke_total = file["basin/mke_total"], eke_total = file["basin/eke_total"],
         depths = file["depths"], profiles, dates = Date.(file["series/dates"]),
         series_eke = file["series/eke"], series_tke = file["series/tke"], maps)
    end
end
ekc_label(r) = @sprintf("%s (%.1f km)", r.experiment, r.mean_spacing)
length(unique((r.from, r.to) for r in ekc_runs)) > 1 &&
    @warn "The runs cover different periods: $(join(unique(["$(r.from)–$(r.to)" for r in ekc_runs]), ", "))"

# The period means are the last row ("mean") of each run's table
ekc_mean(r, q) = getfield(r, q)[end]
ekc_reference = first(ekc_runs)

ekc_report = IOBuffer()
println(ekc_report, "# Kinetic energy across runs\n")
println(ekc_report, "Deep basin (Arctic basins deeper than 500 m), monthly means for the mean flow, as Wang et al. (2020). ",
        "Upper 200 m: area-mean of the vertical integral (m³/s²); total: full depth (PJ). Change from the first run.\n")
println(ekc_report, "| run | period | MKE 0–200 | EKE 0–200 | TKE 0–200 | EKE/TKE | EKE change | TKE change | MKE total | EKE total | TKE total |")
println(ekc_report, "|---|---|---|---|---|---|---|---|---|---|---|")
for r in ekc_runs
    m, e = ekc_mean(r, :mke_upper), ekc_mean(r, :eke_upper)
    mr, er = ekc_mean(ekc_reference, :mke_upper), ekc_mean(ekc_reference, :eke_upper)
    mt, et = ekc_mean(r, :mke_total), ekc_mean(r, :eke_total)
    println(ekc_report, "| $(ekc_label(r)) | $(r.from) – $(r.to) | ",
            @sprintf("%.4f | %.4f | %.4f | %.0f %% | %+.0f %% | %+.0f %% | %.1f | %.1f | %.1f",
                     m, e, m + e, 100e / (m + e), 100(e / er - 1), 100((m + e) / (mr + er) - 1), mt, et, mt + et), " |")
end
println(ekc_report, "\nWang et al. (2020), deep basin, 4 → 1 km: EKE +40 %, TKE +15 %; EKE/TKE 36 % at 1 km.\n")
println(ekc_report, "## By month, EKE 0–200 m (m³/s²)\n")
ekc_months = sort(unique(vcat([r.labels[1:end-1] for r in ekc_runs]...)))
println(ekc_report, "| run | ", join(ekc_months, " | "), " |")
println(ekc_report, "|---|", repeat("---|", length(ekc_months)))
for r in ekc_runs
    cells = [(i = findfirst(==(m), r.labels); isnothing(i) ? "–" : @sprintf("%.4f", r.eke_upper[i])) for m in ekc_months]
    println(ekc_report, "| $(ekc_label(r)) | ", join(cells, " | "), " |")
end
ekc_report_file = joinpath(ekc_out, "$ekc_name.md")
write(ekc_report_file, take!(ekc_report))
print(read(ekc_report_file, String))

ekc_colors = Makie.wong_colors()
ekc_codes  = [("AL", "Alaskan slope"), ("BG", "Beaufort Gyre"), ("SZ", "Severnaya Zemlya"), ("LS", "Laptev Sea slope"),
              ("deep", "deep basin")]
ekc_figure = Figure(size = (1800, 950))
for (c, (code, title)) in enumerate(ekc_codes)
    ax = Axis(ekc_figure[1, c]; title, xlabel = "EKE (10⁻³ m²/s²)", ylabel = c == 1 ? "depth (m)" : "")
    ylims!(ax, -1750, 0)
    for (n, r) in enumerate(ekc_runs)
        haskey(r.profiles, code) && lines!(ax, 1e3 .* r.profiles[code].eke, -r.depths; color = ekc_colors[mod1(n, 7)])
    end
end
ekc_start = minimum(r.from for r in ekc_runs)
ekc_series = Axis(ekc_figure[2, 1:5]; ylabel = "m³/s²", xlabel = "days since $ekc_start",
                  title = "deep basin, upper 200 m: EKE by day (day minus its month's mean)")
for (n, r) in enumerate(ekc_runs)
    lines!(ekc_series, Dates.value.(r.dates .- ekc_start), r.series_eke; color = ekc_colors[mod1(n, 7)], label = ekc_label(r))
end
axislegend(ekc_series; position = :lt)
save(joinpath(ekc_out, "$ekc_name.png"), ekc_figure)

ekc_log(x) = map(v -> isfinite(v) && v > 0 ? log10(v) : NaN, x)
ekc_maps = Figure(size = (450 * length(ekc_runs), 1000))
for (c, r) in enumerate(ekc_runs)
    for (row, (key, title, values, range, colormap)) in enumerate((
            ("eke_upper", "EKE, upper 200 m, log₁₀ (m³/s²)", ekc_log(r.maps["eke_upper"]), (-2, 0), :viridis),
            ("vorticity_100m", "ζ/f, ~100 m, $(get(r.maps, "vorticity_date", ""))", r.maps["vorticity_100m"], (-0.2, 0.2), :balance)))
        ax = Axis(ekc_maps[row, c]; title = row == 1 ? "$(ekc_label(r))\n$title" : title, aspect = DataAspect())
        hidedecorations!(ax)
        hm = heatmap!(ax, values; colorrange = range, colormap, nan_color = :grey80)
        c == length(ekc_runs) && Colorbar(ekc_maps[row, c + 1], hm)
    end
end
save(joinpath(ekc_out, "$(ekc_name)_maps.png"), ekc_maps)
@info "Wrote $ekc_report_file, $ekc_name.png and $(ekc_name)_maps.png in $ekc_out"
