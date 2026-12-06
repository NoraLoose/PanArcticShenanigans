# Zoomed maps of Wang et al.'s (2020) four regions, side by side across runs, from analysis/eddy_energy.jl's
# eddy_energy_<from>_<to>.jld2 files (no rerun needed): rows AL (Alaskan slope), BG (Beaufort Gyre), SZ (north of
# Severnaya Zemlya), LS (Laptev Sea slope); one column per run. Three figures, as their Fig. 1 and 3:
#   <name>_vorticity.png   ζ/f at ~100 m on the snapshot day (±0.05)
#   <name>_eke80.png       mean EKE at ~80 m, log₁₀ (cm²/s²)
#   <name>_eke500.png      mean EKE at ~500 m, log₁₀ (cm²/s²) (the Atlantic Water layer)
# Each panel is the same longitude–latitude window in every run (wider than the profile box, which is outlined in
# black), drawn on the run's own grid cells; land grey; the 500 m isobath in white.
#
#   julia --project=. analysis/eddy_energy_regions.jl --out <folder> [--name <name>] <file 1> <file 2> ...
#
# No config needed. Default name eddy_energy_regions.

using Pkg
Pkg.activate(dirname(@__DIR__))
using JLD2, CairoMakie, Printf

function ekr_option(name, default)
    i = findfirst(==("--$name"), ARGS)
    return isnothing(i) ? default : ARGS[i + 1]
end
ekr_out = ekr_option("out", nothing)
isnothing(ekr_out) && error("--out <folder> is needed")
ekr_out  = mkpath(abspath(ekr_out))
ekr_name = ekr_option("name", "eddy_energy_regions")
ekr_option_positions = [i for (i, a) in enumerate(ARGS) if a in ("--out", "--name")]
ekr_files = [a for (i, a) in enumerate(ARGS) if !(i in ekr_option_positions) && !(i - 1 in ekr_option_positions)]
isempty(ekr_files) && error("No eddy_energy_*.jld2 files given")
foreach(f -> isfile(f) || error("No file $f"), ekr_files)

# (code, title, zoom window (lon, lat), profile box (lon, lat) as in eddy_energy.jl)
const ekr_regions = [
    ("AL", "Alaskan slope",    ((-166.0, -144.0), (70.0, 74.5)), ((-160.0, -150.0), (71.0, 73.0))),
    ("BG", "Beaufort Gyre",    ((-162.0, -128.0), (72.0, 79.0)), ((-155.0, -135.0), (74.0, 77.0))),
    ("SZ", "Severnaya Zemlya", ((88.0, 127.0),    (78.0, 83.0)), ((100.0, 115.0), (79.5, 81.5))),
    ("LS", "Laptev Sea slope", ((108.0, 135.0),   (76.0, 81.0)), ((115.0, 125.0), (77.5, 79.5)))]

ekr_runs = map(ekr_files) do f
    jldopen(f) do file
        (experiment = file["experiment"], mean_spacing = file["mean_spacing_km"],
         lon = Float64.(file["maps/lon"]), lat = Float64.(file["maps/lat"]), H = Float64.(file["maps/bottom_depth"]),
         vorticity = Float64.(file["maps/vorticity_100m"]), date = file["maps/vorticity_date"],
         eke80 = Float64.(file["maps/eke_80m"]), eke500 = Float64.(file["maps/eke_500m"]))
    end
end
ekr_label(r) = @sprintf("%s (%.1f km)", r.experiment, r.mean_spacing)

ekr_inside(λ, φ, box) = box[1][1] ≤ λ ≤ box[1][2] && box[2][1] ≤ φ ≤ box[2][2]
# The index range of a run's map that covers a window, and the window as a mask on it
function ekr_crop(r, window)
    cells = findall(I -> ekr_inside(r.lon[I], r.lat[I], window), CartesianIndices(r.lon))
    isempty(cells) && return nothing
    is = minimum(I[1] for I in cells):maximum(I[1] for I in cells)
    js = minimum(I[2] for I in cells):maximum(I[2] for I in cells)
    return (is, js)
end
ekr_log(x) = map(v -> isfinite(v) && v > 0 ? log10(v) : NaN, x)

function ekr_figure(field, title, colorrange, colormap, transform, label)
    figure = Figure(size = (380 * length(ekr_runs) + 120, 330 * length(ekr_regions) + 80))
    Label(figure[0, 1:length(ekr_runs)], title; fontsize = 18)
    heat = nothing
    for (row, (code, region_title, window, box)) in enumerate(ekr_regions), (col, r) in enumerate(ekr_runs)
        ax = Axis(figure[row, col]; aspect = DataAspect(),
                  title = row == 1 ? "$(ekr_label(r))\n$code: $region_title" : "$code: $region_title",
                  ylabel = col == 1 ? @sprintf("%g–%g°E, %g–%g°N", window[1][1], window[1][2], window[2][1], window[2][2]) : "")
        hidedecorations!(ax; label = false)
        crop = ekr_crop(r, window)
        isnothing(crop) && continue
        is, js = crop
        values = transform(getfield(r, field)[is, js])
        heat = heatmap!(ax, 1:length(is), 1:length(js), values; colorrange, colormap, nan_color = :grey80)
        contour!(ax, 1:length(is), 1:length(js), r.H[is, js]; levels = [500.0], color = :white, linewidth = 0.8)
        in_box = Float64.([ekr_inside(r.lon[i, j], r.lat[i, j], box) for i in is, j in js])
        contour!(ax, 1:length(is), 1:length(js), in_box; levels = [0.5], color = :black, linewidth = 1.2)
    end
    isnothing(heat) || Colorbar(figure[1:length(ekr_regions), length(ekr_runs) + 1], heat; label)
    return figure
end

ekr_dates = unique(r.date for r in ekr_runs)
ekr_saved = String[]
for (field, suffix, title, range, colormap, transform, label) in (
        (:vorticity, "vorticity", "ζ/f at ~100 m, $(join(ekr_dates, ", "))", (-0.05, 0.05), :balance, identity, "ζ/f"),
        (:eke80,  "eke80",  "mean EKE at ~80 m", (0.0, 2.5), :viridis, x -> ekr_log(1e4 .* x), "log₁₀ (cm²/s²)"),
        (:eke500, "eke500", "mean EKE at ~500 m", (-0.5, 2.0), :viridis, x -> ekr_log(1e4 .* x), "log₁₀ (cm²/s²)"))
    file = joinpath(ekr_out, "$(ekr_name)_$suffix.png")
    save(file, ekr_figure(field, title, range, colormap, transform, label))
    push!(ekr_saved, file)
end
@info "Wrote $(join(basename.(ekr_saved), ", ")) in $ekr_out"
