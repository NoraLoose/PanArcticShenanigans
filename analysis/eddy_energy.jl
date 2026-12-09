# Mean and eddy kinetic energy of a run, as Wang et al. (2020, GRL, doi:10.1029/2020GL088550, "Eddy kinetic energy in the
# Arctic Ocean from a global simulation with a 1-km Arctic"), so that runs at different resolutions compare with each
# other (analysis/eddy_energy_compare.jl) and with their numbers.
#
#   julia --project=. analysis/eddy_energy.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--snapshot yyyy-mm-dd] [--output-dir run folder]
#
# Same as Wang et al.:
#   - TKE = (u² + v²)/2 = MKE + EKE, the mean being the monthly mean: MKE = (ū² + v̄²)/2 of the month's mean velocity,
#     EKE = the month's mean of (u′² + v′²)/2, u′ = u − ū. Over several months: the mean of the monthly values.
#   - The Arctic deep basin: columns deeper than 500 m in the Arctic basins (EUBA and AMBA of regions.jl: north of Fram
#     Strait and the Barents/Kara troughs, connected to the pole; deeper than 500 m, the same threshold).
#   - Maps of TKE and EKE integrated over the upper 200 m (m³/s², log₁₀ colour scales as their Fig. 2), EKE/TKE over the
#     upper 200 m (%), EKE at 80 m and 500 m (their Fig. 3a, b), relative vorticity ζ/f on one day at 100 m (their Fig. 1).
#   - EKE profiles (0–1750 m) in their four regions: AL (Alaskan slope), BG (Beaufort Gyre), SZ (north of Severnaya
#     Zemlya), LS (north of the Laptev Sea). The boxes are read off their Fig. 1 and 2b, so approximate (below).
#   - Deep-basin integrals: EKE, MKE, TKE over the upper 200 m and over the full depth; EKE/TKE (theirs: 36 %).
# Different:
#   - The model's daily means, not the time step: our EKE leaves out the variance within each day (inertial
#     oscillations, …); Wang et al. averaged u² online. Theirs is a 10-year run (last 5 years); ours months to 2 years.
#   - Velocities averaged from the cell faces to the centres before squaring (a little of the grid-scale variance lost).
#   - Layer thicknesses of the reference (z*) grid, cells counted wet where their centre is above the sea floor.
# Also (not in Wang et al.): the daily EKE and TKE of the deep basin's upper 200 m, from the first day (spin-up): the
# day's velocity minus its month's mean. And the same numbers for 50–200 m: below the surface layer, whose EKE from daily
# means is mostly wind-driven (Ekman) variance that hardly changes with resolution, and across the halocline, where Wang
# et al. find the EKE maximum (70–110 m).
#
# Writes eddy_energy_<from>_<to>.jld2 (for eddy_energy_compare.jl) and .md to `output_dir`, eddy_energy_<from>_<to>_maps.png
# and _profiles.png to `figure_dir`. CPU; reads every daily average between --from and --to once (a 5 km run: ~1 GB a
# day, minutes per month). Keeps the deep basin's upper 200 m of every day in memory (Float32; ~25 MB a day at 5 km).

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../diagnostics/regions.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: rnodes
using Oceananigans.Operators: Azᶜᶜᶜ, ζ₃ᶠᶠᶜ
using CairoMakie, Dates, JLD2, Printf

const eke_ρ₀ = 1026.0   # kg/m³, for the energies in joules
const eke_Ω  = 7.292e-5
const eke_deep_depth = 500.0
const eke_upper = 200.0
const eke_layer = (50.0, 200.0)   # below the surface (mixed) layer, the halocline: eddies without the daily wind-driven surface variance
# Wang et al.'s regions, (longitude range, latitude range): AL and the Eurasian boxes from their Fig. 1 (a, c, d); BG,
# drawn turned in their Fig. 2b, as a box over the Gyre's centre
const eke_boxes = [("AL", "Alaskan slope",       ((-160.0, -150.0), (71.0, 73.0))),
                   ("BG", "Beaufort Gyre",       ((-155.0, -135.0), (74.0, 77.0))),
                   ("SZ", "Severnaya Zemlya",    ((100.0, 115.0), (79.5, 81.5))),
                   ("LS", "Laptev Sea slope",    ((115.0, 125.0), (77.5, 79.5)))]
const eke_profile_depth = 1750.0

eke_start = DateTime(config["time"]["start_date"])
eke_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
eke_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))

eke_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v"))
eke_grid  = eke_saved["u"].grid
eke_times = eke_saved["u"].times
eke_Nx, eke_Ny, eke_Nz = size(eke_grid)

eke_window  = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
eke_date(t) = Date(eke_start + Millisecond(round(Int, 1000 * t)) - eke_window)
eke_days    = [(n, eke_date(eke_times[n])) for n in findall(>(0), eke_times) if eke_from ≤ eke_date(eke_times[n]) ≤ eke_to]
isempty(eke_days) && error("No daily average of $experiment between $eke_from and $eke_to")
eke_snapshot = Date(command_line_option("snapshot", string(last(eke_days)[2])))
eke_from, eke_to = first(eke_days)[2], last(eke_days)[2]
eke_months = sort(unique(firstdayofmonth.(last.(eke_days))))

#####
##### Geometry
#####

eke_underlying = eke_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid λnodes(grid, C, C, C)[i, j] is
# cell (i-2, j-2) (coordinate arrays with halo H+2, sliced with H; found 8 Dec 2026, patch 230).
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
eke_λ = [λnode(i, j, 1, eke_underlying, Center(), Center(), Center()) for i in 1:size(eke_underlying, 1), j in 1:size(eke_underlying, 2)]
eke_φ = [φnode(i, j, 1, eke_underlying, Center(), Center(), Center()) for i in 1:size(eke_underlying, 1), j in 1:size(eke_underlying, 2)]
if ndims(eke_λ) == 1
    eke_λ, eke_φ = [eke_λ[i] for i in 1:eke_Nx, j in 1:eke_Ny], [eke_φ[j] for i in 1:eke_Nx, j in 1:eke_Ny]
end
eke_λ = mod.(eke_λ .+ 180, 360) .- 180
eke_H = max.(-Array(eke_grid.immersed_boundary.bottom_height[1:eke_Nx, 1:eke_Ny, 1]), 0.0)
eke_A = [Azᶜᶜᶜ(i, j, 1, eke_underlying) for i in 1:eke_Nx, j in 1:eke_Ny]

eke_zf = Float64.(collect(rnodes(eke_underlying, Face())))   # Nz + 1 interfaces, bottom first
eke_zc = (eke_zf[1:end-1] .+ eke_zf[2:end]) ./ 2
eke_Δz = diff(eke_zf)
eke_w200 = [max(0.0, min(eke_zf[k+1], 0.0) - max(eke_zf[k], -eke_upper)) for k in 1:eke_Nz]   # thickness inside the upper 200 m
eke_wlayer = [max(0.0, min(eke_zf[k+1], -eke_layer[1]) - max(eke_zf[k], -eke_layer[2])) for k in 1:eke_Nz]   # inside 50–200 m
eke_level(depth) = argmin(abs.(eke_zc .+ depth))

eke_regions = region_masks(eke_grid; set = "PAN")
eke_deep = (eke_regions.masks["EUBA"] .| eke_regions.masks["AMBA"]) .& (eke_H .> eke_deep_depth)
any(eke_deep) || error("No Arctic deep-basin column on the grid")

# The window of the maps: the columns north of 64°N (the Arctic and its neighbours)
eke_north = findall(eke_φ .≥ 64)
eke_is = minimum(I[1] for I in eke_north):maximum(I[1] for I in eke_north)
eke_js = minimum(I[2] for I in eke_north):maximum(I[2] for I in eke_north)
eke_nx, eke_ny = length(eke_is), length(eke_js)
eke_wet = [eke_zc[k] > -eke_H[i, j] for i in eke_is, j in eke_js, k in 1:eke_Nz]

# The deep basin's upper-200 m cells (for the daily series): indices into the window and their weights A Δz
eke_upper_levels = findall(>(0), eke_w200)
eke_cells   = [CartesianIndex(i - first(eke_is) + 1, j - first(eke_js) + 1, k)
               for I in findall(eke_deep) for (i, j) in ((I[1], I[2]),) for k in eke_upper_levels
               if eke_zc[k] > -eke_H[i, j] && i in eke_is && j in eke_js]
eke_cell_weights = [eke_A[c[1] + first(eke_is) - 1, c[2] + first(eke_js) - 1] * eke_w200[c[3]] for c in eke_cells]
eke_cell_layer_weights = [eke_A[c[1] + first(eke_is) - 1, c[2] + first(eke_js) - 1] * eke_wlayer[c[3]] for c in eke_cells]
eke_deep_area = sum(eke_A[eke_deep])
@info @sprintf("Deep basin: %d columns, %.3g km²; %d cells in its upper %d m; %d days, %d months",
               count(eke_deep), eke_deep_area / 1e6, length(eke_cells), eke_upper, length(eke_days), length(eke_months))

# A saved face field (interior, no halos) at the cell centres of the window, all levels
function eke_centres(a, dim)
    is = dim == 1 ? (eke_is, eke_is .+ 1) : (eke_is, eke_is)
    js = dim == 2 ? (eke_js, eke_js .+ 1) : (eke_js, eke_js)
    if last(is[2]) ≤ size(a, 1) && last(js[2]) ≤ size(a, 2)
        return (Float64.(a[is[1], js[1], :]) .+ Float64.(a[is[2], js[2], :])) ./ 2
    else   # periodic: the face after the last cell is the first
        wrap(r, N) = mod1.(r, N)
        return (Float64.(a[is[1], js[1], :]) .+ Float64.(a[wrap(is[2], size(a, 1)), wrap(js[2], size(a, 2)), :])) ./ 2
    end
end

#####
##### One pass over the days: monthly sums, and the deep basin's upper 200 m of each day
#####

eke_sums = Dict(m => (u = zeros(eke_nx, eke_ny, eke_Nz), v = zeros(eke_nx, eke_ny, eke_Nz),
                      k = zeros(eke_nx, eke_ny, eke_Nz), n = Ref(0)) for m in eke_months)
eke_daily_u = Matrix{Float32}(undef, length(eke_cells), length(eke_days))
eke_daily_v = similar(eke_daily_u)

for (d, (n, date)) in enumerate(eke_days)
    u = eke_centres(Array(interior(eke_saved["u"][n])), 1)
    v = eke_centres(Array(interior(eke_saved["v"][n])), 2)
    s = eke_sums[firstdayofmonth(date)]
    s.u .+= u; s.v .+= v; s.k .+= u .^ 2 .+ v .^ 2; s.n[] += 1
    eke_daily_u[:, d] .= u[eke_cells]
    eke_daily_v[:, d] .= v[eke_cells]
    d % 10 == 0 && @info @sprintf("Read %d / %d days (%s)", d, length(eke_days), date)
end

#####
##### Monthly MKE and EKE, and their means over the months
#####

eke_monthly = Dict{Date, NamedTuple}()
for m in eke_months
    s = eke_sums[m]
    N = s.n[]
    ū, v̄ = s.u ./ N, s.v ./ N
    mke = (ū .^ 2 .+ v̄ .^ 2) ./ 2
    eke = max.(s.k ./ (2N) .- mke, 0.0)
    eke_monthly[m] = (; mke, eke, ū, v̄, days = N)
end
eke_weight(m) = eke_monthly[m].days / sum(eke_monthly[x].days for x in eke_months)
eke_mean(name) = sum(eke_weight(m) .* getfield(eke_monthly[m], name) for m in eke_months)
eke_MKE, eke_EKE = eke_mean(:mke), eke_mean(:eke)
eke_TKE = eke_MKE .+ eke_EKE

# Vertical integrals over the upper 200 m (m³/s²) and the full depth, on the window; NaN on land
eke_land = [eke_H[i, j] ≤ 0 for i in eke_is, j in eke_js]
eke_upper_integral(e) = (x = dropdims(sum(e .* reshape(eke_w200, 1, 1, :) .* eke_wet; dims = 3); dims = 3); x[eke_land] .= NaN; x)
eke_layer_integral(e) = dropdims(sum(e .* reshape(eke_wlayer, 1, 1, :) .* eke_wet; dims = 3); dims = 3)
eke_full_integral(e)  = dropdims(sum(e .* reshape(eke_Δz, 1, 1, :) .* eke_wet; dims = 3); dims = 3)
eke_at(e, depth) = (k = eke_level(depth); x = e[:, :, k]; x[.!eke_wet[:, :, k]] .= NaN; x)

eke_deep_window = eke_deep[eke_is, eke_js]
eke_A_window    = eke_A[eke_is, eke_js]
# Deep-basin numbers of a 3-D energy: area-mean of the upper-200 m and 50–200 m integrals (m³/s²), full-depth total (PJ)
function eke_basin(e)
    upper = eke_upper_integral(e)
    layer = eke_layer_integral(e)
    full  = eke_full_integral(e)
    return (upper = sum(upper[eke_deep_window] .* eke_A_window[eke_deep_window]) / eke_deep_area,
            layer = sum(layer[eke_deep_window] .* eke_A_window[eke_deep_window]) / eke_deep_area,
            total = eke_ρ₀ * sum(full[eke_deep_window] .* eke_A_window[eke_deep_window]) / 1e15)
end

eke_basin_rows = [(label = Dates.format(m, "yyyy-mm"), days = eke_monthly[m].days,
                   mke = eke_basin(eke_monthly[m].mke), eke = eke_basin(eke_monthly[m].eke)) for m in eke_months]
push!(eke_basin_rows, (label = "mean", days = length(eke_days), mke = eke_basin(eke_MKE), eke = eke_basin(eke_EKE)))

# Profiles of the mean EKE (and MKE) in the four regions and the deep basin: area-weighted over the wet cells of each level
function eke_profile(e, mask)
    map(1:eke_Nz) do k
        cells = mask .& eke_wet[:, :, k]
        any(cells) ? sum(e[:, :, k][cells] .* eke_A_window[cells]) / sum(eke_A_window[cells]) : NaN
    end
end
eke_box_mask(box) = [box[1][1] ≤ eke_λ[i, j] ≤ box[1][2] && box[2][1] ≤ eke_φ[i, j] ≤ box[2][2] && eke_H[i, j] > 0
                     for i in eke_is, j in eke_js]
eke_profiles = Dict(code => (eke = eke_profile(eke_EKE, eke_box_mask(box)), mke = eke_profile(eke_MKE, eke_box_mask(box)),
                             columns = count(eke_box_mask(box)))
                    for (code, _, box) in eke_boxes)
eke_profiles["deep"] = (eke = eke_profile(eke_EKE, eke_deep_window), mke = eke_profile(eke_MKE, eke_deep_window),
                        columns = count(eke_deep_window))

# Daily deep-basin EKE and TKE of the upper 200 m (area-mean of the vertical integral, m³/s²)
eke_cell_month = Dict(m => (u = eke_monthly[m].ū[eke_cells], v = eke_monthly[m].v̄[eke_cells]) for m in eke_months)
eke_series = map(enumerate(eke_days)) do (d, (_, date))
    ū = eke_cell_month[firstdayofmonth(date)]
    u, v = Float64.(eke_daily_u[:, d]), Float64.(eke_daily_v[:, d])
    k, e = u .^ 2 .+ v .^ 2, (u .- ū.u) .^ 2 .+ (v .- ū.v) .^ 2
    (tke = sum(eke_cell_weights .* k) / 2 / eke_deep_area, eke = sum(eke_cell_weights .* e) / 2 / eke_deep_area,
     tke_layer = sum(eke_cell_layer_weights .* k) / 2 / eke_deep_area,
     eke_layer = sum(eke_cell_layer_weights .* e) / 2 / eke_deep_area)
end

# Relative vorticity ζ/f on the snapshot day, at 100 m and at the surface
eke_snapshot_index = findfirst(x -> x[2] == eke_snapshot, eke_days)
isnothing(eke_snapshot_index) && error("--snapshot $eke_snapshot is not a day between $eke_from and $eke_to")
eke_vorticity = let n = first(eke_days[eke_snapshot_index])
    u, v = eke_saved["u"][n], eke_saved["v"][n]
    φᶠᶠ = [φnode(i, j, 1, eke_underlying, Face(), Face(), Center()) for i in 1:size(eke_underlying, 1)+1, j in 1:size(eke_underlying, 2)+1]
    φᶠᶠ = ndims(φᶠᶠ) == 1 ? [φᶠᶠ[j] for i in 1:eke_Nx+1, j in eachindex(φᶠᶠ)] : φᶠᶠ
    Dict(depth => begin
             k = eke_level(depth)
             ζ = Field(KernelFunctionOperation{Face, Face, Center}(ζ₃ᶠᶠᶜ, eke_grid, u, v); indices = (:, :, k))
             compute!(ζ)
             z = Array(interior(ζ))[eke_is, eke_js, 1] ./ (2eke_Ω .* sind.(φᶠᶠ[eke_is, eke_js]))
             z[.!eke_wet[:, :, k]] .= NaN
             z
         end for depth in (0.0, 100.0))
end

#####
##### Report, data file and figures
#####

eke_name = "eddy_energy_$(eke_from)_$(eke_to)"
eke_spacing = get(get(config, "grid", Dict()), "spacing_km", NaN)
eke_mean_spacing = sqrt(sum(eke_A[eke_deep]) / count(eke_deep)) / 1e3

eke_report = IOBuffer()
println(eke_report, "# Mean and eddy kinetic energy: $experiment\n")
println(eke_report, "Daily means from $eke_from to $eke_to ($(length(eke_days)) days); grid spacing setting $eke_spacing km, ",
        @sprintf("%.1f", eke_mean_spacing), " km mean in the deep basin. As Wang et al. (2020): monthly means for the ",
        "mean flow; deep basin = Arctic basins (EUBA, AMBA) deeper than 500 m, ", @sprintf("%.3g", eke_deep_area / 1e12),
        " million km². Upper 200 m: area-mean of the vertical integral (m³/s², as their Fig. 2); full depth: total ",
        "(PJ, ρ₀ = $eke_ρ₀ kg/m³). From daily means (no variance within the day).\n")
println(eke_report, "## Deep basin\n")
println(eke_report, "| | days | MKE 0–200 m | EKE 0–200 m | TKE 0–200 m | EKE/TKE 0–200 m | MKE 50–200 m | EKE 50–200 m | TKE 50–200 m | EKE/TKE 50–200 m | MKE total | EKE total | TKE total | EKE/TKE total |")
println(eke_report, "|---|", repeat("---|", 13))
for r in eke_basin_rows
    t_upper, t_layer, t_total = r.mke.upper + r.eke.upper, r.mke.layer + r.eke.layer, r.mke.total + r.eke.total
    println(eke_report, "| $(r.label) | $(r.days) | ",
            @sprintf("%.4f | %.4f | %.4f | %.0f %% | %.4f | %.4f | %.4f | %.0f %% | %.1f | %.1f | %.1f | %.0f %%",
                     r.mke.upper, r.eke.upper, t_upper, 100r.eke.upper / t_upper,
                     r.mke.layer, r.eke.layer, t_layer, 100r.eke.layer / t_layer,
                     r.mke.total, r.eke.total, t_total, 100r.eke.total / t_total), " |")
end
println(eke_report, "\n50–200 m (not in Wang et al.): below the surface layer, whose EKE from daily means is mostly wind-driven ",
        "(Ekman) variance that hardly changes with resolution; the halocline, where Wang et al. find the EKE maximum (70–110 m).")
println(eke_report, "\nWang et al. (2020), 1 km, last 5 of 10 years: EKE/TKE 36 % over the deep basin; EKE +40 %, TKE +15 % from 4 to 1 km.\n")
println(eke_report, "## EKE profiles (10⁻³ m²/s², mean over the period)\n")
eke_profile_levels = [k for k in eke_Nz:-1:1 if -eke_zc[k] ≤ eke_profile_depth]
eke_profile_levels = eke_profile_levels[1:max(1, length(eke_profile_levels) ÷ 12):end]
println(eke_report, "| depth (m) | ", join([code for (code, _, _) in eke_boxes], " | "), " | deep basin |")
println(eke_report, "|---|", repeat("---|", length(eke_boxes) + 1))
for k in eke_profile_levels
    println(eke_report, @sprintf("| %.0f | ", -eke_zc[k]),
            join([@sprintf("%.3f", 1e3 * eke_profiles[code].eke[k]) for code in vcat(first.(eke_boxes), "deep")], " | "), " |")
end
println(eke_report, "\nRegions (lon, lat; columns): ",
        join(["$code $(box[1]), $(box[2]); $(eke_profiles[code].columns)" for (code, _, box) in eke_boxes], " · "))
println(eke_report, "\n## Daily, deep basin (m³/s²; day minus its month's mean)\n")
println(eke_report, "| | first day | last day | min | max |\n|---|---|---|---|---|")
for (q, label) in ((:eke, "EKE 0–200 m"), (:tke, "TKE 0–200 m"), (:eke_layer, "EKE 50–200 m"), (:tke_layer, "TKE 50–200 m"))
    x = getfield.(eke_series, q)
    println(eke_report, "| $label | ", @sprintf("%.4f | %.4f | %.4f | %.4f", first(x), last(x), minimum(x), maximum(x)), " |")
end

eke_report_file = joinpath(output_dir, "$eke_name.md")
write(eke_report_file, take!(eke_report))
print(read(eke_report_file, String))

eke_upper_maps = (tke = eke_upper_integral(eke_TKE), eke = eke_upper_integral(eke_EKE), mke = eke_upper_integral(eke_MKE))
jldopen(joinpath(output_dir, "$eke_name.jld2"), "w") do file
    file["experiment"] = experiment
    file["spacing_km"] = Float64(eke_spacing)
    file["mean_spacing_km"] = eke_mean_spacing
    file["from"], file["to"] = string(eke_from), string(eke_to)
    file["months"] = string.(eke_months)
    file["basin/labels"] = [r.label for r in eke_basin_rows]
    file["basin/days"]   = [r.days for r in eke_basin_rows]
    file["layer"] = collect(eke_layer)
    file["interfaces"] = -eke_zf
    for q in (:mke, :eke), part in (:upper, :layer, :total)
        file["basin/$(q)_$(part)"] = [getfield(getfield(r, q), part) for r in eke_basin_rows]
    end
    file["deep_area"] = eke_deep_area
    file["depths"] = -eke_zc
    for (code, p) in eke_profiles
        file["profiles/$code/eke"], file["profiles/$code/mke"] = p.eke, p.mke
    end
    file["series/dates"] = string.(last.(eke_days))
    file["series/eke"], file["series/tke"] = getfield.(eke_series, :eke), getfield.(eke_series, :tke)
    file["series/eke_layer"], file["series/tke_layer"] = getfield.(eke_series, :eke_layer), getfield.(eke_series, :tke_layer)
    file["maps/lon"], file["maps/lat"] = Float32.(eke_λ[eke_is, eke_js]), Float32.(eke_φ[eke_is, eke_js])
    file["maps/bottom_depth"] = Float32.(eke_H[eke_is, eke_js])
    for (q, m) in pairs(eke_upper_maps)
        file["maps/$(q)_upper"] = Float32.(m)
    end
    file["maps/eke_80m"], file["maps/eke_500m"] = Float32.(eke_at(eke_EKE, 80)), Float32.(eke_at(eke_EKE, 500))
    file["maps/vorticity_date"] = string(eke_snapshot)
    file["maps/vorticity_0m"], file["maps/vorticity_100m"] = Float32.(eke_vorticity[0.0]), Float32.(eke_vorticity[100.0])
end
@info "Wrote $eke_report_file and $(joinpath(output_dir, "$eke_name.jld2"))"

# Maps on the grid's own (polar stereographic) cells; land grey; the 500 m isobath and the deep basin's edge in black
eke_log(x) = map(v -> isfinite(v) && v > 0 ? log10(v) : NaN, x)
function eke_map!(position, values, title; colorrange, colormap = :viridis, label = "")
    ax = Axis(position[1, 1]; title, aspect = DataAspect())
    hidedecorations!(ax)
    hm = heatmap!(ax, 1:eke_nx, 1:eke_ny, values; colorrange, colormap, nan_color = :grey80)
    contour!(ax, 1:eke_nx, 1:eke_ny, eke_H[eke_is, eke_js]; levels = [eke_deep_depth], color = :black, linewidth = 0.4)
    Colorbar(position[2, 1], hm; vertical = false, label, flipaxis = false)
    return ax
end
eke_maps = Figure(size = (1800, 1300))
Label(eke_maps[0, 1:3], "$experiment: kinetic energy, $eke_from to $eke_to (monthly means as Wang et al. 2020)"; fontsize = 18)
eke_map!(eke_maps[1, 1], eke_log(eke_upper_maps.tke), "TKE, upper 200 m"; colorrange = (-2, 0), label = "log₁₀ (m³/s²)")
eke_map!(eke_maps[1, 2], eke_log(eke_upper_maps.eke), "EKE, upper 200 m"; colorrange = (-2, 0), label = "log₁₀ (m³/s²)")
eke_map!(eke_maps[1, 3], 100 .* eke_upper_maps.eke ./ eke_upper_maps.tke, "EKE / TKE, upper 200 m";
         colorrange = (0, 100), colormap = :turbo, label = "%")
eke_map!(eke_maps[2, 1], eke_log(1e4 .* eke_at(eke_EKE, 80)), "EKE at $(round(Int, -eke_zc[eke_level(80)])) m";
         colorrange = (0, 2.5), label = "log₁₀ (cm²/s²)")
eke_map!(eke_maps[2, 2], eke_log(1e4 .* eke_at(eke_EKE, 500)), "EKE at $(round(Int, -eke_zc[eke_level(500)])) m";
         colorrange = (0, 2.5), label = "log₁₀ (cm²/s²)")
eke_map!(eke_maps[2, 3], eke_vorticity[100.0], "ζ/f at $(round(Int, -eke_zc[eke_level(100)])) m, $eke_snapshot";
         colorrange = (-0.05, 0.05), colormap = :balance, label = "ζ/f")
save(joinpath(figure_dir, "$(eke_name)_maps.png"), eke_maps)

eke_figure = Figure(size = (1800, 900))
Label(eke_figure[0, 1:5], "$experiment: EKE profiles (mean, $eke_from to $eke_to) and the deep basin by day"; fontsize = 18)
for (c, code) in enumerate(vcat(first.(eke_boxes), "deep"))
    title = code == "deep" ? "deep basin" : "$code: $(eke_boxes[c][2])"
    ax = Axis(eke_figure[1, c]; title, xlabel = "10⁻³ m²/s²", ylabel = c == 1 ? "depth (m)" : "")
    ylims!(ax, -eke_profile_depth, 0)
    p = eke_profiles[code]
    lines!(ax, 1e3 .* p.eke, eke_zc; color = :red, label = "EKE")
    lines!(ax, 1e3 .* p.mke, eke_zc; color = :black, linestyle = :dash, label = "MKE")
    c == 1 && axislegend(ax; position = :rb)
end
eke_x = [Dates.value(date - Date(eke_start)) for (_, date) in eke_days]
for (c, (suffix, label)) in enumerate((("", "0–200 m"), ("_layer", "50–200 m")))
    ax = Axis(eke_figure[2, c == 1 ? (1:3) : (4:5)]; ylabel = "m³/s²", xlabel = "days since $(Date(eke_start))",
              title = "deep basin, $label: TKE (black) and EKE (red), day minus its month's mean")
    lines!(ax, eke_x, getfield.(eke_series, Symbol("tke", suffix)); color = :black)
    lines!(ax, eke_x, getfield.(eke_series, Symbol("eke", suffix)); color = :red)
end
save(joinpath(figure_dir, "$(eke_name)_profiles.png"), eke_figure)
@info "Wrote $(joinpath(figure_dir, "$(eke_name)_maps.png")) and _profiles.png"
