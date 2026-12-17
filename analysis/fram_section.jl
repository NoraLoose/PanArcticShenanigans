# Fram Strait along the transport section (sections.toml fram_strait, 78°50′N, Svalbard to Greenland): temperature,
# salinity and the velocity across the section, model against GLORYS, and where the freshwater transport differs.
#
#   julia --project=. analysis/fram_section.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--every 2]
#                     [--depth 800] [--output-dir run folder] [--day0]
#
# --day0: the model's initial state (the output's snapshot at t = 0, before any time step) against GLORYS's daily
# mean of the start date, which the initial state is built from. Any difference there is in the initialization
# (interpolation of GLORYS onto the model grid and levels, inpainting near coasts), not the model's dynamics.
# Files fram_section_day0_<start date>.md / .png.
#
# Both on their own grids, through the faces that the transports use (transports.jl section_faces; GLORYS on its 1/12°
# grid with validation/glorys.jl, as its gateway transports): on each open face, the velocity across the section
# (positive into the Arctic, for the fluxes), T and S interpolated to the face as in section_transports, the face area,
# and for the figure the northward velocity (frs_north: both grid components turned to east and north; the velocity
# through the faces alternates along the staircase where the grid is turned against the section).
# Means over the days from --from to --to (every --every days); GLORYS on those of the same days that have its gateway
# transports (analysis/validation_diagnostics.jl GLORYS --run).
#
# Freshwater relative to the config's reference salinity Sᵣ ([transports], else 34.8), as the transports: the flux
# v A (1 − S/Sᵣ). The table splits the section west and east of 0°E (East Greenland Current and shelf; West Spitsbergen
# Current and recirculation) and into 0–100 m, 100–500 m and below 500 m: volume V, freshwater F, and their ratio
# f = F/V (the transport-weighted freshwater fraction). The model − GLORYS difference in F of each part is split as
#   ΔF = ΔV f_G  (more or less water)  +  V_G Δf  (fresher or saltier water)  +  ΔV Δf.
#
# Writes fram_section_<from>_<to>.md to `output_dir` and fram_section_<from>_<to>.png to `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../domain.jl")              # φ_south: GLORYS's domain-wide files (validation/glorys.jl)
include("../transports.jl")          # section_waypoints, section_faces, open_face, reference_values
include("../validation/glorys.jl")   # glorys_section_grid, glorys_section_fields, glorys_transport_dir

using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_zstar_scaling!
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Operators: Axᶠᶜᶜ, Ayᶜᶠᶜ, Δzᶠᶜᶜ, Δzᶜᶠᶜ, ℑxᶠᵃᵃ, ℑyᵃᶠᵃ
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
using CairoMakie, Dates, Printf

const frs_section = "fram_strait"
const frs_lons = Float64.(section_waypoints()[frs_section]["lon"])
const frs_lats = Float64.(section_waypoints()[frs_section]["lat"])
const frs_layers = [("0–100 m", 0.0, 100.0), ("100–500 m", 100.0, 500.0), ("below 500 m", 500.0, Inf)]
const frs_bands  = [("west of 0°E", -Inf, 0.0), ("east of 0°E", 0.0, Inf)]

frs_every = parse(Int, command_line_option("every", "2"))
frs_depth = parse(Float64, command_line_option("depth", "800"))
frs_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
frs_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))
frs_Sᵣ    = reference_values(config).reference_salinity
frs_day0  = "--day0" in Base.ARGS
frs_day0 && (frs_from = frs_to = Date(config["time"]["start_date"]))

#####
##### The section's faces, ordered from Svalbard to Greenland, and what goes through each
#####

# Open faces of the section: (i, j, :u or :v, sign), ordered along the section by longitude (east to west, as the
# waypoints; Fram's section is along one latitude)
function frs_faces(grid)
    sᵘ, sᵛ = section_faces(on_architecture(CPU(), grid), frs_lons, frs_lats)
    faces = vcat([(Tuple(I)..., :u, Int(sᵘ[I])) for I in findall(!=(0), sᵘ)],
                 [(Tuple(I)..., :v, Int(sᵛ[I])) for I in findall(!=(0), sᵛ)])
    longitude(f) = mod(λnode(f[1], f[2], 1, grid, (f[3] == :u ? (Face(), Center(), Center()) :
                                                               (Center(), Face(), Center()))...) + 180, 360) - 180
    faces = sort(faces; by = f -> -longitude(f))
    return faces, [longitude(f) for f in faces]
end

# Running sums over the days, per face and level: velocity through the face (for the fluxes), northward velocity (for
# the figure), T, S, depth of the cell centre, and the volume and freshwater fluxes
function frs_sums(nfaces, Nz)
    z() = zeros(nfaces, Nz)
    return (; v = z(), north = z(), T = z(), S = z(), depth = z(), V = z(), F = z(), n = z(), width = zeros(nfaces))
end

# Angle θ of the grid's x direction, anticlockwise from east, at a face: from the line between the two cell centres the
# face separates (x direction for a u face, y direction, θ + 90°, for a v face). Zero on a latitude–longitude grid.
function frs_angle(grid, i, j, kind)
    c = (Center(), Center(), Center())
    i₁, j₁ = kind == :u ? (i - 1, j) : (i, j - 1)
    λ₁, φ₁ = λnode(i₁, j₁, 1, grid, c...), φnode(i₁, j₁, 1, grid, c...)
    λ₂, φ₂ = λnode(i, j, 1, grid, c...), φnode(i, j, 1, grid, c...)
    dλ = mod(λ₂ - λ₁ + 180, 360) - 180
    direction = atan(φ₂ - φ₁, dλ * cosd((φ₁ + φ₂) / 2))
    return kind == :u ? direction : direction - π / 2
end

# Northward velocity at face (i, j, k): the velocity through the face and the other component averaged from the four
# nearest faces of the other kind, turned from the grid's directions to east and north. This, not the velocity through
# the face, is the flow across Fram's section (along a latitude): on a grid turned against the section, the section is a
# staircase of u and v faces, and the velocity through them alternates between the two grid components.
@inline function frs_north(i, j, k, kind, θ, u, v)
    uᵍ = kind == :u ? u[i, j, k] : (u[i, j - 1, k] + u[i + 1, j - 1, k] + u[i, j, k] + u[i + 1, j, k]) / 4
    vᵍ = kind == :v ? v[i, j, k] : (v[i - 1, j, k] + v[i, j, k] + v[i - 1, j + 1, k] + v[i, j + 1, k]) / 4
    return uᵍ * sin(θ) + vᵍ * cos(θ)
end

function frs_accumulate!(sums, grid, faces, u, v, T, S)
    Nz = size(grid, 3)
    for (m, (i, j, kind, s)) in enumerate(faces)
        loc = kind == :u ? (Face(), Center(), Center()) : (Center(), Face(), Center())
        θ = frs_angle(grid, i, j, kind)
        depth = 0.0
        for k in Nz:-1:1   # from the surface down, for the depth of each cell centre
            open_face(i, j, k, grid, loc...) || continue
            Δz = kind == :u ? Δzᶠᶜᶜ(i, j, k, grid) : Δzᶜᶠᶜ(i, j, k, grid)
            A  = kind == :u ? Axᶠᶜᶜ(i, j, k, grid) : Ayᶜᶠᶜ(i, j, k, grid)
            vn = s * (kind == :u ? u[i, j, k] : v[i, j, k])
            Tf = kind == :u ? ℑxᶠᵃᵃ(i, j, k, grid, T) : ℑyᵃᶠᵃ(i, j, k, grid, T)
            Sf = kind == :u ? ℑxᶠᵃᵃ(i, j, k, grid, S) : ℑyᵃᶠᵃ(i, j, k, grid, S)
            sums.v[m, k] += vn; sums.T[m, k] += Tf; sums.S[m, k] += Sf
            sums.north[m, k] += frs_north(i, j, k, kind, θ, u, v)
            sums.depth[m, k] += depth + Δz / 2
            sums.V[m, k] += vn * A
            sums.F[m, k] += vn * A * (1 - Sf / frs_Sᵣ)
            sums.n[m, k] += 1
            depth += Δz
        end
        sums.width[m] = frs_width(grid, i, j, kind)
    end
    return sums
end

# A face's width (m): its area at the top level over that level's thickness
frs_width(grid, i, j, kind) = kind == :u ? Axᶠᶜᶜ(i, j, size(grid, 3), grid) / Δzᶠᶜᶜ(i, j, size(grid, 3), grid) :
                                         Ayᶜᶠᶜ(i, j, size(grid, 3), grid) / Δzᶜᶠᶜ(i, j, size(grid, 3), grid)

# Means over the days: NaN where a cell was never open; fluxes summed per day and averaged (Sv)
function frs_means(sums, ndays)
    mean(a) = [sums.n[m, k] > 0 ? a[m, k] / sums.n[m, k] : NaN for m in axes(a, 1), k in axes(a, 2)]
    return (; v = mean(sums.v), north = mean(sums.north), T = mean(sums.T), S = mean(sums.S), depth = mean(sums.depth),
              V = sums.V ./ ndays .* 1e-6, F = sums.F ./ ndays .* 1e-6, width = sums.width)
end

#####
##### Model
#####

frs_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v", "T", "S", "η"))
frs_grid  = frs_saved["u"].grid
frs_times = frs_saved["u"].times
frs_start = DateTime(config["time"]["start_date"])
frs_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
frs_date(n) = Date(frs_start + Millisecond(round(Int, 1000 * frs_times[n])) - frs_window)
if frs_day0
    frs_initial = findfirst(==(0), frs_times)
    isnothing(frs_initial) && error("--day0: $ocean_output_file has no snapshot at t = 0 (times start at $(first(frs_times)) s)")
    maximum(abs, interior(frs_saved["S"][frs_initial])) > 0 ||
        error("--day0: the t = 0 snapshot of S in $ocean_output_file is all zeros (an averaged output's empty first record)")
    frs_chosen = [frs_initial]
else
    frs_chosen = [n for n in findall(>(0), frs_times) if frs_from ≤ frs_date(n) ≤ frs_to][1:frs_every:end]
end
isempty(frs_chosen) && error("No daily average of $experiment between $frs_from and $frs_to")

frs_model_faces, frs_model_lon = frs_faces(frs_grid)
frs_u, frs_v = XFaceField(frs_grid), YFaceField(frs_grid)
frs_T, frs_S = CenterField(frs_grid), CenterField(frs_grid)
frs_model_sums = frs_sums(length(frs_model_faces), size(frs_grid, 3))
frs_model_dates = Date[]
for (frs_k, n) in enumerate(frs_chosen)
    for (field, name) in ((frs_u, "u"), (frs_v, "v"), (frs_T, "T"), (frs_S, "S"))
        interior(field) .= interior(frs_saved[name][n])
    end
    fill_halo_regions!((frs_u, frs_v, frs_T, frs_S))
    update_zstar_scaling!(frs_grid, frs_saved["η"][n])
    frs_accumulate!(frs_model_sums, frs_grid, frs_model_faces, frs_u, frs_v, frs_T, frs_S)
    push!(frs_model_dates, frs_day0 ? frs_from : frs_date(n))
    frs_k % 10 == 0 && @info @sprintf("Model: %d / %d days (%s)", frs_k, length(frs_chosen), frs_date(n))
end
frs_model = frs_means(frs_model_sums, length(frs_model_dates))

#####
##### GLORYS, on the same days that have its gateway transports
#####

frs_glorys_dates = frs_day0 ? [frs_from] :
                   filter(date -> isfile(joinpath(glorys_transport_dir(config), "$date.jld2")), frs_model_dates)
isempty(frs_glorys_dates) && error("No GLORYS gateway transports for these days: analysis/validation_diagnostics.jl GLORYS --run $config_file")
frs_glorys_grid, frs_region, frs_levels = glorys_section_grid(frs_lons, frs_lats, first(frs_glorys_dates))
frs_glorys_faces, frs_glorys_lon = frs_faces(frs_glorys_grid)
frs_glorys_sums = frs_sums(length(frs_glorys_faces), size(frs_glorys_grid, 3))
for (frs_k, date) in enumerate(frs_glorys_dates)
    u, v, T, S = glorys_section_fields(frs_glorys_grid, frs_region, frs_levels, date)
    frs_accumulate!(frs_glorys_sums, frs_glorys_grid, frs_glorys_faces, u, v, T, S)
    frs_k % 10 == 0 && @info @sprintf("GLORYS: %d / %d days", frs_k, length(frs_glorys_dates))
end
frs_glorys = frs_means(frs_glorys_sums, length(frs_glorys_dates))
length(frs_glorys_dates) < length(frs_model_dates) &&
    @warn "GLORYS on $(length(frs_glorys_dates)) of the $(length(frs_model_dates)) model days: the means are over different days"

#####
##### Table: volume and freshwater by band and layer, and the split of the difference
#####

function frs_part(means, lon, band, layer)
    V, F = 0.0, 0.0
    for m in eachindex(lon), k in axes(means.V, 2)
        band[2] ≤ lon[m] < band[3] || continue
        d = means.depth[m, k]
        (isfinite(d) && layer[2] ≤ d < layer[3]) || continue
        V += means.V[m, k]; F += means.F[m, k]
    end
    return (; V, F, f = V != 0 ? F / V : NaN)
end

frs_name = frs_day0 ? "fram_section_day0_$(frs_from)" : "fram_section_$(frs_from)_$(frs_to)"
frs_report = IOBuffer()
println(frs_report, "# Fram Strait section (78°50′N): $experiment against GLORYS\n")
frs_day0 && println(frs_report, "**Day 0:** the model's initial state (t = 0 snapshot) against GLORYS's daily mean of $frs_from, ",
                    "which it is built from. Differences here come from the initialization, not the model's dynamics.\n")
println(frs_report, "Means over $(length(frs_model_dates)) model days and $(length(frs_glorys_dates)) GLORYS days, $frs_from to $frs_to ",
        "(every $frs_every days). Positive into the Arctic (northward). V volume (Sv), F freshwater relative to $frs_Sᵣ ",
        "(mSv), f = F/V. ΔF = ΔV f_G + V_G Δf + ΔV Δf: more or less water, fresher or saltier water, both.\n")
println(frs_report, "| Band | Layer | V model | V GLORYS | F model | F GLORYS | f model | f GLORYS | ΔF | ΔV f_G | V_G Δf | ΔV Δf |")
println(frs_report, "|---|---|---|---|---|---|---|---|---|---|---|---|")
frs_total = Dict("model" => [0.0, 0.0], "GLORYS" => [0.0, 0.0])
for band in frs_bands, layer in frs_layers
    m = frs_part(frs_model, frs_model_lon, band, layer)
    g = frs_part(frs_glorys, frs_glorys_lon, band, layer)
    frs_total["model"] .+= (m.V, m.F); frs_total["GLORYS"] .+= (g.V, g.F)
    ΔV, Δf = m.V - g.V, m.f - g.f
    println(frs_report, @sprintf("| %s | %s | %.2f | %.2f | %.1f | %.1f | %.4f | %.4f | %+.1f | %+.1f | %+.1f | %+.1f |",
                                 band[1], layer[1], m.V, g.V, 1000 * m.F, 1000 * g.F, m.f, g.f, 1000 * (m.F - g.F),
                                 1000 * ΔV * g.f, 1000 * g.V * Δf, 1000 * ΔV * Δf))
end
println(frs_report, @sprintf("| all | all | %.2f | %.2f | %.1f | %.1f | | | %+.1f | | | |",
                             frs_total["model"][1], frs_total["GLORYS"][1], 1000 * frs_total["model"][2],
                             1000 * frs_total["GLORYS"][2], 1000 * (frs_total["model"][2] - frs_total["GLORYS"][2])))
println(frs_report, "\nThe totals should be close to tsubouchi_comparison.md's Fram Strait means over the same days ",
        "(these are from daily means: no covariance within the day).")
frs_report_file = joinpath(output_dir, "$frs_name.md")
write(frs_report_file, take!(frs_report))
print(read(frs_report_file, String))

#####
##### Figure: S, T and the across-section velocity, model and GLORYS, against distance from Svalbard
#####

# Distance along the section (km) of each face's centre, from the faces' widths; depth on the reference levels
function frs_matrix(means, field)
    x = cumsum(means.width) .- means.width ./ 2
    x = x ./ 1e3
    z = [let d = filter(isfinite, means.depth[:, k]); isempty(d) ? NaN : sum(d) / length(d) end for k in axes(field, 2)]
    keep = findall(isfinite, z)
    order = sortperm(z[keep])
    return x, z[keep][order], field[:, keep][:, order]
end

frs_figure = Figure(size = (1500, 1100))
Label(frs_figure[0, 1:2], "Fram Strait, 78°50′N, $frs_from to $frs_to: model (left) and GLORYS (right); x from Svalbard (east) to Greenland (west)";
      fontsize = 16)
frs_specs = [(:S, "salinity", :haline, (33.0, 35.2)), (:T, "temperature (°C)", :thermal, (-1.8, 6.0)),
             (:north, "northward velocity (m/s)", :balance, (-0.25, 0.25))]
for (r, (name, label, cmap, crange)) in enumerate(frs_specs)
    for (c, (source, means, lon)) in enumerate((("model", frs_model, frs_model_lon), ("GLORYS", frs_glorys, frs_glorys_lon)))
        x, z, values = frs_matrix(means, getproperty(means, name))
        ax = Axis(frs_figure[r, c]; title = "$source: $label", xlabel = "distance from Svalbard (km)", ylabel = "depth (m)",
                  yreversed = true, limits = (nothing, (0, frs_depth)))
        hm = heatmap!(ax, x, z, values; colormap = cmap, colorrange = crange, nan_color = :grey80)
        greenwich = findfirst(<(0), lon)   # the first face west of 0°E
        isnothing(greenwich) || vlines!(ax, [x[greenwich]]; color = :black, linestyle = :dash, linewidth = 1)
        c == 2 && Colorbar(frs_figure[r, 3], hm; label)
    end
end
frs_figure_file = joinpath(figure_dir, "$frs_name.png")
save(frs_figure_file, frs_figure)
@info "Wrote $frs_report_file and $frs_figure_file"
