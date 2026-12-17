# The Arctic's volume budget through its gateways, model against GLORYS: where the water comes in and where it leaves,
# and, for each gateway, whether its transport is carried by the sea-surface slope across it or by the density
# structure (vertical shear).
#
#   julia --project=. analysis/arctic_budget.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--every 2]
#                     [--output-dir run folder]
#
# The Arctic box: Bering Strait, Barents Sea opening, Fram Strait (sections.toml) and the Archipelago's three channels,
# Nares Strait (Kennedy Channel), Jones Sound and Lancaster Sound (the sections of analysis/archipelago.jl). All
# positive into the Arctic, so their sum is the net inflow into the box: close to zero, minus what river runoff and
# precipitation − evaporation add (~0.1–0.2 Sv), plus the box's volume change; the Fury and Hecla Strait (Foxe Basin to
# the Gulf of Boothia) is not closed. Davis Strait is listed for reference (Baffin Bay lies between it and the channels).
# Fram Strait also west and east of 0°E (outflow side, inflow side).
#
# For each section, per day, through the faces the transports use (transports.jl section_faces, open_face; GLORYS on
# its own 1/12° grid with validation/glorys.jl, as its gateway transports):
#   total      Q   = Σ v A                       (v: velocity across the section, A: face area)
#   surface    Q_s = Σ v_top A                   each column moving with its top level's velocity: the part set by the
#                                                sea-surface slope across the section (geostrophically)
#   shear      Q_z = Q − Q_s = Σ (v − v_top) A   the part set by the density structure (thermal wind, relative to the
#                                                surface) and by bottom friction
#   Δη = η(first end) − η(last end): the sea-level drop across the section, walking from its first waypoint to its last,
#        each end the mean of η next to the two open faces nearest it. Positive Δη drives positive (into the Arctic)
#        surface geostrophic flow, v = −(g/f) ∂η/∂s.
# A depth-mean / deviation split would not do: the deviation integrates to zero in every column, so all of the net
# volume would be "barotropic". The surface reference ties the first part to the free surface directly.
#
# Days: the model's daily averages from --from to --to (default: the whole run) every --every days; GLORYS on those of
# the same days that have its gateway transports (analysis/validation_diagnostics.jl GLORYS --run).
# Writes arctic_budget_<from>_<to>.md and .jld2 (daily values) to `output_dir`, arctic_budget_<from>_<to>.png (daily
# totals, model and GLORYS) to `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")   # command_line_option
include("../domain.jl")              # φ_south: GLORYS's domain-wide files (validation/glorys.jl)
include("../transports.jl")          # section_waypoints, section_faces, open_face, unit_vector, dot3
include("../validation/glorys.jl")   # glorys_section_grid, glorys_section_fields, glorys_transport_dir, read_glorys

using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_zstar_scaling!
using Oceananigans.BoundaryConditions: fill_halo_regions!
using Oceananigans.Operators: Axᶠᶜᶜ, Ayᶜᶠᶜ
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
using CairoMakie, Dates, JLD2, Printf

const abg_box_sections = ["bering_strait", "barents_sea_opening", "fram_strait", "nares_strait", "jones_sound", "lancaster_sound"]
const abg_archipelago = [("nares_strait",    [-62.0, -72.0], [80.6, 80.3]),    # as analysis/archipelago.jl
                         ("jones_sound",     [-84.0, -84.0], [77.0, 75.7]),
                         ("lancaster_sound", [-88.0, -88.0], [75.3, 73.0])]
abg_sections = vcat([(name, Float64.(section_waypoints()[name]["lon"]), Float64.(section_waypoints()[name]["lat"]))
                     for name in ("bering_strait", "barents_sea_opening", "fram_strait")],
                    abg_archipelago,
                    [("davis_strait", Float64.(section_waypoints()["davis_strait"]["lon"]),
                      Float64.(section_waypoints()["davis_strait"]["lat"]))])
const abg_quantities = ("total", "surface", "shear", "west", "east", "head")

abg_every = parse(Int, command_line_option("every", "2"))
abg_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
abg_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))

#####
##### A section's faces, ordered from its first waypoint, and one day's numbers through them
#####

# Open faces (at the surface) of a section: (i, j, :u or :v, sign, longitude), ordered by distance from the first waypoint
function abg_faces(grid, lons, lats)
    sᵘ, sᵛ = section_faces(on_architecture(CPU(), grid), lons, lats)
    Nz = size(grid, 3)
    location(kind) = kind == :u ? (Face(), Center(), Center()) : (Center(), Face(), Center())
    faces = vcat([(Tuple(I)..., :u, Int(sᵘ[I])) for I in findall(!=(0), sᵘ)],
                 [(Tuple(I)..., :v, Int(sᵛ[I])) for I in findall(!=(0), sᵛ)])
    faces = filter(f -> open_face(f[1], f[2], Nz, grid, location(f[3])...), faces)
    # A channel narrower than the grid is closed: nothing passes it, so its transports are zero and its head unknown
    if isempty(faces)
        @warn "Section through ($(first(lons)), $(first(lats))): no open face on this grid, taken as closed"
        return Tuple{Int, Int, Symbol, Int, Float64}[]
    end
    start = unit_vector(first(lons), first(lats))
    λ(f) = λnode(f[1], f[2], 1, grid, location(f[3])...)
    φ(f) = φnode(f[1], f[2], 1, grid, location(f[3])...)
    distance(f) = acos(clamp(dot3(unit_vector(λ(f), φ(f)), start), -1.0, 1.0))
    faces = sort(faces; by = distance)
    return [(f..., mod(λ(f) + 180, 360) - 180) for f in faces]
end

# Total, surface-referenced and shear transports (Sv) and, for Fram, west and east of 0°E
function abg_transports(grid, faces, u, v)
    Nz = size(grid, 3)
    total = surface = west = east = 0.0
    for (i, j, kind, s, λ) in faces
        loc = kind == :u ? (Face(), Center(), Center()) : (Center(), Face(), Center())
        top = s * (kind == :u ? u[i, j, Nz] : v[i, j, Nz])
        column = column_area = 0.0
        for k in Nz:-1:1
            open_face(i, j, k, grid, loc...) || break
            A = kind == :u ? Axᶠᶜᶜ(i, j, k, grid) : Ayᶜᶠᶜ(i, j, k, grid)
            column += s * (kind == :u ? u[i, j, k] : v[i, j, k]) * A
            column_area += A
        end
        total += column; surface += top * column_area
        λ < 0 ? (west += column) : (east += column)
    end
    return (; total = 1e-6total, surface = 1e-6surface, shear = 1e-6(total - surface), west = 1e-6west, east = 1e-6east)
end

# η next to a face (the two cells it separates), from a function η(i, j)
abg_face_η(η, (i, j, kind)) = kind == :u ? (η(i - 1, j) + η(i, j)) / 2 : (η(i, j - 1) + η(i, j)) / 2

# Sea-level drop from the first end to the last (m): the mean over the two open faces nearest each end
function abg_head(η, faces)
    n = min(2, length(faces) ÷ 2)
    n == 0 && return NaN
    first_end = sum(abg_face_η(η, f) for f in faces[1:n]) / n
    last_end  = sum(abg_face_η(η, f) for f in faces[end-n+1:end]) / n
    return first_end - last_end
end

abg_series() = Dict(q => Float64[] for q in abg_quantities)
function abg_record!(series, numbers, head)
    for q in ("total", "surface", "shear", "west", "east")
        push!(series[q], getproperty(numbers, Symbol(q)))
    end
    push!(series["head"], head)
end

#####
##### Model
#####

abg_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v", "η"))
abg_grid  = abg_saved["u"].grid
abg_times = abg_saved["u"].times
abg_start = DateTime(config["time"]["start_date"])
abg_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
abg_date(n) = Date(abg_start + Millisecond(round(Int, 1000 * abg_times[n])) - abg_window)
abg_chosen = [n for n in findall(>(0), abg_times) if abg_from ≤ abg_date(n) ≤ abg_to][1:abg_every:end]
isempty(abg_chosen) && error("No daily average of $experiment between $abg_from and $abg_to")

abg_model_faces = Dict(name => abg_faces(abg_grid, lons, lats) for (name, lons, lats) in abg_sections)
abg_u, abg_v = XFaceField(abg_grid), YFaceField(abg_grid)
abg_model = Dict(name => abg_series() for (name, _, _) in abg_sections)
abg_model_dates = Date[]
for (abg_k, n) in enumerate(abg_chosen)
    interior(abg_u) .= interior(abg_saved["u"][n])
    interior(abg_v) .= interior(abg_saved["v"][n])
    update_zstar_scaling!(abg_grid, abg_saved["η"][n])
    model_η = Array(interior(abg_saved["η"][n]))
    for (name, _, _) in abg_sections
        faces = abg_model_faces[name]
        abg_record!(abg_model[name], abg_transports(abg_grid, faces, abg_u, abg_v),
                    abg_head((i, j) -> Float64(model_η[i, j, 1]), faces))
    end
    push!(abg_model_dates, abg_date(n))
    abg_k % 10 == 0 && @info @sprintf("Model: %d / %d days (%s)", abg_k, length(abg_chosen), abg_date(n))
end

#####
##### GLORYS, on the same days that have its gateway transports
#####

abg_glorys_dates = filter(date -> isfile(joinpath(glorys_transport_dir(config), "$date.jld2")), abg_model_dates)
isempty(abg_glorys_dates) && error("No GLORYS gateway transports for these days: analysis/validation_diagnostics.jl GLORYS --run $config_file")
length(abg_glorys_dates) < length(abg_model_dates) &&
    @warn "GLORYS on $(length(abg_glorys_dates)) of the $(length(abg_model_dates)) model days: means over the common days only"

abg_glorys = Dict(name => abg_series() for (name, _, _) in abg_sections)
function abg_glorys_η(zos, grid, i, j)
    λ = mod(λnode(i, j, 1, grid, Center(), Center(), Center()) + 180, 360) - 180
    φ = φnode(i, j, 1, grid, Center(), Center(), Center())
    return zos.data[argmin(abs.(zos.lon .- λ)), argmin(abs.(zos.lat .- φ))]
end
# Each section's GLORYS grid and faces once; then day by day, GLORYS's η (zos) read once from its domain-wide file (one
# file per day for all sections, not one small box per section and day) and taken at the nearest point
abg_glorys_sections = Dict(name => begin
                               grid, region, levels = glorys_section_grid(lons, lats, first(abg_glorys_dates))
                               (; grid, region, levels, faces = abg_faces(grid, lons, lats))
                           end for (name, lons, lats) in abg_sections)
for (abg_k, date) in enumerate(abg_glorys_dates)
    zos = read_glorys(:free_surface, GLORYSDaily(), glorys_domain_region(); date = DateTime(date))
    for (name, _, _) in abg_sections
        (; grid, region, levels, faces) = abg_glorys_sections[name]
        u, v, _, _ = glorys_section_fields(grid, region, levels, date)
        abg_record!(abg_glorys[name], abg_transports(grid, faces, u, v),
                    abg_head((i, j) -> abg_glorys_η(zos, grid, i, j), faces))
    end
    abg_k % 5 == 0 && @info @sprintf("GLORYS: %d / %d days (%s)", abg_k, length(abg_glorys_dates), date)
end

#####
##### Table: means over the common days
#####

abg_common = [d ∈ abg_glorys_dates for d in abg_model_dates]
abg_mean(x) = (y = filter(isfinite, x); isempty(y) ? NaN : sum(y) / length(y))
abg_model_mean(name, q)  = abg_mean(abg_model[name][q][abg_common])
abg_glorys_mean(name, q) = abg_mean(abg_glorys[name][q])

abg_name = "arctic_budget_$(abg_from)_$(abg_to)"
abg_report = IOBuffer()
println(abg_report, "# Arctic volume budget: $experiment against GLORYS\n")
println(abg_report, "Means over $(length(abg_glorys_dates)) days, $(first(abg_glorys_dates)) to $(last(abg_glorys_dates)) ",
        "(every $abg_every days; daily means). Sv, positive into the Arctic. Q = Q_s + Q_z: Q_s each column moving with its ",
        "surface velocity (set by the sea-surface slope across the section), Q_z the shear relative to the surface ",
        "(density structure, friction). Δη: sea-level drop across the section from its first waypoint to its last (cm); ",
        "positive drives flow into the Arctic.\n")
println(abg_report, "| Section | Q model | Q GLORYS | ΔQ | Q_s model | Q_s GLORYS | Q_z model | Q_z GLORYS | Δη model (cm) | Δη GLORYS (cm) |")
println(abg_report, "|---|---|---|---|---|---|---|---|---|---|")
for (name, _, _) in abg_sections
    Qm, Qg = abg_model_mean(name, "total"), abg_glorys_mean(name, "total")
    println(abg_report, @sprintf("| %s | %.2f | %.2f | %+.2f | %.2f | %.2f | %.2f | %.2f | %.1f | %.1f |", name,
                                 Qm, Qg, Qm - Qg, abg_model_mean(name, "surface"), abg_glorys_mean(name, "surface"),
                                 abg_model_mean(name, "shear"), abg_glorys_mean(name, "shear"),
                                 100abg_model_mean(name, "head"), 100abg_glorys_mean(name, "head")))
end
abg_box(source_mean) = sum(source_mean(name, "total") for name in abg_box_sections)
abg_caa(source_mean) = sum(source_mean(name, "total") for (name, _, _) in abg_archipelago)
println(abg_report, @sprintf("| **Archipelago (Nares + Jones + Lancaster)** | %.2f | %.2f | %+.2f | | | | | | |",
                             abg_caa(abg_model_mean), abg_caa(abg_glorys_mean), abg_caa(abg_model_mean) - abg_caa(abg_glorys_mean)))
println(abg_report, @sprintf("| **Net into the box** (Bering + BSO + Fram + Archipelago) | %.2f | %.2f | %+.2f | | | | | | |",
                             abg_box(abg_model_mean), abg_box(abg_glorys_mean), abg_box(abg_model_mean) - abg_box(abg_glorys_mean)))
println(abg_report, "\nFram Strait by side (Sv): west of 0°E (outflow side) model ",
        @sprintf("%.2f, GLORYS %.2f; east (inflow side) model %.2f, GLORYS %.2f.",
                 abg_model_mean("fram_strait", "west"), abg_glorys_mean("fram_strait", "west"),
                 abg_model_mean("fram_strait", "east"), abg_glorys_mean("fram_strait", "east")))
println(abg_report, "\nNet into the box should be near zero minus runoff and P − E (~0.1–0.2 Sv) plus the box's volume ",
        "change; the Fury and Hecla Strait is not closed. Davis is for reference only. Δη of the model and GLORYS have ",
        "different references, but a drop across one section does not depend on them.")
abg_report_file = joinpath(output_dir, "$abg_name.md")
write(abg_report_file, take!(abg_report))
print(read(abg_report_file, String))

jldopen(joinpath(output_dir, "$abg_name.jld2"), "w") do file
    file["experiment"] = experiment
    file["model/dates"] = string.(abg_model_dates)
    file["glorys/dates"] = string.(abg_glorys_dates)
    for (name, lons, lats) in abg_sections
        file["sections/$name/lon"], file["sections/$name/lat"] = lons, lats
        for q in abg_quantities
            file["model/$name/$q"] = abg_model[name][q]
            file["glorys/$name/$q"] = abg_glorys[name][q]
        end
    end
end

#####
##### Figure: daily totals per section, model and GLORYS (line style and markers, not only colour)
#####

abg_elapsed(dates) = [Dates.value(d - first(abg_model_dates)) for d in dates]
abg_figure = Figure(size = (1500, 1000))
Label(abg_figure[0, 1:3], "$experiment: volume transport into the Arctic (Sv), model (solid, circles) and GLORYS (dashed, triangles)";
      fontsize = 16)
for (p, (name, _, _)) in enumerate(abg_sections)
    ax = Axis(abg_figure[(p - 1) ÷ 3 + 1, (p - 1) % 3 + 1]; title = name, ylabel = "Sv")
    scatterlines!(ax, abg_elapsed(abg_model_dates), abg_model[name]["total"]; color = :black, marker = :circle, markersize = 5,
                  label = "model")
    scatterlines!(ax, abg_elapsed(abg_glorys_dates), abg_glorys[name]["total"]; color = :darkorange, linestyle = :dash,
                  marker = :utriangle, markersize = 6, label = "GLORYS")
    p == 1 && axislegend(ax; position = :lb)
    ax.xlabel = "days since $(first(abg_model_dates))"
end
abg_figure_file = joinpath(figure_dir, "$abg_name.png")
save(abg_figure_file, abg_figure)
@info "Wrote $abg_report_file, $(joinpath(output_dir, "$abg_name.jld2")) and $abg_figure_file"
