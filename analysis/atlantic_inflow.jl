# Where does the Atlantic Water lose its heat? The inflow and the outflow through every section of sections.toml, and
# through the Atlantic open boundary, each with its volume and its transport-weighted temperature and salinity, for a
# run and for GLORYS on its own grid, along the Atlantic Water's path: in over the Greenland-Scotland Ridge (Denmark
# Strait, Iceland-Scotland with the Faroe-Shetland inflow, the North Sea), out of the Nordic Seas into the Arctic through
# the Barents Sea Opening and Fram Strait (the West Spitsbergen Current is Fram's inflow); Davis and Bering for
# completeness.
#
#   julia +1.13 --project=. analysis/atlantic_inflow.jl config.toml [--every 5] [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--output-dir run folder]
#
# "Inflow" is the positive direction of each section (into the Arctic, or north into the Nordic Seas), "outflow" the
# negative one; each face and level counts in one or the other by the sign of its own flow. For each,
#     volume       Σ s u A                         Sv
#     temperature  Σ s u A T / Σ s u A             °C, the transport-weighted temperature (heat / (ρ cₚ volume))
#     salinity     Σ s u A S / Σ s u A             g/kg
# with the faces, signs and face values of T and S of transports.jl (section_faces, u_flux, v_flux), on the model grid
# and on GLORYS's (glorys_section_grid), as for the gateway transports.
#
# Reading it: if the inflow over the Greenland-Scotland Ridge is already colder than GLORYS's, the water enters the
# Nordic Seas too cold (the boundary, or the North Atlantic inside the domain); if it is right there but too cold at the
# Barents Sea Opening and in the West Spitsbergen Current, it cools on the way through the Nordic Seas (air-sea heat loss,
# mixing); a volume error with the right temperature is a dynamics question instead.
#
# The model from its daily averages (arctic_ocean.jld2: u, v, T, S, η) every `--every` days (default 5) between `--from`
# and `--to` (default: the whole run); GLORYS on those of the same days for which the GLORYS gateway transports exist
# (analysis/validation_diagnostics.jl GLORYS --run), from the small boxes around each section (downloaded once; a section
# that the GLORYS transports did not include is downloaded now). The Atlantic boundary is the model's only (it is
# GLORYS's by construction). Offline, so the covariance of u with T and S within a day is left out, for both.
#
# Writes atlantic_inflow.md to `output_dir` (means over the common days, model over the whole period, monthly inflow
# temperatures) and atlantic_inflow.png to `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")
include("../domain.jl")              # φ_south: GLORYS's domain-wide files (validation/glorys.jl)
include("../transports.jl")
include("../validation/glorys.jl")

using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Models.HydrostaticFreeSurfaceModels: update_zstar_scaling!
using Oceananigans.BoundaryConditions: fill_halo_regions!
using CairoMakie, Dates, Printf

const aw_directions = (inflow = 1, outflow = -1)
const aw_path_order = ["atlantic_boundary", "denmark_strait", "iceland_scotland", "north_sea", "barents_sea_opening",
                       "fram_strait", "davis_strait", "bering_strait"]

#####
##### Inflow and outflow through a section
#####

# The flux of a face, kept only where the flow goes in direction `d` (+1 or -1) across the section
@inline aw_directed(F, flow, d) = ifelse(d * flow > 0, F, zero(F))
@inline aw_u_flux(i, j, k, grid, sᵘ, u, c, α, β, d) =
    aw_directed(u_flux(i, j, k, grid, sᵘ, u, c, α, β), (@inbounds sᵘ[i, j] * u[i, j, k]), d)
@inline aw_v_flux(i, j, k, grid, sᵛ, v, c, α, β, d) =
    aw_directed(v_flux(i, j, k, grid, sᵛ, v, c, α, β), (@inbounds sᵛ[i, j] * v[i, j, k]), d)

# As section_flux (transports.jl), for one direction
@inline function aw_section_flux(i, j, k, grid, sᵘ, sᵛ, u, v, c, α, β, d)
    F = aw_u_flux(i, j, k, grid, sᵘ, u, c, α, β, d) + aw_v_flux(i, j, k, grid, sᵛ, v, c, α, β, d)
    F += ifelse(i == grid.Nx, aw_u_flux(i + 1, j, k, grid, sᵘ, u, c, α, β, d), zero(F))
    F += ifelse(j == grid.Ny, aw_v_flux(i, j + 1, k, grid, sᵛ, v, c, α, β, d), zero(F))
    return F
end

# For each section and direction, the sums Σ s u A, Σ s u A T and Σ s u A S (Sv, Sv °C, Sv g/kg) as reductions
function aw_directed_sums(grid, u, v, T, S, sections)
    FT = eltype(grid)
    arch = architecture(grid)
    Nx, Ny = size(grid, 1), size(grid, 2)
    sums = Dict{Tuple{String, Symbol, Symbol}, Any}()
    for (section, sᵘ, sᵛ) in sections
        faces = vcat(findall(!=(0), sᵘ), findall(!=(0), sᵛ))
        i₁, i₂ = extrema(min(I[1], Nx) for I in faces)
        j₁, j₂ = extrema(min(I[2], Ny) for I in faces)
        signs = map(s -> on_architecture(arch, FT.(s)), (sᵘ, sᵛ))
        for (direction, d) in pairs(aw_directions), (quantity, c) in pairs((volume = nothing, temperature = T, salinity = S))
            α, β = isnothing(c) ? (FT(1e-6), zero(FT)) : (zero(FT), FT(1e-6))
            flux = KernelFunctionOperation{Center, Center, Center}(aw_section_flux, grid, signs..., u, v, c, α, β, FT(d))
            sums[(section, direction, quantity)] = Field(Reduction(sum!, Field(flux; indices = (i₁:i₂, j₁:j₂, :)), dims = (1, 2, 3)))
        end
    end
    return sums
end

# The records: (source, section, direction) => (; dates, volume, temperature, salinity)
aw_records = Dict{Tuple{Symbol, String, Symbol}, NamedTuple}()

function aw_record!(records, source, date, sums)
    for (section, direction) in unique((s, d) for (s, d, _) in keys(sums))
        Q, QT, QS = (compute!(sums[(section, direction, q)])[1, 1, 1] for q in (:volume, :temperature, :salinity))
        record = get!(records, (source, section, direction),
                      (dates = Date[], volume = Float64[], temperature = Float64[], salinity = Float64[]))
        push!(record.dates, date)
        push!(record.volume, Q)
        push!(record.temperature, abs(Q) > 1e-6 ? QT / Q : NaN)
        push!(record.salinity, abs(Q) > 1e-6 ? QS / Q : NaN)
    end
    return nothing
end

#####
##### The model
#####

aw_every = parse(Int, command_line_option("every", "5"))
aw_start = DateTime(config["time"]["start_date"])
aw_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
aw_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))

aw_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v", "T", "S", "η"))
aw_grid  = aw_saved["u"].grid
aw_times = aw_saved["u"].times

# Each average covers the `average_hours` before its time; it is dated by the start of its window
aw_window   = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
aw_averages = [n for n in findall(>(0), aw_times)
               if aw_from ≤ Date(aw_start + Millisecond(round(Int, 1000 * aw_times[n])) - aw_window) ≤ aw_to]
isempty(aw_averages) && error("No daily average of $experiment between $aw_from and $aw_to")
aw_chosen = aw_averages[1:aw_every:end]
aw_date(n) = Date(aw_start + Millisecond(round(Int, 1000 * aw_times[n])) - aw_window)

# Every section of sections.toml (whatever the run's [transports] sections were) and the Atlantic boundary
aw_model_sections = vcat(gateway_sections(aw_grid, Dict{String, Any}()), boundary_sections(aw_grid)[1:1])

aw_u, aw_v = XFaceField(aw_grid), YFaceField(aw_grid)
aw_T, aw_S = CenterField(aw_grid), CenterField(aw_grid)
aw_model_sums = aw_directed_sums(aw_grid, aw_u, aw_v, aw_T, aw_S, aw_model_sections)

for (aw_k, n) in enumerate(aw_chosen)
    for (field, name) in ((aw_u, "u"), (aw_v, "v"), (aw_T, "T"), (aw_S, "S"))
        interior(field) .= interior(aw_saved[name][n])
    end
    # T and S on the open-boundary faces average the edge cell with the halo: fill it with the edge value (as in
    # analysis/transports.jl; not u, v, whose default boundary conditions would zero them on the open boundaries)
    fill_halo_regions!((aw_T, aw_S))
    update_zstar_scaling!(aw_grid, aw_saved["η"][n])
    aw_record!(aw_records, :model, aw_date(n), aw_model_sums)
    aw_k % 20 == 0 && @info @sprintf("Model: %d / %d days (%s)", aw_k, length(aw_chosen), aw_date(n))
end

#####
##### GLORYS, on those days that have its gateway transports
#####

aw_glorys_dir   = glorys_transport_dir(config)
aw_glorys_dates = filter(date -> isfile(joinpath(aw_glorys_dir, "$date.jld2")), aw_date.(aw_chosen))
@info "GLORYS: $(length(aw_glorys_dates)) of the $(length(aw_chosen)) days (those with GLORYS transports in $aw_glorys_dir)"

if !isempty(aw_glorys_dates)
    for (section, lons, lats) in transport_sections(Dict{String, Any}())
        glorys_section, region, levels = glorys_section_grid(lons, lats, first(aw_glorys_dates))
        sᵘ, sᵛ = section_faces(glorys_section, lons, lats)
        for date in aw_glorys_dates
            u, v, T, S = glorys_section_fields(glorys_section, region, levels, date)
            aw_record!(aw_records, :glorys, date, aw_directed_sums(glorys_section, u, v, T, S, [(section, sᵘ, sᵛ)]))
        end
        @info "GLORYS: section $section done"
    end
end

#####
##### Tables and figure
#####

aw_sections = let present = unique(s for (_, s, _) in keys(aw_records))
    vcat(filter(in(present), aw_path_order), sort(setdiff(present, aw_path_order)))
end

# Means over `dates` of a record: the volume, and the temperature and salinity weighted by the volume
function aw_means(record, dates)
    isnothing(record) && return (volume = NaN, temperature = NaN, salinity = NaN)
    m = [d in dates for d in record.dates]
    Q = record.volume[m]
    weighted(x) = (ok = isfinite.(x); sum(Q[ok]) == 0 ? NaN : sum(Q[ok] .* x[ok]) / sum(Q[ok]))
    return (volume = isempty(Q) ? NaN : sum(Q) / length(Q), temperature = weighted(record.temperature[m]),
            salinity = weighted(record.salinity[m]))
end

aw_format(x, digits) = isfinite(x) ? @sprintf("%.*f", digits, x) : "–"
aw_pair(m, g, digits) = aw_format(m, digits) * " / " * aw_format(g, digits)

aw_common_dates = Set(aw_glorys_dates)
aw_all_dates    = Set(aw_date.(aw_chosen))
aw_months       = sort(unique(firstdayofmonth.(aw_date.(aw_chosen))))

aw_table = IOBuffer()
println(aw_table, "# Atlantic Water inflow: $experiment\n")
println(aw_table, "Inflow is the positive direction of each section (into the Arctic, or north into the Nordic Seas). ",
        "Temperature and salinity are transport-weighted. Model every $aw_every days from $(first(aw_date.(aw_chosen))) ",
        "to $(last(aw_date.(aw_chosen))); GLORYS on $(length(aw_glorys_dates)) of those days. Offline, from daily means.\n")

for (title, dates, with_glorys) in (("Model / GLORYS, over the $(length(aw_common_dates)) days with both", aw_common_dates, true),
                                    ("Model, over all $(length(aw_all_dates)) days", aw_all_dates, false))
    (with_glorys && isempty(dates)) && continue
    println(aw_table, "## $title\n")
    println(aw_table, "| Section | inflow (Sv) | inflow T (°C) | inflow S | outflow (Sv) | outflow T (°C) | outflow S |")
    println(aw_table, "|---|---|---|---|---|---|---|")
    for section in aw_sections
        cells = String[]
        for direction in (:inflow, :outflow)
            m = aw_means(get(aw_records, (:model, section, direction), nothing), dates)
            g = aw_means(get(aw_records, (:glorys, section, direction), nothing), dates)
            if with_glorys
                push!(cells, aw_pair(m.volume, g.volume, 2), aw_pair(m.temperature, g.temperature, 2),
                      aw_pair(m.salinity, g.salinity, 2))
            else
                push!(cells, aw_format(m.volume, 2), aw_format(m.temperature, 2), aw_format(m.salinity, 2))
            end
        end
        println(aw_table, "| $section | ", join(cells, " | "), " |")
    end
    println(aw_table)
end

println(aw_table, "## Inflow temperature by month (°C), model / GLORYS\n")
println(aw_table, "| Section | ", join(Dates.format.(aw_months, "yyyy-mm"), " | "), " |")
println(aw_table, "|---|", repeat("---|", length(aw_months)))
for section in aw_sections
    cells = map(aw_months) do aw_month
        in_month = Set(d for d in aw_all_dates if firstdayofmonth(d) == aw_month)
        m = aw_means(get(aw_records, (:model, section, :inflow), nothing), in_month)
        g = aw_means(get(aw_records, (:glorys, section, :inflow), nothing), in_month)
        aw_pair(m.temperature, g.temperature, 2)
    end
    println(aw_table, "| $section | ", join(cells, " | "), " |")
end

aw_table_file = joinpath(output_dir, "atlantic_inflow.md")
write(aw_table_file, take!(aw_table))
print(read(aw_table_file, String))
@info "Wrote $aw_table_file"

aw_figure = Figure(size = (1350, 210 * length(aw_sections) + 60))
Label(aw_figure[0, 1:3], "$experiment: inflow through each section (positive direction), model (red) and GLORYS (black)")
aw_day(dates) = [Dates.value(d - Date(aw_start)) for d in dates]
for (r, section) in enumerate(aw_sections)
    for (c, (quantity, aw_unit)) in enumerate(((:volume, "Sv"), (:temperature, "°C"), (:salinity, "g/kg")))
        ax = Axis(aw_figure[r, c]; ylabel = "$(replace(section, "_" => " "))\n$quantity ($aw_unit)",
                  xlabel = r == length(aw_sections) ? "days since $(Date(aw_start))" : "")
        model  = get(aw_records, (:model, section, :inflow), nothing)
        glorys = get(aw_records, (:glorys, section, :inflow), nothing)
        isnothing(model)  || lines!(ax, aw_day(model.dates), getfield(model, quantity); color = :red)
        isnothing(glorys) || scatterlines!(ax, aw_day(glorys.dates), getfield(glorys, quantity); color = :black, markersize = 4)
    end
end
aw_figure_file = joinpath(figure_dir, "atlantic_inflow.png")
save(aw_figure_file, aw_figure)
@info "Wrote $aw_figure_file"
