# Sea ice in the Archipelago's channels and Davis Strait: does the autumn drop in the throughflow line up with freeze-up?
# Model against GLORYS, day by day, in a box around each channel:
#
#   concentration   area-weighted mean of ℵ over the box's ocean cells
#   thickness       Σ A ℵ h / Σ A ℵ: the mean thickness of the ice (as diagnostics/sea_ice.jl; h as GLORYS's sithick)
#   ice speed       mean |uᵢ| over the cells with ℵ > extent_threshold (validation.toml), and the share of their area
#                   where the daily-mean ice speed is below 1 cm/s (nearly stationary ice: a landfast proxy)
#   ocean velocity  the surface ocean velocity along the channel (positive into the Arctic, as the transports)
#   ice stress      the stress of the ice on the ocean along the channel, ℵ ρ₀ C_D |uᵢ − uₒ| (uᵢ − uₒ), area-weighted
#                   mean over the box (positive into the Arctic: a positive stress opposes the outflow)
#
#   julia --project=. analysis/channel_ice.jl config.toml [--every 5] [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--output-dir run folder]
#
# The stress is not saved by the model: it is computed here for both, from daily means, with the same formula, the run's
# ice–ocean drag coefficient ([sea_ice] ice_ocean_drag_coefficient, else 5.5e-3, panarctic.jl's default) and reference
# density (of the online transports, else 1020 kg/m³). From daily means it misses the variance within the day, so it is
# smaller than the model's own stress; the comparison of model and GLORYS is like for like. GLORYS (LIM2, C_D = 5e-3)
# does not save it either.
#
# The model from its daily averages (arctic_ocean.jld2: top-level u, v; arctic_sea_ice.jld2: ℵ, h, uᵢ, vᵢ), velocities
# turned to east and north with the grid's local directions. GLORYS: siconc, sithick, usi, vsi from its domain-wide
# daily files, uo, vo (top level) from the small boxes around each section that the transports use (downloaded if
# missing). Davis Strait's volume transport (model online, GLORYS's stored transports) is shown with them.
#
# Writes channel_ice_<from>_<to>.md and .png to `output_dir` and `figure_dir`. CPU only.

include("../config.jl")
include("../validation_config.jl")
include("../domain.jl")              # φ_south: GLORYS's domain-wide files
include("../transports.jl")
include("../validation/glorys.jl")

using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Operators: Azᶜᶜᶜ
using CairoMakie, Dates, JLD2, Printf

# Channels: the section (first and last waypoint; positive into the Arctic is to the right walking along it, as in
# transports.jl and analysis/archipelago.jl) and the box (longitude, latitude ranges) over which the ice is averaged,
# inside the box GLORYS's velocities are read from (the section's waypoints ± 1°)
const chi_davis = section_waypoints()["davis_strait"]
const chi_channels = [
    (name = "nares_strait",    lons = [-62.0, -72.0], lats = [80.6, 80.3], box = ((-73.0, -61.0), (79.9, 81.3))),  # Kennedy Channel, Hall Basin
    (name = "lancaster_sound", lons = [-88.0, -88.0], lats = [75.3, 73.0], box = ((-89.0, -87.0), (73.6, 74.8))),  # between Devon and Baffin
    (name = "davis_strait",    lons = Float64.(chi_davis["lon"]), lats = Float64.(chi_davis["lat"]),
     box = ((minimum(chi_davis["lon"]) - 1.0, maximum(chi_davis["lon"]) + 1.0),
            (minimum(chi_davis["lat"]) - 0.75, maximum(chi_davis["lat"]) + 0.75)))]

# The unit normal (east, north) of a section, positive into the Arctic: to the right of the chord first → last waypoint
function chi_normal(lons, lats)
    te = (mod(lons[end] - lons[1] + 180, 360) - 180) * cosd((lats[1] + lats[end]) / 2)
    tn = lats[end] - lats[1]
    L  = hypot(te, tn)
    return (tn / L, -te / L)
end

chi_in_box(λ, φ, box) = box[1][1] ≤ λ ≤ box[1][2] && box[2][1] ≤ φ ≤ box[2][2]

chi_threshold = Float64(validation["sea_ice"]["extent_threshold"])
chi_slow      = 0.01   # m/s: nearly stationary ice

# The statistics of one channel box on one day; all arguments are vectors over the box's ocean cells
function chi_statistics(area, ℵ, h, uᵢ, vᵢ, uₒ, vₒ, n̂; ρ₀, C_D)
    number(x) = isfinite(x) ? Float64(x) : 0.0
    c  = clamp.(number.(ℵ), 0, 1)
    hᵢ = max.(number.(h), 0)
    ue, vn = number.(uᵢ), number.(vᵢ)            # ice velocity, east and north
    oe, on = number.(uₒ), number.(vₒ)            # ocean surface velocity
    Δe, Δn = ue .- oe, vn .- on
    τ = ρ₀ * C_D .* c .* hypot.(Δe, Δn) .* (Δe .* n̂[1] .+ Δn .* n̂[2])   # on the ocean, along the normal
    ice   = c .> chi_threshold
    speed = hypot.(ue, vn)
    A, Aice = sum(area), sum(area[ice]; init = 0.0)
    return (concentration = sum(area .* c) / A,
            thickness     = sum(area .* c) > 0 ? sum(area .* c .* hᵢ) / sum(area .* c) : NaN,
            ice_speed     = Aice > 0 ? sum(area[ice] .* speed[ice]) / Aice : NaN,
            stationary    = Aice > 0 ? sum(area[ice] .* (speed[ice] .< chi_slow)) / Aice : NaN,
            ocean_velocity = sum(area .* (oe .* n̂[1] .+ on .* n̂[2])) / A,
            stress        = sum(area .* τ) / A)
end
const chi_quantities = [("concentration", "concentration", "", 1, 2), ("thickness", "ice thickness", "m", 1, 2),
                        ("ice_speed", "ice speed", "cm/s", 100, 1), ("stationary", "stationary ice share", "", 1, 2),
                        ("ocean_velocity", "surface velocity into the Arctic", "cm/s", 100, 1),
                        ("stress", "ice stress into the Arctic", "mN/m²", 1000, 1)]

#####
##### The model
#####

chi_every = parse(Int, command_line_option("every", "5"))
chi_start = DateTime(config["time"]["start_date"])
chi_from  = Date(command_line_option("from", string(Date(config["time"]["start_date"]))))
chi_to    = Date(command_line_option("to", string(Date(DateTime(config["time"]["end_date"]) - Millisecond(1)))))

chi_C_D = Float64(get(get(config, "sea_ice", Dict()), "ice_ocean_drag_coefficient", 5.5e-3))
chi_ρ₀  = isfile(transport_output_file) ?
          jldopen(f -> haskey(f, "metadata/reference_density") ? Float64(f["metadata/reference_density"]) : 1020.0,
                  transport_output_file) : 1020.0

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file")
chi_saved = Dict(name => FieldTimeSeries(ocean_output_file, name; backend = OnDisk()) for name in ("u", "v"))
chi_grid  = chi_saved["u"].grid
chi_times = chi_saved["u"].times
chi_Nx, chi_Ny = size(chi_grid, 1), size(chi_grid, 2)

chi_underlying = chi_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid λnodes(grid, C, C, C)[i, j] is
# cell (i-2, j-2) (coordinate arrays with halo H+2, sliced with H; found 8 Dec 2026, patch 230).
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans
chi_λ = [λnode(i, j, 1, chi_underlying, Center(), Center(), Center()) for i in 1:size(chi_underlying, 1), j in 1:size(chi_underlying, 2)]
chi_φ = [φnode(i, j, 1, chi_underlying, Center(), Center(), Center()) for i in 1:size(chi_underlying, 1), j in 1:size(chi_underlying, 2)]
if ndims(chi_λ) == 1   # a latitude-longitude grid
    chi_λ, chi_φ = [chi_λ[i] for i in 1:chi_Nx, j in 1:chi_Ny], [chi_φ[j] for i in 1:chi_Nx, j in 1:chi_Ny]
end
chi_λ = mod.(chi_λ .+ 180, 360) .- 180
chi_H = max.(-Array(chi_grid.immersed_boundary.bottom_height[1:chi_Nx, 1:chi_Ny, 1]), 0.0)
chi_A = [Azᶜᶜᶜ(i, j, 1, chi_underlying) for i in 1:chi_Nx, j in 1:chi_Ny]

# The grid's x and y directions at each cell centre, as (east, north) unit vectors, from the neighbouring centres
function chi_direction(i₋, j₋, i₊, j₊, i, j)
    e = (mod(chi_λ[i₊, j₊] - chi_λ[i₋, j₋] + 180, 360) - 180) * cosd(chi_φ[i, j])
    n = chi_φ[i₊, j₊] - chi_φ[i₋, j₋]
    L = hypot(e, n)
    return (e / L, n / L)
end
chi_x̂ = [chi_direction(max(i - 1, 1), j, min(i + 1, chi_Nx), j, i, j) for i in 1:chi_Nx, j in 1:chi_Ny]
chi_ŷ = [chi_direction(i, max(j - 1, 1), i, min(j + 1, chi_Ny), i, j) for i in 1:chi_Nx, j in 1:chi_Ny]

# A saved field without halos, at the cell centres: centre fields as they are; face fields (dim 1: x, 2: y) the mean
# of the cell's two faces (the face beyond the last cell taken from the other side if the array has none: periodic)
function chi_centres(a, dim = 0)
    a = ndims(a) == 3 ? a[:, :, end] : a
    hx, hy = (size(a, 1) - chi_Nx) ÷ 2, (size(a, 2) - chi_Ny) ÷ 2
    is, js = hx+1:hx+chi_Nx, hy+1:hy+chi_Ny
    dim == 0 && return Float64.(a[is, js])
    first_faces = Float64.(a[is, js])
    next_is, next_js = dim == 1 ? (is .+ 1, js) : (is, js .+ 1)
    next_faces = (last(next_is) ≤ size(a, 1) && last(next_js) ≤ size(a, 2)) ? Float64.(a[next_is, next_js]) :
                 circshift(first_faces, dim == 1 ? (-1, 0) : (0, -1))
    return (first_faces .+ next_faces) ./ 2
end

# Grid-relative (u, v) at the centres to east and north
chi_east(u, v)  = [u[I] * chi_x̂[I][1] + v[I] * chi_ŷ[I][1] for I in CartesianIndices(u)]
chi_north(u, v) = [u[I] * chi_x̂[I][2] + v[I] * chi_ŷ[I][2] for I in CartesianIndices(u)]

chi_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
chi_date(t) = Date(chi_start + Millisecond(round(Int, 1000 * t)) - chi_window)
chi_ocean_days = Dict(chi_date(chi_times[n]) => n for n in findall(>(0), chi_times))

# The sea ice's averages by date
chi_ice_keys = jldopen(sea_ice_output_file) do file
    iterations = filter(!=("serialized"), keys(file["timeseries/t"]))
    Dict(chi_date(Float64(file["timeseries/t/$k"])) => k for k in iterations if file["timeseries/t/$k"] > 0)
end

chi_model_dates = sort([d for d in keys(chi_ocean_days) if haskey(chi_ice_keys, d) && chi_from ≤ d ≤ chi_to])
isempty(chi_model_dates) && error("No daily average of $experiment with ocean and sea ice between $chi_from and $chi_to")
chi_model_dates = chi_model_dates[1:chi_every:end]

chi_model_cells = Dict(c.name => findall(I -> chi_H[I] > 0 && chi_in_box(chi_λ[I], chi_φ[I], c.box),
                                         CartesianIndices(chi_H)) for c in chi_channels)
for c in chi_channels
    isempty(chi_model_cells[c.name]) && error("The box of $(c.name) has no ocean cell on the model grid")
end

chi_series = Dict{Tuple{String, String, String}, Vector{Float64}}()   # (source, channel, quantity) => values
chi_dates  = Dict("model" => chi_model_dates, "GLORYS" => Date[])
chi_push!(source, channel, stats) = foreach(q -> push!(get!(chi_series, (source, channel, String(q)), Float64[]), stats[q]),
                                            keys(stats))

jldopen(sea_ice_output_file) do file
    for (k, date) in enumerate(chi_model_dates)
        n, key = chi_ocean_days[date], chi_ice_keys[date]
        u = chi_centres(Array(interior(chi_saved["u"][n])), 1)
        v = chi_centres(Array(interior(chi_saved["v"][n])), 2)
        uᵢ = chi_centres(file["timeseries/uᵢ/$key"], 1)
        vᵢ = chi_centres(file["timeseries/vᵢ/$key"], 2)
        ℵ, h = chi_centres(file["timeseries/ℵ/$key"]), chi_centres(file["timeseries/h/$key"])
        oe, on = chi_east(u, v), chi_north(u, v)
        ie, in_ = chi_east(uᵢ, vᵢ), chi_north(uᵢ, vᵢ)
        for c in chi_channels
            cells = chi_model_cells[c.name]
            chi_push!("model", c.name, chi_statistics(chi_A[cells], ℵ[cells], h[cells], ie[cells], in_[cells],
                                                      oe[cells], on[cells], chi_normal(c.lons, c.lats);
                                                      ρ₀ = chi_ρ₀, C_D = chi_C_D))
        end
        k % 20 == 0 && @info @sprintf("Model: %d / %d days (%s)", k, length(chi_model_dates), date)
    end
end

#####
##### GLORYS on the same days
#####

chi_domain = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))

# Indices of `values` in `coordinates` (both GLORYS's points)
chi_match(values, coordinates) = [argmin(abs.(coordinates .- x)) for x in values]

for date in chi_model_dates
    try
        ice = Dict(name => read_glorys(name, GLORYSDaily(), chi_domain; date)
                   for name in (:sea_ice_concentration, :sea_ice_thickness, :sea_ice_u_velocity, :sea_ice_v_velocity))
        results = map(chi_channels) do c
            region = BoundingBox(longitude = (minimum(c.lons) - 1, maximum(c.lons) + 1),
                                 latitude  = (minimum(c.lats) - 1, maximum(c.lats) + 1))
            uo = read_glorys(:u_velocity, GLORYSDaily(), region; date)
            vo = read_glorys(:v_velocity, GLORYSDaily(), region; date)
            is, js = chi_match(uo.lon, ice[:sea_ice_concentration].lon), chi_match(uo.lat, ice[:sea_ice_concentration].lat)
            cells = [I for I in CartesianIndices((length(uo.lon), length(uo.lat)))
                     if isfinite(uo.data[I, 1]) && chi_in_box(uo.lon[I[1]], uo.lat[I[2]], c.box)]
            isempty(cells) && error("The box of $(c.name) has no ocean cell in GLORYS")
            pick(name) = [ice[name].data[is[I[1]], js[I[2]]] for I in cells]
            area = [cosd(uo.lat[I[2]]) for I in cells]
            chi_statistics(area, pick(:sea_ice_concentration), pick(:sea_ice_thickness),
                           pick(:sea_ice_u_velocity), pick(:sea_ice_v_velocity),
                           [uo.data[I, 1] for I in cells], [vo.data[I, 1] for I in cells], chi_normal(c.lons, c.lats);
                           ρ₀ = chi_ρ₀, C_D = chi_C_D)
        end
        push!(chi_dates["GLORYS"], date)
        foreach((c, stats) -> chi_push!("GLORYS", c.name, stats), chi_channels, results)
    catch error_
        error_ isa InterruptException && rethrow()
        @warn "GLORYS on $date: left out" exception = error_
    end
    length(chi_dates["GLORYS"]) % 10 == 0 && @info "GLORYS: $(length(chi_dates["GLORYS"])) days ($date)"
end

# Davis Strait's volume transport: the model's online daily means and GLORYS's stored transports
chi_davis_model = nothing
if isfile(transport_output_file)
    chi_davis_model = jldopen(transport_output_file) do f
        haskey(f["timeseries"], "davis_strait_volume") || return nothing
        iterations = filter(!=("serialized"), keys(f["timeseries/t"]))
        Dict(chi_date(Float64(f["timeseries/t/$k"])) => Float64(only(f["timeseries/davis_strait_volume/$k"]))
             for k in iterations if f["timeseries/t/$k"] > 0)
    end
end
chi_davis_glorys = read_glorys_transports(config, chi_from:Day(1):chi_to)

#####
##### Tables and figure
#####

chi_format(x, places) = isfinite(x) ? @sprintf("%.*f", places, x) : "–"
function chi_mean(source, channel, quantity, month)
    haskey(chi_series, (source, channel, quantity)) || return NaN
    found = [x for (d, x) in zip(chi_dates[source], chi_series[(source, channel, quantity)])
             if firstdayofmonth(d) == month && isfinite(x)]
    return isempty(found) ? NaN : sum(found) / length(found)
end
chi_months = sort(unique(firstdayofmonth.(chi_model_dates)))
chi_monthly(series_, month) = (found = [x for (d, x) in series_ if firstdayofmonth(d) == month && isfinite(x)];
                              isempty(found) ? NaN : sum(found) / length(found))

chi_table = IOBuffer()
println(chi_table, "# Sea ice in the channels: $experiment\n")
println(chi_table, "Model every $chi_every days from $(first(chi_model_dates)) to $(last(chi_model_dates)); GLORYS on ",
        "$(length(chi_dates["GLORYS"])) of those days. Monthly means, model / GLORYS. Velocities and stresses positive into ",
        "the Arctic (a positive ice stress opposes the outflow). Stress from daily means with C_D = $chi_C_D, ",
        "ρ₀ = $chi_ρ₀ kg/m³ for both. Ice speed over the cells with ℵ > $chi_threshold; stationary: the share of that ",
        "area with daily-mean ice speed below $(round(Int, 100chi_slow)) cm/s.\n")
for c in chi_channels
    println(chi_table, "## $(c.name), box $(c.box[1])°E, $(c.box[2])°N ($(length(chi_model_cells[c.name])) model cells)\n")
    println(chi_table, "| | ", join(Dates.format.(chi_months, "yyyy-mm"), " | "), " |")
    println(chi_table, "|---|", repeat("---|", length(chi_months)))
    for (q, label, unit, scale, places) in chi_quantities
        cells = [chi_format(scale * chi_mean("model", c.name, q, m), places) * " / " *
                 chi_format(scale * chi_mean("GLORYS", c.name, q, m), places) for m in chi_months]
        println(chi_table, "| $label", isempty(unit) ? "" : " ($unit)", " | ", join(cells, " | "), " |")
    end
    if c.name == "davis_strait"
        model_values  = isnothing(chi_davis_model) ? Pair{Date, Float64}[] : collect(chi_davis_model)
        glorys_values = isnothing(chi_davis_glorys) || !haskey(chi_davis_glorys.transports, "davis_strait_volume") ?
                        Pair{Date, Float64}[] : collect(zip(chi_davis_glorys.dates, chi_davis_glorys.transports["davis_strait_volume"]))
        cells = [chi_format(chi_monthly(model_values, m), 2) * " / " * chi_format(chi_monthly(glorys_values, m), 2)
                 for m in chi_months]
        println(chi_table, "| volume transport, every day (Sv) | ", join(cells, " | "), " |")
    end
    println(chi_table)
end

chi_name = "channel_ice_$(chi_from)_$(chi_to)"
chi_table_file = joinpath(output_dir, "$chi_name.md")
write(chi_table_file, take!(chi_table))
print(read(chi_table_file, String))
@info "Wrote $chi_table_file"

chi_figure = Figure(size = (1500, 1650))
Label(chi_figure[0, 1:3], "$experiment: sea ice in the channels, model (red) and GLORYS (black)")
chi_day(dates) = [Dates.value(d - Date(chi_start)) for d in dates]
chi_davis_axis = Axis(chi_figure[1, 1:3]; title = "Davis Strait volume transport (into the Arctic)", ylabel = "Sv")
if !isnothing(chi_davis_model)
    days_ = sort([d for d in keys(chi_davis_model) if chi_from ≤ d ≤ chi_to])
    lines!(chi_davis_axis, chi_day(days_), [chi_davis_model[d] for d in days_]; color = :red)
end
if !isnothing(chi_davis_glorys) && haskey(chi_davis_glorys.transports, "davis_strait_volume")
    lines!(chi_davis_axis, chi_day(chi_davis_glorys.dates), chi_davis_glorys.transports["davis_strait_volume"]; color = :black)
end
for (col, c) in enumerate(chi_channels), (row, (q, label, unit, scale, _)) in enumerate(chi_quantities)
    ax = Axis(chi_figure[row + 1, col]; title = row == 1 ? c.name : "", ylabel = col == 1 ? (isempty(unit) ? label : "$label ($unit)") : "",
              xlabel = row == length(chi_quantities) ? "days since $(Date(chi_start))" : "")
    q in ("ocean_velocity", "stress") && hlines!(ax, 0; color = :grey, linewidth = 0.5)
    for (source, color) in (("model", :red), ("GLORYS", :black))
        haskey(chi_series, (source, c.name, q)) && lines!(ax, chi_day(chi_dates[source]), scale .* chi_series[(source, c.name, q)]; color)
    end
end
chi_figure_file = joinpath(figure_dir, "$chi_name.png")
save(chi_figure_file, chi_figure)
@info "Wrote $chi_figure_file"
