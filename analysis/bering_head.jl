# The sea-level difference across Bering Strait (northern Bering Sea minus southern Chukchi Sea), model against GLORYS:
# the head that drives the Bering inflow. With the transports (tsubouchi_comparison.md), it tells friction from forcing:
# a weaker inflow with a larger head than GLORYS's means too much resistance in or around the strait (bottom drag,
# narrow passage); a weaker inflow with a smaller head means too little forcing (the Pacific open boundary, the Bering
# Sea's own circulation).
#
#   julia --project=. analysis/bering_head.jl config.toml [--from yyyy-mm-dd] [--to yyyy-mm-dd] [--output-dir run folder]
#
# Default period: the whole run. Each day: the area-weighted mean sea level over the wet cells of two boxes, the
# model's daily average η and GLORYS's daily zos, and their difference (Bering − Chukchi, cm). Offsets that are the same
# at both ends (the reference level, a domain-wide change) cancel in the difference. With air pressure on and no
# inverse barometer, the model's η holds the ocean's response to pressure that GLORYS's zos does not (run with the
# inverse barometer or without pressure for a like-for-like head).
#
# Writes bering_head_<from>_<to>.md (by month and over the period: mean head model / GLORYS, daily correlation) and
# .jld2 to `output_dir`, and bering_head_<from>_<to>.png to `figure_dir`. Stops if GLORYS's free-surface files are
# missing (analysis/download_glorys.jl --variables free_surface).

include("../config.jl")
include("../validation_config.jl")   # command_line_option, data_dir
include("../domain.jl")              # φ_south
include("../validation/glorys.jl")   # read_glorys, glorys_domain_region
using Oceananigans.Grids: λnode, φnode   # not exported by Oceananigans

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Operators: Azᶜᶜᶜ
using CairoMakie, Dates, JLD2, Printf, Statistics

# Boxes on the two sides of the strait (shallow shelf, ~40–60 m): northern Bering Sea (Chirikov Basin, north of St
# Lawrence Island) and southern Chukchi Sea
const bh_boxes = (bering  = (longitude = (-172.0, -167.5), latitude = (63.8, 65.4)),
                  chukchi = (longitude = (-170.5, -165.5), latitude = (66.8, 68.3)))
bh_inside(box, λ, φ) = box.longitude[1] ≤ λ ≤ box.longitude[2] && box.latitude[1] ≤ φ ≤ box.latitude[2]

bh_start = DateTime(config["time"]["start_date"])
bh_saved = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk())
bh_grid  = bh_saved.grid
bh_window = Millisecond(round(Int, config["output"]["average_hours"] * 3600_000))
bh_date(t) = Date(bh_start + Millisecond(round(Int, 1000 * t)) - bh_window)
bh_all = [(n, bh_date(bh_saved.times[n])) for n in findall(>(0), bh_saved.times)]
bh_from = Date(command_line_option("from", string(first(bh_all)[2])))
bh_to   = Date(command_line_option("to", string(last(bh_all)[2])))
bh_days = filter(d -> bh_from ≤ d[2] ≤ bh_to, bh_all)
isempty(bh_days) && error("No daily average of $experiment between $bh_from and $bh_to")
bh_from, bh_to = first(bh_days)[2], last(bh_days)[2]

bh_glorys_file(day) = metadata_path(Metadatum(:free_surface; dataset = GLORYSDaily(), date = DateTime(day),
                                              region = glorys_domain_region(), dir = glorys_dir))
bh_missing = [day for (_, day) in bh_days if !isfile(bh_glorys_file(day))]
isempty(bh_missing) || error("$(length(bh_missing)) GLORYS free-surface files missing for $bh_from to $bh_to (first: " *
                             "$(first(bh_missing))): run analysis/download_glorys.jl --from $bh_from --to $bh_to " *
                             "--variables free_surface first")

# The model's cells in each box: wet, with their areas
bh_Nx, bh_Ny, _ = size(bh_grid)
bh_underlying = bh_grid.underlying_grid
# Cell centres by λnode/φnode, not λnodes/φnodes: on an OrthogonalSphericalShellGrid the coordinate arrays carry
# two more halo points than the grid's halo, so λnodes(grid, Center(), Center(), Center()) returns cell (i-2, j-2)'s
# coordinates at (i, j) (Oceananigans, found 8 Dec 2026 with bathymetry_gridding.jl). λnode(i, j, k, ...) indexes
# the arrays correctly, as the model, the regridding and transports.jl's section_faces do.
bh_λ = [λnode(i, j, 1, bh_underlying, Center(), Center(), Center()) for i in 1:size(bh_underlying, 1), j in 1:size(bh_underlying, 2)]
bh_φ = [φnode(i, j, 1, bh_underlying, Center(), Center(), Center()) for i in 1:size(bh_underlying, 1), j in 1:size(bh_underlying, 2)]
if ndims(bh_λ) == 1
    bh_λ, bh_φ = [bh_λ[i] for i in 1:bh_Nx, j in 1:bh_Ny], [bh_φ[j] for i in 1:bh_Nx, j in 1:bh_Ny]
end
bh_λ = mod.(bh_λ .+ 180, 360) .- 180
bh_H = max.(-Array(bh_grid.immersed_boundary.bottom_height[1:bh_Nx, 1:bh_Ny, 1]), 0.0)
bh_model_cells = map(bh_boxes) do box
    cells = [I for I in CartesianIndices(bh_H) if bh_H[I] > 0 && bh_inside(box, bh_λ[I], bh_φ[I])]
    isempty(cells) && error("No wet model cell in the box $box")
    (; cells, area = [Azᶜᶜᶜ(I[1], I[2], 1, bh_underlying) for I in cells])
end
@info "Model cells: Bering Sea box $(length(bh_model_cells.bering.cells)), Chukchi Sea box $(length(bh_model_cells.chukchi.cells))"

bh_mean(η, c) = sum(η[I] * a for (I, a) in zip(c.cells, c.area)) / sum(c.area)

# GLORYS: one small region around the strait, read from the domain-wide files
bh_region = BoundingBox(longitude = (-175, -163), latitude = (63, 69))

bh_model  = (bering = Float64[], chukchi = Float64[])
bh_glorys = (bering = Float64[], chukchi = Float64[])
bh_glorys_cells = nothing
for (d, (n, date)) in enumerate(bh_days)
    η = Array(interior(bh_saved[n]))[:, :, 1]
    push!(bh_model.bering, bh_mean(η, bh_model_cells.bering)); push!(bh_model.chukchi, bh_mean(η, bh_model_cells.chukchi))

    g = read_glorys(:free_surface, GLORYSDaily(), bh_region; date = DateTime(date))
    zos = ndims(g.data) == 3 ? g.data[:, :, 1] : g.data
    if isnothing(bh_glorys_cells)
        global bh_glorys_cells = map(bh_boxes) do box
            cells = [CartesianIndex(i, j) for i in eachindex(g.lon), j in eachindex(g.lat)
                     if bh_inside(box, g.lon[i], g.lat[j]) && isfinite(zos[i, j])]
            isempty(cells) && error("No GLORYS ocean point in the box $box")
            (; cells, area = [cosd(g.lat[I[2]]) for I in cells])
        end
    end
    push!(bh_glorys.bering, bh_mean(zos, bh_glorys_cells.bering)); push!(bh_glorys.chukchi, bh_mean(zos, bh_glorys_cells.chukchi))
    d % 30 == 0 && @info @sprintf("Read %d / %d days (%s)", d, length(bh_days), date)
end

bh_dates = last.(bh_days)
bh_head_model  = 100 .* (bh_model.bering .- bh_model.chukchi)     # cm
bh_head_glorys = 100 .* (bh_glorys.bering .- bh_glorys.chukchi)

bh_name = "bering_head_$(bh_from)_$(bh_to)"
bh_report = IOBuffer()
println(bh_report, "# Sea-level difference across Bering Strait: $experiment against GLORYS\n")
println(bh_report, "Northern Bering Sea ($(bh_boxes.bering.longitude[1])° to $(bh_boxes.bering.longitude[2])°E, ",
        "$(bh_boxes.bering.latitude[1])–$(bh_boxes.bering.latitude[2])°N) minus southern Chukchi Sea ",
        "($(bh_boxes.chukchi.longitude[1])° to $(bh_boxes.chukchi.longitude[2])°E, ",
        "$(bh_boxes.chukchi.latitude[1])–$(bh_boxes.chukchi.latitude[2])°N), area-weighted means over wet cells, cm. ",
        "Model: daily averages of η; GLORYS: daily zos. $(length(bh_days)) days from $bh_from to $bh_to. ",
        "Daily correlation of the two heads: $(@sprintf("%.2f", cor(bh_head_model, bh_head_glorys))).\n")
println(bh_report, "| Month | days | head model (cm) | head GLORYS (cm) | model − GLORYS |")
println(bh_report, "|---|---|---|---|---|")
for month in unique(firstdayofmonth.(bh_dates))
    in_month = firstdayofmonth.(bh_dates) .== month
    m, g = mean(bh_head_model[in_month]), mean(bh_head_glorys[in_month])
    println(bh_report, @sprintf("| %s | %d | %.1f | %.1f | %+.1f |", Dates.format(month, "yyyy-mm"), count(in_month), m, g, m - g))
end
println(bh_report, @sprintf("| all | %d | %.1f | %.1f | %+.1f |", length(bh_days), mean(bh_head_model), mean(bh_head_glorys),
                            mean(bh_head_model) - mean(bh_head_glorys)))
bh_report_file = joinpath(output_dir, "$bh_name.md")
write(bh_report_file, take!(bh_report))
print(read(bh_report_file, String))

jldopen(joinpath(output_dir, "$bh_name.jld2"), "w") do file
    file["experiment"] = experiment
    file["dates"] = string.(bh_dates)
    file["boxes"] = Dict(string(k) => (longitude = collect(v.longitude), latitude = collect(v.latitude)) for (k, v) in pairs(bh_boxes))
    file["model/bering"], file["model/chukchi"] = bh_model.bering, bh_model.chukchi
    file["glorys/bering"], file["glorys/chukchi"] = bh_glorys.bering, bh_glorys.chukchi
end

# Daily heads: model solid with circles, GLORYS dashed with squares (colour and line style both differ)
bh_figure = Figure(size = (1200, 450))
bh_ax = Axis(bh_figure[1, 1]; title = "$experiment: sea level, northern Bering Sea minus southern Chukchi Sea",
             ylabel = "head (cm)", xlabel = "date")
bh_x = Dates.value.(bh_dates .- first(bh_dates))
bh_every = max(1, length(bh_x) ÷ 40)
scatterlines!(bh_ax, bh_x, bh_head_model; color = :firebrick, marker = :circle, markersize = 4, label = "model")
lines!(bh_ax, bh_x, bh_head_glorys; color = :black, linestyle = :dash, label = "GLORYS")
scatter!(bh_ax, bh_x[1:bh_every:end], bh_head_glorys[1:bh_every:end]; color = :black, marker = :rect, markersize = 6)
bh_ax.xticks = (bh_x[1:max(1, length(bh_x) ÷ 8):end], string.(bh_dates[1:max(1, length(bh_x) ÷ 8):end]))
axislegend(bh_ax; position = :lt)
bh_figure_file = joinpath(figure_dir, "$bh_name.png")
save(bh_figure_file, bh_figure)
@info "Wrote $bh_report_file, $(joinpath(output_dir, "$bh_name.jld2")) and $bh_figure_file"
