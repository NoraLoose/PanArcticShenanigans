# Day 0 on GLORYS's own grid: with GLORYS's grid and GLORYS's sea floor, does the model's initialization give GLORYS?
#
# On GLORYS's 1/12° cells with its levels and its sea floor (glorys_grid of validation/glorys.jl, the grid GLORYS's
# contents are computed on), for each PAN region inside the model domain and for the Eurasian Basin north of 85°N:
#   1. geometry: the ocean volume of the grid alone (wet cells, the bottom cell cut at deptho), and Σ A·deptho;
#   2. GLORYS: the volume the contents count on GLORYS's own T, S of the day (diagnostics/ocean_content.jl stops a
#      column at the first cell where T or S is NaN), as in the GLORYS contents of plotting/ocean_content.jl;
#   3. model start: T, S set as NumericalEarth's nested_ocean_model starts the ocean (GLORYS's daily means as a
#      FieldTimeSeries on NumericalEarth's native GLORYS grid, inpainted, sampled at 00:00 of the day), and their contents.
# Cell by cell: T, S of 3 against GLORYS's in the wet cells where GLORYS has values; the wet cells where GLORYS has
# none; the cells where GLORYS has values but its sea floor makes land. And whether NumericalEarth's native grid for
# GLORYS has the file's longitudes, latitudes and depths.
#
# What to expect if the initialization is right: 3 equals GLORYS wherever GLORYS has values (at 00:00 the daily-mean
# series is halfway between the day before and the day, so compare with their mean), and 3's volume equals 1's.
# 1 − 2 is what the GLORYS contents leave out (water the model has and GLORYS's contents do not count).
#
# CPU only, no config file. In a REPL in the clone's top folder:
#   empty!(ARGS); append!(ARGS, ["--date", "2004-09-01"])
#   @eval module Day0SameGrid1; include("analysis/day0_same_grid.jl"); end
# Prints a table; also written to <validation_dir>/GLORYS/day0_same_grid/<date>.csv. Reads GLORYS over 43–90°N
# (the box of the GLORYS contents); downloads the day before if it is not there yet.

include("../validation_config.jl")   # validation, validation_dir, command_line_option, content_settings

using Dates, Printf

include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../validation/glorys.jl")

using Oceananigans
using Oceananigans.Grids: inactive_node
using Oceananigans.Operators: Azᶜᶜᶜ, Δzᶜᶜᶜ
using Oceananigans.OutputReaders: Clamp
using NumericalEarth.DataWrangling: Metadata, bracketing_dates
using NumericalEarth.NestedModels: sample_parent!, boundary_location

day0_date     = DateTime(Date(command_line_option("date", "2004-09-01")))
day0_before   = day0_date - Day(1)
day0_settings = content_settings(validation)
day0_region   = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
day0_dataset  = GLORYSDaily()

# ## GLORYS's grid and regions, as for its contents

day0_grid, day0_levels, day0_depths = glorys_grid(day0_region, day0_date)
day0_Nx, day0_Ny, day0_Nz = size(day0_grid)
day0_within = within_model_domain(day0_grid)
day0_pan    = region_masks(day0_grid; set = "PAN", within = day0_within)
day0_φ      = [φnode(i, j, 1, day0_grid, Center(), Center(), Center()) for i in 1:day0_Nx, j in 1:day0_Ny]
day0_north  = (set = "EUBA85", codes = ["EUBA85"], names = ["Eurasian Basin north of 85°N"],
               masks = Dict("EUBA85" => day0_pan.masks["EUBA"] .& (day0_φ .> 85)))
day0_deptho = max.(-Array(day0_grid.immersed_boundary.bottom_height[1:day0_Nx, 1:day0_Ny, 1]), 0.0)
@info @sprintf("GLORYS's grid: %d × %d × %d, levels down to %.0f m", day0_Nx, day0_Ny, day0_Nz, maximum(day0_depths))

# ## GLORYS's own T, S: the day, and the day before

day0_raw(name, date) = glorys_level_data(name, day0_region, day0_levels, date)
day0_T₁, day0_S₁ = day0_raw(:temperature, day0_date),   day0_raw(:salinity, day0_date)
day0_T₀, day0_S₀ = day0_raw(:temperature, day0_before), day0_raw(:salinity, day0_before)

# ## T, S as the model starts: nested_ocean_model's PrescribedOcean snapshot (DataWrangling/prescribed_ocean.jl), then
# set_from_parent! (NestedModels/nested_ocean_model.jl), here for T and S only

day0_native_dates = bracketing_dates(day0_dataset, :temperature, [day0_date])
day0_series(name) = FieldTimeSeries(Metadata(name; dataset = day0_dataset, dates = day0_native_dates,
                                             region = day0_region, dir = glorys_dir), CPU();
                                    time_indices_in_memory = 2, time_indexing = Clamp(), start_time = day0_date)
day0_T_series = day0_series(:temperature)
day0_S_series = day0_series(:salinity)
@info "Model start: GLORYS daily means of $(join(string.(Date.(day0_native_dates)), ", ")) at times (s) " *
      "$(day0_T_series.times), sampled at 0"

day0_Tᵢ, day0_Sᵢ = CenterField(day0_grid), CenterField(day0_grid)
sample_parent!(day0_Tᵢ, boundary_location(:T), day0_T_series, 0.0)
sample_parent!(day0_Sᵢ, boundary_location(:S), day0_S_series, 0.0)

# ## NumericalEarth's native GLORYS grid against the file's coordinates

function day0_offset(name, ne, file)
    if length(ne) == length(file)
        @info @sprintf("%-9s NumericalEarth's native grid vs the file: %d nodes, max |Δ| = %.3g", name, length(ne),
                       maximum(abs.(ne .- file)))
    else
        @warn @sprintf("%-9s NumericalEarth's native grid has %d nodes, the file %d: first %.4f vs %.4f, last %.4f vs %.4f",
                       name, length(ne), length(file), first(ne), first(file), last(ne), last(file))
    end
end

let native = day0_T_series.grid, file = read_glorys(:temperature, day0_dataset, day0_region; date = day0_date)
    day0_offset("longitude", Array(λnodes(native, Center())), file.lon)
    day0_offset("latitude",  Array(φnodes(native, Center())), file.lat)
    day0_offset("depth",     -Array(znodes(native, Center())), reverse(file.depth))
end

# ## Per region: geometry and cells

function day0_geometry(grid, mask, deptho)
    Nx, Ny, Nz = size(grid)
    ccc = (Center(), Center(), Center())
    area, volume, floor_volume = 0.0, 0.0, 0.0
    for j in 1:Ny, i in 1:Nx
        mask[i, j] || continue
        A = Azᶜᶜᶜ(i, j, 1, grid)
        area += A
        floor_volume += A * deptho[i, j]
        for k in 1:Nz
            inactive_node(i, j, k, grid, ccc...) || (volume += A * Δzᶜᶜᶜ(i, j, k, grid))
        end
    end
    return (; area, volume, floor_volume)
end

# Wet cells where GLORYS has no T or S (and their volume), cells where it has values but the grid is land, and the
# largest differences of the model's start from GLORYS (mean of the two days, and the day itself) where GLORYS has values
function day0_cells(grid, mask, Tᵢ, Sᵢ, T₀, S₀, T₁, S₁)
    Nx, Ny, Nz = size(grid)
    ccc = (Center(), Center(), Center())
    wet_nan, wet_nan_volume, dry_valued, compared = 0, 0.0, 0, 0
    ΔT_mean, ΔS_mean, ΔT_day, ΔS_day = 0.0, 0.0, 0.0, 0.0
    for j in 1:Ny, i in 1:Nx
        mask[i, j] || continue
        A = Azᶜᶜᶜ(i, j, 1, grid)
        for k in 1:Nz
            valued = isfinite(T₁[i, j, k]) && isfinite(S₁[i, j, k])
            if inactive_node(i, j, k, grid, ccc...)
                valued && (dry_valued += 1)
            elseif !valued
                wet_nan += 1
                wet_nan_volume += A * Δzᶜᶜᶜ(i, j, k, grid)
            elseif isfinite(T₀[i, j, k]) && isfinite(S₀[i, j, k])
                compared += 1
                ΔT_mean = max(ΔT_mean, abs(Tᵢ[i, j, k] - (T₀[i, j, k] + T₁[i, j, k]) / 2))
                ΔS_mean = max(ΔS_mean, abs(Sᵢ[i, j, k] - (S₀[i, j, k] + S₁[i, j, k]) / 2))
                ΔT_day  = max(ΔT_day,  abs(Tᵢ[i, j, k] - T₁[i, j, k]))
                ΔS_day  = max(ΔS_day,  abs(Sᵢ[i, j, k] - S₁[i, j, k]))
            end
        end
    end
    return (; wet_nan, wet_nan_volume, dry_valued, compared, ΔT_mean, ΔS_mean, ΔT_day, ΔS_day)
end

# Volume and freshwater of the whole column from the contents (as plotting/ocean_content.jl): freshwater + 1000 salt / (ρ₀ S_ref)
function day0_contents(grid, T, S, regions, settings)
    c = ocean_content(grid, T, S, regions; settings...)
    B = length(settings.depth_bounds)
    ρ₀, S_ref = default_reference_density, settings.reference_salinity
    volume = [c.freshwater[B, r] + 1000 * c.salt[B, r] / (ρ₀ * S_ref) for r in eachindex(regions.codes)]
    return (; volume, freshwater = c.freshwater[B, :])
end

day0_T₁_field, day0_S₁_field = CenterField(day0_grid), CenterField(day0_grid)
set!(day0_T₁_field, day0_T₁)
set!(day0_S₁_field, day0_S₁)
day0_Ti, day0_Si = Array(interior(day0_Tᵢ)), Array(interior(day0_Sᵢ))

day0_header = ["region", "area_m2", "depth_deptho", "depth_grid", "depth_glorys_contents", "depth_start_contents",
               "left_out_m", "wet_nan_cells", "wet_nan_m", "dry_valued_cells", "fw_glorys_m", "fw_start_m",
               "cells_compared", "maxdT_vs_mean", "maxdS_vs_mean", "maxdT_vs_day", "maxdS_vs_day"]
day0_rows = []
for regions in (day0_pan, day0_north)
    glorys = day0_contents(day0_grid, day0_T₁_field, day0_S₁_field, regions, day0_settings)
    start  = day0_contents(day0_grid, day0_Tᵢ, day0_Sᵢ, regions, day0_settings)
    for (r, code) in enumerate(regions.codes)
        mask  = regions.masks[code]
        g     = day0_geometry(day0_grid, mask, day0_deptho)
        cells = day0_cells(day0_grid, mask, day0_Ti, day0_Si, day0_T₀, day0_S₀, day0_T₁, day0_S₁)
        A = g.area
        A > 0 || continue
        push!(day0_rows, (code, A, g.floor_volume / A, g.volume / A, glorys.volume[r] / A, start.volume[r] / A,
                          (g.volume - glorys.volume[r]) / A, cells.wet_nan, cells.wet_nan_volume / A, cells.dry_valued,
                          glorys.freshwater[r] / A, start.freshwater[r] / A, cells.compared,
                          cells.ΔT_mean, cells.ΔS_mean, cells.ΔT_day, cells.ΔS_day))
    end
end

println()
println("Day 0 on GLORYS's grid, $(Date(day0_date)): mean depths (m) = volume / area; left out = grid − GLORYS contents;")
println("wet NaN = wet cells without GLORYS T/S (count, m per area); start = T, S as the model starts; ΔT, ΔS = largest")
println("|start − GLORYS| where GLORYS has values, against the mean of the two days and against the day")
@printf("%-7s %8s %8s %8s %8s %8s %7s %9s %6s %7s %7s %7s %9s %9s %9s %9s\n", "region", "deptho", "grid", "GLORYS",
        "start", "left", "wetNaN", "wetNaN m", "dryVal", "FW Gl", "FW st", "ΔT mean", "ΔS mean", "ΔT day", "ΔS day", "compared")
for row in day0_rows
    @printf("%-7s %8.1f %8.1f %8.1f %8.1f %8.1f %7d %9.2f %6d %7.2f %7.2f %7.3g %9.3g %9.3g %9.3g %9d\n",
            row[1], row[3], row[4], row[5], row[6], row[7], row[8], row[9], row[10], row[11], row[12],
            row[14], row[15], row[16], row[17], row[13])
end

day0_folder = joinpath(validation_dir, "GLORYS", "day0_same_grid")
mkpath(day0_folder)
day0_csv = joinpath(day0_folder, "$(Date(day0_date)).csv")
open(day0_csv, "w") do io
    println(io, join(day0_header, ","))
    for row in day0_rows
        println(io, join(string.(row), ","))
    end
end
@info "Written $day0_csv"
