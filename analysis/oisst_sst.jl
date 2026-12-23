# Sea-surface temperature over open water: the run and GLORYS against NOAA's OISST v2.1 (daily, 0.25°, AVHRR-only), by
# region. Tells whether the shelves' September heat (claude/sea-ice-investigation-plan.md, 18 Dec: Laptev/ESS 0–10 m
# holds +26 MJ/m² more than GLORYS by 1 October, ~8 days of cooling) is our model's error or GLORYS's: GLORYS assimilates
# satellite SST, so GLORYS ≈ OISST with ours warmer means our surface heat loss is too weak; ours ≈ OISST with GLORYS
# colder means GLORYS's cooling comes from its assimilation, not from physics we lack.
#
#   julia --project=. analysis/oisst_sst.jl [config.toml] [--every 2]
#
# For every `every`-th day of the run (default 2; counted from its first day): on the model's cells, where all three are
# free of ice (model ℵ, GLORYS siconc and OISST ice below extent_threshold, 0.15) and have a value:
#   model    the daily mean temperature of the model's top cell
#   GLORYS   its daily mean thetao at its top level (0.5 m), nearest point
#   OISST    its daily SST (a ~0.5 m bulk temperature), nearest point
# Area-weighted means by region. OISST under and near ice is a proxy from the ice concentration and north of ~70°N has
# few in-situ data; only open water is compared. OISST files (~1.6 MB a day) are downloaded from NOAA NCEI into
# <validation_dir>/OISST/raw. GLORYS's 3-D temperature is read whole for each day (as analysis/glorys_surface_heat.jl;
# the days are on disk if that ran): ~1 GB of memory, the slow part.
#
# Writes oisst_sst_<set>.md (figure folder): per region, ten-day means of open-water area, the three SSTs and
# model − OISST, GLORYS − OISST (°C); and oisst_sst_<set>.csv (diagnostics folder): every region and day. CPU.

include("../config.jl")
include("../validation_config.jl")
include("../domain.jl")
include("../diagnostics/ocean_content.jl")
include("../diagnostics/ts_profiles.jl")
include("../diagnostics/sea_ice.jl")
include("../diagnostics/sea_ice_transport.jl")
include("../diagnostics/sea_ice_drift_split.jl")
include("../diagnostics/surface_heat.jl")
include("../validation/glorys.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode, inactive_node
using NumericalEarth.DataWrangling: Downloads, NCDatasets
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")
config["output"]["average_hours"] == 24 || error("oisst_sst.jl expects daily averages")

const oisst_url = "https://www.ncei.noaa.gov/data/sea-surface-temperature-optimum-interpolation/v2.1/access/avhrr"
oisst_every = parse(Int, something(command_line_option("every"), "2"))
oisst_threshold = sea_ice_settings(validation).extent_threshold
oisst_region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))

# ## The model's grid, cells and days

oisst_T = FieldTimeSeries(ocean_output_file, "T"; backend = OnDisk())
oisst_grid = oisst_T.grid
oisst_Nx, oisst_Ny, oisst_Nz = size(oisst_grid)
oisst_ccc = (Center(), Center(), Center())
oisst_λ = [λnode(i, j, oisst_Nz, oisst_grid, oisst_ccc...) for i in 1:oisst_Nx, j in 1:oisst_Ny]
oisst_φ = [φnode(i, j, oisst_Nz, oisst_grid, oisst_ccc...) for i in 1:oisst_Nx, j in 1:oisst_Ny]
oisst_wet = [!inactive_node(i, j, oisst_Nz, oisst_grid, oisst_ccc...) for i in 1:oisst_Nx, j in 1:oisst_Ny]
oisst_area = cell_areas(oisst_grid)
oisst_sets = [region_masks(oisst_grid; set) for set in region_set_names(validation)]

oisst_start = DateTime(config["time"]["start_date"])
day_of(t) = Date(oisst_start + Millisecond(round(Int, 1000 * t)) - Day(1))   # an average's day (its window's start)
oisst_T_of_day = Dict(day_of(t) => n for (n, t) in enumerate(oisst_T.times) if t > 0)
oisst_ice_keys, oisst_ice_times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
oisst_ice_of_day = Dict(day_of(t) => oisst_ice_keys[n] for (n, t) in enumerate(oisst_ice_times) if t > 0)
oisst_all_days = sort(collect(intersect(keys(oisst_T_of_day), keys(oisst_ice_of_day))))
oisst_days = oisst_all_days[1:oisst_every:end]
@info "OISST comparison: $(length(oisst_days)) days, $(first(oisst_days)) to $(last(oisst_days)), every $oisst_every"

# ## Nearest points on regular longitude–latitude grids (OISST 0.25°, GLORYS 1/12°), once per dataset

function oisst_nearest_indices(lon, lat)
    Δλ, Δφ = lon[2] - lon[1], lat[2] - lat[1]
    (all(x -> isapprox(x, Δλ; rtol = 1e-3), diff(lon)) && all(x -> isapprox(x, Δφ; rtol = 1e-3), diff(lat))) ||
        error("Grid not regular: the nearest-point lookup assumes it")
    periodic = isapprox(length(lon) * Δλ, 360; atol = Δλ / 2)
    is = [periodic ? mod(round(Int, mod(λ - lon[1], 360) / Δλ), length(lon)) + 1 :
                     clamp(round(Int, (mod(λ - lon[1] + 180, 360) - 180) / Δλ) + 1, 1, length(lon)) for λ in oisst_λ]
    js = [clamp(round(Int, (φ - lat[1]) / Δφ) + 1, 1, length(lat)) for φ in oisst_φ]
    return is, js
end
oisst_maps = Dict{String, Any}()
function at_cells(label, lon, lat, data)
    haskey(oisst_maps, label) || (oisst_maps[label] = oisst_nearest_indices(lon, lat))
    is, js = oisst_maps[label]
    return [data[is[c], js[c]] for c in CartesianIndices(is)]
end

# ## OISST: one file a day

function oisst_file(day)
    dir = mkpath(joinpath(validation_dir, "OISST", "raw"))
    name = "oisst-avhrr-v02r01.$(Dates.format(day, "yyyymmdd")).nc"
    file = joinpath(dir, name)
    isfile(file) && return file
    url = "$oisst_url/$(Dates.format(day, "yyyymm"))/$name"
    for attempt in 1:3
        try
            Downloads.download(url, file * ".download")
            mv(file * ".download", file; force = true)
            return file
        catch err
            attempt == 3 && rethrow()
            @warn "OISST: $url failed ($(sprint(showerror, err))); attempt $(attempt + 1) of 3 in 30 s"
            sleep(30)
        end
    end
end

function oisst_read(day)
    NCDatasets.Dataset(oisst_file(day)) do ds
        lon, lat = Float64.(ds["lon"][:]), Float64.(ds["lat"][:])
        two_d(name) = (v = ds[name]; Float64.(coalesce.(ndims(v) == 4 ? v[:, :, 1, 1] : v[:, :], NaN)))
        sst, ice = two_d("sst"), two_d("ice")
        ice = ifelse.(isfinite.(sst) .& .!isfinite.(ice), 0.0, ice)   # no ice value over open ocean: no ice
        return (; lon, lat, sst, ice)
    end
end

# ## Every day

oisst_rows = NamedTuple[]
jldopen(sea_ice_output_file) do file
    for day in oisst_days
        ℵ = saved_centres(file["timeseries/ℵ/$(oisst_ice_of_day[day])"], oisst_Nx, oisst_Ny)
        model = Float64.(Array(interior(oisst_T[oisst_T_of_day[day]], :, :, oisst_Nz)))
        o = oisst_read(day)
        oisst_sst = at_cells("oisst", o.lon, o.lat, o.sst)
        oisst_ice = at_cells("oisst", o.lon, o.lat, o.ice)
        gT = read_glorys(:temperature, GLORYSDaily(), oisst_region; date = day)
        gℵ = read_glorys(:sea_ice_concentration, GLORYSDaily(), oisst_region; date = day)
        glorys_sst = at_cells("glorys", gT.lon, gT.lat, view(gT.data, :, :, 1))   # top level, from the surface down
        glorys_ice = at_cells("glorys", gℵ.lon, gℵ.lat, coalesce.(gℵ.data, NaN))
        open_water = oisst_wet .& isfinite.(ℵ) .& (ℵ .< oisst_threshold) .& isfinite.(model) .&
                     isfinite.(oisst_sst) .& (oisst_ice .< oisst_threshold) .&
                     isfinite.(glorys_sst) .& (.!isfinite.(glorys_ice) .| (glorys_ice .< oisst_threshold))
        for regions in oisst_sets, (r, code) in enumerate(regions.codes)
            cells = regions.masks[code] .& open_water
            a = oisst_area[cells]
            A = sum(a; init = 0.0)
            mean_of(x) = A > 0 ? sum(a .* x[cells]) / A : NaN
            push!(oisst_rows, (; set = regions.set, code, name = regions.names[r], day, area = A,
                                 model = mean_of(model), glorys = mean_of(glorys_sst), oisst = mean_of(oisst_sst)))
        end
        @info "OISST comparison: $day"
    end
end

# ## Files and tables

for regions in oisst_sets
    rows = filter(r -> r.set == regions.set, oisst_rows)
    open(joinpath(run_diagnostics_dir, "oisst_sst_$(lowercase(regions.set)).csv"), "w") do io
        println(io, "code,day,open_water_area_km2,model,glorys,oisst")
        for r in rows
            @printf(io, "%s,%s,%.0f,%.3f,%.3f,%.3f\n", r.code, r.day, r.area / 1e6, r.model, r.glorys, r.oisst)
        end
    end
    io = IOBuffer()
    println(io, "# Open-water SST against OISST v2.1: $experiment, $(regions.set) regions\n")
    println(io, "Every $oisst_every days from $(first(oisst_days)) to $(last(oisst_days)), ten-day means. Cells free of ice ",
            "(< $oisst_threshold) in the model, GLORYS and OISST. Model top cell, GLORYS top level, OISST SST (nearest ",
            "points); area-weighted, °C. Area: mean open-water area compared, 10³ km².\n")
    println(io, "| Region | Days | Area | Model | GLORYS | OISST | Model − OISST | GLORYS − OISST |")
    println(io, "|---|---|---|---|---|---|---|---|")
    periods = [(Date(y, m, d1), Date(y, m, d2)) for (y, m) in unique((year(d), month(d)) for d in oisst_days)
               for (d1, d2) in ((1, 10), (11, 20), (21, daysinmonth(Date(y, m))))]
    for code in regions.codes
        for (from, to) in periods
            group = filter(r -> r.code == code && from ≤ r.day ≤ to && r.area > 0, rows)
            isempty(group) && continue
            m(q) = sum(getfield(r, q) for r in group) / length(group)
            @printf(io, "| %s | %s–%s | %.0f | %.2f | %.2f | %.2f | %+.2f | %+.2f |\n", code, Dates.format(from, "d u"),
                    Dates.format(to, "d u"), m(:area) / 1e9, m(:model), m(:glorys), m(:oisst), m(:model) - m(:oisst),
                    m(:glorys) - m(:oisst))
        end
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "oisst_sst_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
