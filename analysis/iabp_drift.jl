# Ice drift from the IABP drifting buoys against the run's and GLORYS's, by region: an independent check of the ice
# speed (claude/sea-ice-investigation-plan.md, 18 Dec: is the remaining ~30 % of our speed excess over GLORYS our error
# or GLORYS's?).
#
#   julia --project=. analysis/iabp_drift.jl [config.toml]
#
# Buoys: IABP's 3-hourly product up to 2016 (one CSV per buoy; iabp_3hourly_files), Level 1 after
# (https://iabp.apl.uw.edu/LEVEL1_BASIC_Download.html, one file per year); downloaded once into
# <validation_dir>/IABP/raw. For every buoy and every day
# of the run: the displacement between its positions closest to 00:00 of that day and of the next (each within 3 h),
# divided by the time between them: the buoy's mean drift over the day (great circle, small steps), placed at the
# midpoint. This is what the daily means of the ice velocity hold, so the speeds compare like for like:
#   model    |daily mean of uᵢ, vᵢ| at the model cell nearest the midpoint (cell centres; the speed does not depend on
#            the grid's directions)
#   GLORYS   |daily mean of usi, vsi| at its nearest point (its daily files over the domain-wide box, as the drift split)
# Kept: buoy-days with ice in both models there (ℵ and siconc > extent_threshold), a buoy speed below 1.5 m/s (a bad
# position otherwise) and a buoy that moved (more than ~10 m over the day: a repeated position otherwise). Each buoy-day is counted in the PAN region of its model cell.
#
# Writes iabp_drift_<set>.md (figure folder): per region, the number of buoy-days and buoys, mean speeds (cm/s) of the
# buoys, the model and GLORYS, and model / buoys, GLORYS / buoys; and iabp_drift_pairs.csv (diagnostics folder): every
# kept buoy-day. CPU.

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
using Oceananigans.Grids: λnode, φnode
using NumericalEarth.DataWrangling: Downloads
using Dates, JLD2, Printf

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")

const iabp_earth_radius = 6.371e6
const iabp_max_speed = 1.5            # m/s
const iabp_max_offset = Hour(3)       # the position used for 00:00 must be this close to it
const iabp_still_degrees = 1e-4      # ~10 m: a buoy that moves less over a day holds a repeated position
iabp_still = Ref(0)

# ## The buoys' positions (Level 1, one file per year)

function iabp_year_file(year)
    dir = mkpath(joinpath(validation_dir, "IABP", "raw"))
    file = joinpath(dir, "iabp_level1_$year.csv")
    isfile(file) && return file
    url = "https://iabp.apl.uw.edu/downloadL1?year=$year&requesttype=yeardump"
    download_path = file * ".download"
    for attempt in 1:3
        try
            Downloads.download(url, download_path)
            break
        catch err
            attempt == 3 && rethrow()
            @warn "IABP download failed (attempt $attempt), retrying in 30 s" err
            sleep(30)
        end
    end
    magic = open(f -> read(f, 2), download_path)
    if magic == UInt8['P', 'K']   # a zip archive: take the CSV inside
        unzip_dir = mkpath(file * ".unzipped")
        run(`unzip -o -q $download_path -d $unzip_dir`)
        csvs = filter(endswith(".csv"), readdir(unzip_dir; join = true))
        length(csvs) == 1 || error("The IABP archive for $year holds $(length(csvs)) CSV files: $(readdir(unzip_dir))")
        mv(only(csvs), file)
        rm(download_path)
    else
        mv(download_path, file)
    end
    @info "IABP Level 1 $year: $file ($(round(filesize(file) / 1e6; digits = 1)) MB)"
    return file
end

# The IABP 3-hourly product (positions at 00, 03, …, 21 UTC, one CSV per buoy and year, 1979–2016;
# https://iabp.apl.uw.edu/Data_Products/BUOY_DATA/3HOURLY_DATA/<year>/; columns BuoyID, Year, Hour, DOY, Lat, Lon, …):
# far more buoys than Level 1 for the early years (2005: 58 files vs 3 buoys in Level 1, 18 Dec). Downloaded once into
# <validation_dir>/IABP/raw/3hourly/<year>.
function iabp_download(url, path)
    for attempt in 1:3
        try
            Downloads.download(url, path * ".download")
            mv(path * ".download", path; force = true)
            return path
        catch err
            attempt == 3 && rethrow()
            @warn "IABP download of $url failed (attempt $attempt), retrying in 30 s" err
            sleep(30)
        end
    end
end

function iabp_3hourly_files(year)
    dir = mkpath(joinpath(validation_dir, "IABP", "raw", "3hourly", string(year)))
    base = "https://iabp.apl.uw.edu/Data_Products/BUOY_DATA/3HOURLY_DATA/$year/"
    index = joinpath(dir, "index.html")
    isfile(index) || iabp_download(base, index)
    names = unique(m.captures[1] for m in eachmatch(r"href=\"([0-9]+\.csv)\"", read(index, String)))
    isempty(names) && error("No buoy files listed in $index")
    files = String[]
    for name in names
        file = joinpath(dir, name)
        isfile(file) || iabp_download(base * name, file)
        push!(files, file)
    end
    @info "IABP 3-hourly $year: $(length(files)) buoy files in $dir"
    return files
end

# Positions of every buoy between `first_time` and `last_time`: Dict(buoy => (times, lat, lon)), sorted in time.
# The 3-hourly product up to 2016, Level 1 after.
function iabp_positions(first_time, last_time)
    positions = Dict{String, Tuple{Vector{DateTime}, Vector{Float64}, Vector{Float64}}}()
    keep!(buoy, time, lat, lon) = begin
        (60 ≤ lat ≤ 90 && -360 ≤ lon ≤ 360) || return
        first_time - Day(1) ≤ time ≤ last_time + Day(1) || return
        times, lats, lons = get!(positions, buoy, (DateTime[], Float64[], Float64[]))
        push!(times, time); push!(lats, lat); push!(lons, lon)
    end
    for year in Dates.year(first_time):Dates.year(last_time)
        if year ≤ 2016
            for path in iabp_3hourly_files(year)
                header = nothing
                for line in eachline(path)
                    fields = strip.(split(line, ','))
                    if isnothing(header)
                        header = Dict(name => k for (k, name) in enumerate(fields))
                        all(haskey(header, c) for c in ("BuoyID", "Year", "DOY", "Lat", "Lon")) ||
                            error("Unexpected IABP 3-hourly header in $path: $line")
                        continue
                    end
                    length(fields) < length(header) && continue
                    y, doy, lat, lon = (tryparse(Float64, fields[header[c]]) for c in ("Year", "DOY", "Lat", "Lon"))
                    any(isnothing, (y, doy, lat, lon)) && continue
                    time = DateTime(Int(y)) + Millisecond(round(Int, (doy - 1) * 86_400_000))
                    keep!(fields[header["BuoyID"]], time, lat, lon)
                end
            end
        else
            path = iabp_year_file(year)
            header = nothing
            for line in eachline(path)
                fields = strip.(split(line, ','))
                if isnothing(header)
                    # "Min" on the web page, "Minute" in the files (18 Dec): accept both
                    header = Dict((name == "Minute" ? "Min" : name) => k for (k, name) in enumerate(fields))
                    all(haskey(header, c) for c in ("BuoyID", "Year", "Month", "Day", "Hour", "Min", "Lat", "Lon")) ||
                        error("Unexpected IABP header in $path: $line")
                    continue
                end
                length(fields) < length(header) && continue
                parts = [tryparse(Float64, fields[header[c]]) for c in ("Year", "Month", "Day", "Hour", "Min", "Lat", "Lon")]
                any(isnothing, parts) && continue
                y, mo, d, h, mi, lat, lon = parts
                keep!(fields[header["BuoyID"]], DateTime(Int(y), Int(mo), Int(d), Int(h), Int(mi)), lat, lon)
            end
        end
    end
    for (buoy, (times, lats, lons)) in positions
        order = sortperm(times)
        positions[buoy] = (times[order], lats[order], lons[order])
    end
    return positions
end

# The buoy's position closest to `time`, if within iabp_max_offset
function iabp_position_at(times, lats, lons, time)
    isempty(times) && return nothing
    k = argmin(abs.(Dates.value.(times .- time)))
    abs(times[k] - time) ≤ iabp_max_offset || return nothing
    return times[k], lats[k], lons[k]
end

# ## The model's grid, its daily means, and GLORYS

iabp_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
iabp_Nx, iabp_Ny = size(iabp_grid)[1:2]
iabp_ccc = (Center(), Center(), Center())
iabp_λ = [λnode(i, j, 1, iabp_grid, iabp_ccc...) for i in 1:iabp_Nx, j in 1:iabp_Ny]
iabp_φ = [φnode(i, j, 1, iabp_grid, iabp_ccc...) for i in 1:iabp_Nx, j in 1:iabp_Ny]
iabp_xyz = [(cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ)) for (λ, φ) in zip(iabp_λ, iabp_φ)]
iabp_sets = [region_masks(iabp_grid; set) for set in region_set_names(validation)]
iabp_threshold = sea_ice_settings(validation).extent_threshold

function iabp_nearest_cell(xyz, λ, φ)
    x, y, z = cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ)
    best, cell = -Inf, CartesianIndex(1, 1)
    for c in CartesianIndices(xyz)
        p = xyz[c]
        d = p[1] * x + p[2] * y + p[3] * z
        d > best && (best = d; cell = c)
    end
    return cell
end

iabp_keys, iabp_times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
config["output"]["average_hours"] == 24 || error("iabp_drift.jl expects daily averages")
iabp_start = DateTime(config["time"]["start_date"])
iabp_average_of_day = Dict(Date(iabp_start + Millisecond(round(Int, 1000 * t)) - Day(1)) => n
                           for (n, t) in enumerate(iabp_times) if t > 0)
iabp_days = sort(collect(keys(iabp_average_of_day)))

iabp_region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
function iabp_glorys_nearest(v, λ, φ)
    i = argmin(abs.(mod.(v.lon .- λ .+ 180, 360) .- 180))
    j = argmin(abs.(v.lat .- φ))
    return v.data[i, j]
end

# ## Every buoy-day

iabp_all = iabp_positions(DateTime(first(iabp_days)), DateTime(last(iabp_days)) + Day(1))
@info "IABP: $(length(iabp_all)) buoys with positions north of 60°N around the run's days"

iabp_pairs = NamedTuple[]
jldopen(sea_ice_output_file) do file
    for day in iabp_days
        n = iabp_average_of_day[day]
        saved(name) = file["timeseries/$name/$(iabp_keys[n])"]
        ℵ = saved_centres(saved("ℵ"), iabp_Nx, iabp_Ny)
        speed = saved_ice_speed(saved("uᵢ"), saved("vᵢ"), iabp_Nx, iabp_Ny)
        glorys = nothing
        for (buoy, (times, lats, lons)) in iabp_all
            a = iabp_position_at(times, lats, lons, DateTime(day))
            b = iabp_position_at(times, lats, lons, DateTime(day) + Day(1))
            (isnothing(a) || isnothing(b)) && continue
            Δt = Dates.value(b[1] - a[1]) / 1000
            Δt > 12 * 3600 || continue
            φm = (a[2] + b[2]) / 2
            Δλ = mod(b[3] - a[3] + 180, 360) - 180
            λm = a[3] + Δλ / 2
            east  = iabp_earth_radius * cosd(φm) * deg2rad(Δλ) / Δt
            north = iabp_earth_radius * deg2rad(b[2] - a[2]) / Δt
            buoy_speed = hypot(east, north)
            buoy_speed < iabp_max_speed || continue
            # A buoy whose position does not change over the day (to ~10 m) holds a repeated position (no data, the
            # 3-hourly product's fill, or a buoy on land): left out (18 Dec: a buoy at 0.0 cm/s for 6 days in EEUR)
            if abs(b[2] - a[2]) < iabp_still_degrees && abs(Δλ) * cosd(φm) < iabp_still_degrees
                iabp_still[] += 1
                continue
            end
            cell = iabp_nearest_cell(iabp_xyz, λm, φm)
            (isfinite(ℵ[cell]) && ℵ[cell] > iabp_threshold) || continue
            isnothing(glorys) && (glorys = (; ℵ = read_glorys(:sea_ice_concentration, GLORYSDaily(), iabp_region; date = day),
                                             u = read_glorys(:sea_ice_u_velocity, GLORYSDaily(), iabp_region; date = day),
                                             v = read_glorys(:sea_ice_v_velocity, GLORYSDaily(), iabp_region; date = day)))
            gℵ = iabp_glorys_nearest(glorys.ℵ, λm, φm)
            (isfinite(gℵ) && gℵ > iabp_threshold) || continue
            glorys_speed = hypot(iabp_glorys_nearest(glorys.u, λm, φm), iabp_glorys_nearest(glorys.v, λm, φm))
            isfinite(glorys_speed) || continue
            push!(iabp_pairs, (; buoy, day, lat = φm, lon = λm, i = cell[1], j = cell[2], buoy_speed,
                                 model_speed = speed[cell], glorys_speed))
        end
    end
end
@info "IABP: $(length(iabp_pairs)) buoy-days kept, $(length(unique(p.buoy for p in iabp_pairs))) buoys; $(iabp_still[]) buoy-days left out for a position that did not move"
isempty(iabp_pairs) && error("No buoy-day kept: check the IABP file and the run's days")

# ## Files and tables

open(joinpath(run_diagnostics_dir, "iabp_drift_pairs.csv"), "w") do io
    println(io, "buoy,day,lat,lon,i,j,buoy_speed,model_speed,glorys_speed")
    for p in iabp_pairs
        @printf(io, "%s,%s,%.4f,%.4f,%d,%d,%.4f,%.4f,%.4f\n", p.buoy, p.day, p.lat, p.lon, p.i, p.j, p.buoy_speed,
                p.model_speed, p.glorys_speed)
    end
end

for regions in iabp_sets
    io = IOBuffer()
    println(io, "# Ice drift against the IABP buoys: $experiment, $(regions.set) regions\n")
    println(io, "$(first(iabp_days)) to $(last(iabp_days)). Daily drift of each buoy (displacement over the day) and the ",
            "speed of the daily mean ice velocity of the model (nearest cell) and GLORYS (nearest point), where both have ",
            "ice (ℵ > $iabp_threshold). cm/s.\n")
    println(io, "| Region | Buoy-days | Buoys | Buoys | Model | GLORYS | Model / buoys | GLORYS / buoys |")
    println(io, "|---|---|---|---|---|---|---|---|")
    groups = [(code * " " * regions.names[r], filter(p -> regions.masks[code][p.i, p.j], iabp_pairs))
              for (r, code) in enumerate(regions.codes)]
    push!(groups, ("All", iabp_pairs))
    for (label, group) in groups
        isempty(group) && continue
        mean_of(q) = 100 * sum(getfield(p, q) for p in group) / length(group)
        b, m, g = mean_of(:buoy_speed), mean_of(:model_speed), mean_of(:glorys_speed)
        @printf(io, "| %s | %d | %d | %.1f | %.1f | %.1f | %.2f | %.2f |\n", label, length(group),
                length(unique(p.buoy for p in group)), b, m, g, m / b, g / b)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "iabp_drift_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
