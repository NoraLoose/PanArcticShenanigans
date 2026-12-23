# JRA55-do 10 m wind files with ERA5's winds in them, for an ERA5-wind twin ([atmosphere] wind_dir, patch 303).
#
#   julia --project=. forcing/era5_winds_as_jra55.jl config.toml
#
# For the run's dates (start_date to end_date + 1 day, every 3 hours, as the model reads JRA55-do), copies the year's
# JRA55-do uas and vas files into [atmosphere] wind_dir (a relative path is inside data_dir, or inside NumericalEarth's
# JRA55 download folder when data_dir is empty) and, in the copies, replaces the winds north of 43°N by ERA5's
# 10 m winds (u10, v10), bilinear from ERA5's own coordinates onto JRA55-do's grid, blended linearly into JRA55-do's
# over 43–47°N. Everything else in the files (grid, times, attributes, the other records) is unchanged, so the model
# reads them exactly as it reads JRA55-do; only the wind values differ. Temperature, humidity, pressure, radiation,
# precipitation and runoff stay JRA55-do's.
#
# ERA5 is read from the NetCDF files with their own longitudes and latitudes, not through NumericalEarth's ERA5 Field
# (over lon (−180, 180) it is shifted by 180°, 18 Dec; patch 296). Needs the ERA5 files downloaded by
# panarctic-tools/sandbox/download_era5_winds.jl (same box, ERA5_WIND_REGION below), and NUMERICALEARTH_DATA_DIRECTORY
# set as for that download. CPU; a few minutes per month of run. Each copy is as large as the JRA55-do file (~1–2 GB).
#
# The copies carry global attributes panarctic_winds ("ERA5") and panarctic_winds_from / _to (the dates replaced);
# panarctic.jl refuses a wind_dir whose files lack them or do not cover the run.

include("../config.jl")

using NumericalEarth
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.ERA5: ERA5HourlySingleLevel
using Dates, Printf

const wind_dir = atmosphere_wind_dir()
isempty(wind_dir) && error("$config_file has no [atmosphere] wind_dir: nothing to write")
haskey(ENV, "NUMERICALEARTH_DATA_DIRECTORY") ||
    error("NUMERICALEARTH_DATA_DIRECTORY is not set: run ocean_setup first (the ERA5 files are under it)")

# The box of the ERA5 download (panarctic-tools/sandbox/download_era5_winds.jl; the file names include it)
const ERA5_WIND_REGION = BoundingBox(longitude = (-180, 180), latitude = (43, 90))
const ERA5_BLEND = (43.0, 47.0)   # JRA55-do below the first latitude, ERA5 above the second, linear in between

era5_from = DateTime(config["time"]["start_date"])
era5_to   = DateTime(config["time"]["end_date"]) + Day(1)   # as panarctic.jl's atmosphere (one extra day)
era5_dates = collect(era5_from:Hour(3):era5_to)

mkpath(wind_dir)
@info "ERA5 winds into JRA55-do files: $(first(era5_dates)) to $(last(era5_dates)), $(length(era5_dates)) times, in $wind_dir"

era5_names = Dict(:eastward_velocity => "u10", :northward_velocity => "v10")
jra55_names = Dict(:eastward_velocity => "uas", :northward_velocity => "vas")

# One ERA5 field at one time, with ascending latitudes: longitudes, latitudes, data[λ, φ]
function era5_read(name, date)
    path = metadata_path(Metadatum(name; dataset = ERA5HourlySingleLevel(), date, region = ERA5_WIND_REGION))
    isfile(path) || error("No $path: download it first (panarctic-tools/sandbox/download_era5_winds.jl)")
    NCDatasets.Dataset(path) do ds
        λs = Float64.(ds[haskey(ds, "longitude") ? "longitude" : "lon"][:])
        φs = Float64.(ds[haskey(ds, "latitude") ? "latitude" : "lat"][:])
        var = ds[era5_names[name]]
        dims = NCDatasets.dimnames(var)
        (startswith(dims[1], "lon") && startswith(dims[2], "lat")) || error("Unexpected dimensions $dims in $path")
        t = 1
        if ndims(var) == 3 && size(var, 3) > 1
            t = findfirst(==(date), DateTime.(ds[dims[3]][:]))
            isnothing(t) && error("$date is not in $path")
        end
        data = Float64.(coalesce.(ndims(var) == 3 ? var[:, :, t] : var[:, :], NaN))
        if φs[1] > φs[end]
            φs = reverse(φs)
            data = data[:, end:-1:1]
        end
        return λs, φs, data
    end
end

# Bilinear weights from ERA5's grid (regular in longitude, round the globe) to JRA55-do's points (λⱼ, φⱼ)
function era5_weights(λs, φs, λj, φj)
    Δλ = λs[2] - λs[1]
    Nλ = length(λs)
    isapprox(Nλ * Δλ, 360; atol = Δλ) || error("ERA5 longitudes do not go round the globe")
    x = mod.(λj .- λs[1], 360) ./ Δλ
    i₀ = floor.(Int, x)
    wλ = x .- i₀
    i₁ = mod.(i₀ .+ 1, Nλ) .+ 1
    i₀ = mod.(i₀, Nλ) .+ 1
    j₀ = [clamp(searchsortedlast(φs, φ), 1, length(φs) - 1) for φ in φj]
    wφ = [(φ - φs[j]) / (φs[j + 1] - φs[j]) for (φ, j) in zip(φj, j₀)]
    return (; i₀, i₁, wλ, j₀, wφ, λs, φs)
end

function era5_interpolate(data, w)
    out = zeros(length(w.i₀), length(w.j₀))
    for (b, j) in enumerate(w.j₀), (a, i) in enumerate(w.i₀)
        i₁, s, t = w.i₁[a], w.wλ[a], w.wφ[b]
        out[a, b] = (1 - s) * (1 - t) * data[i, j] + s * (1 - t) * data[i₁, j] +
                    (1 - s) * t * data[i, j + 1] + s * t * data[i₁, j + 1]
    end
    return out
end

for name in (:eastward_velocity, :northward_velocity)
    vname = jra55_names[name]
    # The JRA55-do files (one a year) that hold the run's dates
    files = unique(metadata_path(Metadatum(name; dataset = MultiYearJRA55(), date, dir_kw...)) for date in era5_dates)
    for source in files
        isfile(source) || error("No $source: run the model once on JRA55-do (it downloads the files) or download them")
        target = joinpath(wind_dir, basename(source))
        @info "Copying $source → $target"
        cp(source, target; force = true)
        NCDatasets.Dataset(target, "a") do ds
            λj = Float64.(ds["lon"][:])
            φj = Float64.(ds["lat"][:])
            times = DateTime.(ds["time"][:])
            north = findall(≥(ERA5_BLEND[1]), φj)
            rows = first(north):last(north)   # a range: NCDatasets writes ranges
            length(rows) == length(north) || error("Latitudes in $target are not monotonic")
            blend = clamp.((φj[rows] .- ERA5_BLEND[1]) ./ (ERA5_BLEND[2] - ERA5_BLEND[1]), 0, 1)
            var = ds[vname]
            dims = NCDatasets.dimnames(var)
            (startswith(dims[1], "lon") && startswith(dims[2], "lat")) || error("Unexpected dimensions $dims in $target")
            weights = nothing
            done = DateTime[]
            Δmax = 0.0
            for date in era5_dates
                n = findfirst(==(date), times)
                isnothing(n) && continue   # in the other year's file
                λs, φs, data = era5_read(name, date)
                isnothing(weights) && (weights = era5_weights(λs, φs, λj, φj[rows]))
                era5 = era5_interpolate(data, weights)
                all(isfinite, era5) || error("ERA5 $name at $date has missing values over 43–90°N")
                jra55 = Float64.(coalesce.(var[:, rows, n], NaN))
                new = jra55 .* (1 .- blend') .+ era5 .* blend'
                Δmax = max(Δmax, maximum(abs, new .- jra55))
                var[:, rows, n] = new
                push!(done, date)
            end
            isempty(done) && error("None of the run's dates are in $target")
            ds.attrib["panarctic_winds"] = "ERA5"
            ds.attrib["panarctic_winds_from"] = string(first(done))
            ds.attrib["panarctic_winds_to"] = string(last(done))
            ds.attrib["panarctic_winds_note"] = "$vname north of $(ERA5_BLEND[1])°N replaced by ERA5 $(era5_names[name]) " *
                "(bilinear from ERA5's own coordinates; linear blend over $(ERA5_BLEND[1])–$(ERA5_BLEND[2])°N) for " *
                "$(first(done)) to $(last(done)), PanArcticShenanigans forcing/era5_winds_as_jra55.jl"
            @info @sprintf("%s: %d records replaced (%s to %s), largest change %.1f m/s", basename(target), length(done),
                           first(done), last(done), Δmax)
        end
    end
end

@info "Done. Run the twin with [atmosphere] wind_dir = \"$(get(atmosphere_config, "wind_dir", ""))\""
