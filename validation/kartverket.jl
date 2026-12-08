# Norwegian tide gauges of Kartverket (the Norwegian Mapping Authority, Hydrographic Service; © Kartverket, CC BY 4.0,
# https://kartverket.no/en/api-and-data/tidal-and-water-level-data): observed sea level and Kartverket's tidal
# prediction every 10 minutes, a validation dataset for the run's free surface on time scales of hours to weeks (storm
# surges, the barotropic response to the wind). The model has no tides, so it is compared with the observed residual,
# observation − prediction.
#
# From Kartverket's open API (https://vannstand.kartverket.no/tideapi.php: no registration or key; the API asks to
# cache the data and keep requests to a minimum), one request per station and year, in UTC and relative to mean sea
# level, kept in <validation_dir>/Kartverket/raw as <code>_<year>.csv (time, observation, prediction, in cm; a year
# not over yet is downloaded again). The station list comes from the API too (stations.xml).
#
# The run's sea-level pressure does not act on its ocean ([atmosphere] pressure = false), whereas the observed sea level
# carries the inverse barometer, −(pᵃ − ⟨pᵃ⟩)/(ρ₀g) (about −1 cm per hPa): kartverket_inverse_barometer gives it from
# JRA55's sea-level pressure at each station (the run's own forcing), to remove from the observations.
#
# Needs validation_config.jl (raw_dir).

using Dates, Printf, Statistics
using Downloads: Downloads
using NumericalEarth: MultiYearJRA55
using NumericalEarth.DataWrangling: Metadatum, NCDatasets
using .NCDatasets: NCDataset

const kartverket_api           = "https://vannstand.kartverket.no/tideapi.php"
const kartverket_step          = Minute(10)
const kartverket_min_fraction  = 2 / 3    # a window's mean needs at least this fraction of its 10-minute values

# Ask the API, trying again a few times when it does not answer (a timeout, a dropped connection, a server error)
# COV_EXCL_START: downloads, faked by the tests (test/synthetic_data.jl)
function kartverket_request(query; retries = 5, wait = 20)
    url = kartverket_api * "?" * join(["$k=$v" for (k, v) in query], "&")
    for attempt in 1:retries + 1
        io = IOBuffer()
        response = Downloads.request(url; output = io, throw = false)
        response isa Downloads.Response && response.status == 200 && return String(take!(io))
        message = response isa Downloads.Response ? "HTTP $(response.status)" : response.message
        attempt > retries && error("Kartverket: $url failed: $message")
        @warn "Kartverket: $message; trying again in $wait s ($attempt of $retries)"
        sleep(wait)
    end
end
# COV_EXCL_STOP

# The permanent stations: code => (; code, name, lon, lat), from stations.xml in raw_dir (downloaded if missing)
function kartverket_station_list()
    file = joinpath(raw_dir("Kartverket"), "stations.xml")
    isfile(file) || write(file, kartverket_request(["tide_request" => "stationlist", "type" => "perm", "lang" => "en"]))   # COV_EXCL_LINE: downloads, faked by the tests
    stations = Dict{String, NamedTuple}()
    for m in eachmatch(r"<location name=\"([^\"]*)\" code=\"([A-Z]+)\" latitude=\"([-0-9.]+)\" longitude=\"([-0-9.]+)\"",
                       read(file, String))
        stations[m[2]] = (; code = String(m[2]), name = String(m[1]), lon = parse(Float64, m[4]), lat = parse(Float64, m[3]))
    end
    isempty(stations) && error("No stations in $file: delete it to download the list again")
    return stations
end

function kartverket_stations(codes)
    list = kartverket_station_list()
    missing_codes = filter(c -> !haskey(list, c), codes)
    isempty(missing_codes) || error("Kartverket has no permanent station $(join(missing_codes, ", ")): one of " *
                                    join(sort(collect(keys(list))), ", "))
    return [list[c] for c in codes]
end

# The file of a station's year in raw_dir, downloaded if missing or if the year was not over when it was downloaded
function kartverket_year_file(code, year)
    file = joinpath(raw_dir("Kartverket"), "$(code)_$year.csv")
    complete(file) = isfile(file) && Date(unix2datetime(mtime(file))) > Date(year + 1, 1, 1)
    complete(file) && return file
    # COV_EXCL_START: downloads, faked by the tests (test/synthetic_data.jl)
    @info "Kartverket: downloading $code $year"
    xml = kartverket_request(["tide_request" => "stationdata", "stationcode" => code,
                              "fromtime" => "$year-01-01T00:00", "totime" => "$year-12-31T23:50",
                              "datatype" => "all", "refcode" => "msl", "interval" => "10", "tzone" => "0", "lang" => "en"])
    values = Dict{String, Dict{DateTime, Float64}}()
    for block in split(xml, "<data type=\"")[2:end]
        kind = first(split(block, "\""))
        values[kind] = Dict(DateTime(m[2]) => parse(Float64, m[1])
                            for m in eachmatch(r"value=\"([-0-9.]+)\" time=\"([0-9T:-]+)\+00:00\"", block))
    end
    observed, predicted = get(values, "observation", Dict()), get(values, "prediction", Dict())
    isempty(predicted) && error("Kartverket: no prediction for $code in $year (an error from the API?): $(first(xml, 300))")
    open(file * ".part", "w") do io
        println(io, "# Kartverket tide gauge $code, $year: UTC, cm relative to mean sea level; © Kartverket, CC BY 4.0")
        println(io, "time,observation,prediction")
        for t in sort(collect(keys(predicted)))
            @printf(io, "%s,%s,%.1f\n", t, haskey(observed, t) ? @sprintf("%.1f", observed[t]) : "NaN", predicted[t])
        end
    end
    mv(file * ".part", file; force = true)
    isempty(observed) && @warn "Kartverket: no observations at $code in $year"
    return file
    # COV_EXCL_STOP
end

# A station's 10-minute observation and prediction (m) from `from` up to `to`: times, observation (NaN where missing),
# prediction
function kartverket_series(code, from::DateTime, to::DateTime)
    times, observed, predicted = DateTime[], Float64[], Float64[]
    for year in Dates.year(from):Dates.year(to - Millisecond(1))
        for line in Iterators.drop(eachline(kartverket_year_file(code, year)), 2)
            t, o, p = split(line, ",")
            t = DateTime(t)
            from ≤ t < to || continue
            push!(times, t); push!(observed, parse(Float64, o) / 100); push!(predicted, parse(Float64, p) / 100)
        end
    end
    return times, observed, predicted
end

# The means of the residual (observation − prediction, m) over windows of length `window` ending at `ends`, as the
# model's averages: NaN where fewer than kartverket_min_fraction of the window's 10-minute values were observed
function kartverket_window_residuals(code, ends, window)
    times, observed, predicted = kartverket_series(code, first(ends) - window, last(ends) + kartverket_step)
    residual = Dict(t => o - p for (t, o, p) in zip(times, observed, predicted) if isfinite(o))
    expected = window ÷ kartverket_step
    map(ends) do t_end
        # the samples in (t_end − window, t_end]: those the model's average over the window saw
        values = [residual[t] for t in (t_end - window + kartverket_step):kartverket_step:t_end if haskey(residual, t)]
        length(values) ≥ kartverket_min_fraction * expected ? mean(values) : NaN
    end
end

# ## The inverse barometer
#
# −(pᵃ − ⟨pᵃ⟩)/(ρ₀g) at each station, from the sea-level pressure of the atmosphere that forces the run (`atmosphere`),
# so that the gauges are corrected with the pressure of the same weather that drives the model's winds; any good
# analysis would do for the correction itself. Interpolated bilinearly to the station and linearly in time to the window
# means at `ends` (the mean of the window's start and end values), with ⟨pᵃ⟩ the station's mean over `ends`. A matrix
# (window, station) in m. "jra55": MultiYearJRA55's 3-hourly pressure, from NumericalEarth's download cache (downloaded
# if missing). ERA5 (NumericalEarth's :mean_sea_level_pressure) is still to add, with the run's ERA5 forcing.

const ρ₀g = 1026 * 9.81

function kartverket_inverse_barometer(stations, ends, window; atmosphere = "jra55", dir_kw = (;))
    lowercase(atmosphere) == "jra55" ||
        error("The inverse barometer from $atmosphere's pressure is not there yet: add it to validation/kartverket.jl")
    from, to = first(ends) - window - Hour(3), last(ends) + Hour(3)
    times, pressure = DateTime[], Matrix{Float64}(undef, 0, length(stations))
    for year in Dates.year(first(ends) - window):Dates.year(last(ends))   # not the year before for a start on 1 January
        # The year's file, asked for at the first date needed in it (the real download is the whole year either way)
        date = max(from, DateTime(year, 1, 1))
        metadatum = Metadatum(:sea_level_pressure; dataset = MultiYearJRA55(), date = floor(date, Hour(3)), dir_kw...)
        path = Downloads.download(metadatum)   # NumericalEarth's: only if missing
        t, p = jra55_station_pressure(path isa AbstractVector ? first(path) : path, stations; from, to)
        append!(times, t)
        pressure = vcat(pressure, p)
    end
    at(t) = interpolate_in_time(times, pressure, t)
    p = reduce(vcat, [(at(t_end - window) .+ at(t_end))' ./ 2 for t_end in ends])
    return -(p .- mean(p; dims = 1)) ./ ρ₀g
end

# The sea-level pressure (Pa) of one JRA55 file (a path, or an OPeNDAP URL) at the stations, bilinear between the four
# cells around each, at the file's times from `from` to `to`: those times and a matrix (time, station)
function jra55_station_pressure(path, stations; from = DateTime(0), to = DateTime(9999))
    NCDataset(path) do ds
        λ, φ = Float64.(ds["lon"][:]), Float64.(ds["lat"][:])
        all_times = DateTime.(ds["time"][:])
        n = findall(t -> from ≤ t ≤ to, all_times)
        isempty(n) && return DateTime[], Matrix{Float64}(undef, 0, length(stations))
        n = first(n):last(n)
        times = all_times[n]
        psl = ds["psl"]
        columns = map(stations) do s
            i₁, i₂, wi = bracket(λ, mod(s.lon, 360); periodic = true)
            j₁, j₂, wj = bracket(φ, s.lat)
            corner(i, j) = Float64.(psl[i, j, n])
            (1 - wi) * (1 - wj) .* corner(i₁, j₁) .+ wi * (1 - wj) .* corner(i₂, j₁) .+
            (1 - wi) * wj .* corner(i₁, j₂) .+ wi * wj .* corner(i₂, j₂)
        end
        return times, reduce(hcat, columns)
    end
end

# The neighbours of x in the sorted xs and the weight of the second: (i₁, i₂, w)
function bracket(xs, x; periodic = false)
    n = length(xs)
    if periodic && (x < xs[1] || x ≥ xs[n])
        span = xs[1] + 360 - xs[n]
        return n, 1, mod(x - xs[n], 360) / span
    end
    i = clamp(searchsortedlast(xs, x), 1, n - 1)
    return i, i + 1, clamp((x - xs[i]) / (xs[i + 1] - xs[i]), 0, 1)
end

function interpolate_in_time(times, values, t)
    i = searchsortedlast(times, t)
    (i < 1 || i ≥ length(times) && times[end] != t) && error("JRA55's pressure does not cover $t")
    i == length(times) && return values[i, :]
    w = (t - times[i]) / (times[i + 1] - times[i])
    return (1 - w) .* values[i, :] .+ w .* values[i + 1, :]
end
