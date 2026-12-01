# Synthetic stand-ins for the datasets the model and the validation download, so that the tests run anywhere, quickly
# and without accounts: included by paths.jl when PANARCTIC_SYNTHETIC_DATA is set (test/runtests.jl sets it, and the
# scripts that compare_with_validation.jl starts inherit it): "true" for all three datasets below, or some of them, as in
# "jra55,woa23" (the real-data test, test/real_data.jl, which reads the real GLORYS).
#
# - GLORYS (daily, monthly, static): NumericalEarth's GLORYS grid is made 1/2° (instead of 1/12°) with 25 of GLORYS's
#   50 levels, and its download writes a file of that grid over the region asked for, instead of calling Copernicus
#   Marine. The sea floor is GLORYS's own, averaged to 1/2° (test/data/glorys_deptho_0.5deg.jld2); temperature, salinity,
#   velocities, free surface and sea ice are smooth functions of position, depth and date, stably stratified.
# - JRA55 (multi-year and repeat-year): a coarse grid (2.8° atmosphere, 1° rivers and icebergs), and the download
#   writes a file with the dates asked for (±10 days, within the file's year).
# - WOA23: 2° files in <validation_dir>/WOA23/raw/<decade>/, as if downloaded from NCEI, written once (validation/woa23.jl
#   turns them into its cache and deletes them). Only 2005–2014 and 2015–2022 have monthly climatologies, as at 0.25°.
#
# Everything is written where the real data would go (data_dir, validation_dir of the paths file), so the scripts run
# unchanged.

module SyntheticData

using NumericalEarth
using NumericalEarth.DataWrangling: DataWrangling, Metadata, Metadatum, metadata_path, all_dates
using NumericalEarth.DataWrangling.GLORYS: GLORYS, GLORYSDataset, GLORYSStatic, GLORYSMonthly, GLORYS_dataset_variable_names
using NumericalEarth.DataWrangling.JRA55: JRA55, MultiYearJRA55, RepeatYearJRA55, JRA55_dataset_variable_names
using NumericalEarth.DataWrangling.NCDatasets: NCDataset, defDim, defVar
using Dates, JLD2
import Downloads

const setting = lowercase(get(ENV, "PANARCTIC_SYNTHETIC_DATA", "true"))
const datasets = setting == "true" ? ["glorys", "jra55", "woa23"] : strip.(split(setting, ","))
issubset(datasets, ["glorys", "jra55", "woa23"]) ||
    error("PANARCTIC_SYNTHETIC_DATA = \"$setting\": \"true\" or some of glorys, jra55, woa23 (comma-separated)")

#####
##### The sea floor: GLORYS's, at 1/2°
#####

const bathymetry = JLD2.load(joinpath(@__DIR__, "data", "glorys_deptho_0.5deg.jld2"))
const fixture_lat = bathymetry["lat"]      # 1/2° rows from 40°N to 90°N
const fixture_deptho = bathymetry["deptho"]

# GLORYS's sea floor depth (m, positive) at (λ, φ); NaN on land. South of the fixture, its southernmost row.
function sea_floor(λ, φ)
    i = mod(floor(Int, (λ + 180) * 2), 720) + 1
    j = clamp(floor(Int, (φ - first(fixture_lat) + 0.25) * 2) + 1, 1, length(fixture_lat))
    return Float64(fixture_deptho[i, j])
end

#####
##### Smooth, stably stratified fields
#####

season(date) = isnothing(date) ? 0.0 : sinpi(2 * (dayofyear(date) - 100) / 365)

# Warm, salty Atlantic water in the south; cold, fresh surface water over a warmer, saltier layer in the north
function temperature(λ, φ, d, date)
    surface = -1.8 + 13.8 * clamp((80 - φ) / 37, 0, 1) + 0.3 * season(date)
    return surface * exp(-d / 400) + 0.5 * (1 - exp(-d / 400)) * exp(-d / 3000)
end
salinity(λ, φ, d, date) = 34.9 - 2.5 * clamp((φ - 60) / 25, 0, 1) * exp(-d / 80) + 0.01 * cospi(λ / 90)
velocity_u(λ, φ, d, date) = 0.05 * sinpi(λ / 180) * exp(-d / 1000)
velocity_v(λ, φ, d, date) = 0.05 * cospi(λ / 180) * exp(-d / 1000)
free_surface(λ, φ, d, date) = 0.3 * (66 - φ) / 24 + 0.05 * sinpi(λ / 60) + 0.02 * season(date)
ice_concentration(λ, φ, d, date) = φ > 75 ? 0.95 : φ > 68 ? 0.5 + 0.2 * season(date) : 0.0
ice_thickness(λ, φ, d, date) = φ > 75 ? 2.0 : φ > 68 ? 0.5 : 0.0
ice_velocity(λ, φ, d, date) = 0.02 * cospi(λ / 180)

const glorys_fields = Dict(:temperature => temperature, :salinity => salinity,
                           :u_velocity => velocity_u, :v_velocity => velocity_v, :free_surface => free_surface,
                           :sea_ice_concentration => ice_concentration, :sea_ice_thickness => ice_thickness,
                           :sea_ice_u_velocity => ice_velocity, :sea_ice_v_velocity => ice_velocity)

#####
##### GLORYS: a 1/2° grid with 25 levels
#####

const Δ = 1 / 2
const glorys_size = (720, 340, 25)   # longitude (-180, 180), latitude (-80, 90), levels
const glorys_longitudes = [-180 + (i - 0.5) * Δ for i in 1:glorys_size[1]]
const glorys_latitudes  = [-80 + (j - 0.5) * Δ for j in 1:glorys_size[2]]
const glorys_depths = [0.494025, 2.645669, 5.078224, 7.92956, 11.405, 15.81007, 21.59882, 29.44473, 40.34405, 55.76429,
                       77.85385, 109.7293, 155.8507, 222.4752, 318.1274, 453.9377, 643.5668, 902.3393, 1245.291,
                       1684.284, 2225.078, 2865.703, 3597.032, 4405.224, 5274.784]   # every other level of GLORYS's 50

if "glorys" in datasets
    @eval GLORYS begin
        Base.size(::GLORYSDataset, variable) = $glorys_size
        Base.size(::GLORYSMetadatum) = ($(glorys_size)..., 1)
    end
end

# The cells over `bounds` (padded by two cells, as NumericalEarth's Copernicus download does), longitudes in the
# convention of `bounds`
function glorys_longitude_range(bounds)
    isnothing(bounds) && return glorys_longitudes
    lo, hi = bounds[1] - 2Δ, bounds[2] + 2Δ
    hi - lo ≥ 360 - Δ && return glorys_longitudes
    first_center = lo + mod(-180 + Δ / 2 - lo, Δ)   # the first cell centre at or east of lo
    return collect(first_center:Δ:hi)
end

function glorys_latitude_range(bounds)
    isnothing(bounds) && return glorys_latitudes
    return filter(φ -> bounds[1] - 2Δ ≤ φ ≤ bounds[2] + 2Δ, glorys_latitudes)
end

missing_if_nan(x) = isnan(x) ? missing : Float32(x)
with_missing(data) = convert(Array{Union{Missing, Float32}}, data)   # also when all is land

function write_glorys(path, metadatum)
    name   = metadatum.name
    region = metadatum.region
    λs = glorys_longitude_range(isnothing(region) ? nothing : region.longitude)
    φs = glorys_latitude_range(isnothing(region) ? nothing : region.latitude)
    zbounds = isnothing(region) || isnothing(region.z) ? nothing : region.z
    ds = isnothing(zbounds) ? glorys_depths : filter(d -> -zbounds[2] - 1 ≤ d ≤ -zbounds[1] + 1, glorys_depths)
    date = metadatum.dates
    variable = GLORYS_dataset_variable_names[name]
    three_dimensional = !(name in GLORYS.GLORYS_surface_variables)

    mkpath(dirname(path))
    part = path * ".part"
    NCDataset(part, "c") do file
        defVar(file, "longitude", Float32.(λs), ("longitude",); attrib = ["units" => "degrees_east"])
        defVar(file, "latitude",  Float32.(φs), ("latitude",);  attrib = ["units" => "degrees_north"])
        if name == :depth
            data = with_missing([missing_if_nan(sea_floor(λ, φ)) for λ in λs, φ in φs])
            defVar(file, variable, data, ("longitude", "latitude"); fillvalue = 9.96921f36, attrib = ["units" => "m"])
            return
        end
        defVar(file, "time", [date], ("time",); attrib = ["units" => "hours since 1950-01-01", "calendar" => "gregorian"])
        field = glorys_fields[name]
        if three_dimensional
            defVar(file, "depth", Float32.(ds), ("depth",); attrib = ["units" => "m"])
            data = with_missing([sea_floor(λ, φ) ≥ d ? missing_if_nan(field(λ, φ, d, date)) : missing
                                 for λ in λs, φ in φs, d in ds, _ in 1:1])
            defVar(file, variable, data, ("longitude", "latitude", "depth", "time"); fillvalue = -32767f0, deflatelevel = 1)
        else
            data = with_missing([isfinite(sea_floor(λ, φ)) ? missing_if_nan(field(λ, φ, 0.0, date)) : missing
                                 for λ in λs, φ in φs, _ in 1:1])
            defVar(file, variable, data, ("longitude", "latitude", "time"); fillvalue = -32767f0, deflatelevel = 1)
        end
    end
    mv(part, path; force = true)
    return path
end

# Instead of NumericalEarth's Copernicus Marine download (NumericalEarthCopernicusMarineExt)
if "glorys" in datasets
    function Downloads.download(metadatum::GLORYS.GLORYSMetadatum; kwargs...)
        path = metadata_path(metadatum)
        isfile(path) || write_glorys(path, metadatum)
        return path
    end

    Downloads.download(metadata::GLORYS.GLORYSMetadata; kwargs...) = [Downloads.download(m; kwargs...) for m in metadata]
end

#####
##### JRA55: coarse grids
#####

const jra55_size  = (128, 64, 1)   # 2.8125°
const river_size  = (360, 180, 1)  # 1°
const river_names = (:river_freshwater_flux, :iceberg_freshwater_flux)

"jra55" in datasets && @eval JRA55 Base.size(::JRA55Dataset, variable) = variable in $river_names ? $river_size : $jra55_size

function jra55_value(name, λ, φ, date)
    s = season(date)
    name == :temperature                     && return 273.15 + 15 * cospi(φ / 90) - 10 * clamp((φ - 60) / 30, 0, 1) + 5s
    name == :specific_humidity               && return 0.001 + 0.01 * cospi(φ / 180)^2
    name == :sea_level_pressure              && return 101325 + 500 * sinpi(λ / 90) * cospi(φ / 180)
    name == :eastward_velocity               && return 5 * cospi(φ / 45)
    name == :northward_velocity              && return 2 * sinpi(λ / 90)
    name == :downwelling_longwave_radiation  && return 250 + 80 * cospi(φ / 180)
    name == :downwelling_shortwave_radiation && return max(0, 150 * cospi(φ / 180) * (1 + s))
    name == :rain_freshwater_flux            && return 2e-5 * cospi(φ / 180)
    name == :snow_freshwater_flux            && return 5e-6 * (1 - cospi(φ / 180))
    name == :river_freshwater_flux           && return 1e-5
    name == :iceberg_freshwater_flux         && return 0.0
    error("No synthetic JRA55 $name")
end

function write_jra55(path, name, dates)
    Nλ, Nφ, _ = name in river_names ? river_size : jra55_size
    Δλ, Δφ = 360 / Nλ, 180 / Nφ
    λ = [(i - 0.5) * Δλ for i in 1:Nλ]
    φ = [-90 + (j - 0.5) * Δφ for j in 1:Nφ]
    variable = JRA55_dataset_variable_names[name]
    mkpath(dirname(path))
    part = path * ".part"
    NCDataset(part, "c") do file
        defDim(file, "bnds", 2)
        defVar(file, "time", collect(dates), ("time",); attrib = ["units" => "days since 1900-01-01 00:00:00", "calendar" => "gregorian"])
        defVar(file, "lon", λ, ("lon",); attrib = ["units" => "degrees_east"])
        defVar(file, "lat", φ, ("lat",); attrib = ["units" => "degrees_north"])
        defVar(file, "lon_bnds", vcat((λ .- Δλ / 2)', (λ .+ Δλ / 2)'), ("bnds", "lon"))
        defVar(file, "lat_bnds", vcat((φ .- Δφ / 2)', (φ .+ Δφ / 2)'), ("bnds", "lat"))
        data = [Float32(jra55_value(name, λ[i], φ[j], date)) for i in 1:Nλ, j in 1:Nφ, date in dates]
        defVar(file, variable, data, ("lon", "lat", "time"); fillvalue = 1f20, deflatelevel = 1)
    end
    mv(part, path; force = true)
    return path
end

# Instead of downloading from ESGF: each year's file with the dates asked for, ±10 days within that year
"jra55" in datasets && function Downloads.download(metadata::Metadata{<:MultiYearJRA55})
    asked = metadata.dates isa AbstractArray ? metadata.dates : [metadata.dates]
    window = (first(asked) - Day(10), last(asked) + Day(10))
    for metadatum in metadata
        path = metadata_path(metadatum)
        isfile(path) && continue
        year  = Dates.year(metadatum.dates)
        dates = filter(d -> Dates.year(d) == year && window[1] ≤ d ≤ window[2], all_dates(metadata.dataset, metadata.name))
        write_jra55(path, metadata.name, dates)
    end
    return metadata_path(metadata)
end

# The repeat year: the whole year, as NumericalEarth indexes it by position
"jra55" in datasets && function Downloads.download(metadata::Metadata{<:RepeatYearJRA55})
    path = metadata_path(first(metadata))
    isfile(path) || write_jra55(path, metadata.name, all_dates(metadata.dataset, metadata.name))
    return metadata_path(metadata)
end

#####
##### WOA23: 2° files where validation/woa23.jl would download them
#####

const woa_longitudes = collect(-179.0:2:179)
const woa_latitudes  = collect(41.0:2:89)
const woa_standard_depths = [0, 10, 20, 30, 50, 75, 100, 125, 150, 200, 250, 300, 400, 500, 600, 700, 800, 900, 1000, 1100,
                             1200, 1300, 1400, 1500, 1750, 2000, 2500, 3000, 3500, 4000, 4500, 5000, 5500]
const woa_monthly_decades = ("A5B4", "B5C2")   # at 0.25°, 1985–1994 and 1995–2004 have only annual and seasonal ones

function write_woa(path, variable, period)
    depths = period in 1:12 ? filter(≤(1500), woa_standard_depths) : woa_standard_depths
    month  = period == 0 ? 7 : period ≤ 12 ? period : 3 * (period - 13) + 2
    date   = DateTime(2000, month, 15)
    field  = variable == "t" ? temperature : salinity
    data = with_missing([sea_floor(λ, φ) ≥ d ? Float32(field(λ, φ, d, date)) : missing
                         for λ in woa_longitudes, φ in woa_latitudes, d in depths, _ in 1:1])
    mkpath(dirname(path))
    NCDataset(path * ".part", "c") do file
        defVar(file, "lon", woa_longitudes, ("lon",))
        defVar(file, "lat", woa_latitudes, ("lat",))
        defVar(file, "depth", Float64.(depths), ("depth",))
        defVar(file, "$(variable)_an", data, ("lon", "lat", "depth", "time"); fillvalue = 9.96921f36)
    end
    mv(path * ".part", path; force = true)
end

function write_woa23(raw, decades)
    for decade in decades, variable in ("t", "s"), period in 0:16
        period in 1:12 && !(decade in woa_monthly_decades) && continue
        file = "woa23_$(decade)_$(variable)$(lpad(period, 2, '0'))_04.nc"
        dir  = joinpath(raw, decade)
        # Already there, or already turned into validation/woa23.jl's cache
        (isfile(joinpath(dir, file)) || (isdir(dir) && any(startswith(replace(file, ".nc" => "_an_")), readdir(dir)))) && continue
        write_woa(joinpath(dir, file), variable, period)
    end
end

end # module SyntheticData

# WOA23 into the validation folder of the paths file (as validation_config.jl finds it), for the decades of validation.toml
"woa23" in SyntheticData.datasets && let
    validation = TOML.parsefile(get(ENV, "PANARCTIC_VALIDATION", joinpath(@__DIR__, "..", "validation.toml")))
    raw = joinpath(abspath(get(paths, "validation_dir", "validation_data")), "WOA23", "raw")
    SyntheticData.write_woa23(raw, keys(validation["datasets"]["WOA23"]["decades"]))
end
@info "Synthetic data (test/synthetic_data.jl): $(join(uppercase.(SyntheticData.datasets), ", "))"
