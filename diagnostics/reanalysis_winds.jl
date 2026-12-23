# Daily wind stress from a reanalysis's 10 m winds at the cells of any grid (the model's, GLORYS's): the mean over the 8
# times 00, 03, …, 21 UTC of ρₐ C |U| U, U at the nearest point of the file's own grid. For
# analysis/sea_ice_energetics.jl (JRA55-do, or the run's [atmosphere] wind_dir) and validation/glorys.jl (ERA5, as a
# stand-in for GLORYS12's ERA-Interim). The files are read with NCDatasets on their own coordinates, as
# analysis/wind_stress_over_ice.jl (patch 296: NumericalEarth's ERA5 Field over longitude (−180, 180) has its grid at
# (−360, 0) while the data run from −180). Needs NumericalEarth loaded.

using NumericalEarth
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.ERA5: ERA5HourlySingleLevel

# The ERA5 download box: as panarctic-tools/sandbox/download_era5_winds.jl and analysis/wind_stress_over_ice.jl
const reanalysis_era5_region = BoundingBox(longitude = (-180, 180), latitude = (43, 90))

const reanalysis_netcdf_names = Dict((MultiYearJRA55, :eastward_velocity) => "uas",
                                     (MultiYearJRA55, :northward_velocity) => "vas",
                                     (ERA5HourlySingleLevel, :eastward_velocity) => "u10",
                                     (ERA5HourlySingleLevel, :northward_velocity) => "v10")

# One 10 m wind component at one time from its file: (longitudes, latitudes, data)
function reanalysis_wind_read(name, dataset, date; region = nothing, dir = nothing)
    kw = isnothing(dir) ? (;) : (; dir)
    md = isnothing(region) ? Metadatum(name; dataset, date, kw...) : Metadatum(name; dataset, date, region, kw...)
    path = metadata_path(md)
    isfile(path) || error("No $path: download it first (ERA5: panarctic-tools/sandbox/download_era5_winds.jl)")
    NCDatasets.Dataset(path) do ds
        coordinate(names) = (k = findfirst(n -> haskey(ds, n), names); isnothing(k) && error("No $(names) in $path"); names[k])
        λs = Float64.(ds[coordinate(("longitude", "lon"))][:])
        φs = Float64.(ds[coordinate(("latitude", "lat"))][:])
        var = ds[reanalysis_netcdf_names[(typeof(dataset), name)]]
        dims = NCDatasets.dimnames(var)
        (startswith(dims[1], "lon") && startswith(dims[2], "lat")) || error("Unexpected dimensions $dims in $path")
        t = 1
        if ndims(var) == 3 && size(var, 3) > 1
            t = findfirst(==(date), ds[dims[3]][:])
            isnothing(t) && error("$date is not in $path")
        end
        data = Float64.(coalesce.(ndims(var) == 3 ? var[:, :, t] : var[:, :], NaN))
        return λs, φs, data
    end
end

# The nearest file point (i, j) of every target point, longitudes regular and round the globe
function reanalysis_index_map(λs, φs, λ, φ)
    Δλ = λs[2] - λs[1]
    isapprox(length(λs) * Δλ, 360; atol = Δλ) || error("The wind file's longitudes do not go round the globe")
    is = [mod(round(Int, (x - λs[1]) / Δλ), length(λs)) + 1 for x in λ]
    js = [argmin(abs.(φs .- y)) for y in φ]
    return is, js
end

"""
    reanalysis_daily_wind_stress(dataset, day, λ, φ; maps, air_density, drag, region = nothing, dir = nothing)

The day's mean wind stress ρₐ C |U| U (N/m², east and north) and mean wind speed (m/s) at the points (λ, φ) (arrays of
the target cells' longitudes and latitudes), from the 8 three-hourly 10 m winds of `dataset` (`MultiYearJRA55()`, or
`ERA5HourlySingleLevel()` with `region = reanalysis_era5_region`). `maps` (a Dict) keeps the index map, built once per
dataset and target grid. East and north are the target grid's only if its cells are aligned with them (GLORYS's are;
the model's are rotated: see reanalysis_to_grid_axes).
"""
function reanalysis_daily_wind_stress(dataset, day, λ, φ; maps, air_density, drag, region = nothing, dir = nothing)
    τx, τy, U = zeros(size(λ)), zeros(size(λ)), zeros(size(λ))
    for hour in 0:3:21
        date = DateTime(day) + Hour(hour)
        λs, φs, u = reanalysis_wind_read(:eastward_velocity, dataset, date; region, dir)
        _, _, v   = reanalysis_wind_read(:northward_velocity, dataset, date; region, dir)
        key = (typeof(dataset), size(λ))
        haskey(maps, key) || (maps[key] = reanalysis_index_map(λs, φs, λ, φ))
        is, js = maps[key]
        ue = [u[is[c], js[c]] for c in CartesianIndices(is)]
        vn = [v[is[c], js[c]] for c in CartesianIndices(is)]
        speed = hypot.(ue, vn)
        τx .+= air_density * drag .* speed .* ue ./ 8
        τy .+= air_density * drag .* speed .* vn ./ 8
        U  .+= speed ./ 8
    end
    return τx, τy, U
end

# East and north components on a rotated grid's own axes (the model's conformal-conic cells), as Oceananigans'
# intrinsic_vector: x = e cos θ − n sin θ, y = e sin θ + n cos θ, θ = rotation_angle at the cell centre. Arrays (Nx, Ny).
function reanalysis_to_grid_axes(e, n, grid)
    g = grid isa ImmersedBoundaryGrid ? grid.underlying_grid : grid
    θ = [Oceananigans.Operators.rotation_angle(i, j, g) for i in 1:size(e, 1), j in 1:size(e, 2)]
    return e .* cos.(θ) .- n .* sin.(θ), e .* sin.(θ) .+ n .* cos.(θ)
end
