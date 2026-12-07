# The NOAA/NSIDC Climate Data Record of passive-microwave sea-ice concentration (Meier et al., NOAA/NSIDC CDR, version 4;
# daily, 25 km, north polar stereographic; SSM/I and SSMIS from 1987), a validation dataset of the sea-ice diagnostics
# (diagnostics/sea_ice.jl): read one day, and map it onto a model grid's columns. Used by analysis/sea_ice_diagnostics.jl,
# which compares a run's concentration with it on the same columns (the observations have no sea floor to define the
# regions with, and their pole hole and coasts must be left out of the model as well).
#
# Downloads one file per day (~4 MB) from NCEI's THREDDS server into <validation_dir>/NOAA_CDR/raw (validation_config.jl).
#
# Mapping: each model column takes the observed cell it falls in, from the product's projection (NSIDC north polar
# stereographic: Hughes 1980 ellipsoid, true scale at 70°N, central meridian 45°W) and the file's own x and y coordinates,
# checked against the latitudes stored in the file (cdr_columns). Caveats: 25 km observations against the model's
# cells (the observed ice edge is smoother); passive microwave underestimates the concentration in summer (melt ponds).

using NumericalEarth.DataWrangling: NCDatasets, Downloads
using .NCDatasets: Dataset
using Dates
using Printf

const cdr_thredds = "https://www.ncei.noaa.gov/thredds"
const cdr_catalogs = Dict{Int, String}()

# COV_EXCL_START: downloads, faked by the tests (test/synthetic_data.jl)
# A download from NCEI, tried again after a pause when it fails (the THREDDS server is sometimes slow to answer);
# `fetch` makes the whole download each time
function cdr_with_retries(fetch, url; attempts = 3, pause_seconds = 30)
    for attempt in 1:attempts
        try
            return fetch()
        catch failure
            attempt == attempts && rethrow()
            @warn "NOAA/NSIDC CDR: $url failed ($(sprint(showerror, failure))); attempt $(attempt + 1) of $attempts in $pause_seconds s"
            sleep(pause_seconds)
        end
    end
end

function cdr_year_catalog(year)
    haskey(cdr_catalogs, year) && return cdr_catalogs[year]
    url = "$cdr_thredds/catalog/cdr/sea-ice-concentration/$year/catalog.xml"
    cdr_catalogs[year] = cdr_with_retries(() -> String(take!(Downloads.download(url, IOBuffer()))), url)
    return cdr_catalogs[year]
end
# COV_EXCL_STOP

"""
    cdr_file(date)

The path of the observed daily file of `date` in <validation_dir>/NOAA_CDR/raw: the one already there if there is one
(without asking NCEI), else downloaded; `nothing` if the record has no file for that day.
"""
function cdr_file(date)
    stamp = Dates.format(Date(date), "yyyymmdd")
    pattern = Regex("seaice_conc_daily_nh_[a-z0-9]+_$(stamp)_v[0-9]+r[0-9]+\\.nc")
    raw = raw_dir("NOAA_CDR")
    on_disk = isdir(raw) ? sort(filter(n -> endswith(n, ".nc") && occursin(pattern, n), readdir(raw))) : String[]
    isempty(on_disk) || return joinpath(raw, first(on_disk))
    # COV_EXCL_START: downloads, faked by the tests (test/synthetic_data.jl)
    names = sort(unique(m.match for m in eachmatch(pattern, cdr_year_catalog(year(date)))))
    isempty(names) && return nothing
    path = joinpath(raw_dir("NOAA_CDR"), first(names))
    if !isfile(path)
        partial = path * ".part"
        url = "$cdr_thredds/fileServer/cdr/sea-ice-concentration/$(year(date))/$(first(names))"
        cdr_with_retries(() -> Downloads.download(url, partial), url)
        mv(partial, path; force = true)
    end
    return path
    # COV_EXCL_STOP
end

first_variable(ds, candidates) = (name = findfirst(n -> haskey(ds, n), candidates);
                                  isnothing(name) ? nothing : candidates[name])

"""
    read_cdr(path; report = false)

One observed day: `(; concentration, x, y, latitude)`, the concentration in 0–1 on the product's grid with NaN on coasts,
land, lakes, missing values and the pole hole; x, y the cell centres (m); latitude the file's own (or `nothing`). The
pole hole (no satellite coverage north of ~87°N) is not a flag in these files: any observed value below 15 % north of
86°N is taken as the hole (there is no open water there in winter, and little in summer); `report` prints its raw values.
"""
function read_cdr(path; report = false)
    ds = Dataset(path)
    name = first_variable(ds, ["cdr_seaice_conc", "seaice_conc_cdr"])
    isnothing(name) && error("No CDR concentration variable in $path; it has: $(join(keys(ds), ", "))")
    raw  = ds[name]
    data = ndims(raw) == 3 ? raw[:, :, 1] : raw[:, :]
    # The cell centres (m); the product's documented 25 km grid when the file does not carry them
    x = haskey(ds, "xgrid") ? Float64.(ds["xgrid"][:]) : collect(-3837500.0:25000.0:3737500.0)
    y = haskey(ds, "ygrid") ? Float64.(ds["ygrid"][:]) : collect(5837500.0:-25000.0:-5337500.0)
    latitude_name = first_variable(ds, ["latitude", "lat"])
    latitude = isnothing(latitude_name) ? nothing : Float64.(ds[latitude_name][:, :])
    close(ds)
    isnothing(latitude) && @warn "No latitude in $path: the pole hole cannot be told from open water"
    size(data) == (length(x), length(y)) || error("Unexpected grid in $path: $(size(data)) values, $(length(x)) × $(length(y)) cells")

    concentration = map(v -> ismissing(v) || !(0 ≤ v ≤ 1) ? NaN : Float64(v), data)
    if !isnothing(latitude)
        hole = [latitude[k] ≥ 86 && !(isfinite(concentration[k]) && concentration[k] ≥ 0.15) for k in CartesianIndices(data)]
        report && @info "Pole hole: $(count(hole)) observed cells north of 86°N without ice; raw values there: " *
                        join(string.(unique(data[hole])[1:min(end, 8)]), ", ") * "; left out of model and observations"
        concentration[hole] .= NaN
    end
    return (; concentration, x, y, latitude)
end

# NSIDC north polar stereographic (Hughes 1980 ellipsoid, true scale at 70°N, central meridian 45°W; Snyder 1987)
function cdr_projection(λ, φ)
    a, e = 6378273.0, 0.081816153
    φc, λ₀ = deg2rad(70), deg2rad(-45)
    t(ϕ) = tan(π/4 - ϕ/2) / ((1 - e * sin(ϕ)) / (1 + e * sin(ϕ)))^(e/2)
    m(ϕ) = cos(ϕ) / sqrt(1 - e^2 * sin(ϕ)^2)
    ρ = a * m(φc) * t(deg2rad(φ)) / t(φc)
    return ρ * sin(deg2rad(λ) - λ₀), -ρ * cos(deg2rad(λ) - λ₀)
end

"""
    cdr_columns(observed, λ, φ, ocean)

The observed cell (indices into `observed.concentration`) of each `ocean` column at longitude λ and latitude φ (degrees):
two Int matrices, 0 outside the observed grid. Stops if the projection disagrees with the file's latitudes by more than
0.5° (25 km cells: under ~0.3° is expected).
"""
function cdr_columns(observed, λ, φ, ocean)
    (; x, y, latitude) = observed
    cell_x, cell_y = zeros(Int, size(λ)), zeros(Int, size(λ))
    for j in axes(λ, 2), i in axes(λ, 1)
        ocean[i, j] || continue
        px, py = cdr_projection(λ[i, j], φ[i, j])
        ix = round(Int, (px - x[1]) / (x[2] - x[1])) + 1
        iy = round(Int, (py - y[1]) / (y[2] - y[1])) + 1
        if 1 ≤ ix ≤ length(x) && 1 ≤ iy ≤ length(y)
            cell_x[i, j], cell_y[i, j] = ix, iy
        end
    end
    mapped = cell_x .> 0
    @info "NOAA/NSIDC CDR grid $(length(x)) × $(length(y)); $(count(mapped)) of $(count(ocean)) ocean columns inside it"
    if !isnothing(latitude) && any(mapped)
        mismatch = maximum(abs(latitude[cell_x[k], cell_y[k]] - φ[k]) for k in CartesianIndices(mapped) if mapped[k])
        @info @sprintf("NOAA/NSIDC CDR mapping check: largest latitude difference %.2f°", mismatch)
        mismatch > 0.5 && error("The polar-stereographic mapping disagrees with the file's latitudes; stopping")
    end
    return cell_x, cell_y
end

# The observed concentration on the model's columns (NaN outside the observed grid and where it is not valid)
cdr_on_columns(observed, cell_x, cell_y) = [cell_x[k] > 0 ? observed.concentration[cell_x[k], cell_y[k]] : NaN
                                            for k in CartesianIndices(cell_x)]
