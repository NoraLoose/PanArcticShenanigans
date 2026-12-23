# The wind stress over a run's ice from two reanalyses: JRA55-do (the model's forcing) and ERA5 (close to ERA-Interim,
# GLORYS12's), by region. Tests whether the ~1.8× ice–ocean stress (patch 291, claude/ice-speed-investigation.md) comes
# from the winds: with the same formula and coefficient for both, the ratio is the winds' alone.
#
#   julia --project=. analysis/wind_stress_over_ice.jl [config.toml]
#
# For every daily mean of the run: the model's ice concentration (arctic_sea_ice.jld2) and, at the same 8 times of the
# day (00, 03, …, 21 UTC; JRA55-do's 3-hourly instantaneous winds), each reanalysis's 10 m wind taken at the model's
# cell centres (nearest point of the file's own grid). Over the cells with ice (ℵ > extent_threshold), area-weighted means of
#   jra55_stress, era5_stress   ρₐ C |U|² with ρₐ = 1.225 kg/m³, C = 1.63e-3 (CORE's air–ice): N/m², daily mean of the 8
#   jra55_speed,  era5_speed    |U|, m/s
# Neutral, constant coefficient, the wind not relative to the ice: the forcings compared, not the model's stress.
# Writes wind_stress_over_ice_<set>.jld2 (diagnostics folder) and wind_stress_over_ice_<set>.md (figure folder: by
# month and over the run, ratio ERA5 / JRA55).
#
# Needs ERA5's 10 m winds for the run's days, 3-hourly, over WIND_STRESS_ERA5_REGION, downloaded beforehand by
# panarctic-tools/sandbox/download_era5_winds.jl (CDS credentials; NumericalEarth's test environment). JRA55 from the
# files the run used. CPU.

include("../config.jl")
include("../validation_config.jl")
include("../diagnostics/sea_ice.jl")

using Oceananigans
using Oceananigans.OutputReaders: OnDisk
using Oceananigans.Grids: λnode, φnode
using NumericalEarth
using NumericalEarth.DataWrangling: Metadatum, BoundingBox, metadata_path, NCDatasets
using NumericalEarth.DataWrangling.ERA5: ERA5HourlySingleLevel
using Dates, JLD2, Printf

# The box of the ERA5 download: the same in panarctic-tools/sandbox/download_era5_winds.jl (the file names include it)
const WIND_STRESS_ERA5_REGION = BoundingBox(longitude = (-180, 180), latitude = (43, 90))
const wind_stress_ρₐ = 1.225
const wind_stress_C  = 1.63e-3

isfile(sea_ice_output_file) || error("No sea-ice output $sea_ice_output_file: run panarctic.jl $config_file first")

wind_stress_grid = FieldTimeSeries(ocean_output_file, "η"; backend = OnDisk()).grid
wind_stress_Nx, wind_stress_Ny = size(wind_stress_grid)[1:2]
wind_stress_area = cell_areas(wind_stress_grid)
wind_stress_sets = [region_masks(wind_stress_grid; set) for set in region_set_names(validation)]
wind_stress_settings = sea_ice_settings(validation)
wind_stress_ccc = (Center(), Center(), Center())
wind_stress_λ = [λnode(i, j, 1, wind_stress_grid, wind_stress_ccc...) for i in 1:wind_stress_Nx, j in 1:wind_stress_Ny]
wind_stress_φ = [φnode(i, j, 1, wind_stress_grid, wind_stress_ccc...) for i in 1:wind_stress_Nx, j in 1:wind_stress_Ny]

# The saved sea-ice averages after the initial state, and the start of each (daily) window
wind_stress_keys, wind_stress_times = jldopen(sea_ice_output_file) do file
    keys_ = sort(filter(!=("serialized"), keys(file["timeseries/t"])), by = s -> parse(Int, s))
    keys_, [Float64(file["timeseries/t/$n"]) for n in keys_]
end
wind_stress_averages = findall(>(0), wind_stress_times)
config["output"]["average_hours"] == 24 || error("wind_stress_over_ice.jl expects daily averages")
wind_stress_start = DateTime(config["time"]["start_date"])
wind_stress_days = [wind_stress_start + Millisecond(round(Int, 1000 * wind_stress_times[n])) - Day(1)
                    for n in wind_stress_averages]

# A reanalysis's 10 m wind at one time, at the model's cell centres: the nearest point of the file's own longitudes
# (regular) and latitudes. Read from the NetCDF file directly, with the file's coordinates: NumericalEarth's ERA5 Field
# over longitude (−180, 180) has its grid at (−360, 0) while the data run from −180, a 180° shift (18 Dec; patch 296).
# The index map is built once per dataset.
wind_stress_maps = Dict{String, Any}()
wind_stress_netcdf_names = Dict(("jra55", :eastward_velocity) => "uas", ("jra55", :northward_velocity) => "vas",
                                ("era5", :eastward_velocity) => "u10", ("era5", :northward_velocity) => "v10")

function wind_stress_read(label, name, dataset, date, region)
    md = region === nothing ? Metadatum(name; dataset, date, dir_kw...) : Metadatum(name; dataset, date, region)
    path = metadata_path(md)
    isfile(path) || error("No $path: download it first (ERA5: panarctic-tools/sandbox/download_era5_winds.jl)")
    ds = NCDatasets.Dataset(path)
    coordinate(names) = (k = findfirst(n -> haskey(ds, n), names); isnothing(k) && error("No $(names) in $path"); names[k])
    λs = Float64.(ds[coordinate(("longitude", "lon"))][:])
    φs = Float64.(ds[coordinate(("latitude", "lat"))][:])
    var = ds[wind_stress_netcdf_names[(label, name)]]
    dims = NCDatasets.dimnames(var)
    (startswith(dims[1], "lon") && startswith(dims[2], "lat")) || error("Unexpected dimensions $dims in $path")
    t = 1
    if ndims(var) == 3 && size(var, 3) > 1
        times = ds[dims[3]][:]
        t = findfirst(==(date), times)
        isnothing(t) && error("$date is not in $path")
    end
    data = Float64.(coalesce.(ndims(var) == 3 ? var[:, :, t] : var[:, :], NaN))
    close(ds)
    return λs, φs, data
end

function wind_stress_at_cells(label, name, dataset, date, region)
    λs, φs, data = wind_stress_read(label, name, dataset, date, region)
    if !haskey(wind_stress_maps, label)
        Δλ = λs[2] - λs[1]
        isapprox(length(λs) * Δλ, 360; atol = Δλ) || error("$label: longitudes do not go round the globe")
        is = [mod(round(Int, (λ - λs[1]) / Δλ), length(λs)) + 1 for λ in wind_stress_λ]
        js = [argmin(abs.(φs .- φ)) for φ in wind_stress_φ]
        wind_stress_maps[label] = (is, js)
        @info @sprintf("%s: file grid %d × %d, longitudes %.3f to %.3f (%.4f°), latitudes %.2f to %.2f", label,
                       length(λs), length(φs), first(λs), last(λs), Δλ, minimum(φs), maximum(φs))
    end
    is, js = wind_stress_maps[label]
    return [data[is[c], js[c]] for c in CartesianIndices(is)]
end

# ## Every day

wind_stress_results = [Any[] for _ in wind_stress_sets]
jldopen(sea_ice_output_file) do file
    for (t, n) in enumerate(wind_stress_averages)
        day = wind_stress_days[t]
        ℵ = saved_centres(file["timeseries/ℵ/$(wind_stress_keys[n])"], wind_stress_Nx, wind_stress_Ny)
        τ = Dict(k => zeros(wind_stress_Nx, wind_stress_Ny) for k in ("jra55", "era5"))
        U = Dict(k => zeros(wind_stress_Nx, wind_stress_Ny) for k in ("jra55", "era5"))
        for hour in 0:3:21
            date = day + Hour(hour)
            for (label, dataset, region) in (("jra55", MultiYearJRA55(), nothing),
                                             ("era5", ERA5HourlySingleLevel(), WIND_STRESS_ERA5_REGION))
                u = wind_stress_at_cells(label, :eastward_velocity, dataset, date, region)
                v = wind_stress_at_cells(label, :northward_velocity, dataset, date, region)
                speed = hypot.(u, v)
                τ[label] .+= wind_stress_ρₐ * wind_stress_C .* speed .^ 2 ./ 8
                U[label] .+= speed ./ 8
            end
        end
        with_ice = map(x -> isfinite(x) && x > wind_stress_settings.extent_threshold, ℵ)
        for (s, regions) in enumerate(wind_stress_sets)
            R = length(regions.codes)
            stats = (jra55_stress = fill(NaN, R), era5_stress = fill(NaN, R), jra55_speed = fill(NaN, R),
                     era5_speed = fill(NaN, R))
            for (r, code) in enumerate(regions.codes)
                cells = regions.masks[code] .& with_ice
                any(cells) || continue
                a = wind_stress_area[cells]
                weighted(x) = sum(a .* x[cells]) / sum(a)
                stats.jra55_stress[r] = weighted(τ["jra55"])
                stats.era5_stress[r]  = weighted(τ["era5"])
                stats.jra55_speed[r]  = weighted(U["jra55"])
                stats.era5_speed[r]   = weighted(U["era5"])
            end
            push!(wind_stress_results[s], stats)
        end
        @info "Wind stress over the ice: $(Date(day))"
    end
end

# ## Files and tables

wind_stress_file(set) = joinpath(run_diagnostics_dir, "wind_stress_over_ice_$(lowercase(set)).jld2")

function wind_stress_mean(results, q, r, span)
    x = filter(isfinite, [getfield(results[t], q)[r] for t in span])
    return isempty(x) ? NaN : sum(x) / length(x)
end

for (s, regions) in enumerate(wind_stress_sets)
    results = [r for r in wind_stress_results[s]]
    save_diagnostics(wind_stress_file(regions.set), results, regions, wind_stress_grid;
                     dates = wind_stress_days, times = wind_stress_times[wind_stress_averages], average_hours = 24)
    T = length(results)
    months = unique(Date(year(d), month(d)) for d in wind_stress_days)
    spans  = [(Dates.format(m, "yyyy-mm"), findall(d -> Date(year(d), month(d)) == m, wind_stress_days)) for m in months]
    length(spans) > 1 && push!(spans, ("Whole run", collect(1:T)))

    io = IOBuffer()
    println(io, "# Wind stress over the ice, JRA55-do vs ERA5: $experiment, $(regions.set) regions\n")
    println(io, "Means of the daily values over the model's cells with ice (ℵ > $(wind_stress_settings.extent_threshold)); ",
            "ρₐ C |U|², C = $wind_stress_C, the 10 m wind at 00, 03, …, 21 UTC, nearest native point. N/m² and m/s.\n")
    for (label, span) in spans
        @printf(io, "## %s (%s to %s)\n\n", label, Date(wind_stress_days[first(span)]),
                Date(wind_stress_days[last(span)]) + Day(1))
        println(io, "| Region | Stress JRA55 | Stress ERA5 | JRA55 / ERA5 | Wind JRA55 | Wind ERA5 |")
        println(io, "|---|---|---|---|---|---|")
        for (r, code) in enumerate(regions.codes)
            m(q) = wind_stress_mean(results, q, r, span)
            isfinite(m(:jra55_stress)) || continue
            @printf(io, "| %s %s | %.3f | %.3f | %.2f | %.2f | %.2f |\n", code, regions.names[r], m(:jra55_stress),
                    m(:era5_stress), m(:jra55_stress) / m(:era5_stress), m(:jra55_speed), m(:era5_speed))
        end
        println(io)
    end
    table = String(take!(io))
    print(table)
    file = joinpath(figure_dir, "wind_stress_over_ice_$(lowercase(regions.set)).md")
    write(file, table)
    @info "Wrote $file"
end
