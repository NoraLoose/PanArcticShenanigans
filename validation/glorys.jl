# GLORYS12 daily (or monthly) means on their own 1/12° grid, a validation dataset: read a variable, and build an
# Oceananigans latitude-longitude grid whose cells are GLORYS's cells, with GLORYS's levels and sea floor (deptho, as
# partial bottom cells), so the model's code runs on it: diagnostics/ (glorys_ocean_diagnostics!) and transports.jl
# (glorys_transports!), both for analysis/validation_diagnostics.jl.
# Needs `data_dir`, where the GLORYS downloads are (paths.jl: paths.toml or your paths_local.toml).

using NumericalEarth, Dates
using CopernicusMarine   # enables the GLORYS download extension
using NumericalEarth.DataWrangling: BoundingBox, Metadatum, NCDatasets, Downloads, default_download_directory, metadata_path
using NumericalEarth.DataWrangling: inpaint_mask!, NearestNeighborInpainting
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily, GLORYSMonthly, GLORYSStatic, GLORYS_dataset_variable_names
using .NCDatasets: Dataset, dimnames
using Printf
using Oceananigans.BoundaryConditions: fill_halo_regions!

glorys_dir = isempty(data_dir) ? default_download_directory(GLORYSDaily()) : data_dir

# GLORYS over the whole domain: one file per variable and day (or month), shared by every region and analysis
# (analysis/download_glorys.jl downloads them ahead)
glorys_domain_region() = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))

# The indices of `coordinates` (increasing) within `bounds`
function glorys_index_range(coordinates, bounds)
    first_index, last_index = findfirst(>=(bounds[1]), coordinates), findlast(<=(bounds[2]), coordinates)
    (isnothing(first_index) || isnothing(last_index) || first_index > last_index) &&
        error("GLORYS's domain files have no points in $bounds")
    return first_index:last_index
end

# A GLORYS variable over `region` (one day or month, or static), with NaN on land: (; lon, lat, depth, data). Cut out of
# the domain-wide file (downloaded if missing), unless `region` has files of its own from before (its static file is
# on disk): then from those, as before, so that regions computed earlier keep their exact cells.
function read_glorys(name, dataset, region; date = nothing)
    metadatum(file_region) = isnothing(date) ? Metadatum(name; dataset, region = file_region, dir = glorys_dir) :
                                               Metadatum(name; dataset, date, region = file_region, dir = glorys_dir)
    # The domain-wide region itself is always cut out of the domain-wide file: its static file is that file's, so
    # testing for it would read the whole file once it is there and only the cut before (deptho and a variable would
    # then differ by the rows outside `region`)
    domain = glorys_domain_region()
    whole_domain = region.longitude == domain.longitude && region.latitude == domain.latitude
    own_files = !whole_domain && isfile(metadata_path(Metadatum(:depth; dataset = GLORYSStatic(), region, dir = glorys_dir)))
    path = Downloads.download(metadatum(own_files ? region : glorys_domain_region()))
    ds   = Dataset(path)
    var  = ds[GLORYS_dataset_variable_names[name]]
    lon, lat = Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:])
    i = own_files ? eachindex(lon) : glorys_index_range(lon, region.longitude)
    j = own_files ? eachindex(lat) : glorys_index_range(lat, region.latitude)
    dims = dimnames(var)
    if "depth" in dims
        dims[1:3] == ("longitude", "latitude", "depth") || error("unexpected dimensions $dims in $path")
        data, depth = Float64.(coalesce.(var[i, j, :, 1], NaN)), Float64.(ds["depth"][:])
    else
        dims[1:2] == ("longitude", "latitude") || error("unexpected dimensions $dims in $path")
        data, depth = Float64.(coalesce.(ndims(var) == 3 ? var[i, j, 1] : var[i, j], NaN)), nothing
    end
    close(ds)
    return (; lon = lon[i], lat = lat[j], depth, data)
end

# Interfaces of GLORYS's levels (m below the surface), halfway between the level depths, the top one at the surface
function level_interfaces(depth)
    zf = vcat(0.0, (depth[1:end-1] .+ depth[2:end]) ./ 2)
    return vcat(zf, depth[end] + (depth[end] - zf[end]))
end

# Interfaces of GLORYS's levels for glorys_grid, the top one at the surface, such that every cell's centre (halfway
# between its interfaces) is at GLORYS's level depth: each interface is the mirror of the one above about the level
# between them. As NumericalEarth's native GLORYS grid (patch 167), so that a field sampled from it lands on the same
# depths; level_interfaces (still used for WOA23, whose first level is at the surface) puts the centres up to 6.4 m off
# GLORYS's depths.
function glorys_level_interfaces(depth)
    zf = accumulate((f, d) -> 2d - f, Float64.(depth); init = 0.0)
    issorted(vcat(0.0, zf); lt = ≤) || error("GLORYS's levels $depth give no increasing interfaces")
    return vcat(0.0, zf)
end

"""
    glorys_grid(region, date; sample = :temperature, dataset = GLORYSDaily())

GLORYS's cells over `region` (a `BoundingBox`): an `ImmersedBoundaryGrid` on the CPU with GLORYS's sea floor (deptho) as
partial bottom cells, periodic in longitude if the region goes all the way round. Returns the grid, the levels kept
(every level with ocean somewhere in the region, numbered from the surface down) and their depths (m). The levels are
read from the `sample` variable of `dataset` on `date`.
"""
function glorys_grid(region, date; sample = :temperature, dataset = GLORYSDaily())
    static  = read_glorys(:depth, GLORYSStatic(), region)
    sampled = read_glorys(sample, dataset, region; date)
    (static.lon ≈ sampled.lon && static.lat ≈ sampled.lat) || error("GLORYS's deptho and $sample are on different grids")

    lon, lat = static.lon, static.lat
    Δλ, Δφ = lon[2] - lon[1], lat[2] - lat[1]
    deptho = [isfinite(d) && d > 0 ? d : 0.0 for d in static.data]
    zf     = glorys_level_interfaces(sampled.depth)
    levels = 1:findlast(<(maximum(deptho)), zf[1:end-1])

    periodic  = isapprox(length(lon) * Δλ, 360; atol = Δλ / 2)
    west      = lon[1] - Δλ / 2
    east      = periodic ? west + 360 : lon[end] + Δλ / 2
    latitude  = vcat(lat .- Δφ / 2, min(90, lat[end] + Δφ / 2))   # faces; the last cell is cut at the pole
    underlying = LatitudeLongitudeGrid(CPU(); size = (length(lon), length(lat), length(levels)),
                                       longitude = (west, east), latitude,
                                       z = reverse(-zf[1:last(levels) + 1]),
                                       topology = (periodic ? Periodic : Bounded, Bounded, Bounded))
    grid = ImmersedBoundaryGrid(underlying, PartialCellBottom(-deptho))
    return grid, levels, sampled.depth[levels]
end

# A GLORYS variable of one day (or month, with GLORYSMonthly) on the levels of glorys_grid, in Oceananigans' order
# (bottom first); NaN on land
glorys_level_data(name, region, levels, date; dataset = GLORYSDaily()) =
    reverse(read_glorys(name, dataset, region; date).data[:, :, levels], dims = 3)

"""
    glorys_ocean_diagnostics!(days; settings, set_names)

GLORYS's heat, salt and freshwater content (diagnostics/ocean_content.jl) and T, S profiles (diagnostics/ts_profiles.jl)
of each day of `days`, or of each month they are in with means = "monthly" (validation.toml [datasets.GLORYS]), and each
region set of `set_names`, over the columns inside the model domain (domain.jl), kept in
<validation_dir>/<GLORYS or GLORYSMonthly>/<family>/<set>/<day or month>.jld2 (with the regions once in regions.jld2).
Periods already there are skipped, so runs over the same days share them. Needs domain.jl, diagnostics/ocean_content.jl,
diagnostics/ts_profiles.jl and validation_config.jl.
"""
function glorys_ocean_diagnostics!(days; settings, set_names)
    folder  = glorys_folder()
    dataset = glorys_means() == "monthly" ? GLORYSMonthly() : GLORYSDaily()
    periods = glorys_periods(days)
    region  = glorys_domain_region()
    grid, levels, depths = glorys_grid(region, first(periods); dataset)
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    @info @sprintf("GLORYS, %s means: %d × %d columns, %d levels; %d columns in the model domain", glorys_means(),
                   size(grid)[1:2]..., length(levels), count(within))
    # The level interfaces are stored with the settings, so that days computed on other levels are not reused
    level_interfaces = collect(znodes(grid.underlying_grid, Face()))
    for regions in sets, family in ocean_families
        save_dataset_regions(folder, family, regions, grid; level_depths = reverse(depths),
                             settings = (; family_file_settings(family, settings)..., level_interfaces))
    end

    T, S = CenterField(grid), CenterField(grid)
    for date in periods
        name = glorys_period_name(date)
        todo = [(regions, family) for regions in sets for family in ocean_families
                   if !isfile(period_file(folder, family, regions.set, name))]
        isempty(todo) && continue
        set!(T, glorys_level_data(:temperature, region, levels, date; dataset))
        set!(S, glorys_level_data(:salinity,    region, levels, date; dataset))
        for (regions, family) in todo
            result = ocean_family(family, grid, T, S, regions; settings)
            save_dataset_period(folder, family, regions.set, name, [result]; dates = [date])
        end
    end
end

# ## Transports through the sections of a run's config

# GLORYS's cells over a box around one section: the grid, the box and the levels kept (from the surface down)
function glorys_section_grid(lons, lats, date)
    region = BoundingBox(longitude = (minimum(lons) - 1, maximum(lons) + 1), latitude = (minimum(lats) - 1, maximum(lats) + 1))
    grid, levels, _ = glorys_grid(region, date; sample = :u_velocity)
    return grid, region, levels
end

# GLORYS's u, v, T, S of one day on the section's grid; the levels flipped to Oceananigans' order (bottom first). GLORYS
# has every variable at cell centres, so the velocity on a face is the mean of the two cells on either side.
#
# GLORYS has no data (NaN) on land and below its sea floor. The section's grid (PartialCellBottom of deptho) can still
# count some of those cells as water, mostly next to the sea floor and on steep slopes, so their faces are "open". Such
# a face is closed here, as in GLORYS itself: its velocity is 0 unless both cells have data. (NumericalEarth inpaints
# velocities too, for initial and boundary conditions; here that would carry water through GLORYS's sea floor.)
# T and S of the cells without data are inpainted as NumericalEarth does for GLORYS initial and boundary conditions
# (inpaint_mask!, NearestNeighborInpainting(Inf): same-depth neighbours first, then downward), never set to 0: with
# S = 0, a face between such a cell and a real one had S ≈ 17 and, with half the neighbour's velocity, carried spurious
# fresh water (Fram Strait on 1 Sep 2004: 162 faces below 50 m, +27 mSv; T = 0 hid it in the heat transports). Since
# such faces are now closed, the filled values do not enter the transports; they only keep T and S finite.
function glorys_section_fields(grid, region, levels, date)
    level_data(name) = glorys_level_data(name, region, levels, date)
    uᶜ, vᶜ = level_data(:u_velocity), level_data(:v_velocity)
    Nλ, Nφ, Nz = size(uᶜ)

    face_mean(a, b) = isfinite(a) && isfinite(b) ? (a + b) / 2 : 0.0   # closed unless both sides have data
    u, v = XFaceField(grid), YFaceField(grid)
    T, S = CenterField(grid), CenterField(grid)
    uᶠ = zeros(Nλ + 1, Nφ, Nz); uᶠ[2:Nλ, :, :] .= face_mean.(uᶜ[1:end-1, :, :], uᶜ[2:end, :, :])
    vᶠ = zeros(Nλ, Nφ + 1, Nz); vᶠ[:, 2:Nφ, :] .= face_mean.(vᶜ[:, 1:end-1, :], vᶜ[:, 2:end, :])
    set!(u, uᶠ); set!(v, vᶠ)
    glorys_inpainted!(T, level_data(:temperature)); glorys_inpainted!(S, level_data(:salinity))
    foreach(fill_halo_regions!, (u, v, T, S))
    return u, v, T, S
end

# A tracer on GLORYS's levels into `field`, with the cells without data (NaN) inpainted by NumericalEarth's own
# routine, the one it applies to GLORYS initial and boundary conditions
function glorys_inpainted!(field, data)
    set!(field, data)
    mask = Field{Center, Center, Center}(field.grid, Bool)
    set!(mask, Array{Bool}(isnan.(data)))
    inpaint_mask!(field, mask; inpainting = NearestNeighborInpainting(Inf))
    return field
end

"""
    glorys_transports!(days, config)

GLORYS's daily-mean transports through the sections of `config` (sections.toml), on GLORYS's own 1/12° grid
with the same code as the model's (transports.jl): for each section, an Oceananigans grid of GLORYS's cells over a box
around it, with GLORYS's levels and sea floor; then section_faces and section_transports give the faces, signs and
formulas the model uses (the same staircase rule, positive into the Arctic, the config's reference temperature and
salinity, NumericalEarth's reference density and heat capacity). GLORYS's daily means do not contain the covariance of
velocity and tracers within the day.

Kept in glorys_transport_dir(config) (validation_config.jl), a folder per set of sections and reference values, one
file per day: "date" and "transports/<section>_<quantity>" (in the units of transport_units). Days already there are
skipped. Downloads, once, small boxes around each section: daily uo, vo, thetao, so, and the static deptho.
"""
function glorys_transports!(days, config)
    dir = glorys_transport_dir(config)
    missing_days = filter(date -> !isfile(joinpath(dir, "$date.jld2")), days)
    isempty(missing_days) && return @info "GLORYS transports: all $(length(days)) days already in $dir"

    values = Dict(date => Dict{String, Float64}() for date in missing_days)
    for (name, lons, lats) in transport_sections(config)
        grid, region, levels = glorys_section_grid(lons, lats, first(missing_days))
        sᵘ, sᵛ = section_faces(grid, lons, lats)
        u_faces, v_faces, deepest = open_faces(grid, sᵘ, sᵛ)
        @info @sprintf("GLORYS, section %s: %d open faces at the surface, deepest %.0f m, %d levels",
                       name, length(u_faces) + length(v_faces), deepest, length(levels))
        for date in missing_days
            u, v, T, S = glorys_section_fields(grid, region, levels, date)
            for (key, field) in section_transports(grid, u, v, T, S, [(name, sᵘ, sᵛ)]; reference_values(config)...)
                compute!(field)
                values[date][key] = field[1, 1, 1]
            end
        end
    end

    for date in missing_days
        jldopen(joinpath(dir, "$date.jld2"), "w") do file
            file["date"] = string(date)
            for (key, value) in values[date]
                file["transports/$key"] = value
            end
        end
    end
    @info "GLORYS transports of $(length(missing_days)) days written to $dir"
end

# ## Sea ice

"""
    glorys_sea_ice_diagnostics!(days; settings, set_names, grid_date = first(days))

GLORYS's sea-ice area, extent, volume, thickness and speed (diagnostics/sea_ice.jl) on each day of `days`, from its
daily means of siconc, sithick, usi and vsi on its own 1/12° cells (the speed of its eastward and northward ice
velocity), over the columns inside the model domain (domain.jl), for each region set of `set_names`; kept in
<validation_dir>/GLORYS/sea_ice/<set>/<day>.jld2 (with the regions once in regions.jld2). Always the daily means (2-D,
small), whatever [datasets.GLORYS] means is; the cells and regions are those of the contents (glorys_grid of the period
of `grid_date`: pass the first day of the contents' days, so that no other 3-D file is read). Days already there are
skipped. Needs domain.jl, diagnostics/sea_ice.jl and validation_config.jl.
"""
function glorys_sea_ice_diagnostics!(days; settings, set_names, grid_date = nothing)
    isempty(days) && return @info "GLORYS sea ice: no day of [sea_ice] every_days in the period"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([something(grid_date, first(days))]));
                             dataset = glorys_means() == "monthly" ? GLORYSMonthly() : GLORYSDaily())
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    for regions in sets
        save_dataset_regions("GLORYS", "sea_ice", regions, grid; settings = sea_ice_file_settings(settings))
    end
    area = cell_areas(grid)
    Nx, Ny = size(grid)[1:2]

    for date in Date.(days)
        todo = [regions for regions in sets if !isfile(period_file("GLORYS", "sea_ice", regions.set, string(date)))]
        isempty(todo) && continue
        variable(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                          size(v.data) == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                          v.data)
        ℵ = variable(:sea_ice_concentration)
        h = variable(:sea_ice_thickness)
        speed = hypot.(variable(:sea_ice_u_velocity), variable(:sea_ice_v_velocity))   # NaN on land and open water
        for regions in todo
            result = sea_ice_statistics(area, ℵ, h, speed, regions; settings...)
            save_dataset_period("GLORYS", "sea_ice", regions.set, string(date), [result]; dates = [date])
        end
    end
end
