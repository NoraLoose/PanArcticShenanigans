# GLORYS12 daily (or monthly) means on their own 1/12° grid, a validation dataset: read a variable, and build an
# Oceananigans latitude-longitude grid whose cells are GLORYS's cells, with GLORYS's levels and sea floor (deptho, as
# partial bottom cells), so the model's code runs on it: diagnostics/ (glorys_ocean_diagnostics!) and transports.jl
# (glorys_transports!), both for analysis/validation_diagnostics.jl.
# Needs `data_dir`, where the GLORYS downloads are (paths.jl: paths.toml or your paths_local.toml).

using NumericalEarth, Dates
using CopernicusMarine   # enables the GLORYS download extension
using NumericalEarth.DataWrangling: BoundingBox, Metadatum, NCDatasets, Downloads, default_download_directory
using NumericalEarth.DataWrangling: inpaint_mask!, NearestNeighborInpainting
using NumericalEarth.DataWrangling.GLORYS: GLORYSDaily, GLORYSMonthly, GLORYSStatic, GLORYS_dataset_variable_names
using .NCDatasets: Dataset, dimnames
using Printf
using Oceananigans.BoundaryConditions: fill_halo_regions!

glorys_dir = isempty(data_dir) ? default_download_directory(GLORYSDaily()) : data_dir

# A GLORYS variable over `region` (one day or month, or static), with NaN on land: (; lon, lat, depth, data)
function read_glorys(name, dataset, region; date = nothing)
    metadata = isnothing(date) ? Metadatum(name; dataset, region, dir = glorys_dir) :
                                 Metadatum(name; dataset, date, region, dir = glorys_dir)
    path = Downloads.download(metadata)
    ds   = Dataset(path)
    var  = ds[GLORYS_dataset_variable_names[name]]
    lon, lat = Float64.(ds["longitude"][:]), Float64.(ds["latitude"][:])
    dims = dimnames(var)
    if "depth" in dims
        dims[1:3] == ("longitude", "latitude", "depth") || error("unexpected dimensions $dims in $path")
        data, depth = Float64.(coalesce.(var[:, :, :, 1], NaN)), Float64.(ds["depth"][:])
    else
        dims[1:2] == ("longitude", "latitude") || error("unexpected dimensions $dims in $path")
        data, depth = Float64.(coalesce.(ndims(var) == 3 ? var[:, :, 1] : var[:, :], NaN)), nothing
    end
    close(ds)
    return (; lon, lat, depth, data)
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
    region  = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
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

# ## Sea-ice volume budget by region

# GLORYS's ice velocity (eastward: dim = 1, northward: dim = 2, at its cell centres, NaN on land and open water) on the
# faces of its cells, as diagnostics/sea_ice_transport.jl takes it: `f[i, j]` on the face west (dim = 1; face 1 is
# between columns Nx and 1, used only on a grid periodic in longitude) or south (dim = 2) of column (i, j). The mean of
# the two columns where both have ice, the one that has where only one does (the ice edge), 0 where neither has.
function glorys_ice_faces(c, dim)
    Nx, Ny = size(c)
    face_value(a, b) = isfinite(a) ? (isfinite(b) ? (a + b) / 2 : a) : (isfinite(b) ? b : 0.0)
    f = zeros(Nx, Ny)
    if dim == 1
        for j in 1:Ny, i in 1:Nx
            f[i, j] = face_value(c[i == 1 ? Nx : i - 1, j], c[i, j])
        end
    else
        for j in 2:Ny, i in 1:Nx
            f[i, j] = face_value(c[i, j-1], c[i, j])
        end
    end
    return f
end

"""
    glorys_sea_ice_budget!(days; set_names, grid_date = first(days))

GLORYS's ice volume and the volume carried into each region across its edges, every day of `days`, from its daily means
of siconc, sithick, usi and vsi on its own 1/12° cells, with the same code as the model's
(diagnostics/sea_ice_transport.jl: upwind and centred, faces between ocean columns, across the dateline too). Over its
regions inside the model domain; ice carried in from outside the domain (Bering Strait, the Atlantic) counts as
transport. Kept in <validation_dir>/GLORYS/sea_ice_budget/<set>/<day>.jld2: volume (m³), inflow and inflow_centred
(m³/s), one value per region. The rest of GLORYS's change of volume is its thermodynamics **and** its assimilation
increments (it assimilates concentration). Days already there are skipped. Needs domain.jl, diagnostics/sea_ice.jl,
diagnostics/sea_ice_transport.jl and validation_config.jl.
"""
function glorys_sea_ice_budget!(days; set_names, grid_date = first(days))
    isempty(days) && return @info "GLORYS sea-ice budget: no days"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([grid_date]));
                             dataset = glorys_means() == "monthly" ? GLORYSMonthly() : GLORYSDaily())
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    foreach(regions -> save_dataset_regions("GLORYS", "sea_ice_budget", regions, grid), sets)
    index  = [region_index(grid, regions) for regions in sets]
    area   = cell_areas(grid)
    faces  = sea_ice_budget_faces(grid)
    Nx, Ny = size(grid)[1:2]
    @info @sprintf("GLORYS sea-ice budget: %d × %d columns, %s in longitude, %d days", Nx, Ny,
                   faces.x_faces == 1:Nx ? "periodic" : "bounded", length(days))

    for date in Date.(days)
        todo = [s for (s, regions) in enumerate(sets)
                if !isfile(period_file("GLORYS", "sea_ice_budget", regions.set, string(date)))]
        isempty(todo) && continue
        variable(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                          size(v.data) == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                          v.data)
        q = sea_ice_volume_per_area(variable(:sea_ice_concentration), variable(:sea_ice_thickness))
        u = glorys_ice_faces(variable(:sea_ice_u_velocity), 1)
        v = glorys_ice_faces(variable(:sea_ice_v_velocity), 2)
        for s in todo
            regions = sets[s]
            volume = [sum(area[regions.masks[code]] .* q[regions.masks[code]]; init = 0.0) for code in regions.codes]
            inflow, inflow_centred = sea_ice_region_inflow(q, u, v, faces, index[s], length(regions.codes))
            save_dataset_period("GLORYS", "sea_ice_budget", regions.set, string(date),
                                [(; volume, inflow, inflow_centred)]; dates = [date])
        end
    end
end

# ## Ice drift split: ocean current under the ice + slip (diagnostics/sea_ice_drift_split.jl)

# The thickness-weighted mean of a GLORYS 3-D field (levels from the surface down, NaN without data) over the top
# `top_depth` metres, with the level interfaces of glorys_level_interfaces; NaN where no level of that span has data
function glorys_top_mean(data, depth, top_depth)
    zf = glorys_level_interfaces(depth)
    weights = [max(0.0, min(zf[k+1], top_depth) - zf[k]) for k in eachindex(depth)]
    total = zeros(size(data, 1), size(data, 2))
    covered = zeros(size(data, 1), size(data, 2))
    for k in findall(>(0), weights)
        layer = view(data, :, :, k)
        has_data = isfinite.(layer)
        total   .+= ifelse.(has_data, weights[k] .* layer, 0.0)
        covered .+= weights[k] .* has_data
    end
    return ifelse.(covered .> 0, total ./ max.(covered, eps()), NaN)
end

"""
    glorys_sea_ice_drift_split!(days; settings, set_names, top_depth, grid_date = first(days))

GLORYS's ice drift split by region, every day of `days`, from its daily means of siconc, usi, vsi and the 3-D uo, vo (all
at its cell centres, over the domain-wide box): `sea_ice_drift_split` with its top level (0.5 m, the level its ice drags
against; with its ice–ocean stress for drag coefficient `drag`, LIM2's 5e-3 against that level), and again (fields ending
`_top_cell`, no stress) with the current averaged over the top `top_depth` metres, the depth of
the model's top cell, so that the two models' currents are compared over the same depth. Kept in
<validation_dir>/GLORYS/sea_ice_drift_split/<set>/<day>.jld2; days already there are skipped. Downloads the 3-D uo and vo
of days not on disk (large). Needs domain.jl, diagnostics/sea_ice.jl, diagnostics/sea_ice_drift_split.jl and
validation_config.jl.
"""
function glorys_sea_ice_drift_split!(days; settings, set_names, top_depth, drag = 5e-3, grid_date = first(days))
    isempty(days) && return @info "GLORYS ice drift split: no days"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([grid_date])); dataset = GLORYSDaily())
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    for regions in sets
        save_dataset_regions("GLORYS", "sea_ice_drift_split", regions, grid;
                             settings = (; sea_ice_file_settings(settings)..., top_depth = Float64(top_depth),
                                         ice_ocean_drag = Float64(drag)))
    end
    area   = cell_areas(grid)
    Nx, Ny = size(grid)[1:2]

    for date in Date.(days)
        todo = [s for (s, regions) in enumerate(sets)
                if !isfile(period_file("GLORYS", "sea_ice_drift_split", regions.set, string(date)))]
        isempty(todo) && continue
        read_on_grid(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                              size(v.data)[1:2] == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                              v)
        ℵ  = read_on_grid(:sea_ice_concentration).data
        uᵢ = read_on_grid(:sea_ice_u_velocity).data
        vᵢ = read_on_grid(:sea_ice_v_velocity).data
        u3 = read_on_grid(:u_velocity)
        v3 = read_on_grid(:v_velocity)
        uₒ, vₒ = u3.data[:, :, 1], v3.data[:, :, 1]
        uₜ, vₜ = glorys_top_mean(u3.data, u3.depth, top_depth), glorys_top_mean(v3.data, v3.depth, top_depth)
        for s in todo
            regions = sets[s]
            top_level = sea_ice_drift_split(area, ℵ, uᵢ, vᵢ, uₒ, vₒ, regions; settings..., drag)
            top_cell  = sea_ice_drift_split(area, ℵ, uᵢ, vᵢ, uₜ, vₜ, regions; settings...)
            result = (; top_level..., current_along_top_cell = top_cell.current_along,
                        slip_along_top_cell = top_cell.slip_along, current_speed_top_cell = top_cell.current_speed,
                        slip_speed_top_cell = top_cell.slip_speed)
            save_dataset_period("GLORYS", "sea_ice_drift_split", regions.set, string(date), [result]; dates = [date])
        end
        @info "GLORYS ice drift split: $date"
    end
end

# ## Sea-ice energy budget and ocean kinetic energy under the ice (diagnostics/sea_ice_energetics.jl)

"""
    glorys_sea_ice_energetics!(days; settings, set_names, drag = 5e-3, air_drag = 1.63e-3, grid_date = first(days))

GLORYS's `sea_ice_energetics` and `ocean_kinetic_energy` by region, every day of `days`, from its daily means of siconc,
sithick, usi, vsi and the 3-D uo, vo on its own 1/12° cells (domain-wide box, regions inside the model domain), with
the same code as the model's (analysis/sea_ice_energetics.jl): its ice–ocean stress with `drag` (LIM2's 5e-3) against
its top level (0.5 m, as glorys_sea_ice_drift_split!), the wind work with ERA5's 10 m winds (a stand-in for GLORYS12's
ERA-Interim forcing; downloaded beforehand by panarctic-tools/sandbox/download_era5_winds.jl) and `air_drag`, its cells
aligned with east and north. Kept in <validation_dir>/GLORYS/sea_ice_energetics/<set>/<day>.jld2; days already there are
skipped (all are computed again if a setting changes). Downloads the 3-D uo and vo of days not on disk (large). Needs
domain.jl, diagnostics/sea_ice.jl, diagnostics/sea_ice_energetics.jl, diagnostics/reanalysis_winds.jl and
validation_config.jl.
"""
function glorys_sea_ice_energetics!(days; settings, set_names, drag = 5e-3, air_drag = 1.63e-3, grid_date = first(days))
    isempty(days) && return @info "GLORYS sea-ice energetics: no days"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([grid_date])); dataset = GLORYSDaily())
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    for regions in sets
        save_dataset_regions("GLORYS", "sea_ice_energetics", regions, grid;
                             settings = sea_ice_energetics_file_settings(settings; drag, air_drag))
    end
    area   = cell_areas(grid)
    Nx, Ny = size(grid)[1:2]
    ccc = (Center(), Center(), Center())
    λ = [λnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    maps = Dict{Any, Any}()

    for date in Date.(days)
        todo = [s for (s, regions) in enumerate(sets)
                if !isfile(period_file("GLORYS", "sea_ice_energetics", regions.set, string(date)))]
        isempty(todo) && continue
        read_on_grid(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                              size(v.data)[1:2] == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                              v)
        ℵ  = read_on_grid(:sea_ice_concentration).data
        h  = read_on_grid(:sea_ice_thickness).data
        uᵢ = read_on_grid(:sea_ice_u_velocity).data
        vᵢ = read_on_grid(:sea_ice_v_velocity).data
        u3 = read_on_grid(:u_velocity)
        v3 = read_on_grid(:v_velocity)
        zf = glorys_level_interfaces(u3.depth)
        Nk = size(u3.data, 3)
        τx, τy, _ = reanalysis_daily_wind_stress(ERA5HourlySingleLevel(), date, λ, φ; maps, region = reanalysis_era5_region,
                                                 air_density = sea_ice_energetics_settings.air_density, drag = air_drag)
        with_ice = map(x -> isfinite(x) && x > settings.extent_threshold, ℵ)
        cell(i, j, n) = ((n > Nk || !isfinite(u3.data[i, j, n]) || !isfinite(v3.data[i, j, n])) ? nothing :
                         (zf[n+1] - zf[n], u3.data[i, j, n]^2 + v3.data[i, j, n]^2))
        for s in todo
            regions = sets[s]
            terms = sea_ice_energetics(area, ℵ, h, uᵢ, vᵢ, u3.data[:, :, 1], v3.data[:, :, 1], τx, τy, regions;
                                       settings..., drag)
            ke = ocean_kinetic_energy(area, with_ice, regions, Nk, cell)
            save_dataset_period("GLORYS", "sea_ice_energetics", regions.set, string(date),
                                [(; terms..., ocean_kinetic_energy = ke)]; dates = [date])
        end
        @info "GLORYS sea-ice energetics: $date"
    end
end

"""
    glorys_sea_ice_energetics_by_concentration!(days; settings, drag = 5e-3, air_drag = 1.63e-3, grid_date = first(days))

GLORYS's `sea_ice_energetics` over classes of ice concentration and of ice speed within groups of PAN regions
(concentration_classes, speed_classes, diagnostics/sea_ice_energetics.jl), with the tilt work from its daily zos
(patch 314), every day of `days`, as glorys_sea_ice_energetics! (same coefficients, ERA5 winds, its 0.5 m level) without
the ocean's kinetic energy. Kept in <validation_dir>/GLORYS/sea_ice_energetics_concentration/{conc,speed}/<day>.jld2 with
its coefficients and class edges; a day whose files have other ones is computed again.
"""
function glorys_sea_ice_energetics_by_concentration!(days; settings, drag = 5e-3, air_drag = 1.63e-3,
                                                     grid_date = first(days))
    isempty(days) && return @info "GLORYS sea-ice energetics by class: no days"
    stored = (; ice_ocean_drag = Float64(drag), air_ice_drag = Float64(air_drag),
                extent_threshold = Float64(settings.extent_threshold),
                edges = Float64.(sea_ice_energetics_concentration_edges),
                speed_edges = Float64.(sea_ice_energetics_speed_edges), with_tilt = true)
    up_to_date(path) = isfile(path) &&
        jldopen(f -> all(haskey(f, string(k)) && f[string(k)] == v for (k, v) in pairs(stored)), path)
    todo = [d for d in Date.(days)
            if !all(up_to_date(period_file("GLORYS", "sea_ice_energetics_concentration", set, string(d)))
                    for set in ("CONC", "SPEED"))]
    isempty(todo) && return @info "GLORYS sea-ice energetics by class: all $(length(days)) days already there"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, _, _ = glorys_grid(region, first(glorys_periods([grid_date])); dataset = GLORYSDaily())
    pan  = region_masks(grid; set = "PAN", within = within_model_domain(grid))
    area = cell_areas(grid)
    Nx, Ny = size(grid)[1:2]
    ccc = (Center(), Center(), Center())
    λ = [λnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    φ = [φnode(i, j, 1, grid, ccc...) for i in 1:Nx, j in 1:Ny]
    maps = Dict{Any, Any}()
    for date in todo
        read_on_grid(name) = (v = read_glorys(name, GLORYSDaily(), region; date);
                              size(v.data)[1:2] == (Nx, Ny) || error("GLORYS's $name ($(size(v.data))) is not on the grid of its deptho ($Nx × $Ny)");
                              v)
        ℵ  = read_on_grid(:sea_ice_concentration).data
        h  = read_on_grid(:sea_ice_thickness).data
        uᵢ = read_on_grid(:sea_ice_u_velocity).data
        vᵢ = read_on_grid(:sea_ice_v_velocity).data
        uₒ = read_on_grid(:u_velocity).data[:, :, 1]
        vₒ = read_on_grid(:v_velocity).data[:, :, 1]
        ssh = read_on_grid(:free_surface)
        # ∇η on its lon–lat cells, east and north (as usi, vsi)
        R  = 6.371e6
        Δλ = deg2rad(ssh.lon[2] - ssh.lon[1])
        Δφ = deg2rad(ssh.lat[2] - ssh.lat[1])
        dx = [R * cosd(ssh.lat[j]) * Δλ for i in 1:Nx, j in 1:Ny]
        dy = fill(R * Δφ, Nx, Ny)
        ∂η∂x, ∂η∂y = centred_gradient(ssh.data, dx, dx, dy, dy)
        τx, τy, _ = reanalysis_daily_wind_stress(ERA5HourlySingleLevel(), date, λ, φ; maps, region = reanalysis_era5_region,
                                                 air_density = sea_ice_energetics_settings.air_density, drag = air_drag)
        for classes in (concentration_classes(pan, ℵ), speed_classes(pan, uᵢ, vᵢ))
            terms = sea_ice_energetics(area, ℵ, h, uᵢ, vᵢ, uₒ, vₒ, τx, τy, classes; settings..., drag, ∂η∂x, ∂η∂y)
            save_dataset_period("GLORYS", "sea_ice_energetics_concentration", classes.set, string(date), [terms];
                                dates = [date], codes = classes.codes, pairs(stored)...)
        end
        @info "GLORYS sea-ice energetics by class: $date"
    end
end

# ## Heat to lose before freezing (diagnostics/surface_heat.jl)

"""
    glorys_surface_heat!(days; set_names, grid_date = first(days))

GLORYS's `surface_heat` by region (heat to lose before freezing over the top 10, 25, 50 m; T and S of the top 10 m),
every day of `days`, from its daily 3-D T and S on its own cells over the domain-wide box, over its regions inside the
model domain. Kept in <validation_dir>/GLORYS/surface_heat/<set>/<day>.jld2; days already there are skipped (all are
computed again if the settings or GLORYS's levels change). Needs domain.jl, diagnostics/surface_heat.jl and
validation_config.jl.
"""
function glorys_surface_heat!(days; set_names, grid_date = first(days))
    isempty(days) && return @info "GLORYS surface heat: no days"
    region = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))
    grid, levels, _ = glorys_grid(region, Date(grid_date); dataset = GLORYSDaily())
    within = within_model_domain(grid)
    sets   = [region_masks(grid; set, within) for set in set_names]
    level_interfaces = collect(znodes(grid.underlying_grid, Face()))
    for regions in sets
        save_dataset_regions("GLORYS", "surface_heat", regions, grid;
                             settings = (; surface_heat_settings..., level_interfaces))
    end
    T, S = CenterField(grid), CenterField(grid)
    for date in Date.(days)
        todo = [regions for regions in sets if !isfile(period_file("GLORYS", "surface_heat", regions.set, string(date)))]
        isempty(todo) && continue
        set!(T, glorys_level_data(:temperature, region, levels, date))
        set!(S, glorys_level_data(:salinity,    region, levels, date))
        for regions in todo
            save_dataset_period("GLORYS", "surface_heat", regions.set, string(date), [surface_heat(grid, T, S, regions)];
                                dates = [date])
        end
        @info "GLORYS surface heat: $date"
    end
end
