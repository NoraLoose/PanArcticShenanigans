# Downloads, before a run, every file that panarctic.jl reads with the same config: GLORYS (the strips along the open
# sides, the initial state, the parent's sea floor, the sea ice and the free surface for the volume control), JRA55
# (atmosphere, radiation, rivers and icebergs) and the global bathymetry file. On the CPU, in one process, with the
# run's whole grid, so that it asks for exactly the files the run asks for, on one GPU or split over several; files
# already there are skipped. The run then only reads, and no GPU waits on a download.
#
# With "bathymetry", it regrids the sea floor onto the grid instead and caches it, as the run's first step would:
# no internet, but ~55 GB of memory for GEBCO.
#
#     julia --project=. prefetch.jl config.toml               # downloads, e.g. on a login node
#     julia --project=. prefetch.jl config.toml bathymetry    # regridding, e.g. on a compute node
#
# Downloads from Copernicus need COPERNICUSMARINE_SERVICE_USERNAME and COPERNICUSMARINE_SERVICE_PASSWORD (or a
# `copernicusmarine login`) on the machine.

prefetch_stage = length(ARGS) ≥ 2 ? ARGS[2] : "downloads"
prefetch_stage in ("downloads", "bathymetry") ||
    error("prefetch.jl config.toml [downloads | bathymetry], not \"$prefetch_stage\"")

include("setup.jl")   # with prefetch_stage: grid is the whole grid on the CPU, without its sea floor; dates, dir_kw

using Downloads, Printf
using NumericalEarth.DataWrangling: BoundaryPrescribedComponent, Metadata, Metadatum, PrescribedOcean,
                                    bracketing_dates, default_horizontal_padding, matching_bathymetry
using NumericalEarth.NestedModels: cells_spanning, default_relaxation_degrees

if prefetch_stage == "bathymetry"
    @info "Regridding the $bathymetry sea floor onto the $(grid_kw.size[1]) × $(grid_kw.size[2]) grid"
    global_bottom_height()   # cached in the field cache, where the run finds it
    @info "Sea floor regridded and cached"
    exit()
end

function prefetch_step(f, what)
    @info "$what ..."
    elapsed = @elapsed f()
    @info @sprintf("%s: done in %.1f minutes", what, elapsed / 60)
end


dir     = get(dir_kw, :dir, NumericalEarth.DataWrangling.default_download_directory(dataset))
padding = default_horizontal_padding(dataset)
region  = BoundingBox(grid; padding)   # the whole domain: also what each rank asks for when split

# As nested_ocean_simulation, nested_sea_ice_simulation (NumericalEarth) and parent_free_surface (volume_control.jl)
# with panarctic.jl's arguments
prefetch_step("GLORYS sea floor (parent)") do
    Downloads.download(matching_bathymetry(dataset; region, dir))
end

prefetch_step("GLORYS initial state, $(Date(start_date))") do
    PrescribedOcean(region, [start_date], dataset; architecture = CPU(), dir)
end

prefetch_step("GLORYS strips along the open sides, $(Date(start_date)) to $(Date(end_date))") do
    BoundaryPrescribedComponent(PrescribedOcean, grid, (start_date, end_date), dataset;
                                width = cells_spanning(grid, default_relaxation_degrees), padding,
                                sides = (:south, :north), dir, time_indices_in_memory = 2)
end

for name in (:sea_ice_thickness, :sea_ice_concentration, :sea_ice_u_velocity, :sea_ice_v_velocity)
    prefetch_step("GLORYS $name") do
        Downloads.download(Metadata(name; dataset, dates = bracketing_dates(dataset, name, (start_date, end_date)),
                                    region, dir))
    end
end

prefetch_step("GLORYS free surface (volume control)") do
    native = bracketing_dates(dataset, :free_surface, (start_date, end_date + Day(1)))
    Downloads.download(Metadata(:free_surface; dataset, dates = native, region, dir))
end

# As panarctic.jl's atmosphere, radiation and land
jra55 = (; dataset = MultiYearJRA55(), start_date, end_date = end_date + Day(1))
prefetch_step("JRA55 atmosphere") do
    JRA55PrescribedAtmosphere(CPU(); jra55..., dir_kw..., time_indices_in_memory = 2)
end
prefetch_step("JRA55 radiation") do
    JRA55PrescribedRadiation(CPU(); jra55..., dir_kw..., time_indices_in_memory = 2)
end
for name in (:river_freshwater_flux, :iceberg_freshwater_flux)
    prefetch_step("JRA55 $name") do
        Downloads.download(Metadata(name; jra55..., dir_kw...))
    end
end

# The global bathymetry file (regridded by `prefetch.jl config.toml bathymetry` or by the run)
if bathymetry in ("GEBCO2026", "ETOPO")
    prefetch_step("$bathymetry global file") do
        Downloads.download(Metadatum(:bottom_height; dataset = bathymetry == "GEBCO2026" ? GEBCO2026() : ETOPO2022(),
                                     dir_kw...))
    end
else
    @info "[grid] bathymetry = \"GLORYS\": its files come with the regridding (prefetch.jl config.toml bathymetry)"
end

@info "All files for $config_file are in place"
