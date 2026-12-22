# Shared setup for panarctic.jl and the plotting scripts (plotting/): settings, grid and dates.
# Included with `include("setup.jl")`; the config file is the first command-line argument (default config.toml).

include("config.jl")
include("domain.jl")   # domain_x, domain_y, domain_projection, φ_south

using NumericalEarth, Oceananigans, Oceananigans.Units
using Oceananigans.OrthogonalSphericalShellGrids: ConformalConicGrid
using Oceananigans.Architectures: on_architecture
using NumericalEarth.DataWrangling: GEBCO2026, ETOPO2022   # not exported by NumericalEarth
using Dates, CUDA
using CopernicusMarine   # enables the GLORYS download extension
using Oceananigans.DistributedComputations: Distributed, Partition, global_barrier
include("distributed_conformal_conic_grid.jl")   # until Oceananigans has it (CliMA/Oceananigans.jl, fjp/distributed-conformal-conic-grid)
include("distributed_bounding_box.jl")         # the region of the whole domain on every rank (NumericalEarth)
Base.include(Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces,
             joinpath(@__DIR__, "distributed_net_inflow_pin.jl"))   # the volume control's pin on a split grid (Oceananigans)
Base.include(Oceananigans.Models.HydrostaticFreeSurfaceModels,
             joinpath(@__DIR__, "distributed_open_boundary_columns.jl"))   # open-side boundary columns at the seams (Oceananigans)
Base.include(Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces,
             joinpath(@__DIR__, "oceananigans_extended_halos_connected_only.jl"))   # barotropic substeps off the open sides (Oceananigans #6691)

# Several GPUs (or CPUs): [parallel] partition = [Px, Py] splits the grid into Px × Py pieces, one per MPI rank, when
# launched on Px × Py ranks (e.g. oceananigans-hpc's tools/run_local.sh --gpus 4). Started as a single process (the
# plotting and analysis scripts), the grid is not split. Default [1, 1].
Px, Py = get(get(config, "parallel", Dict{String, Any}()), "partition", [1, 1])
Py == 1 || launched_ranks == 1 ||
    error("[parallel] partition = [Px, 1] for now: with a split in y, the ranks would ask for different strips of the parent, which only rank 0 downloads (distributed_bounding_box.jl)")
prefetching = @isdefined(prefetch_stage)   # prefetch.jl: the whole grid, on the CPU, without its sea floor
device_architecture = config["architecture"] == "GPU" && !prefetching ? GPU() : CPU()
arch = Px * Py == 1 || launched_ranks == 1 || prefetching ? device_architecture :
       Distributed(device_architecture; partition = Partition(Px, Py))
rank = arch isa Distributed ? arch.local_rank : 0

# ## Grid
#
# Polar stereographic (ConformalConicGrid, λ₀ = −40°) over the domain of domain.jl. Open boundaries on the Atlantic
# (j = 1) and Pacific (j = Ny) edges; east/west edges are land. `spacing_km` is the largest
# spacing (at the pole; cells shrink ~15% toward the Atlantic edge).

Nz      = config["grid"]["Nz"]
depth   = config["grid"]["depth"] * meters
spacing = config["grid"]["spacing_km"] * kilometers
include("vertical_grid.jl")   # [grid] vertical: "exponential" (default) or "glorys" (GLORYS12's 50 levels)
z       = vertical_discretization(config["grid"])

(x₁, x₂), (y₁, y₂) = domain_x, domain_y
grid_kw = (; size = (round(Int, (x₂ - x₁) / spacing), round(Int, (y₂ - y₁) / spacing), Nz),
             x = (x₁, x₂), y = (y₁, y₂), domain_projection..., z, halo = (7, 7, 7))
underlying_grid = ConformalConicGrid(arch; grid_kw...)

Nx, Ny = size(underlying_grid)[1:2]   # this rank's piece (the whole grid on one GPU)
# Sizes of the pieces along one direction (the last takes the remainder, as in rank_offsets)
function piece_sizes(N, P)
    first_pieces = [local_size(N, P, r) for r in 1:P-1]
    return join([first_pieces; N - sum(first_pieces; init = 0)], " + ")
end
@info "Grid: $(grid_kw.size[1]) × $(grid_kw.size[2]) × $Nz, largest spacing $(spacing / 1e3) km" *
      (arch isa Distributed ? ", split $Px × $Py into ($(piece_sizes(grid_kw.size[1], Px))) × ($(piece_sizes(grid_kw.size[2], Py)))" : "")

# Bathymetry ([grid] bathymetry), regridded on a CPU copy of the grid (the global file would otherwise go to the GPU:
# ~28 GB for GEBCO, too much for 40 GB cards):
# - "GEBCO2026" (default): 15″, includes IBCAO for the Arctic. First run downloads ~7.5 GB, and regridding a new grid
#   needs ~55 GB of memory (the global file is read in full); the result is cached, so later runs are quick.
# - "ETOPO": ETOPO 2022 (60″, NumericalEarth's default); cached.
# - "GLORYS": GLORYS's own sea floor (glorys_bathymetry.jl), so the gateways and sills have the depths GLORYS's
#   transports were computed over; recomputed each run.
# The cache does not depend on the architecture, so CPU and GPU runs share it.
include("glorys_bathymetry.jl")   # glorys_bottom_height; included here, not in the `if` below (world age)
bathymetry_kw = (; minimum_depth = 15, interpolation_passes = 2, major_basins = 1)
cpu_grid      = ConformalConicGrid(CPU(); grid_kw...)   # the whole grid, also when split: regridded once, then sliced
bathymetry    = get(config["grid"], "bathymetry", "GEBCO2026")
global_bottom_height() = if bathymetry == "GEBCO2026"
    regrid_bathymetry(cpu_grid, Metadatum(:bottom_height; dataset = GEBCO2026(), dir_kw...); bathymetry_kw...)
elseif bathymetry == "ETOPO"
    regrid_bathymetry(cpu_grid, Metadatum(:bottom_height; dataset = ETOPO2022(), dir_kw...); bathymetry_kw...)
elseif bathymetry == "GLORYS"
    glorys_bottom_height(cpu_grid; bathymetry_kw...)
else
    error("[grid] bathymetry must be \"GEBCO2026\", \"ETOPO\" or \"GLORYS\", not \"$bathymetry\"")
end

if prefetching   # the files the run reads depend only on the grid, not on its sea floor
    grid = underlying_grid
else
    # Split: rank 0 regrids first (and fills the cache), then the others read it; each keeps its own piece
    rank == 0 && (bottom_height = global_bottom_height())
    arch isa Distributed && global_barrier()
    rank == 0 || (bottom_height = global_bottom_height())
    i₀, j₀ = arch isa Distributed ? rank_offsets(arch, grid_kw.size) : (0, 0)

    # Bottom cells ([grid] bottom): "partial" (default) cuts the bottom cell at the sea floor; "full" uses whole cells
    # (the sea floor moves to the nearest cell face). The bottom jets that partial cells allowed (Oceananigans issue #6532)
    # are fixed in Oceananigans since #6538.
    bottom_kind = get(config["grid"], "bottom", "partial")
    bottom_kind in ("partial", "full") || error("[grid] bottom must be \"partial\" or \"full\", not \"$bottom_kind\"")
    Bottom = bottom_kind == "full" ? GridFittedBottom : PartialCellBottom
    grid = ImmersedBoundaryGrid(underlying_grid, Bottom(Array(interior(bottom_height, i₀+1:i₀+Nx, j₀+1:j₀+Ny, 1)));
                                active_cells_map = get(get(config, "test", Dict{String, Any}()), "active_cells_map", true))   # [test] active_cells_map = false: no map
    @info "Bathymetry: $bathymetry, $bottom_kind bottom cells"
end

# ## Dates
#
# The run goes from 00:00 on start_date to 00:00 on end_date (or to end_date's time of day, if it has one).
# Model time counts from 00:00 on start_date, as in nested_ocean_model, which starts the ocean and sea ice
# from GLORYS on start_date.

dataset    = GLORYSDaily()
start_date = DateTime(config["time"]["start_date"])
end_date   = DateTime(config["time"]["end_date"])
end_date > start_date || error("end_date ($end_date) must be after start_date ($start_date).")

seconds(Δ) = Dates.value(Millisecond(Δ)) / 1000
stop_time  = seconds(end_date - start_date)

# GLORYS daily means over the run and the region they are read from, for plotting/glorys_free_surface.jl.
dates   = floor(start_date, Day) : Day(1) : floor(end_date, Day)
region  = BoundingBox(longitude = (-180, 180), latitude = (φ_south, 90))

# GLORYS free surface on the model grid, for plotting/glorys_free_surface.jl.
glorys_free_surface() = FieldTimeSeries(Metadata(:free_surface; dates, dataset, region, dir_kw...), grid,
                                        inpainting=100, time_indices_in_memory=length(dates))
