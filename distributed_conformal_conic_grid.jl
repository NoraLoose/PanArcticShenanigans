# ConformalConicGrid on a Distributed architecture: each rank builds its own piece of the global grid.
#
# Oceananigans (0.118.3, and main on 2026-12-10) has no distributed ConformalConicGrid: given a Distributed
# architecture, ConformalConicGrid builds the full grid on every rank, and on_architecture(::Distributed, grid)
# copies the full grid to every rank. This file adds the missing method, the way Oceananigans' distributed
# TripolarGrid does for the same grid family, until it is proposed upstream (to
# src/OrthogonalSphericalShellGrids/distributed_conformal_conic_grid.jl, written so that it can move there as is).
#
# How: the conformal conic map is analytic. Cell i's x-node is x₁ + (i - ½)Δx, so the piece of a rank whose first
# cell is global cell i₀ + 1 is the same map with x₁ shifted by i₀ Δx (y likewise). Each rank fills its coordinates
# and metrics, halos included, from its shifted map: the halos then hold the neighbours' values (to round-off: the
# shifted x₁ is rounded once), with no communication. The partition can be in x, y or both (not z).
#
#     arch = Distributed(GPU(); partition = Partition(4, 2))
#     grid = ConformalConicGrid(arch; size = (Nx, Ny, Nz), x, y, z, ...)   # Nx, Ny: global sizes, as serially
#
# Also here, for the distributed grid: with_halo (used by SplitExplicitFreeSurface to widen the halos), similar,
# with_number_type, reconstruct_global_grid (the serial global grid, e.g. for regridding the bathymetry once) and
# constructor_arguments (the rank's own piece as a serial grid).

using Oceananigans
using Oceananigans.Architectures: architecture, child_architecture
using Oceananigans.DistributedComputations: DistributedComputations, Distributed, insert_connected_topology,
                                            local_size, concatenate_local_sizes
using Oceananigans.Grids: Grids, OrthogonalSphericalShellGrid, Bounded, halo_size, topology
using Oceananigans.OrthogonalSphericalShellGrids: OrthogonalSphericalShellGrids, ConformalConic, ConformalConicGrid

const _CCG = OrthogonalSphericalShellGrids

const DistributedConformalConicGrid{FT, TX, TY, TZ, Z, CC, FC, CF, FF} =
    OrthogonalSphericalShellGrid{FT, TX, TY, TZ, Z, <:ConformalConic, CC, FC, CF, FF, <:Distributed}

# The global map, exactly as the serial constructor builds it (upstream: factor this out of ConformalConicGrid and
# call it from both constructors).
function conformal_conic_mapping(FT, global_size;
                                 center = nothing,
                                 spacing = nothing,
                                 extent = nothing,
                                 x = nothing,
                                 y = nothing,
                                 standard_parallel = nothing,
                                 standard_parallels = nothing,
                                 central_longitude = nothing,
                                 latitude_of_origin = nothing,
                                 false_easting = 0,
                                 false_northing = 0,
                                 radius = Oceananigans.defaults.planet_radius)

    if !isnothing(center)
        center = _CCG.validate_conformal_conic_center(center, FT)
    end

    if isnothing(central_longitude)
        isnothing(center) && throw(ArgumentError("central_longitude is required when center is not supplied."))
        central_longitude = center[1]
    end

    if isnothing(latitude_of_origin)
        isnothing(center) && throw(ArgumentError("latitude_of_origin is required when center is not supplied."))
        latitude_of_origin = center[2]
    end

    projection = (; standard_parallel, standard_parallels, central_longitude, latitude_of_origin,
                    false_easting, false_northing, radius)

    temporary_map = ConformalConic(FT; projection..., x₁ = zero(FT), y₁ = zero(FT), Δx = one(FT), Δy = one(FT))
    x₁, y₁, Δx, Δy = _CCG.parse_conformal_conic_domain(FT, temporary_map, global_size; x, y, center, extent, spacing)

    return ConformalConic(FT; projection..., x₁, y₁, Δx, Δy)
end

# The same map with its first cell moved by (i₀, j₀) cells
shift_conformal_conic(m::ConformalConic{FT}, i₀, j₀) where FT =
    ConformalConic{FT}(m.central_longitude, m.latitude_of_origin, m.standard_parallel_1, m.standard_parallel_2,
                       m.false_easting, m.false_northing, m.radius, m.cone_constant, m.scale_constant,
                       m.origin_radius, m.x₁ + i₀ * m.Δx, m.y₁ + j₀ * m.Δy, m.Δx, m.Δy)

# Index of a rank's first cell minus one, in each direction (no communication: the sizes of the ranks before it,
# which `local_size` gives without the remainder that only the last rank takes)
function rank_offsets(arch::Distributed, global_size)
    Nx, Ny, _ = global_size
    ri, rj, _ = arch.local_index
    i₀ = sum((local_size(Nx, arch.partition.x, r) for r in 1:ri-1); init = 0)
    j₀ = sum((local_size(Ny, arch.partition.y, r) for r in 1:rj-1); init = 0)
    return i₀, j₀
end

# A rank's piece: a serial grid on the child architecture, with the rank's topology, filled from the shifted map,
# then given the Distributed architecture (as distribute_tripolar_grid does). The metric kernel fills the
# reciprocal metrics too; the outer constructor recomputes them from the metrics, with the same values.
function local_conformal_conic_grid(arch::Distributed, FT, local_map, local_sz, halo, local_topology, z)
    child_arch = child_architecture(arch)
    LX, LY, LZ = local_topology
    nx, ny, nz = local_sz
    Hx, Hy, Hz = halo

    piece = OrthogonalSphericalShellGrid(child_arch, FT; size = local_sz, z, radius = local_map.radius,
                                         halo, topology = local_topology, conformal_mapping = local_map)

    _CCG.fill_conformal_conic_coordinates_and_metrics!(piece)

    return OrthogonalSphericalShellGrid{LX, LY, LZ}(arch, nx, ny, nz, Hx, Hy, Hz, piece.Lz,
                                                    piece.λᶜᶜᵃ, piece.λᶠᶜᵃ, piece.λᶜᶠᵃ, piece.λᶠᶠᵃ,
                                                    piece.φᶜᶜᵃ, piece.φᶠᶜᵃ, piece.φᶜᶠᵃ, piece.φᶠᶠᵃ,
                                                    piece.z,
                                                    piece.Δxᶜᶜᵃ, piece.Δxᶠᶜᵃ, piece.Δxᶜᶠᵃ, piece.Δxᶠᶠᵃ,
                                                    piece.Δyᶜᶜᵃ, piece.Δyᶠᶜᵃ, piece.Δyᶜᶠᵃ, piece.Δyᶠᶠᵃ,
                                                    piece.Azᶜᶜᵃ, piece.Azᶠᶜᵃ, piece.Azᶜᶠᵃ, piece.Azᶠᶠᵃ,
                                                    piece.radius, local_map)
end

"""
    ConformalConicGrid(arch::Distributed, FT = Oceananigans.defaults.FloatType; size, z, kw...)

Return this rank's piece of the `ConformalConicGrid` that the same arguments give on a serial architecture.
`size` is the global size. The partition may be in x, y or both, not in z.
"""
function _CCG.ConformalConicGrid(arch::Distributed,
                                 FT::DataType = Oceananigans.defaults.FloatType;
                                 size,
                                 z,
                                 halo = nothing,
                                 topology = (Bounded, Bounded, Bounded),
                                 warn = true,
                                 projection...)

    _, _, Rz = arch.ranks
    Rz == 1 || throw(ArgumentError("ConformalConicGrid: a partition in z is not supported."))

    TX, TY, TZ = _CCG.validate_conformal_conic_topology(topology)
    global_sz  = Grids.validate_size(TX, TY, TZ, size)
    halo       = Grids.validate_halo(TX, TY, TZ, global_sz, halo)
    z          = Grids.validate_dimension_specification(TZ, z, :z, global_sz[3], FT)

    global_map = conformal_conic_mapping(FT, global_sz; projection...)
    _CCG.validate_conformal_conic_projected_domain(global_map, global_sz; warn = warn && arch.local_rank == 0)

    Rx, Ry, _  = arch.ranks
    ri, rj, _  = arch.local_index
    local_topology = (insert_connected_topology(TX, Rx, ri), insert_connected_topology(TY, Ry, rj), TZ)

    local_sz = local_size(arch, global_sz)
    i₀, j₀   = rank_offsets(arch, global_sz)
    local_map = shift_conformal_conic(global_map, i₀, j₀)

    return local_conformal_conic_grid(arch, FT, local_map, local_sz, halo, local_topology, z)
end

# The same piece with other halos, or another number type: rebuilt from the rank's own map, with no
# communication and without going through the global grid. (The serial with_halo and similar would treat the
# piece as a whole grid.)
function rebuild(grid::DistributedConformalConicGrid; FT = eltype(grid), halo = halo_size(grid))
    m = grid.conformal_mapping
    local_map = ConformalConic{FT}(map(f -> convert(FT, getfield(m, f)), fieldnames(ConformalConic))...)
    z = Grids.validate_dimension_specification(topology(grid, 3), Grids.cpu_face_constructor_z(grid), :z, size(grid, 3), FT)
    return local_conformal_conic_grid(architecture(grid), FT, local_map, size(grid), halo, topology(grid), z)
end

function Grids.with_halo(new_halo, grid::DistributedConformalConicGrid)
    halo = length(new_halo) == 3 ? new_halo : (new_halo..., halo_size(grid)[3])
    return rebuild(grid; halo)
end

Base.similar(grid::DistributedConformalConicGrid) = rebuild(grid)
Grids.with_number_type(FT, grid::DistributedConformalConicGrid) = rebuild(grid; FT)

# The rank's piece as a serial grid (e.g. what a per-rank output file describes)
function Grids.constructor_arguments(grid::DistributedConformalConicGrid)
    m = grid.conformal_mapping
    FT = eltype(grid)
    args = _CCG.OrderedDict(:architecture => child_architecture(architecture(grid)), :number_type => FT)
    kwargs = Dict(:size => size(grid),
                  :halo => halo_size(grid),
                  :x => (m.x₁, m.x₁ + convert(FT, grid.Nx) * m.Δx),
                  :y => (m.y₁, m.y₁ + convert(FT, grid.Ny) * m.Δy),
                  :z => Grids.cpu_face_constructor_z(grid),
                  :topology => (Bounded, Bounded, topology(grid, 3)),
                  :standard_parallels => (_CCG.radians_to_degrees(FT, m.standard_parallel_1),
                                          _CCG.radians_to_degrees(FT, m.standard_parallel_2)),
                  :central_longitude => _CCG.radians_to_degrees(FT, m.central_longitude),
                  :latitude_of_origin => _CCG.radians_to_degrees(FT, m.latitude_of_origin),
                  :false_easting => m.false_easting,
                  :false_northing => m.false_northing,
                  :radius => m.radius)
    return args, kwargs
end

# The serial global grid on the child architecture (collective: every rank must call it)
function DistributedComputations.reconstruct_global_grid(grid::DistributedConformalConicGrid)
    arch = architecture(grid)
    FT = eltype(grid)
    Nx, Ny, Nz = map(sum, concatenate_local_sizes(size(grid), arch))
    i₀, j₀ = rank_offsets(arch, (Nx, Ny, Nz))
    m = shift_conformal_conic(grid.conformal_mapping, -i₀, -j₀)
    return ConformalConicGrid(child_architecture(arch), FT;
                              size = (Nx, Ny, Nz),
                              halo = halo_size(grid),
                              x = (m.x₁, m.x₁ + convert(FT, Nx) * m.Δx),
                              y = (m.y₁, m.y₁ + convert(FT, Ny) * m.Δy),
                              z = Grids.cpu_face_constructor_z(grid),
                              topology = (Bounded, Bounded, topology(grid, 3)),
                              standard_parallels = (_CCG.radians_to_degrees(FT, m.standard_parallel_1),
                                                    _CCG.radians_to_degrees(FT, m.standard_parallel_2)),
                              central_longitude = _CCG.radians_to_degrees(FT, m.central_longitude),
                              latitude_of_origin = _CCG.radians_to_degrees(FT, m.latitude_of_origin),
                              false_easting = m.false_easting,
                              false_northing = m.false_northing,
                              radius = m.radius,
                              warn = false)
end
