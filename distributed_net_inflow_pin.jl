# The barotropic net-inflow pin (`target_transport = NetInflow(...)` on `GravityWaveRadiation` boundaries, used by the
# volume control) on a split grid, for Oceananigans 0.118.3. Included into
# Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces (setup.jl), whose names it uses; to go to
# Oceananigans (barotropic_targeted_transport.jl), where distributed grids are refused for now.
#
# Serially, one kernel sums the net inflow Q and the weight L over the open sides and shifts every wet boundary column
# by -s Hᵖ (Q - target) / L. Split, each rank sums its own part of the sides, the two sums go through one all_reduce,
# and every rank applies the same shift: to its own columns and to those in its halos on the sides it shares with a
# neighbour, which it steps itself between halo exchanges. Every rank must hold a NetInflow side (true with a split in
# x when the open sides are south and north, as here), or it would not take part in the all_reduce.

using Oceananigans.BoundaryConditions: NetInflow, get_target_transport
using Oceananigans.Architectures: child_architecture, on_architecture
using Oceananigans.DistributedComputations: Distributed
using Oceananigans.Grids: halo_size

targeted_net_inflow(bc) = targeted_side(bc) && get_target_transport(bc.classification.scheme) isa NetInflow

function HydrostaticFreeSurfaceModels.validate_free_surface_boundary_conditions(::SplitExplicitFreeSurface,
                                                                              boundary_conditions,
                                                                              grid::DistributedGrid)
    U = get(boundary_conditions, :U, nothing)
    V = get(boundary_conditions, :V, nothing)
    conditions = (side_condition(U, :west), side_condition(U, :east), side_condition(V, :south), side_condition(V, :north))
    for bc in conditions
        if targeted_side(bc) && !targeted_net_inflow(bc)
            throw(ArgumentError("On distributed grids, `target_transport` on `GravityWaveRadiation` boundary conditions " *
                                "is supported as a `NetInflow` only."))
        end
    end
    return nothing
end

# Range of the columns along a face: the rank's own, and its halo on a side shared with a neighbour
connected_left(::Type{TwoSided{L, R}}) where {L, R} = L === Connected
connected_left(T) = false
connected_right(::Type{TwoSided{L, R}}) where {L, R} = R === Connected
connected_right(T) = false

function face_range(T, N, H)
    first = connected_left(T)  ? 1 - H : 1
    last  = connected_right(T) ? N + H : N
    return first, last
end

# The rank's own part of Q = Σ s ∫ U dl and L = Σ ∫ Hᵖ dl, in sums[1] and sums[2] (one workgroup, fixed order)
@kernel function _net_inflow_partial_sums!(sums, U, V, grid, p, sʷ, sᵉ, sˢ, sⁿ)
    t = @index(Local, Linear)
    workgroup_size = @uniform prod(@groupsize())
    ΣQ = @localmem eltype(grid) (workgroup_size,)
    ΣL = @localmem eltype(grid) (workgroup_size,)

    Q = zero(grid)
    L = zero(grid)
    for j in t:workgroup_size:size(grid, 2)
        Δyʷ = abs(sʷ) * wet_face_width(1, j, grid, Val(:x))
        Δyᵉ = abs(sᵉ) * wet_face_width(size(grid, 1) + 1, j, grid, Val(:x))
        @inbounds Q += sʷ * U[1, j, 1] * Δyʷ + sᵉ * U[size(grid, 1) + 1, j, 1] * Δyᵉ
        L += Δyʷ * column_depthᶠᶜᵃ(1, j, grid)^p + Δyᵉ * column_depthᶠᶜᵃ(size(grid, 1) + 1, j, grid)^p
    end
    for i in t:workgroup_size:size(grid, 1)
        Δxˢ = abs(sˢ) * wet_face_width(i, 1, grid, Val(:y))
        Δxⁿ = abs(sⁿ) * wet_face_width(i, size(grid, 2) + 1, grid, Val(:y))
        @inbounds Q += sˢ * V[i, 1, 1] * Δxˢ + sⁿ * V[i, size(grid, 2) + 1, 1] * Δxⁿ
        L += Δxˢ * column_depthᶜᶠᵃ(i, 1, grid)^p + Δxⁿ * column_depthᶜᶠᵃ(i, size(grid, 2) + 1, grid)^p
    end
    @inbounds ΣQ[t] = Q
    @inbounds ΣL[t] = L
    @synchronize

    if t == 1
        Q = zero(grid)
        L = zero(grid)
        for m in 1:workgroup_size
            @inbounds Q += ΣQ[m]
            @inbounds L += ΣL[m]
        end
        @inbounds sums[1] = Q
        @inbounds sums[2] = L
    end
end

# Each wet column of a side with inflow sign s, halo columns i₁:i₂ (j₁:j₂) included, moves by -s Hᵖ shift
@kernel function _shift_net_inflow!(U, V, grid, p, sʷ, sᵉ, sˢ, sⁿ, i₁, i₂, j₁, j₂, shift)
    t = @index(Local, Linear)
    workgroup_size = @uniform prod(@groupsize())
    for j in j₁ + t - 1:workgroup_size:j₂
        @inbounds U[1, j, 1]                 -= sʷ * shift * depth_weightᶠᶜᵃ(1, j, grid, p)
        @inbounds U[size(grid, 1) + 1, j, 1] -= sᵉ * shift * depth_weightᶠᶜᵃ(size(grid, 1) + 1, j, grid, p)
    end
    for i in i₁ + t - 1:workgroup_size:i₂
        @inbounds V[i, 1, 1]                 -= sˢ * shift * depth_weightᶜᶠᵃ(i, 1, grid, p)
        @inbounds V[i, size(grid, 2) + 1, 1] -= sⁿ * shift * depth_weightᶜᶠᵃ(i, size(grid, 2) + 1, grid, p)
    end
end

struct DistributedNetInflowPin{A, S, K1, A1, K2, A2, T}
    arch       :: A
    sums       :: S    # the rank's (Q, L), on the device
    sum!       :: K1
    sum_args   :: A1
    shift!     :: K2
    shift_args :: A2
    target     :: T
end

# The target and exponent of the ranks that hold a NetInflow side; ranks without one take part with zeros
function global_net_inflow_target(arch, targets, grid, signs)
    FT = eltype(grid)
    holds = any(!iszero, signs)
    target, p = holds ? net_inflow_target(targets, grid) : (zero(FT), zero(FT))
    total = all_reduce(+, FT[holds * target, holds * p, holds], arch)
    total[3] > 0 || return nothing
    return total[1] / total[3], total[2] / total[3]
end

function configure_net_inflow_pin(arch::Distributed, grid, U, V, targets)
    signs = net_inflow_signs(targets)
    target_and_exponent = global_net_inflow_target(arch, targets, grid, signs)
    isnothing(target_and_exponent) && return nothing
    target, p = target_and_exponent

    Nx, Ny, _ = size(U.grid)
    Hx, Hy, _ = halo_size(U.grid)
    TX, TY, _ = topology(U.grid)
    i₁, i₂ = face_range(TX, Nx, Hx)
    j₁, j₂ = face_range(TY, Ny, Hy)

    workgroup = StaticSize((256,))
    sums = on_architecture(child_architecture(arch), zeros(eltype(grid), 2))
    sum!   = _net_inflow_partial_sums!(device(arch), workgroup, workgroup)
    shift! = _shift_net_inflow!(device(arch), workgroup, workgroup)
    sum_args   = convert_to_device(arch, (sums, U, V, grid, p, signs...))
    shift_args = convert_to_device(arch, (U, V, grid, p, signs..., i₁, i₂, j₁, j₂))

    return DistributedNetInflowPin(arch, sums, sum!, sum_args, shift!, shift_args, target)
end

function pin_barotropic_face!(pin::DistributedNetInflowPin)
    pin.sum!(pin.sum_args...)
    Q, L = all_reduce(+, Array(pin.sums), pin.arch)
    shift = ifelse(L > 0, (Q - pin.target) / L, zero(Q))
    pin.shift!(pin.shift_args..., shift)
    return nothing
end

# After the barotropic step, step_free_surface! starts an asynchronous halo fill of (U, V) and then re-pins the faces,
# halo columns included. The pending exchange is unpacked later (synchronize_communication!, from the next step's
# wait_free_surface_communication! and the buffer recompute), which puts back the owners' values from before the pin in
# the halo columns at the seams of the open sides: 1 and 2 GPUs then differ there (2026-12-16, 2hW: η 4e-3, u, v 3e-3 to
# 6e-3 at (34–35, 1) from the first output, with follow_glorys_volume = true; exactly 0 without it, 2hR). Here the pin is
# followed by a synchronous exchange of the communicated sides only (no open-side refill, which would undo the pin), so
# the halos hold the owners' pinned columns and a later unpack of the same buffers changes nothing.
# CliMA/Oceananigans.jl#6307 (aklocker42, open) fixes the same thing upstream (synchronize before the shift, and unpack
# each asynchronous fill once): remove this file once a release with #6307 reaches PanArctic.

using Oceananigans.BoundaryConditions: FieldBoundaryConditions as _FieldBoundaryConditions, PBC as _PBC, DCBC as _DCBC,
                                       fill_halo_regions! as _fill_halo_regions!
using Oceananigans.Fields: Field as _Field, location as _location

function fill_connected_halos!(field)
    bcs = field.boundary_conditions
    connected(bc) = bc isa Union{_PBC, _DCBC} ? bc : nothing
    connected_bcs = _FieldBoundaryConditions(connected(bcs.west), connected(bcs.east),
                                             connected(bcs.south), connected(bcs.north), nothing, nothing, nothing)
    LX, LY, LZ = _location(field)
    connected_field = _Field{LX, LY, LZ}(field.grid, field.data, connected_bcs, field.indices,
                                         field.operand, field.status, field.communication_buffers)
    _fill_halo_regions!(connected_field)   # waits for the pending asynchronous fill, then exchanges synchronously
    return nothing
end

function enforce_barotropic_transport_targets!(arch::Distributed, grid, U, V, targets)
    isnothing(targets) && return nothing
    pin_barotropic_faces!(configure_face_pins(arch, grid, U, V, targets))
    fill_connected_halos!(U)
    fill_connected_halos!(V)
    return nothing
end
