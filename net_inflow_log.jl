# [test] log_net_inflow = true (patch 334): NumericalEarth's `adjust_exterior_transport!` (pin 1017a62, unchanged in
# what it computes) plus a log line for each of its first 120 calls: on every rank, the rank's own partial sums q, w
# (before the reduction), then the reduced Q, W, the target net inflow and the shift applied to the depth means.
# Included into NumericalEarth.NestedModels by panarctic.jl. Why (22 Dec): split runs from fresh servers gain 0.7 cm of
# mean η per hour while reporting growing outflow; the first owned difference (halo test 333) is the barotropic V on
# the Atlantic open row next to the seam at initialization. If Q, W or the shift differ grossly between 1 and 2 GPUs,
# the pin on a split grid is the cause; if they agree, the boundary data near the seam is.
# NOTE: a method override persists in a session server: restart the server (`session.sh`) after a test that used it.

using Oceananigans.DistributedComputations: Distributed
using Printf

if !isdefined(@__MODULE__, :net_inflow_log_calls)
    const net_inflow_log_calls = Ref(0)
end
net_inflow_log_calls[] = 0   # count from this run's start

function adjust_exterior_transport!(depth_means, correction::ExteriorNetInflow)
    sides = keys(depth_means)
    areas, weights, factors = correction.face_areas, correction.face_weights, correction.depth_factors
    arch = architecture(correction.grid)
    q = sum(side -> inflow_sign(side) * sum(interior(depth_means[side].current) .* interior(areas[side])), sides;
            init = zero(correction.grid))
    w = sum(side -> sum(interior(weights[side])), sides; init = zero(correction.grid))
    # A rank that holds none of the open sides has `sides = ()`, but still joins the reductions
    Q = all_reduce(+, q, arch)
    W = all_reduce(+, w, arch)
    target = net_inflow_value(correction.net_inflow)
    shift = (Q - target) / W
    for side in sides
        Base.parent(depth_means[side].current) .-= inflow_sign(side) * shift .* Base.parent(factors[side])
    end
    net_inflow_log_calls[] += 1
    if net_inflow_log_calls[] ≤ 120
        rank = arch isa Distributed ? arch.local_rank : 0
        @info @sprintf("[net inflow %d, rank %d] sides %s: own q %.6e m³/s, w %.6e; Q %.6e m³/s, W %.6e, target %.6e, shift %.6e",
                       net_inflow_log_calls[], rank, string(sides), q, w, Q, W, target, shift)
    end
    return nothing
end
