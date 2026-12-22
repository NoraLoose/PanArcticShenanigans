# CliMA/Oceananigans.jl#6691 (Andreas Klocker, open, 20 Dec 2026), ported to Oceananigans 0.118.3 (patch 335): remove
# this file and its include in setup.jl once a release with #6691 reaches PanArctic.
#
# With `ExtendedHalos` (the default on a split grid), the barotropic substeps of the SplitExplicitFreeSurface were
# launched over `surface_kernel_parameters(grid)`, which spans the halos in every direction, the non-Connected ones
# included. Here y is TwoSided{Open, Open} (the Atlantic and Pacific sides), so on a split grid the substeps also step
# the open boundary rows and the y halos, which one GPU never steps: the transport there no longer is the one the
# boundary condition (and the net-inflow pin) sets. Symptom (22 Dec, 330–334): 2-GPU runs gain ~0.7 cm of mean η per
# hour from the first step while the pinned outflow grows (−27 Sv by day 1), with a 6–7 m/s jet where the seam meets
# the Atlantic side; the pin's sums are right (334), and the first owned difference is the barotropic V on that open
# row at initialization (333). #6691: launch over the `Connected` sides' halos only (the ranges `LocalHaloFilling`
# already uses). On one GPU nothing changes (the range is the interior: `Val(:xy)`).

materialized_kernel_parameters(::ExtendedHalos, grid, kernel_sizes) = KernelParameters(kernel_sizes...)
