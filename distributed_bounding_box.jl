# NumericalEarth's BoundingBox of an OrthogonalSphericalShellGrid covers only this rank's piece of a split grid.
# nested_ocean_model reads the parent's sea floor over that box and regrids it onto the whole grid (regrid_bathymetry
# works on the global grid when the grid is split), which reads outside the data. Here the box covers the whole domain
# on every rank, as BoundingBox already does for other grids; the strips along the sides (`i` or `j` given) stay this
# rank's own. To go to NumericalEarth.
using NumericalEarth.DataWrangling: DataWrangling

function DataWrangling.BoundingBox(grid::DistributedConformalConicGrid; padding = 0, i = nothing, j = nothing)
    isnothing(i) && isnothing(j) &&
        return DataWrangling.BoundingBox(DistributedComputations.reconstruct_global_grid(grid); padding)
    i = something(i, 1:size(grid, 1) + 1)
    j = something(j, 1:size(grid, 2) + 1)
    return invoke(DataWrangling.BoundingBox, Tuple{OrthogonalSphericalShellGrid}, grid; padding, i, j)
end

# The strips along the open sides, where the parent (GLORYS) is read: those of the whole domain, the same on every rank.
# Only rank 0 downloads (NumericalEarth's download runs under @root), so every rank must ask for the same files; each
# rank then interpolates the strip onto its own part of the side. With a split in x only ([parallel] partition =
# [Px, 1]) every rank holds both open sides (south and north) and asks for them in the same order.
DataWrangling.boundary_strip_regions(grid::DistributedConformalConicGrid, width, padding) =
    DataWrangling.boundary_strip_regions(DistributedComputations.reconstruct_global_grid(grid), width, padding)
