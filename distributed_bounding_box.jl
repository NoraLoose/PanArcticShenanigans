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
