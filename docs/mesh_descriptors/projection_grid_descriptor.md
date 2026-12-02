# ProjectionGridDescriptor
```{index} single: Mesh Descriptors; ProjectionGridDescriptor
```

A descriptor for grids based on map projections.

## Overview
The `ProjectionGridDescriptor` class describes logically rectangular grids
with 1D `x` and `y` coordinates (in meters) in a map projection.  These grids
are always treated as regional.  See
[Polar Projections](../polar_projections/index.md) for common polar
stereographic projections and grids.

## Attributes
- `projection`: The `pyproj.Proj` map projection used for the grid.
- `x`, `y`: The coordinates of cell centers in the projection.
- `x_corner`, `y_corner`: The coordinates of cell corners in the projection.

## Methods
- `read`: Reads a projection grid from a file.
- `create`: Creates a projection grid from 1D arrays of `x` and `y` at cell
  centers.
- `to_scrip`: Converts the grid to a SCRIP file.
- `project_to_lat_lon`: Transforms `x` and `y` to latitude and longitude.

## Grid-Cell Corners
`read()` uses the CF `bounds` of the `x` and `y` variables to find the corners
of each grid cell in projection space when they are available and describe
contiguous cells.  Otherwise, corners are interpolated between cell centers
and extrapolated at the ends of the grid.  Corners are transformed from
projection space to latitude and longitude by `to_scrip()`.

## Example
```python
import numpy as np
import pyproj

from pyremap import ProjectionGridDescriptor

projection = pyproj.Proj(
    "+proj=stere +lat_ts=-71.0 +lat_0=-90 +lon_0=0.0 +k_0=1.0 "
    "+x_0=0.0 +y_0=0.0 +ellps=WGS84"
)
x = np.linspace(-3000e3, 3000e3, 601)
y = np.linspace(-2500e3, 2500e3, 501)
descriptor = ProjectionGridDescriptor.create(
    projection, x, y, mesh_name="6000x5000km_10km_Antarctic_stereo"
)
descriptor.to_scrip("grid.scrip.nc")
```
