# LatLonGridDescriptor
```{index} single: Mesh Descriptors; LatLonGridDescriptor
```

A descriptor for latitude-longitude grids.

## Overview
The `LatLonGridDescriptor` class is used to describe a latitude-longitude grid
where latitude and longitude are 1D coordinates.

## Attributes
- `lat`, `lon`: Latitude and longitude of cell centers.
- `lat_corner`, `lon_corner`: Latitude and longitude of cell corners, with one
  more value than `lat` and `lon`.
- `units`: `'degrees'` or `'radians'`.

## Methods
- `read`: Reads a latitude-longitude grid from a file.
- `create`: Creates a latitude-longitude grid from 1D arrays of corner
  latitude and longitude.
- `to_scrip`: Converts the grid to a SCRIP file.

The function `get_lat_lon_descriptor(dlon, dlat)` is a shortcut for creating a
global grid with a given resolution in degrees.

If `mesh_name` is not given, the grid is named after its resolution (e.g.
`0.5x0.5degree`).  If `regional` is not given, the grid is treated as global
if it is periodic in longitude and regional otherwise.

## Grid-Cell Corners
Remapping needs the corners of each grid cell, not just the cell centers.
When `read()` is used, corners come from the CF `bounds` attribute of the
latitude and longitude variables if it is present:
```
double lat(lat) ;
    lat:units = "degrees_north" ;
    lat:bounds = "lat_bnds" ;
double lat_bnds(lat, nbnd) ;
```
The bounds must describe contiguous cells (the upper edge of each cell is the
lower edge of the next), since a 1D lat/lon grid is described by 1D arrays of
corners.  If the `bounds` attribute is missing, points to a variable that is
not in the file, has the wrong shape, or describes cells with gaps or overlaps
between them, corners are instead interpolated between cell centers and
extrapolated at the ends of the grid, and a warning is raised in all but the
first of these cases.

Latitude corners never go past the poles, so on a grid with cell centers at
the poles, as in many reanalysis data sets, the polar cells end at the pole.

## Example
```python
import numpy as np

from pyremap import LatLonGridDescriptor, get_lat_lon_descriptor

# a global 1-degree grid from the latitude and longitude of cell corners
lat_corner = np.linspace(-90.0, 90.0, 181)
lon_corner = np.linspace(-180.0, 180.0, 361)
descriptor = LatLonGridDescriptor.create(lat_corner, lon_corner)
descriptor.to_scrip("grid.scrip.nc")

# the same grid made with the shortcut
descriptor = get_lat_lon_descriptor(dlon=1.0, dlat=1.0)

# a grid read from a file
descriptor = LatLonGridDescriptor.read(
    "grid.nc", lat_var_name="lat", lon_var_name="lon"
)
```
