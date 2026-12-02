# Destination Grid Setup
```{index} single: Remapper; Destination Grid Setup
```

How to set up the destination grid for remapping.

## Overview
The destination grid defines the spatial representation of the output data after remapping. It can also be created from various grid types.

## Methods
- `dst_from_lon_lat`: Read a latitude-longitude grid (with 1D or 2D latitude
  and longitude) from a file.
- `dst_global_lon_lat`: Create a global latitude-longitude grid with a given
  resolution in degrees.
- `dst_from_mpas`: Read an MPAS mesh from a file.
- `dst_from_points`: Read a collection of points from a file.
- `dst_from_proj`: Read a projection grid from a file.

As for the source grid, these methods record which grid to use and the
destination descriptor is created when `build_map()`, `prepare_map()`,
`ncremap()` or `remap_numpy()` is called.

## Example
```python
from pyremap import Remapper

remapper = Remapper()
remapper.dst_global_lon_lat(dlon=1.0, dlat=1.0)
```

## Setting `dst_descriptor` Directly
The `dst_descriptor` attribute can be set directly to define the destination
grid. This is useful when you already have a pre-defined grid descriptor
object or need functionality not provided by the `dst_from_*()` methods.

### Example
```python
from pyremap import Remapper, get_polar_descriptor

# Create a descriptor for a 10-km Antarctic stereographic grid
dst_descriptor = get_polar_descriptor(
    lx=6000.0, ly=5000.0, dx=10.0, dy=10.0, projection='antarctic'
)

# Set the destination descriptor directly
remapper = Remapper()
remapper.dst_descriptor = dst_descriptor
```
