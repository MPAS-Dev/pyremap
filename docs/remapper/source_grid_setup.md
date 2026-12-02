# Source Grid Setup
```{index} single: Remapper; Source Grid Setup
```

How to set up the source grid for remapping.

## Overview
The source grid defines the spatial representation of the data to be remapped. It can be created from various grid types, such as latitude-longitude grids, MPAS meshes, or projected grids.

## Methods
- `src_from_lon_lat`: Read a latitude-longitude grid (with 1D or 2D latitude
  and longitude) from a file.
- `src_from_mpas`: Read an MPAS mesh from a file.  `mesh_type` is `'cell'`
  (the default), `'edge'` or `'vertex'`.
- `src_from_proj`: Read a projection grid from a file with 1D `x` and `y`
  coordinates.  The projection is given either as a proj string (`proj_str`)
  or as the name of a global attribute in the file that holds one
  (`proj_attr`).

These methods record which grid to use.  The source descriptor is created when
`build_map()`, `prepare_map()`, `ncremap()` or `remap_numpy()` is called.

## Example
```python
from pyremap import Remapper

remapper = Remapper()
remapper.src_from_lon_lat('grid_file.nc', lon_var='lon', lat_var='lat')
```

## Regional vs. Global Grids
By default, both `src_from_lon_lat` and `dst_from_lon_lat` determine whether a
1D lat/lon grid is regional or global automatically, based on whether the grid
is periodic in longitude (i.e. its longitudes wrap a full circle). Latitude
extent does not affect this: a zonally periodic but latitude-bounded grid (a
polar cap or zonal band) is treated as global so that longitude wraps across
the antimeridian.  Grids with 2D latitude and longitude are treated as
regional.

The optional `regional` argument overrides this auto-detection. Pass
`regional=True` to force a grid to be treated as regional or `regional=False`
to force it to be treated as global:
```python
remapper.src_from_lon_lat('grid_file.nc', regional=False)
```

## Setting Source Descriptor Directly
The `src_descriptor` attribute can be set directly to define the source grid.
This is useful when you already have a pre-defined grid descriptor or need
additional capabilities not provided in the `src_from_*()` methods.

### Example
```python
from pyremap import Remapper, LatLonGridDescriptor

lat_lon_descriptor = LatLonGridDescriptor.read(filename='grid_file.nc')
remapper = Remapper()
remapper.src_descriptor = lat_lon_descriptor
```

The descriptor can also be passed to the constructor:
`Remapper(src_descriptor=lat_lon_descriptor)`.
