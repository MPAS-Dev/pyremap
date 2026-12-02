# Smoothing with `expand_dist` and `expand_factor`
```{index} single: Remapper; Smoothing
```

`pyremap` provides a unique capability for controlled smoothing when writing out the destination mesh descriptor. This is achieved through the use of two optional attributes of the `Remapper`: `expand_dist` and `expand_factor`. The `Remapper` passes them to the `to_scrip()` method of the destination descriptor, which expands each destination cell outward from its center before the mapping file is built.

## Attributes Overview

- **`expand_dist`**:
  Specifies a distance in meters by which each grid cell is expanded. This can be provided as:
  - A single float value, which applies the same expansion distance to all grid cells.
  - A `numpy.ndarray` with one value per destination cell, allowing for cell-specific expansion distances.

- **`expand_factor`**:
  Specifies a factor by which to multiply the distance from the center of each grid cell to its corners. This can also be provided as:
  - A single float value, applying a uniform expansion factor to all grid cells.
  - A `numpy.ndarray` with one value per destination cell, enabling cell-specific expansion factors.

> **Note**: Both attributes are `None` by default, which is the same as `expand_dist = 0.0` and `expand_factor = 1.0` and results in no smoothing.  If both are given, each corner is moved to `expand_factor` times its original distance from the cell center plus `expand_dist`.

## Usage and Behavior

These attributes are particularly useful for producing highly controlled smoothing as part of the remapping process. By expanding grid cells either by a fixed distance (`expand_dist`) or in proportion to their size (`expand_factor`), users can fine-tune the smoothing effect to meet specific requirements.

## Combination with the `conserve` Method

The `expand_dist` and `expand_factor` attributes must be used in combination with the `conserve` remapping method. This is because they leverage the area-weighted interpolation mechanism inherent to this method.

## Unstructured Destination Meshes

Expanded cells no longer share corners with their neighbors, so with ESMF, smoothing works only when the destination is an unstructured mesh such as an MPAS mesh.  `ESMF_RegridWeightGen` fails for expanded logically rectangular grids such as lat-lon and projection grids.

## Example
```python
from pyremap import Remapper

remapper = Remapper(method="conserve")
remapper.src_from_lon_lat("grid.nc")
remapper.dst_from_mpas("mesh.nc", mesh_name="oQU240")
# expand each destination cell by 100 km in all directions
remapper.expand_dist = 100e3
remapper.build_map()
```
