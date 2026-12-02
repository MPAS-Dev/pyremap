# Remapping Data
```{index} single: Remapper; Remapping Data
```

How to remap data using the generated mapping file.

## Overview
Once the mapping file is created, it can be used to remap data from the source
grid to the destination grid.

## Methods
- `ncremap`: Use the NCO `ncremap` tool to remap a NetCDF file.  Options
  include `variable_list` (the variables to remap, all by default),
  `overwrite` and `renormalize`.  A point collection cannot be the source
  grid.
- `remap_numpy`: Remap an `xarray.Dataset` or `xarray.DataArray` in memory
  with sparse matrix multiplication and return the result.  Variables that
  don't have the source grid's dimensions are copied unchanged.

With `renormalize` (for `ncremap`) or `renormalization_threshold` (for
`remap_numpy`), source values that are missing (`NaN` for `remap_numpy`) are
left out, results are renormalized by the weight of valid source data, and
destination cells where that weight is below the threshold are masked.

## Attributes
- `map_filename`: The mapping file to use for remapping data.

To reuse a mapping file made earlier, set `map_filename` and the source and
destination grids, and skip `build_map()`.  `remap_numpy()` uses
`src_descriptor` and `dst_descriptor`, which the `src_from_*()` and
`dst_from_*()` methods only set up when `build_map()`, `prepare_map()` or
`ncremap()` is called, so set these attributes directly in this case.

## Example
```python
import xarray as xr

from pyremap import Remapper

remapper = Remapper(method="bilinear")
remapper.src_from_mpas("mesh.nc", mesh_name="oQU240")
remapper.dst_global_lon_lat(dlon=1.0, dlat=1.0)
remapper.build_map()

# remap a file with ncremap
remapper.ncremap("input.nc", "output.nc")

# remap a data set in memory
ds = xr.open_dataset("input.nc")
ds_out = remapper.remap_numpy(ds, renormalization_threshold=0.01)
ds_out.to_netcdf("output_numpy.nc")
```
