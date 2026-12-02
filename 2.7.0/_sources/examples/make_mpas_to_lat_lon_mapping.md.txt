# Make MPAS to Lat-Lon Mapping
```{index} single: Examples; MPAS to Lat-Lon
```

This example demonstrates how to create a mapping file from an MPAS cell mesh
to a regular latitude-longitude grid and use it to remap data.

## Script Overview

The script uses `pyremap` to:
- Read an MPAS mesh file.
- Define a target 0.5-degree latitude-longitude grid.
- Generate a mapping file for regridding.
- Remap the initial sea-surface temperature from the mesh file, first with
  `ncremap` and then with `remap_numpy()`.

## Example Code

From
[`examples/make_mpas_to_lat_lon_mapping.py`](https://github.com/MPAS-Dev/pyremap/blob/main/examples/make_mpas_to_lat_lon_mapping.py):

```{literalinclude} ../../examples/make_mpas_to_lat_lon_mapping.py
:language: python
:start-at: import
```

## Expected Output

The script generates:
- the mapping file `map_oQU240_to_0.5x0.5degree_esmfbilin.nc`
- the sea-surface temperature on the MPAS mesh, `temp_oQU240.nc`
- the sea-surface temperature remapped to the latitude-longitude grid with
  `ncremap`, `temp_0.5x0.5degree_file.nc`, and with `remap_numpy()`,
  `temp_0.5x0.5degree_array.nc`
