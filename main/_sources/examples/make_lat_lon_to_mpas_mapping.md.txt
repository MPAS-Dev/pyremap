# Make Lat-Lon to MPAS Mapping
```{index} single: Examples; Lat-Lon to MPAS
```

This example demonstrates how to create a mapping file from a regular
latitude-longitude grid to an MPAS cell mesh and use it to remap data.

## Script Overview

The script uses `pyremap` to:
- Define a source 0.5-degree latitude-longitude grid.
- Read the destination MPAS mesh file.
- Generate a mapping file for regridding.
- Make up a field on the latitude-longitude grid and remap it, first with
  `ncremap` and then with `remap_numpy()`.

## Example Code

From
[`examples/make_lat_lon_to_mpas_mapping.py`](https://github.com/MPAS-Dev/pyremap/blob/main/examples/make_lat_lon_to_mpas_mapping.py):

```{literalinclude} ../../examples/make_lat_lon_to_mpas_mapping.py
:language: python
:start-at: import
```

## Expected Output

The script generates:
- the mapping file `map_0.5x0.5degree_to_oQU240_esmfbilin.nc`
- the made-up field on the latitude-longitude grid, `temp_0.5x0.5degree.nc`
- the field remapped to the MPAS mesh with `ncremap`, `temp_oQU240_file.nc`,
  and with `remap_numpy()`, `temp_oQU240_array.nc`
