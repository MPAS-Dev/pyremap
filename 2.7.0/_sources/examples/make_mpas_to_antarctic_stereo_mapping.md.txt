# Make MPAS to Antarctic Stereo Mapping
```{index} single: Examples; MPAS to Antarctic Stereo
```

This example demonstrates how to create a mapping file from an MPAS mesh to an Antarctic stereographic grid.

## Script Overview

The script uses `pyremap` to:
- Read an MPAS mesh file.
- Define a target 6000 x 5000 km Antarctic stereographic grid with 10-km
  resolution.
- Generate a mapping file for regridding, using 4 MPI tasks.
- Remap the initial sea-surface temperature from the mesh file, first with
  `ncremap` and then with `remap_numpy()`.

## Example Code

From
[`examples/make_mpas_to_antarctic_stereo_mapping.py`](https://github.com/MPAS-Dev/pyremap/blob/main/examples/make_mpas_to_antarctic_stereo_mapping.py):

```{literalinclude} ../../examples/make_mpas_to_antarctic_stereo_mapping.py
:language: python
:start-at: import
```

## Expected Output

The script generates a mapping file named:
```
map_oQU240_to_6000.0x5000.0km_10.0km_Antarctic_stereo_esmfbilin.nc
```
that can be used for regridding MPAS data to an Antarctic stereographic grid.
It also writes the sea-surface temperature on the MPAS mesh,
`temp_oQU240.nc`, and remapped to the stereographic grid with `ncremap`,
`temp_6000.0x5000.0km_10.0km_Antarctic_stereo_file.nc`, and with
`remap_numpy()`, `temp_6000.0x5000.0km_10.0km_Antarctic_stereo_array.nc`.
