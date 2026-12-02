# Make MPAS Vertex to Antarctic Stereo Mapping
```{index} single: Examples; MPAS Vertex to Antarctic Stereo
```

This example demonstrates how to create a mapping file from MPAS mesh vertices to an Antarctic stereographic grid.

## Script Overview

The script uses `pyremap` to:
- Read an MPAS mesh file, using its vertices (`mesh_type='vertex'`).
- Define a target 6000 x 5000 km Antarctic stereographic grid with 10-km
  resolution.
- Generate a conservative mapping file for regridding, using 4 MPI tasks.
- Remap the vertex IDs and a random field on the vertices, first with
  `ncremap` and then with `remap_numpy()`.

## Example Code

From
[`examples/make_mpas_vertex_to_antarctic_stereo_mapping.py`](https://github.com/MPAS-Dev/pyremap/blob/main/examples/make_mpas_vertex_to_antarctic_stereo_mapping.py):

```{literalinclude} ../../examples/make_mpas_vertex_to_antarctic_stereo_mapping.py
:language: python
:start-at: import
```

## Expected Output

The script generates a mapping file named:
```
map_oQU240_vertex_to_6000.0x5000.0km_10.0km_Antarctic_stereo_esmfaave.nc
```
that can be used for regridding MPAS vertex data to an Antarctic stereographic
grid.  It also writes the fields on the MPAS vertices,
`vertex_id_oQU240_vertex.nc`, and remapped to the stereographic grid with
`ncremap`, `vertex_id_6000.0x5000.0km_10.0km_Antarctic_stereo_file.nc`, and
with `remap_numpy()`,
`vertex_id_6000.0x5000.0km_10.0km_Antarctic_stereo_array.nc`.
