# API reference
```{index} single: API reference
```

This page provides an auto-generated summary of the pyremap API.  `Remapper`,
the mesh descriptors (other than `MeshDescriptor`), `get_lat_lon_descriptor()`,
`get_polar_descriptor()` and `get_polar_descriptor_from_file()` can also be
imported directly from `pyremap`.

## Mesh Descriptors

```{eval-rst}
.. currentmodule:: pyremap.descriptor

.. autosummary::
   :toctree: generated/

   MeshDescriptor
   MeshDescriptor.to_scrip
   MeshDescriptor.write_netcdf
   MeshDescriptor.mesh_name_from_attr

   get_lat_lon_descriptor
   LatLonGridDescriptor
   LatLonGridDescriptor.read
   LatLonGridDescriptor.create
   LatLonGridDescriptor.to_scrip

   LatLon2DGridDescriptor
   LatLon2DGridDescriptor.read
   LatLon2DGridDescriptor.to_scrip

   MpasCellMeshDescriptor
   MpasCellMeshDescriptor.to_scrip

   MpasEdgeMeshDescriptor
   MpasEdgeMeshDescriptor.to_scrip

   MpasVertexMeshDescriptor
   MpasVertexMeshDescriptor.to_scrip

   PointCollectionDescriptor
   PointCollectionDescriptor.to_scrip

   ProjectionGridDescriptor
   ProjectionGridDescriptor.read
   ProjectionGridDescriptor.create
   ProjectionGridDescriptor.to_scrip
   ProjectionGridDescriptor.project_to_lat_lon

   get_corners_1d
   get_corners_2d
   interp_extrap_corner
   interp_extrap_corners_2d
```

## Remapping

```{eval-rst}
.. currentmodule:: pyremap.remapper

.. autosummary::
   :toctree: generated/

   Remapper

   Remapper.src_from_lon_lat
   Remapper.src_from_mpas
   Remapper.src_from_proj

   Remapper.dst_from_lon_lat
   Remapper.dst_global_lon_lat
   Remapper.dst_from_mpas
   Remapper.dst_from_points
   Remapper.dst_from_proj

   Remapper.build_map
   Remapper.prepare_map
   Remapper.finalize_map

   Remapper.ncremap
   Remapper.remap_numpy
```

## Polar projections

```{eval-rst}
.. currentmodule:: pyremap.polar

.. autosummary::
   :toctree: generated/

   get_arctic_stereographic_projection
   get_antarctic_stereographic_projection
   get_polar_descriptor_from_file
   get_polar_descriptor
   to_polar
   from_polar
```
