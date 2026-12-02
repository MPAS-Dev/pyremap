# Polar Descriptor

A polar descriptor is a
{py:class}`ProjectionGridDescriptor <pyremap.descriptor.ProjectionGridDescriptor>`
for a polar stereographic grid centered on the North or South Pole, using the
[Arctic](arctic_stereographic.md) or [Antarctic](antarctic_stereographic.md)
stereographic projection.

## Usage in pyremap

`get_polar_descriptor(lx, ly, dx, dy, projection)` creates a grid with size
`lx` by `ly` and resolution `dx` by `dy` (all in km), where `projection` is
`'arctic'`, `'antarctic'` (the default) or a `pyproj.Proj`.  The mesh name is
something like `6000.0x5000.0km_10.0km_Arctic_stereo`, or
`6000.0x5000.0km_10.0km_stereo` for a `pyproj.Proj`.

`get_polar_descriptor_from_file(filename, projection)` instead reads the `x`
and `y` coordinates (in meters) of the grid from a file.  Its mesh name is
something like `6000x5000km_10km_arctic_stereo`, or `6000x5000km_10km_stereo`
for a `pyproj.Proj`.

```python
from pyremap import get_polar_descriptor

# Example: Create a polar descriptor for the Arctic
arctic_descriptor = get_polar_descriptor(
    lx=6000.0, ly=5000.0, dx=10.0, dy=10.0, projection='arctic')
arctic_descriptor.to_scrip(f'{arctic_descriptor.mesh_name}_scrip.nc')
```
