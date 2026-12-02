# Antarctic Stereographic Projection

The Antarctic stereographic projection is widely used for mapping the Antarctic region. It is ideal for preserving geometric properties in polar areas.

## Usage in pyremap

The `get_antarctic_stereographic_projection()` function provides a common
`pyproj` projection that can be used in `pyremap` workflows and beyond.  It is
a polar stereographic projection on the WGS84 ellipsoid centered on the South
Pole with true scale at 71°S, as used by many Antarctic data sets such as
BEDMAP2.

```python
import numpy as np

from pyremap import ProjectionGridDescriptor
from pyremap.polar import get_antarctic_stereographic_projection

# Example: Create a 6000 x 5000 km grid with 10-km resolution for the Antarctic
antarctic_proj = get_antarctic_stereographic_projection()
x = np.linspace(-3000e3, 3000e3, 601)
y = np.linspace(-2500e3, 2500e3, 501)
antarctic_descriptor = ProjectionGridDescriptor.create(
    antarctic_proj, x, y, mesh_name='6000x5000km_10km_Antarctic_stereo')
antarctic_descriptor.to_scrip(f'{antarctic_descriptor.mesh_name}_scrip.nc')
```

The same grid can be made with
`get_polar_descriptor(lx=6000.0, ly=5000.0, dx=10.0, dy=10.0, projection='antarctic')`
(see [Polar Descriptor](polar_descriptor.md)).

`to_polar()` and `from_polar()` transform an array of points between longitude
and latitude (in degrees) and `x` and `y` (in meters) in this projection.
