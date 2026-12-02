# Arctic Stereographic Projection

The Arctic stereographic projection is commonly used for mapping the Arctic region. It preserves angles and shapes over small areas, making it suitable for polar studies.

## Usage in pyremap

The `get_arctic_stereographic_projection()` function provides a common
`pyproj` projection that can be used in `pyremap` workflows and beyond.  It is
a polar stereographic projection on the WGS84 ellipsoid centered on the North
Pole with true scale at 75°N.

```python
import numpy as np

from pyremap import ProjectionGridDescriptor
from pyremap.polar import get_arctic_stereographic_projection

# Example: Create a 6000 x 5000 km grid with 10-km resolution for the Arctic
arctic_proj = get_arctic_stereographic_projection()
x = np.linspace(-3000e3, 3000e3, 601)
y = np.linspace(-2500e3, 2500e3, 501)
arctic_descriptor = ProjectionGridDescriptor.create(
    arctic_proj, x, y, mesh_name='6000x5000km_10km_Arctic_stereo')
arctic_descriptor.to_scrip(f'{arctic_descriptor.mesh_name}_scrip.nc')
```

The same grid can be made with
`get_polar_descriptor(lx=6000.0, ly=5000.0, dx=10.0, dy=10.0, projection='arctic')`
(see [Polar Descriptor](polar_descriptor.md)).
