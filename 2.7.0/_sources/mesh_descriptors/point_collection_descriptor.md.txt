# PointCollectionDescriptor
```{index} single: Mesh Descriptors; PointCollectionDescriptor
```

A descriptor for a collection of points.

## Overview
The `PointCollectionDescriptor` class describes a set of points with latitude and longitude.

> **Note**: Point collections can only be used as destination meshes and are limited to the `bilinear` or `neareststod` remapping methods.

## Attributes
- `lat`: Latitude values of the points.
- `lon`: Longitude values of the points.
- `units`: `'degrees'` (the default) or `'radians'`.

## Methods
- `to_scrip`: Converts the point collection to a SCRIP file.

## Example
```python
import numpy as np

from pyremap import PointCollectionDescriptor

lat = np.array([-75.0, -70.0, -65.0])
lon = np.array([0.0, 30.0, 60.0])
descriptor = PointCollectionDescriptor(lat, lon, "point_collection")
descriptor.to_scrip("points.scrip.nc")
```
