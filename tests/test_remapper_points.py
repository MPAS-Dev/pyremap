# This software is open source software available under the BSD-3 license.
#
# Copyright (c) 2025 Triad National Security, LLC. All rights reserved.
# Copyright (c) 2025 Lawrence Livermore National Security, LLC. All rights
# reserved.
# Copyright (c) 2025 UT-Battelle, LLC. All rights reserved.
#
# Additional copyright and license information can be found in the LICENSE file
# distributed with this code, or at
# https://raw.githubusercontent.com/MPAS-Dev/pyremap/main/LICENSE
"""
Tests for remapping to points read with ``Remapper.dst_from_points()``
"""

import numpy as np
import xarray as xr

from pyremap import LatLonGridDescriptor, PointCollectionDescriptor, Remapper


def test_dst_from_points(tmp_path, monkeypatch):
    """
    The points in a file become the destination of the mapping
    """
    monkeypatch.chdir(tmp_path)

    # put the points at source cell centers, where bilinear interpolation
    # gives back the source values
    lats = np.array([-45.0, 1.0, 31.0])
    lons = np.array([-101.0, 1.0, 121.0])
    ds_points = xr.Dataset()
    ds_points['lat'] = ('nPoints', lats, {'units': 'degrees_north'})
    ds_points['lon'] = ('nPoints', lons, {'units': 'degrees_east'})
    ds_points.to_netcdf('points.nc')

    src_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.linspace(-90.0, 90.0, 91),
        lon_corner=np.linspace(-180.0, 180.0, 181),
        units='degrees',
    )
    remapper = Remapper(
        map_filename='map.nc',
        method='bilinear',
        src_descriptor=src_descriptor,
        use_tmp=False,
    )
    remapper.dst_from_points('points.nc', mesh_name='points')
    remapper.build_map()

    dst_descriptor = remapper.dst_descriptor
    assert isinstance(dst_descriptor, PointCollectionDescriptor)
    assert dst_descriptor.units == 'degrees'
    np.testing.assert_array_equal(dst_descriptor.lat, lats)
    np.testing.assert_array_equal(dst_descriptor.lon, lons)

    lat = src_descriptor.coords['lat']['data']
    lon = src_descriptor.coords['lon']['data']
    lon_2d, lat_2d = np.meshgrid(lon, lat)
    da = xr.DataArray(lat_2d + 0.01 * lon_2d, dims=('lat', 'lon'))
    remapped = remapper.remap_numpy(da)
    np.testing.assert_allclose(remapped.values, lats + 0.01 * lons)
