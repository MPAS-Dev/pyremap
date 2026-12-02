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
Tests that ``Remapper.remap_numpy()`` does not depend on the order of the
dimensions of the data
"""

import numpy as np
import pytest
import xarray as xr

from pyremap import LatLonGridDescriptor, Remapper


@pytest.mark.parametrize(
    'dims', [('lon', 'lat'), ('time', 'lon', 'lat'), ('lon', 'time', 'lat')]
)
def test_remap_numpy_source_dim_order(tmp_path, monkeypatch, dims):
    """
    Data with the source dimensions in a different order than in the mesh
    descriptor is remapped to the same values
    """
    monkeypatch.chdir(tmp_path)

    src_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.linspace(-90.0, 90.0, 46),
        lon_corner=np.linspace(-180.0, 180.0, 91),
        units='degrees',
    )
    dst_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.linspace(-90.0, 90.0, 91),
        lon_corner=np.linspace(-180.0, 180.0, 181),
        units='degrees',
    )
    remapper = Remapper(
        map_filename='map.nc',
        method='bilinear',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    remapper.build_map()

    lat = src_descriptor.coords['lat']['data']
    lon = src_descriptor.coords['lon']['data']
    lon_2d, lat_2d = np.meshgrid(np.deg2rad(lon), np.deg2rad(lat))
    field = np.sin(lat_2d) + 0.5 * np.cos(lon_2d)
    field = np.stack([field, 2.0 * field], axis=0)
    da = xr.DataArray(field, dims=('time', 'lat', 'lon'), name='field')
    if 'time' not in dims:
        da = da.isel(time=0)

    expected = remapper.remap_numpy(da)
    remapped = remapper.remap_numpy(da.transpose(*dims))

    assert set(remapped.dims) == set(expected.dims)
    np.testing.assert_allclose(
        remapped.transpose(*expected.dims).values, expected.values
    )
