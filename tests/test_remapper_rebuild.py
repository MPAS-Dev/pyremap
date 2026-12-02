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
Tests for remapping with a mapping file that is rebuilt after it was used
"""

import numpy as np
import pytest
import xarray as xr

from pyremap import LatLonGridDescriptor, Remapper


@pytest.mark.parametrize('new_map_filename', ['map.nc', 'map_conserve.nc'])
def test_remap_numpy_after_rebuilding_map(
    tmp_path, monkeypatch, new_map_filename
):
    """
    After ``remap_numpy()`` has used a mapping file, ``build_map()`` can
    make a new one, in the same file or another, and ``remap_numpy()``
    then uses the new weights
    """
    monkeypatch.chdir(tmp_path)

    src_descriptor, dst_descriptor = _get_descriptors()
    da = _get_field(src_descriptor)

    remapper = Remapper(
        map_filename='map.nc',
        method='bilinear',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    remapper.build_map()
    remapper.remap_numpy(da)

    remapper.method = 'conserve'
    remapper.map_filename = new_map_filename
    remapper.build_map()
    remapped = remapper.remap_numpy(da)

    src_descriptor, dst_descriptor = _get_descriptors()
    fresh = Remapper(
        map_filename=new_map_filename,
        method='conserve',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    expected = fresh.remap_numpy(da)

    np.testing.assert_array_equal(remapped.values, expected.values)


def test_build_map_while_map_in_use(tmp_path, monkeypatch):
    """
    A mapping file that one remapper has used in ``remap_numpy()`` can be
    rebuilt by another remapper
    """
    monkeypatch.chdir(tmp_path)

    src_descriptor, dst_descriptor = _get_descriptors()
    da = _get_field(src_descriptor)

    in_use = Remapper(
        map_filename='map.nc',
        method='bilinear',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    in_use.build_map()
    in_use.remap_numpy(da)

    rebuilt = Remapper(
        map_filename='map.nc',
        method='conserve',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    rebuilt.build_map()
    with xr.open_dataset('map.nc') as ds_map:
        assert ds_map.attrs['map_method'] == 'Conservative remapping'


def _get_field(src_descriptor):
    lat = src_descriptor.coords['lat']['data']
    lon = src_descriptor.coords['lon']['data']
    lon_2d, lat_2d = np.meshgrid(np.deg2rad(lon), np.deg2rad(lat))
    return xr.DataArray(
        np.sin(lat_2d) * np.cos(lon_2d), dims=('lat', 'lon'), name='field'
    )


def _get_descriptors():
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
    return src_descriptor, dst_descriptor
