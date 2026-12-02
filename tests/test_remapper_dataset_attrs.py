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
Tests that ``Remapper.remap_numpy()`` gives a remapped Dataset the
attributes of the destination coordinates, not the source ones
"""

import numpy as np
import xarray as xr

from pyremap import LatLonGridDescriptor, Remapper


def test_remap_numpy_dataset_coord_attrs(tmp_path, monkeypatch):
    """
    A remapped Dataset has the same destination coordinates as a remapped
    DataArray, and keeps the attributes of the Dataset and its variables
    """
    monkeypatch.chdir(tmp_path)

    lat_corner = np.linspace(-90.0, 90.0, 46)
    lon_corner = np.linspace(-180.0, 180.0, 91)
    src_descriptor = LatLonGridDescriptor.create(
        lat_corner=lat_corner, lon_corner=lon_corner, units='degrees'
    )
    # the destination is in radians, so its coordinates' units differ
    dst_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.deg2rad(np.linspace(-90.0, 90.0, 91)),
        lon_corner=np.deg2rad(np.linspace(-180.0, 180.0, 181)),
        units='radians',
    )
    remapper = Remapper(
        map_filename='map.nc',
        method='bilinear',
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
    )
    remapper.build_map()

    lat = 0.5 * (lat_corner[:-1] + lat_corner[1:])
    lon = 0.5 * (lon_corner[:-1] + lon_corner[1:])
    ds = xr.Dataset(
        data_vars={
            'field': (
                ('time', 'lat', 'lon'),
                np.ones((2, lat.size, lon.size)),
                {'units': 'm'},
            ),
            'lat_bnds': (
                ('lat', 'nbnd'),
                np.stack([lat_corner[:-1], lat_corner[1:]], axis=1),
            ),
            'time_bnds': (('time', 'nbnd'), np.zeros((2, 2))),
        },
        coords={
            'lat': (
                'lat',
                lat,
                {'units': 'degrees_north', 'bounds': 'lat_bnds'},
            ),
            'lon': ('lon', lon, {'units': 'degrees_east'}),
            'time': ('time', [0.0, 1.0], {'units': 'days since 2000-01-01'}),
        },
        attrs={'title': 'test data'},
    )

    remapped = remapper.remap_numpy(ds)
    remapped_field = remapper.remap_numpy(ds.field)

    for coord in ['lat', 'lon']:
        xr.testing.assert_identical(
            remapped[coord], remapped_field[coord].reset_coords(drop=True)
        )
    assert remapped.lat.attrs['units'] == 'radians'
    assert 'bounds' not in remapped.lat.attrs

    # attributes of the Dataset, its variables and coordinates not on the
    # source grid are kept
    assert remapped.attrs['title'] == 'test data'
    assert remapped.field.attrs == {'units': 'm'}
    assert remapped.time.attrs == {'units': 'days since 2000-01-01'}
    assert 'time_bnds' in remapped
    assert 'lat_bnds' not in remapped

    # the input is not modified
    assert ds.lat.attrs['units'] == 'degrees_north'
    assert 'history' not in ds.attrs
