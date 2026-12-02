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
Unit tests for grid-cell corners of lat-lon grids with cell centers at the
poles, as in many reanalysis data sets
"""

import numpy as np
import pytest
import xarray as xr

from pyremap import LatLon2DGridDescriptor, LatLonGridDescriptor


def _pole_dataset(units):
    """
    A 2.5-degree lat-lon dataset with the first and last latitudes at the
    poles, with both 1D and 2D latitude and longitude
    """
    lat = np.linspace(-90.0, 90.0, 73)
    lon = np.arange(0.0, 360.0, 2.5)
    if units == 'radians':
        lat = np.deg2rad(lat)
        lon = np.deg2rad(lon)
    lon2d, lat2d = np.meshgrid(lon, lat)
    ds = xr.Dataset(
        coords={
            'lat': ('lat', lat, {'units': units}),
            'lon': ('lon', lon, {'units': units}),
        }
    )
    ds['lat2d'] = (('lat', 'lon'), lat2d, {'units': units})
    ds['lon2d'] = (('lat', 'lon'), lon2d, {'units': units})
    return ds


@pytest.mark.parametrize('units', ['degrees', 'radians'])
@pytest.mark.parametrize('descending', [False, True])
def test_lat_lon_corners_stop_at_poles(units, descending):
    """
    Corners extrapolated from cell centers at the poles must not go past the
    poles, where they would fold the polar cells over the pole
    """
    ds = _pole_dataset(units)
    if descending:
        ds = ds.isel(lat=slice(None, None, -1))
    pole = 90.0 if units == 'degrees' else 0.5 * np.pi

    descriptor = LatLonGridDescriptor.read(ds=ds, mesh_name='test')

    lat_corner = descriptor.lat_corner
    expected = np.array([-pole, pole])
    if descending:
        expected = expected[::-1]
    np.testing.assert_allclose(lat_corner[[0, -1]], expected)
    # corners between cells are still midway between the centers
    lat = ds.lat.values
    np.testing.assert_allclose(lat_corner[1:-1], 0.5 * (lat[:-1] + lat[1:]))


@pytest.mark.parametrize('units', ['degrees', 'radians'])
def test_lat_lon_2d_corners_stop_at_poles(units):
    """
    As for 1D lat-lon grids, extrapolated corners of 2D lat-lon grids must
    not go past the poles
    """
    ds = _pole_dataset(units)
    pole = 90.0 if units == 'degrees' else 0.5 * np.pi

    descriptor = LatLon2DGridDescriptor.read(
        ds=ds, lat_var_name='lat2d', lon_var_name='lon2d', mesh_name='test'
    )

    lat_corner = descriptor.lat_corner
    np.testing.assert_allclose(lat_corner[0, :], -pole)
    np.testing.assert_allclose(lat_corner[-1, :], pole)
    lat = ds.lat.values
    np.testing.assert_allclose(lat_corner[1:-1, 0], 0.5 * (lat[:-1] + lat[1:]))
