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
Unit tests for grid-cell corners of 2D lat-lon grids whose longitude jumps
by a full circle between neighboring cells, as on many curvilinear ocean
grids
"""

import numpy as np
import pytest
import xarray as xr

from pyremap import LatLon2DGridDescriptor
from pyremap.descriptor import interp_extrap_corners_2d


def _lat_lon_2d_descriptor(lon, units):
    """A 2D lat-lon descriptor with the given 1D longitude in every row"""
    lat = np.arange(-89.0, 90.0, 2.0)
    if units == 'radians':
        lat = np.deg2rad(lat)
    lon2d, lat2d = np.meshgrid(lon, lat)
    ds = xr.Dataset()
    ds['lat2d'] = (('y', 'x'), lat2d, {'units': units})
    ds['lon2d'] = (('y', 'x'), lon2d, {'units': units})
    return LatLon2DGridDescriptor.read(
        ds=ds, lat_var_name='lat2d', lon_var_name='lon2d', mesh_name='test'
    )


@pytest.mark.parametrize('units', ['degrees', 'radians'])
def test_lat_lon_2d_corners_across_lon_jump(units):
    """
    Corners interpolated across a jump in longitude of a full circle must be
    the same (modulo a full circle) as for longitude without the jump
    """
    lon = np.arange(1.0, 360.0, 2.0)
    period = 360.0
    if units == 'radians':
        lon = np.deg2rad(lon)
        period = 2.0 * np.pi
    # the same longitudes, but jumping from 179 to -179 degrees
    lon_jump = np.where(lon >= 0.5 * period, lon - period, lon)

    descriptor = _lat_lon_2d_descriptor(lon, units)
    descriptor_jump = _lat_lon_2d_descriptor(lon_jump, units)

    diff = descriptor_jump.lon_corner - descriptor.lon_corner
    diff = (diff + 0.5 * period) % period - 0.5 * period
    np.testing.assert_allclose(diff, 0.0, atol=1e-10)
    np.testing.assert_allclose(
        descriptor_jump.lat_corner, descriptor.lat_corner
    )


def test_lat_lon_2d_corners_without_lon_jump():
    """Longitude without a jump gives the same corners as before"""
    lon = np.arange(-179.0, 180.0, 2.0)

    descriptor = _lat_lon_2d_descriptor(lon, 'degrees')

    lon2d, _ = np.meshgrid(lon, np.arange(-89.0, 90.0, 2.0))
    np.testing.assert_array_equal(
        descriptor.lon_corner, interp_extrap_corners_2d(lon2d)
    )
