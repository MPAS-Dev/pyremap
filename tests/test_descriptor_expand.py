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
Unit tests for expanding the cells in SCRIP files
"""

import os

import numpy as np
import xarray as xr

from pyremap import MpasVertexMeshDescriptor
from pyremap.descriptor.utility import expand_scrip

MPAS_MESH_FILENAME = os.path.join(
    os.path.dirname(__file__), 'test_interpolate', 'mpasMesh.nc'
)


def _scrip_with_corner_at_center():
    """A SCRIP dataset with one cell, one of whose corners is its center"""
    ds = xr.Dataset()
    ds['grid_center_lat'] = (('grid_size',), [0.0], {'units': 'degrees'})
    ds['grid_center_lon'] = (('grid_size',), [0.0], {'units': 'degrees'})
    ds['grid_corner_lat'] = (
        ('grid_size', 'grid_corners'),
        [[-1.0, -1.0, 1.0, 0.0]],
        {'units': 'degrees'},
    )
    ds['grid_corner_lon'] = (
        ('grid_size', 'grid_corners'),
        [[-1.0, 1.0, 1.0, 0.0]],
        {'units': 'degrees'},
    )
    return ds


def test_expand_scrip_corner_at_center():
    """
    A corner at the cell center has no outward direction, so it stays put
    while the other corners move outward
    """
    ds = _scrip_with_corner_at_center()
    lat_before = ds.grid_corner_lat.values.copy()

    expand_scrip(ds, expand_dist=1000.0, expand_factor=None)

    lat = ds.grid_corner_lat.values
    lon = ds.grid_corner_lon.values
    assert np.all(np.isfinite(lat))
    assert np.all(np.isfinite(lon))
    np.testing.assert_allclose(lat[0, 3], 0.0, atol=1e-10)
    np.testing.assert_allclose(lon[0, 3], 0.0, atol=1e-10)
    assert np.all(np.abs(lat[0, 0:3]) > np.abs(lat_before[0, 0:3]))


def test_mpas_vertex_scrip_expand(tmp_path):
    """
    Expanding the cells of an MPAS vertex mesh with boundaries, where some
    corners are at the vertex itself, gives a SCRIP file with finite corners
    """
    descriptor = MpasVertexMeshDescriptor(MPAS_MESH_FILENAME, mesh_name='test')
    scrip_filename = str(tmp_path / 'scrip.nc')

    descriptor.to_scrip(scrip_filename, expand_dist=1000.0)

    with xr.open_dataset(scrip_filename) as ds:
        assert np.all(np.isfinite(ds.grid_corner_lat.values))
        assert np.all(np.isfinite(ds.grid_corner_lon.values))
