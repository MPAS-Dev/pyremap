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
Unit tests for the mesh names of polar descriptors read from files
"""

import numpy as np
import pytest
import xarray as xr

from pyremap import get_polar_descriptor_from_file
from pyremap.polar import get_arctic_stereographic_projection


def _write_grid(filename, dx):
    """Write the x and y coordinates of a 600 x 500 km grid in meters"""
    x = np.linspace(-300e3, 300e3, int(600 / dx) + 1)
    y = np.linspace(-250e3, 250e3, int(500 / dx) + 1)
    xr.Dataset(coords={'x': x, 'y': y}).to_netcdf(filename)


@pytest.mark.parametrize(
    'projection, dx, mesh_name',
    [
        ('antarctic', 100.0, '600x500km_100km_antarctic_stereo'),
        ('arctic', 100.0, '600x500km_100km_arctic_stereo'),
        ('antarctic', 0.5, '600x500km_0.5km_antarctic_stereo'),
        ('proj', 100.0, '600x500km_100km_stereo'),
    ],
)
def test_polar_descriptor_from_file_mesh_name(
    tmp_path, projection, dx, mesh_name
):
    """
    The mesh name gives the projection (if it has a name) and the
    resolution, so the names of different grids (and of their mapping files)
    differ
    """
    filename = str(tmp_path / 'grid.nc')
    _write_grid(filename, dx)
    if projection == 'proj':
        projection = get_arctic_stereographic_projection()

    descriptor = get_polar_descriptor_from_file(
        filename, projection=projection
    )

    assert descriptor.mesh_name == mesh_name
