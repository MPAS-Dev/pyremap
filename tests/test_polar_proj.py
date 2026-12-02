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
Unit tests for polar descriptors with a ``pyproj.Proj`` projection
"""

import numpy as np

from pyremap import get_polar_descriptor
from pyremap.polar import get_arctic_stereographic_projection


def test_polar_descriptor_from_proj():
    """
    A ``pyproj.Proj`` can be given in place of the name of a projection
    """
    projection = get_arctic_stereographic_projection()

    descriptor = get_polar_descriptor(
        600.0, 500.0, 100.0, 100.0, projection=projection
    )

    assert descriptor.projection is projection
    assert descriptor.mesh_name == '600.0x500.0km_100.0km_stereo'
    # the same grid as with the name of the projection
    named = get_polar_descriptor(
        600.0, 500.0, 100.0, 100.0, projection='arctic'
    )
    for coord in ['x', 'y', 'lat', 'lon']:
        np.testing.assert_allclose(
            descriptor.coords[coord]['data'], named.coords[coord]['data']
        )
