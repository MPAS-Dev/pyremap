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
Tests for using a mapping file that was built earlier
"""

import numpy as np
import xarray as xr

from pyremap import Remapper


def _get_remapper():
    """
    Get a remapper with its grids defined by ``src_from_*()`` and
    ``dst_*()`` methods and the default mapping file name
    """
    remapper = Remapper(method='bilinear', use_tmp=False)
    remapper.src_from_lon_lat('src.nc')
    remapper.dst_global_lon_lat(dlon=2.0, dlat=2.0)
    return remapper


def test_remap_numpy_with_existing_map(tmp_path, monkeypatch):
    """
    ``remap_numpy()`` can use a mapping file built by another remapper
    without calling ``build_map()`` first, as ``ncremap()`` can
    """
    monkeypatch.chdir(tmp_path)

    lat = np.linspace(-87.0, 87.0, 30)
    lon = np.linspace(-177.0, 177.0, 60)
    lon_2d, lat_2d = np.meshgrid(np.deg2rad(lon), np.deg2rad(lat))
    ds = xr.Dataset()
    ds['lat'] = ('lat', lat, {'units': 'degrees_north'})
    ds['lon'] = ('lon', lon, {'units': 'degrees_east'})
    ds['field'] = (('lat', 'lon'), np.sin(lat_2d) * np.cos(lon_2d))
    ds.to_netcdf('src.nc')

    remapper = _get_remapper()
    remapper.build_map()
    expected = remapper.remap_numpy(ds)

    remapper = _get_remapper()
    remapped = remapper.remap_numpy(ds)

    np.testing.assert_array_equal(remapped.field.values, expected.field.values)
