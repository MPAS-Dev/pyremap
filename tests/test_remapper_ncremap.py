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
Tests for remapping files with ``Remapper.ncremap()``
"""

import os

import numpy as np
import xarray as xr

from pyremap import LatLonGridDescriptor, MpasCellMeshDescriptor, Remapper

MESH_FILENAME = os.path.join(
    os.path.dirname(__file__), 'test_interpolate', 'mpasMesh.nc'
)


def test_mpas_renormalize_matches_remap_numpy(tmp_path, monkeypatch):
    """
    ``ncremap()`` applies the ``renormalize`` threshold to data on an MPAS
    mesh, masking the same destination cells as ``remap_numpy()``
    """
    monkeypatch.chdir(tmp_path)
    threshold = 0.99

    src_descriptor = MpasCellMeshDescriptor(MESH_FILENAME, mesh_name='oQU240')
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

    # mask every other cell in the tropics, so many destination cells get
    # only part of their weight from valid cells
    with xr.open_dataset(MESH_FILENAME) as ds_mesh:
        lat_cell = np.rad2deg(ds_mesh.latCell.values)
    field = np.ones(len(lat_cell))
    invalid = np.logical_and(
        np.abs(lat_cell) < 30.0, np.arange(len(lat_cell)) % 2 == 0
    )
    field[invalid] = np.nan
    ds_in = xr.Dataset()
    ds_in['field'] = ('nCells', field)
    ds_in.to_netcdf(
        'in.nc', encoding={'field': {'_FillValue': -9.99999979e33}}
    )

    remapper.ncremap('in.nc', 'out.nc', renormalize=threshold)

    with xr.open_dataset('in.nc') as ds_in:
        ds_numpy = remapper.remap_numpy(ds_in, threshold)
        ds_unmasked = remapper.remap_numpy(ds_in, 0.0)
    valid_numpy = np.isfinite(ds_numpy.field.values)
    # the threshold must mask something for this test to mean anything
    assert np.count_nonzero(valid_numpy) < np.count_nonzero(
        np.isfinite(ds_unmasked.field.values)
    )

    with xr.open_dataset('out.nc') as ds_out:
        valid_ncremap = np.isfinite(ds_out.field.values)
    np.testing.assert_array_equal(valid_ncremap, valid_numpy)
