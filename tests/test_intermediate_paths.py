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
Tests that intermediate files are named from the file name alone, and that
``write_netcdf()`` does not leave its intermediate file behind
"""

import os
from types import SimpleNamespace
from unittest import mock

import netCDF4
import numpy as np
import pytest
import xarray as xr

from pyremap.remapper.build_map import _moab_convert_scrip_file
from pyremap.utility import write_netcdf


@pytest.mark.parametrize('subdir', ['.', 'run.nc_dir'])
def test_write_netcdf_netcdf3_64bit_data(tmp_path, subdir):
    """
    Writing NETCDF3_64BIT_DATA leaves only the requested file, also in a
    directory with ``.nc`` in its name
    """
    out_dir = tmp_path / subdir
    out_dir.mkdir(exist_ok=True)
    filename = str(out_dir / 'out.nc')
    ds = xr.Dataset({'a': ('x', np.arange(3.0))})

    write_netcdf(ds, filename, 'NETCDF3_64BIT_DATA')

    assert os.listdir(out_dir) == ['out.nc']
    with netCDF4.Dataset(filename) as nc:
        assert nc.data_model == 'NETCDF3_64BIT_DATA'
    with xr.open_dataset(filename) as ds_in:
        np.testing.assert_array_equal(ds_in.a.values, ds.a.values)


@pytest.mark.parametrize('ntasks', [1, 4])
def test_moab_h5m_names_keep_directories(ntasks):
    """
    The .h5m files for MOAB replace only the extension of the SCRIP file,
    not ``.nc`` elsewhere in its path
    """
    remapper = SimpleNamespace(ntasks=ntasks)
    in_filename = 'run.nc_dir/src_mesh.nc'
    with mock.patch('pyremap.remapper.build_map.check_call') as check_call:
        out_filename = _moab_convert_scrip_file(
            remapper, in_filename, moab_path=None, logger=None
        )

    convert_args = check_call.call_args_list[0].args[0]
    assert convert_args[-1] == 'run.nc_dir/src_mesh.h5m'
    if ntasks == 1:
        assert out_filename == 'run.nc_dir/src_mesh.h5m'
    else:
        part_args = check_call.call_args_list[1].args[0]
        assert part_args[-2:] == [
            'run.nc_dir/src_mesh.h5m',
            f'run.nc_dir/src_mesh.p{ntasks}.h5m',
        ]
        assert out_filename == f'run.nc_dir/src_mesh.p{ntasks}.h5m'
