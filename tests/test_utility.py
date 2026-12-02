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

"""Regression tests for the paths used during NetCDF conversion."""

import netCDF4
import numpy as np
import pytest
import xarray as xr

from pyremap.utility import write_netcdf


@pytest.mark.parametrize('directory', ['standard', 'run.nc_dir'])
def test_write_cdf5_does_not_leave_intermediates(tmp_path, directory):
    """Conversion works under dotted parents and leaves only the output."""
    out_dir = tmp_path / directory
    out_dir.mkdir()
    out = out_dir / 'result.nc'
    ds = xr.Dataset({'a': ('x', np.arange(3.0))})
    write_netcdf(ds, str(out), 'NETCDF3_64BIT_DATA')
    assert list(out_dir.iterdir()) == [out]
    with netCDF4.Dataset(out) as model:
        assert model.data_model == 'NETCDF3_64BIT_DATA'
    with xr.open_dataset(out) as actual:
        xr.testing.assert_identical(actual.a, ds.a)
