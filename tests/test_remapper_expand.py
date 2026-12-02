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
Tests of mapping files made with expanded destination cells
(``expand_dist``), for lat-lon, projection and MPAS destinations
"""

import os

import numpy as np
import pytest
import xarray as xr

from pyremap import (
    MpasCellMeshDescriptor,
    Remapper,
    get_lat_lon_descriptor,
    get_polar_descriptor,
)
from pyremap.utility import check_call

MPAS_MESH = os.path.join(
    os.path.dirname(__file__), 'test_interpolate', 'mpasMesh.nc'
)

EXPAND_DIST = 100e3


def _get_dst_descriptor(dst_type):
    if dst_type == 'lat_lon':
        return get_lat_lon_descriptor(dlon=10.0, dlat=10.0)
    if dst_type == 'polar':
        return get_polar_descriptor(
            lx=6000.0, ly=5000.0, dx=500.0, dy=500.0, projection='antarctic'
        )
    return MpasCellMeshDescriptor(MPAS_MESH, mesh_name='oQU240')


def _get_remapper(dst_type, map_filename, expand_dist):
    remapper = Remapper(
        ntasks=1,
        method='conserve',
        map_filename=map_filename,
        src_descriptor=get_lat_lon_descriptor(dlon=2.0, dlat=2.0),
        dst_descriptor=_get_dst_descriptor(dst_type),
        use_tmp=False,
    )
    remapper.expand_dist = expand_dist
    return remapper


@pytest.mark.parametrize('dst_type', ['lat_lon', 'polar', 'mpas'])
def test_expanded_map_has_true_dst_grid(tmp_path, monkeypatch, dst_type):
    """
    A map with expanded destination cells can be built, and describes the
    true destination grid, with only its weights differing from a map
    without expansion
    """
    monkeypatch.chdir(tmp_path)

    plain = _get_remapper(dst_type, 'map_plain.nc', expand_dist=None)
    plain.build_map()
    expanded = _get_remapper(dst_type, 'map_expanded.nc', EXPAND_DIST)
    expanded.build_map()

    with (
        xr.open_dataset('map_plain.nc') as ds_plain,
        xr.open_dataset('map_expanded.nc') as ds_expanded,
    ):
        np.testing.assert_array_equal(
            ds_expanded.dst_grid_dims.values, ds_plain.dst_grid_dims.values
        )
        for var in ['xc_b', 'yc_b', 'xv_b', 'yv_b']:
            np.testing.assert_allclose(
                ds_expanded[var].values, ds_plain[var].values, atol=1e-10
            )
        np.testing.assert_allclose(
            ds_expanded.area_b.values, ds_plain.area_b.values, rtol=1e-6
        )
        # the expansion is in the weights
        assert ds_expanded.sizes['n_s'] > ds_plain.sizes['n_s']

    ds = xr.Dataset()
    src_descriptor = expanded.src_descriptor
    ds['field'] = (src_descriptor.dims, np.ones(src_descriptor.dim_sizes))
    for dim, coord in src_descriptor.coords.items():
        ds.coords[dim] = (coord['dims'], coord['data'])
    remapped = expanded.remap_numpy(ds)
    assert list(remapped.field.dims) == expanded.dst_descriptor.dims
    valid = remapped.field.notnull()
    assert valid.any()
    np.testing.assert_allclose(remapped.field.values[valid.values], 1.0)


def test_expanded_lat_lon_ncremap(tmp_path, monkeypatch):
    """
    ncremap with a map with expanded lat-lon destination cells writes the
    same grid as without expansion
    """
    monkeypatch.chdir(tmp_path)

    for name, expand_dist in [('plain', None), ('expanded', EXPAND_DIST)]:
        remapper = _get_remapper('lat_lon', f'map_{name}.nc', expand_dist)
        remapper.build_map()
        if name == 'plain':
            src_descriptor = remapper.src_descriptor
            ds = xr.Dataset()
            ds['field'] = (
                src_descriptor.dims,
                np.ones(src_descriptor.dim_sizes),
            )
            for dim, coord in src_descriptor.coords.items():
                ds.coords[dim] = (coord['dims'], coord['data'], coord['attrs'])
            ds.to_netcdf('in.nc')
        remapper.ncremap('in.nc', f'out_{name}.nc')

    with (
        xr.open_dataset('out_plain.nc') as ds_plain,
        xr.open_dataset('out_expanded.nc') as ds_expanded,
    ):
        assert ds_expanded.field.dims == ds_plain.field.dims
        for var in ['lat', 'lon', 'lat_bnds', 'lon_bnds', 'area']:
            np.testing.assert_allclose(
                ds_expanded[var].values, ds_plain[var].values, rtol=1e-6
            )


def test_prepare_then_finalize_matches_build(tmp_path, monkeypatch):
    """
    Running the command from prepare_map() and then finalize_map() gives
    the same mapping file as build_map()
    """
    monkeypatch.chdir(tmp_path)

    built = _get_remapper('lat_lon', 'map_built.nc', EXPAND_DIST)
    built.build_map()

    prepared = _get_remapper('lat_lon', 'map_prepared.nc', EXPAND_DIST)
    check_call(prepared.prepare_map())
    prepared.finalize_map()

    with (
        xr.open_dataset('map_built.nc') as ds_built,
        xr.open_dataset('map_prepared.nc') as ds_prepared,
    ):
        for var in ['dst_grid_dims', 'xv_b', 'yv_b', 'area_b', 'S']:
            np.testing.assert_array_equal(
                ds_prepared[var].values, ds_built[var].values
            )
