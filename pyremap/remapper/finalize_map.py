import os
from tempfile import TemporaryDirectory

import netCDF4
import numpy as np
import xarray as xr

from pyremap.remapper.setup import _setup_remapper
from pyremap.utility import write_netcdf


def _finalize_map(remapper):
    """
    Give a mapping file made with expanded destination cells the true
    destination grid

    Parameters
    ----------
    remapper : pyremap.Remapper
        The remapper whose mapping file to finalize
    """
    if remapper.expand_dist is None and remapper.expand_factor is None:
        return

    _setup_remapper(remapper)

    # weights loaded by remap_numpy() are from the file being rewritten
    remapper._ds_map = None
    remapper._matrix = None

    map_filename = remapper.map_filename

    with TemporaryDirectory() as tmp_dir:
        scrip_filename = os.path.join(tmp_dir, 'dst_mesh.nc')
        remapper.dst_descriptor.to_scrip(scrip_filename)
        with xr.open_dataset(scrip_filename) as ds_scrip:
            ds_scrip = ds_scrip.load()

    with netCDF4.Dataset(map_filename) as nc:
        file_format = nc.data_model
    with xr.open_dataset(map_filename) as ds_map:
        ds_map = ds_map.load()

    ds_map = _replace_dst_grid(ds_map, ds_scrip)

    write_netcdf(ds_map, map_filename, format=file_format)


def _replace_dst_grid(ds_map, ds_scrip):
    """
    Replace the destination grid's shape, corners and (for conservative
    maps) cell areas in a mapping file with those from a SCRIP file of the
    unexpanded destination grid
    """
    grid_dims = ds_scrip.grid_dims.values.astype(ds_map.dst_grid_dims.dtype)
    corner_lat = _to_units(
        ds_scrip.grid_corner_lat, ds_map.yv_b.attrs.get('units', 'degrees')
    )
    corner_lon = _to_units(
        ds_scrip.grid_corner_lon, ds_map.xv_b.attrs.get('units', 'degrees')
    )

    # the ranks and numbers of corners may differ from the expanded grid,
    # so drop the variables (and with them, their dimensions) and add them
    # back
    replaced = {
        'dst_grid_dims': (('dst_grid_rank',), grid_dims, {}),
        'yv_b': (('n_b', 'nv_b'), corner_lat, ds_map.yv_b.attrs),
        'xv_b': (('n_b', 'nv_b'), corner_lon, ds_map.xv_b.attrs),
    }
    # area_b is zero for methods that don't compute areas
    if np.any(ds_map.area_b.values != 0.0):
        area = _spherical_polygon_area(
            ds_scrip.grid_corner_lat.values,
            ds_scrip.grid_corner_lon.values,
            radians='rad' in ds_scrip.grid_corner_lat.attrs['units'],
        )
        replaced['area_b'] = (('n_b',), area, ds_map.area_b.attrs)

    ds_map = ds_map.drop_vars(list(replaced))
    for var, (dims, values, attrs) in replaced.items():
        ds_map[var] = xr.DataArray(values, dims=dims, attrs=dict(attrs))
    return ds_map


def _to_units(da, units):
    """Convert a SCRIP field in degrees or radians to the given units"""
    values = da.values
    in_radians = 'rad' in da.attrs['units']
    out_radians = 'rad' in units
    if in_radians and not out_radians:
        values = np.rad2deg(values)
    elif out_radians and not in_radians:
        values = np.deg2rad(values)
    return values


def _spherical_polygon_area(corner_lat, corner_lon, radians):
    """
    The area of each cell on the unit sphere, for cells whose corners are
    joined by great circles, as ESMF computes them

    Each cell is split into triangles that fan out from its first corner.
    A corner repeated to pad a cell with fewer corners than the array has
    gives a triangle of zero area.
    """
    if not radians:
        corner_lat = np.deg2rad(corner_lat)
        corner_lon = np.deg2rad(corner_lon)
    xyz = np.stack(
        [
            np.cos(corner_lat) * np.cos(corner_lon),
            np.cos(corner_lat) * np.sin(corner_lon),
            np.sin(corner_lat),
        ],
        axis=-1,
    )
    a = xyz[:, 0, :]
    area = np.zeros(xyz.shape[0])
    for index in range(1, xyz.shape[1] - 1):
        b = xyz[:, index, :]
        c = xyz[:, index + 1, :]
        # the solid angle of the triangle (Van Oosterom and Strackee, 1983)
        triple = np.einsum('ij,ij->i', a, np.cross(b, c))
        denom = (
            1.0
            + np.einsum('ij,ij->i', a, b)
            + np.einsum('ij,ij->i', b, c)
            + np.einsum('ij,ij->i', c, a)
        )
        area += 2.0 * np.arctan2(np.abs(triple), denom)
    return area
