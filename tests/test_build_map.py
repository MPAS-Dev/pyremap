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
Unit tests for the commands pyremap builds to make mapping files.
"""

import os
import shutil
import tempfile
from unittest import mock

import numpy as np
import pytest

from pyremap import LatLonGridDescriptor, Remapper
from pyremap.remapper.build_map import _moab_convert_scrip_file
from tests import TestCase


def _get_descriptors():
    src_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.linspace(-90.0, 90.0, 46),
        lon_corner=np.linspace(-180.0, 180.0, 91),
        units='degrees',
    )
    dst_descriptor = LatLonGridDescriptor.create(
        lat_corner=np.linspace(-90.0, 90.0, 91),
        lon_corner=np.linspace(-180.0, 180.0, 181),
        units='degrees',
    )
    return src_descriptor, dst_descriptor


def _build_map_calls(ntasks, map_tool='moab', method='bilinear'):
    """
    Build a map with ``check_call`` mocked out, returning the list of argument
    lists that would have been passed to ``check_call``
    """
    src_descriptor, dst_descriptor = _get_descriptors()
    remapper = Remapper(
        ntasks=ntasks,
        map_tool=map_tool,
        method=method,
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=False,
    )
    with mock.patch(
        'pyremap.remapper.build_map.check_call'
    ) as mock_check_call:
        remapper.build_map()

    return [call.args[0] for call in mock_check_call.call_args_list]


class TestBuildMapArgs(TestCase):
    """
    Test the argument lists passed to the mapping tools, with ``check_call``
    mocked out so no ESMF or MOAB binaries are needed.
    """

    def setUp(self):
        self.test_dir = tempfile.mkdtemp()
        self.cwd = os.getcwd()
        os.chdir(self.test_dir)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.test_dir)

    def test_moab_serial_does_not_partition(self):
        """
        ``mbpart`` cannot make a single partition, so it must not be called
        when ``ntasks=1``
        """
        calls = _build_map_calls(ntasks=1)

        executables = [os.path.basename(args[0]) for args in calls]
        assert 'mbpart' not in executables

        # the SCRIP files are still converted to HDF5, which mbtempest needs
        assert executables == ['mbconvert', 'mbconvert', 'mbtempest']

        mbtempest_args = calls[-1]
        # no MPI launcher and the unpartitioned .h5m meshes are used
        assert mbtempest_args[0].endswith('mbtempest')
        loaded = [
            mbtempest_args[index + 1]
            for index, arg in enumerate(mbtempest_args)
            if arg == '--load'
        ]
        assert loaded == ['src_mesh.h5m', 'dst_mesh.h5m']

    def test_moab_parallel_partitions(self):
        """
        With more than one task, the meshes are partitioned with ``mbpart``
        and mbtempest is launched with an MPI launcher
        """
        ntasks = 2
        calls = _build_map_calls(ntasks=ntasks)

        executables = [os.path.basename(args[0]) for args in calls]
        assert executables == [
            'mbconvert',
            'mbpart',
            'mbconvert',
            'mbpart',
            'mpirun',
        ]

        for args in calls:
            if os.path.basename(args[0]) == 'mbpart':
                assert args[1] == f'{ntasks}'

        mbtempest_args = calls[-1]
        assert mbtempest_args[:3] == ['mpirun', '-np', f'{ntasks}']
        loaded = [
            mbtempest_args[index + 1]
            for index, arg in enumerate(mbtempest_args)
            if arg == '--load'
        ]
        assert loaded == [
            f'src_mesh.p{ntasks}.h5m',
            f'dst_mesh.p{ntasks}.h5m',
        ]

    def test_esmf_serial(self):
        """
        The ESMF branch never partitions, whatever the task count
        """
        calls = _build_map_calls(ntasks=1, map_tool='esmf')

        assert len(calls) == 1
        assert os.path.basename(calls[0][0]) == 'ESMF_RegridWeightGen'


@pytest.mark.parametrize('ntasks', [1, 2])
def test_moab_serial_args_match_parallel(ntasks):
    """
    Whatever the task count, mbtempest gets the same weight-generation
    options
    """
    cwd = os.getcwd()
    test_dir = tempfile.mkdtemp()
    os.chdir(test_dir)
    try:
        calls = _build_map_calls(ntasks=ntasks)
    finally:
        os.chdir(cwd)
        shutil.rmtree(test_dir)

    mbtempest_args = calls[-1]
    start = mbtempest_args.index('--file')
    assert mbtempest_args[start:] == [
        '--file',
        mbtempest_args[start + 1],
        '--weights',
        '--gnomonic',
        '--boxeps',
        '1e-9',
        '--method',
        'fv',
        '--method',
        'fv',
        '--order',
        '1',
        '--order',
        '1',
        '--fvmethod',
        'bilin',
    ]


def _prepare_map(ntasks, map_tool, use_tmp=False):
    """
    Prepare a map with ``check_call`` mocked out, returning the command
    ``prepare_map()`` returns and the argument lists that would have been
    passed to ``check_call``
    """
    src_descriptor, dst_descriptor = _get_descriptors()
    remapper = Remapper(
        ntasks=ntasks,
        map_tool=map_tool,
        src_descriptor=src_descriptor,
        dst_descriptor=dst_descriptor,
        use_tmp=use_tmp,
    )
    with mock.patch(
        'pyremap.remapper.build_map.check_call'
    ) as mock_check_call:
        args = remapper.prepare_map()

    calls = [call.args[0] for call in mock_check_call.call_args_list]
    return args, calls


class TestPrepareMap(TestCase):
    """
    Test that ``prepare_map()`` writes what the mapping tool reads and
    returns its command without running it or adding a launcher
    """

    def setUp(self):
        self.test_dir = tempfile.mkdtemp()
        self.cwd = os.getcwd()
        os.chdir(self.test_dir)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.test_dir)

    def test_esmf(self):
        """
        The ESMF command is returned, not run, and its SCRIP files exist
        """
        args, calls = _prepare_map(ntasks=4, map_tool='esmf')

        assert calls == []
        assert os.path.basename(args[0]) == 'ESMF_RegridWeightGen'
        for flag in ['--source', '--destination']:
            filename = args[args.index(flag) + 1]
            assert os.path.exists(filename)

    def test_moab_parallel(self):
        """
        The meshes are converted and partitioned for ``ntasks``, and only
        mbtempest itself is left for the caller to launch
        """
        ntasks = 2
        args, calls = _prepare_map(ntasks=ntasks, map_tool='moab')

        executables = [os.path.basename(call[0]) for call in calls]
        assert executables == ['mbconvert', 'mbpart', 'mbconvert', 'mbpart']
        assert os.path.basename(args[0]) == 'mbtempest'
        loaded = [
            args[index + 1]
            for index, arg in enumerate(args)
            if arg == '--load'
        ]
        assert loaded == [
            f'src_mesh.p{ntasks}.h5m',
            f'dst_mesh.p{ntasks}.h5m',
        ]

    def test_matches_build_map(self):
        """
        ``build_map()`` runs exactly the command ``prepare_map()`` returns,
        behind the launcher
        """
        ntasks = 2
        args, _ = _prepare_map(ntasks=ntasks, map_tool='moab')
        built = _build_map_calls(ntasks=ntasks)[-1]
        assert built == ['mpirun', '-np', f'{ntasks}'] + args

    def test_use_tmp_rejected(self):
        """
        Files in a temporary directory would be gone before the caller could
        run the command
        """
        with pytest.raises(ValueError, match='use_tmp=False'):
            _prepare_map(ntasks=1, map_tool='esmf', use_tmp=True)


def test_build_map_use_tmp_cleans_up():
    """
    With ``use_tmp``, the SCRIP files are written in a temporary directory
    that is gone once the map is built
    """
    cwd = os.getcwd()
    test_dir = tempfile.mkdtemp()
    os.chdir(test_dir)
    try:
        src_descriptor, dst_descriptor = _get_descriptors()
        remapper = Remapper(
            map_tool='esmf',
            src_descriptor=src_descriptor,
            dst_descriptor=dst_descriptor,
            use_tmp=True,
        )
        with mock.patch(
            'pyremap.remapper.build_map.check_call'
        ) as mock_check_call:
            remapper.build_map()
        args = mock_check_call.call_args.args[0]
        src_scrip = args[args.index('--source') + 1]
        assert os.path.dirname(src_scrip) != ''
        assert not os.path.exists(src_scrip)
        assert os.listdir(test_dir) == []
    finally:
        os.chdir(cwd)
        shutil.rmtree(test_dir)


def test_moab_outputs_keep_dotted_parent(monkeypatch, tmp_path):
    """The MOAB converter and partitioner change only the filename suffix."""
    scrip = tmp_path / 'run.nc_dir' / 'grid.nc'
    calls = []
    monkeypatch.setattr(
        'pyremap.remapper.build_map.check_call',
        lambda args, **kw: calls.append(args),
    )
    remapper = mock.Mock(ntasks=2)
    output = _moab_convert_scrip_file(remapper, str(scrip), None, None)
    assert calls[0][-1] == str(scrip.with_suffix('.h5m'))
    assert calls[1][-2] == str(scrip.with_suffix('.h5m'))
    assert calls[1][-1] == output == str(scrip.with_suffix('.p2.h5m'))
