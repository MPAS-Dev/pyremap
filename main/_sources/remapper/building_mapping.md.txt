# Building the Mapping
```{index} single: Remapper; Building the Mapping
```

How to build the mapping file for remapping.

## Overview
The mapping file contains the weights needed to remap data from the source
grid to the destination grid. It can be generated with ESMF's
`ESMF_RegridWeightGen` (the default) or with MOAB's `mbtempest`.

## Methods
- `build_map`: Build the mapping file using the specified remapping method and
tool.
- `prepare_map`: Write the files the mapping tool needs and return the
  command that builds the mapping file, without running it.  This is for
  workflows that launch the tool themselves (see below).
- `finalize_map`: Finish a mapping file made by the command from
  `prepare_map()`.  `build_map()` calls it itself.

## Attributes
- `map_filename`: The name of the file where the mapping weights will be saved.
  If it is not set, it is
  `map_{source mesh name}_to_{destination mesh name}_{tool}{method}.nc`, where
  `{tool}` is `esmf` or `mbtr` (MOAB) and `{method}` is `bilin`, `aave`
  (conservative) or `neareststod`, e.g.
  `map_oQU240_to_0.5x0.5degree_esmfbilin.nc`.
- `method`: The remapping method to use: `bilinear` (the default), `conserve`
  or `neareststod` (nearest neighbor).
- `map_tool`: The tool to use for generating the mapping file (`esmf` or
  `moab`).
- `esmf_path`: The path to the ESMF installation, if `ESMF_RegridWeightGen` is
  not in your path.
- `moab_path`: The path to the MOAB installation, if `mbtempest` is not in
  your path.
- `ntasks`: The number of MPI tasks to use to build the mapping file.  With
  `ntasks=1`, the mapping tool is run in serial (without `parallel_exec`) and,
  for `moab`, the meshes are not partitioned.
- `parallel_exec`: The parallel executable (e.g. `srun` or `mpirun`) to use
  to run the mapping tool.  This may include additional flags, e.g.
  `srun --mpi=pmi2`.
- `use_tmp`: Whether to write the SCRIP files in a temporary directory that
  is deleted afterward (the default) or in the current directory.

## Example
```python
from pyremap import Remapper

remapper = Remapper(ntasks=4, method="conserve")
remapper.src_from_mpas("mesh.nc", mesh_name="oQU240")
remapper.dst_global_lon_lat(dlon=1.0, dlat=1.0)
remapper.build_map()
```
This writes `map_oQU240_to_1.0x1.0degree_esmfaave.nc`.

## Using MOAB
With `map_tool="moab"`, the SCRIP files are converted to MOAB's format with
`mbconvert` and, if `ntasks` is greater than 1, partitioned with `mbpart`
before `mbtempest` computes the weights.  MOAB supports the `bilinear` and
`conserve` methods but not `neareststod`.  MOAB is not a dependency of
`pyremap`, so it must be installed separately (with TempestRemap support).

## Launching the mapping tool yourself
A workflow that runs MPI jobs with its own launcher and flags can call
`prepare_map()` instead of `build_map()`.  It writes the SCRIP files (and, for
`moab`, converts and partitions them) and returns the mapping tool's command
line.  The command has no parallel launcher in front of it, so the caller adds
one and runs it with `ntasks` MPI tasks.  `use_tmp` must be `False`, since the
tool reads the files after `prepare_map()` returns.

```python
import subprocess

from pyremap import Remapper

remapper = Remapper(
    ntasks=64, method="conserve", map_tool="moab", use_tmp=False
)
remapper.src_from_mpas("mesh.nc", mesh_name="oQU240")
remapper.dst_global_lon_lat(dlon=0.5, dlat=0.5)
args = remapper.prepare_map()
subprocess.check_call(["srun", "-n", "64"] + args)
remapper.finalize_map()
```

`finalize_map()` only changes the mapping file when `expand_dist` or
`expand_factor` is set (see [Smoothing](smoothing.md)), but calling it every
time means a workflow keeps working if smoothing is added later.

```{note}
For 1D lat/lon grids, whether a grid is treated as regional or global is
governed by longitude periodicity. Latitude extent does not force a grid to be
regional, so a zonally periodic but latitude-bounded grid is still global. Use
the `regional` argument of `src_from_lon_lat`/`dst_from_lon_lat` to override the
auto-detection.
```
