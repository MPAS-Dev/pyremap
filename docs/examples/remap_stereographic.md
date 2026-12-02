# Remap Between Stereographic Grids
```{index} single: Examples; Stereographic to Stereographic
```

This example demonstrates how to remap data from one Antarctic stereographic
grid to another with the same extent but a different resolution.

## Script Overview

The script takes an input file with 1D `x` and `y` coordinates (in meters) on
the [Antarctic stereographic projection](../polar_projections/antarctic_stereographic.md)
and uses `pyremap` to:
- Define the source grid from `x` and `y` and the destination grid with the
  requested resolution (in km).
- Generate a mapping file for regridding with the requested method and number
  of MPI tasks.
- Remap all variables in the input file with `remap_numpy()`, masking
  destination cells where less than 1% of the source data is valid.

For example, to remap to a 20-km grid with conservative remapping on 4 MPI
tasks:
```bash
python remap_stereographic.py -i input.nc -o output_20km.nc -r 20 -m conserve -t 4
```

## Example Code

From
[`examples/remap_stereographic.py`](https://github.com/MPAS-Dev/pyremap/blob/main/examples/remap_stereographic.py):

```{literalinclude} ../../examples/remap_stereographic.py
:language: python
:start-at: import
```

## Expected Output

The script writes the remapped data to the output file and the mapping file,
named something like
`map_6000x5000km_10km_Antarctic_stereo_to_6000x5000km_20.0km_Antarctic_stereo_esmfaave.nc`,
to the current directory.
