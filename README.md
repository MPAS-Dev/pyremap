# pyremap

![pyremap logo](docs/_static/logo.png)

Python remapping tools for climate and earth system models.

## Documentation

[https://mpas-dev.github.io/pyremap/main/](https://mpas-dev.github.io/pyremap/main/)

## Installation

Released versions are available from conda-forge:
```bash
conda install -c conda-forge pyremap
```

For development, get the code from
[https://github.com/MPAS-Dev/pyremap](https://github.com/MPAS-Dev/pyremap)
and install the [pixi](https://pixi.sh) environment:
```bash
pixi install
pixi shell
```
This installs all dependencies (including ESMF and NCO) for Python 3.14,
with `pyremap` installed in editable mode, so your changes take effect
without reinstalling. Use `pixi install -e py311` (or `py312`, `py313`)
for another Python version. If you prefer conda, `dev-spec.txt` lists the
same dependencies.

## Examples

Detailed examples of how to use `pyremap` can be found in the [documentation](http://mpas-dev.github.io/pyremap/main/). These include:

1. Creating mapping files for remapping to a lat-lon grid.
2. Creating mapping files for remapping to an Antarctic stereographic grid.
3. Remapping data between different stereographic grids.

For step-by-step walkthroughs, see the [examples section](http://mpas-dev.github.io/pyremap/main/examples/index.html).
