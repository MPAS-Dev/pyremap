# Generating and Previewing Documentation
```{index} single: Documentation; Generating and Previewing
```

This guide explains how to build and preview the documentation for `pyremap`.

## Building the Documentation

The default pixi environment includes everything needed to build the
documentation. After running `pixi install` (see the
[Developer Guide](index.md#development-environment)), run:
```bash
cd docs
pixi run make versioned-html DOCS_VERSION=test
```
This will generate the static site in the `_build/html/test` directory. Run
`pixi run make clean` first if you need a fresh build.

## Previewing the Documentation

To preview the documentation locally, open the `index.html` file in the `_build/html/test` directory with your browser or try:
```bash
cd _build/html
python -m http.server 8000
```
Then, open http://0.0.0.0:8000/test/ in your browser.
