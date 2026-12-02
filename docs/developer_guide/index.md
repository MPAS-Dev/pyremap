# Developer Guide
```{index} single: Developer Guide
```

Welcome to the Developer Guide for `pyremap`. This section provides resources and guidelines for contributors.

## Development Environment

`pyremap` uses [pixi](https://pixi.sh) to manage its development
environment, defined in `pixi.toml` and pinned in `pixi.lock`. From the root
of your clone (or worktree), run:
```bash
pixi install
pixi shell
```
This installs `pyremap` in editable mode along with its dependencies
(including ESMF and NCO) and the tools for linting, testing and building the
documentation. To run a single command without entering the shell, use
`pixi run <command>`.

The default environment uses Python 3.14. The `py311`, `py312`, `py313` and
`py314` environments select a specific Python version (e.g.
`pixi shell -e py311`), and the `package` environment adds `rattler-build`
for building the conda package.

## Coding Standards

- Follow [PEP 8](https://peps.python.org/pep-0008/) for Python code style.
- Use descriptive variable and function names.
- Write clear and concise docstrings for all public functions and classes.
- Ensure code is compatible with Python 3.11+.
- Linting and formatting are enforced with `pre-commit` (ruff, flynt and
  mypy). Install the git hook once with `pixi run pre-commit install`.

## Testing

- Write unit tests for all new features and bug fixes.
- Use the `pytest` framework for testing.
- Place tests in the `tests/` directory.
- Run tests locally before submitting changes:
  ```bash
  pixi run pytest --pyargs tests
  ```

## Contribution Guidelines

- Fork the repository and create a feature branch for your changes.
- Write clear and concise commit messages.
- Ensure all tests pass before submitting a pull request.
- Include documentation updates for any new features or changes.
- Submit a pull request with a detailed description of your changes.

## Additional Resources

```{toctree}
:maxdepth: 2

contribution_workflow
testing_instructions
generate_preview_docs
releasing
api
```
