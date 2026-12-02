# Testing Instructions
```{index} single: Testing Instructions
```

This document provides detailed instructions for testing `pyremap`.

## Running Tests

1. Set up the development environment (once per clone or worktree), which
   installs `pyremap` in editable mode with all its dependencies:
   ```bash
   pixi install
   ```

2. Run the test suite using `pytest`:
   ```bash
   pixi run pytest --pyargs tests
   ```

3. To run a specific test file, provide the file path:
   ```bash
   pixi run pytest tests/test_interpolate.py
   ```

4. For more verbose output, use the `-v` flag:
   ```bash
   pixi run pytest -v --pyargs tests
   ```

5. To test with a different Python version, choose its environment. CI runs
   the tests in `py311`, `py312`, `py313` and `py314`:
   ```bash
   pixi run -e py311 pytest --pyargs tests
   ```

Inside `pixi shell`, you can drop the `pixi run` prefix.

## Testing the Conda Package

The conda recipe in `recipe/recipe.yaml` runs the test suite against the
built package. To build it and run those tests, as CI does:
```bash
pixi run -e package rattler-build build -r recipe/ -c conda-forge \
    --output-dir rattler-build-output
```

## Writing Tests

- Place all test files in the `tests/` directory.
- Use descriptive names for test functions and files.
- Follow the `pytest` conventions for writing tests.

## Debugging Failures

- Use the `--pdb` flag to drop into the Python debugger on test failure:
  ```bash
  pixi run pytest --pdb --pyargs tests
  ```

- Review the stack trace provided by `pytest` to identify the source of the failure.

## Additional Resources

- Refer to the [pytest documentation](https://docs.pytest.org/en/latest/) for advanced usage and features.
