---
applyTo: "**/*.py"
---

# Python Instructions

- Keep lines at 79 characters or fewer whenever possible.
- Adhere to `ruff format` formatting.
- Keep imports at module scope whenever possible. Avoid local imports
  unless they are needed for circular-import avoidance, lazy loading, or
  optional dependencies.
- Avoid nested functions whenever possible. Prefer private module-level
  helper functions.
- Put public functions before private helper functions whenever
  practical.
- Give public functions, classes and methods numpy-style docstrings.
- New behaviour and bug fixes get tests in `tests/`.
