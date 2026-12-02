# pyremap Copilot Instructions

Follow `AGENTS.md` at the repo root. It covers the environment, style,
documentation, commit messages, pull requests and validation. Before
writing a pull request description, review, `Testing` comment, release
notes or plan, read the matching `.agents/skills/<name>/SKILL.md`.

- Follow the automated style configuration in `pyproject.toml` and
  `.pre-commit-config.yaml`.
- For Python, follow `.github/instructions/python.instructions.md`.
- For documentation in `docs/`, follow
  `.github/instructions/docs.instructions.md`.
- Run tools with `pixi run <command>` or from a `pixi shell`. Do not call
  a binary under `.pixi/envs/` by its path: `ESMF_RegridWeightGen` and
  `ncremap` are then not on `PATH` and the tests fail.
- Keep dependencies consistent across `pyproject.toml`, `pixi.toml` and
  `recipe/recipe.yaml`.
- Run `pixi run pre-commit run --files <changed files>` and
  `pixi run pytest --pyargs tests` before finishing.
- Prefer changes that pass the configured pre-commit hooks without
  adding ignores or suppressions.
