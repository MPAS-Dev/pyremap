# pyremap Agent Instructions

These instructions apply to the whole repository unless a deeper
`AGENTS.md` overrides them.

## Source of truth

- Follow the repo's automated style and lint configuration in
  `pyproject.toml` and `.pre-commit-config.yaml`.
- If an instruction here conflicts with automated tooling, follow the
  automated tooling.

## Environment

- `pixi.toml` and `pixi.lock` at the repo root define the development
  environment. Run tools with `pixi run <command>`, for example
  `pixi run pytest --pyargs tests`, or from a `pixi shell`.
- The default environment uses Python 3.14. Use `pixi run -e py311` (and
  so on through `py314`) to test another Python.
- Do not call a binary under `.pixi/envs/` by its path. That does not
  activate the environment, so `ESMF_RegridWeightGen` and `ncremap`, which
  the tests run, are not on `PATH` and the tests fail.
- The `package` environment has `rattler-build`. Build the conda package
  from `recipe/recipe.yaml` with
  `pixi run -e package rattler-build build -r recipe/ -c conda-forge --output-dir <dir>`.
- Do not fall back to another Python environment, `pip install` into the
  pixi one, or set `PYTHONPATH`. If `pixi run` fails, say so and ask.

## Bugs outside the task

- A bug that blocks the task is fixed as part of it, in a commit or branch
  of its own, and only as far as the task needs. A workaround does not make
  a blocker a non-blocker if the task's goal needs the feature that fails.
- Park any other bug, including a review finding the pull request did not
  introduce: do not reproduce it, search for issues or fix it. Name it in
  one line of your report, offer to open an issue, and go back to the task.
- If you cannot tell whether a bug blocks the task, ask.

## Python style

- Keep Python lines at 79 characters or fewer whenever possible.
- Use `ruff format` style. Do not preserve manual formatting that Ruff
  would rewrite.
- Keep imports at module scope whenever possible. Avoid local imports
  unless they are needed to prevent circular imports, defer expensive
  dependencies, or avoid optional dependency failures.
- Avoid nested functions whenever possible. Prefer private module-level
  helpers instead.
- Put public functions before private helper functions whenever
  practical.
- Name private helper functions with a leading underscore.
- Give public functions, classes and methods numpy-style docstrings. The
  API reference is built from them.

## Documentation

- The docs are MyST markdown under `docs/`. Keep a new page consistent
  with its neighbours and add it to a toctree.
- List new or changed public functions, classes and methods in
  `docs/developer_guide/api.md`, and remove ones that are gone.
- Build the docs from `docs/` with
  `pixi run make versioned-html DOCS_VERSION=test SPHINXOPTS="-W --keep-going"`
  and fix every warning; CI fails on them.

## Commit messages

- Write for a developer reading `git log` or `git blame` years from now,
  who has not seen the pull request, its discussion or any plan behind it.
- Say what the change does in the code's own terms: "Base lat/lon
  regional flag on longitude periodicity", not "Do step 2 of the plan".
- Do not use pull request or issue numbers, work-package numbers, stage
  letters or design-decision numbers as names for things. A reference may
  appear beside a description, for example a `Fixes #123` line, but the
  message must make sense without following it.

## GitHub pull requests and issues

- Do not hard-wrap. Write each paragraph and each bullet as a single
  line, however long. GitHub wraps them for display, and hard breaks
  make later edits show up as reflowed paragraphs in the diff.
- Start with a paragraph summarizing what the pull request or issue is
  about, then use sections for the detail.
- Follow `.github/pull_request_template.md`: the description goes at
  the top, and use closing keywords for any issue the pull request fixes.
- Never tick checklist boxes on the developer's behalf. Remove a
  checklist line only after the developer agrees that it does not apply.
- Name the repository in every reference to an issue or pull request
  outside pyremap, such as `E3SM-Project/polaris#875` or
  `MPAS-Dev/MPAS-Analysis#983`. A bare number links to pyremap's own
  issue or pull request with that number.
- Do not list individual commits in a pull request description. The
  commits are already on the pull request; describe what the change
  accomplishes as a whole instead.
- Do not describe testing in a pull request description. Testing goes
  in its own `Testing` comment on the pull request, which is what the
  template's checklist asks for.
- An issue should say what happens, what was expected instead, and
  enough about the grids, options and commands used to reproduce it.

## Writing for human readers

These rules apply to anything a colleague reads: GitHub comments, pull
request descriptions, issues, release notes, plans. Not code comments or
commit messages, where a reader who wants the mechanism is already in the
right place. Per-artifact rules and worked examples are in
`.agents/skills/<artifact>/SKILL.md`, as plain markdown. Agents that do not
load skills by themselves should read the matching one before writing.
(`.claude/skills` is a link to the same directory.)

Assume the reader is a pyremap developer who knows the structure and
purpose of the code base at a high level.

Never repeat explanations of existing, unchanged features already explained
in `docs`; link to the relevant page of the published docs instead
(https://mpas-dev.github.io/pyremap/main/). Explanations are appropriate
where there is a change, particularly one of a conceptual nature. They are
also appropriate to highlight nuance that informs the current discussion.

Write less; do not pack the same content into denser sentences. Keep
headings, tables and links. Colleagues mostly write unstructured prose, and
structure is an improvement on it. The problem is length.

- **Lead with the answer.** The first two sentences say what you found,
  changed, or propose. Setup and reproduction go last.
- **One point per paragraph, and few paragraphs.** Colleagues here write
  one or two per pull request description; Copilot's ran to eleven.
  That gap is the complaint. Say each thing once.
- **Do not narrate the mechanism.** The chain of calls, and why the fix is
  right, go in the commit message. Here, say what broke and where to look.
- **Cut clauses that qualify rather than inform**, and any sentence whose
  only job is to justify the one before it. One clause per sentence where
  one will do.
- **Use backticks about half as often as feels natural.** They are for what
  a reader would type or grep. Code blocks hold artifacts you did not
  write, never authored prose.
- **One document, one decision.** Anything still relevant after this merges
  is an issue, not a comment.

Sign anything posted to GitHub on someone's behalf: pull request
descriptions, issues, comments and release notes. Put the signature at the
end of a pull request description or release notes, below a line holding
only `---`, and on its own line at the top of anything else:

```
*Posted by <agent> on @<user>'s behalf*
```

That signature is only accurate when the user gave no significant input on
the content. When the text grew out of the user's own draft or substantial
direction, sign it instead with:

```
*Drafted by @<user> and <agent> together*
```

Name the agent, not the vendor: `Claude Code`, `Codex`, and so on.

## Packaging and releases

- The version is set in `pyremap/version.py` and `recipe/recipe.yaml`.
  Change both, in a commit of its own.
- Between releases, `main` carries the next minor version with a `.dev0`
  suffix, such as `2.8.0.dev0`. The release pull request drops the suffix,
  and a pull request after the release starts the next one.
- Keep dependencies consistent across `pyproject.toml`, `pixi.toml` and
  `recipe/recipe.yaml`. After changing any of them in `pyproject.toml` or
  `pixi.toml`, run `pixi lock` and commit the updated `pixi.lock`.
- `recipe/recipe.yaml` mirrors the recipe in conda-forge's
  `pyremap-feedstock`. A change to one needs the same change in the other.
- `docs/developer_guide/releasing.md` covers tagging and the feedstock
  update.

## Validation

- Running `pixi run pre-commit run --files <changed files>` is required
  before finishing. If sandboxed execution fails, request escalation, and
  do not close the task until it has run or the user declines.
- Run `pixi run pytest --pyargs tests` after any change to `pyremap/` or
  `tests/`. New behaviour and bug fixes get tests in `tests/`.
- Fix lint and formatting issues rather than suppressing them.
