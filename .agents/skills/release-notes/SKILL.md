---
name: release-notes
description: Write or revise the notes for a pyremap GitHub release. Use when preparing a release or rewriting an existing release's description.
---

# Release notes

The reader uses pyremap and wants to know what is new and what will break
when they upgrade. The notes replace GitHub's generated list of pull
requests, but every pull request still appears somewhere. Release
candidates get a tag but no release page, so no notes.

## Structure

```
<1 or 2 sentences: what this release is about>

## New features
- <What changed for the user> (#N, @author)

## Breaking changes
## Bug fixes
## Documentation
## Dependencies
## Developer tools and CI
## New contributors
**Full changelog**: https://github.com/MPAS-Dev/pyremap/compare/<prev>...<tag>
```

Drop an empty section. Tags have no `v`; the release title is the tag
with one, such as `v2.6.0`.

## Gathering

- Take the list of pull requests from GitHub, not from merge commits:
  `gh api repos/MPAS-Dev/pyremap/releases/generate-notes -f tag_name=<tag> -f previous_tag_name=<prev> -q .body`.
  Keep its New contributors list.
- Read each pull request's title and description with `gh pr view`.
- Take dependency versions from `pyproject.toml`, `pixi.toml` and
  `recipe/recipe.yaml` at the two tags, not from titles. Many changes
  arrive in feature pull requests; find them with
  `git diff <prev> <tag> -- pyproject.toml pixi.toml recipe/recipe.yaml`.
  Older tags have `ci/recipe/meta.yaml` instead of the recipe.

## Sorting

- Breaking changes: removed or renamed functions, methods, arguments or
  descriptors; changed defaults; anything a user's scripts will trip
  over. A pull request can appear both here and in a feature or fix
  section.
- Dependencies: a raised minimum gives the old one and what an
  environment pinned below it gets.
- Bug fixes say what was wrong, not how it was fixed. Flag a fix that
  changes mapping weights or remapped output.
- Developer tools and CI collapses the bot updates of pre-commit hooks
  into one line, and those of GitHub Actions into another.
- Leave out pull requests that only bump the version.

## Writing

- One line per bullet and per paragraph; GitHub release notes are not
  hard-wrapped.
- Rewrite titles as what changed for the user, not what the pull request
  did.
- Credit the human: a pull request opened by Copilot or Claude for @xylar
  is `@xylar`.
- End with the signature from `AGENTS.md`.

## Checking

Every number from the generated notes must appear in the draft, apart from
the version bumps you dropped on purpose:

```
gh api repos/MPAS-Dev/pyremap/releases/generate-notes \
    -f tag_name=<tag> -f previous_tag_name=<prev> -q .body \
  | grep -o 'pull/[0-9]*' | cut -d/ -f2 | sort -nu \
  | while read n; do grep -q "#$n\b" notes.md || echo "missing #$n"; done
```

Show the draft to the user before posting it with
`gh release edit <tag> --notes-file notes.md`. After the release, the
conda-forge `pyremap-feedstock` needs the new version; see
`docs/developer_guide/releasing.md`.

## Example

From the 2.5.0 notes:

> This release adds a way to get the command that builds a mapping file
> without running it, for workflows that launch the mapping tool
> themselves.
>
> ## New features
> - `Remapper.prepare_map()` writes the files the mapping tool reads (the
>   SCRIP files and, for MOAB, their HDF5 conversion and partitioning) and
>   returns the tool's command without a parallel launcher, so the caller
>   can launch it with its own launcher and flags. It requires
>   `use_tmp=False`. With `use_tmp`, `build_map()` now also removes its
>   temporary directory when the mapping tool fails. (#191, @xylar)
>
> ## Developer tools and CI
> - Update the pre-commit hooks (#188, #189)

From the 2.6.0 notes:

> ## Dependencies
> - NCO must now be 5.4.2 or newer (previously 4.8.1), because older
>   versions don't support `--mpa_flg`. Environments pinned to an older
>   NCO will keep pyremap 2.5.x. (#190)

The full 2.5.0 and 2.6.0 notes are the reference for tone and length.
