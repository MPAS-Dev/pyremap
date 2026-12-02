---
name: testing-comments
description: Write a Testing comment on a pull request, recording what was run and what the results were. Use after running tests, builds, remapping runs or linting for a PR.
---

# Testing comments

What you ran, with what, and whether it passed.

- Say the result: passed, identical, or the numbers if they matter.
- For `pytest`, name the pixi environment if it was not the default, and
  how many tests passed.
- For a docs build, name the pages you checked. For a package build, say
  that `recipe/recipe.yaml` built and its tests passed.
- For a remapping run, give the source and destination grids, the method,
  the map tool (ESMF or MOAB) and the number of tasks. Say what you
  compared, such as the weights (`S`, `row`, `col`) or a remapped field,
  and against what: `main`, a release, or the other map tool. Give the
  path to the output.
- For a run in another package, such as MPAS-Analysis or Polaris, name
  the pull request or branch, the machine and what ran.
- Leave out the pull request's own CI checks; reviewers see them. A run
  they cannot see, such as CI on a fork, is worth a line.
- Use a table only when there are several runs to compare. A planned run
  that could not run stays in, saying why.
- Name the test that failed or the field that differed. Say what caused
  it only if you checked; otherwise say the cause is not known.
- Long output and logs go in a `<details>` fold. Do not restate in prose
  what a table or a pasted result already shows.
- Failures unrelated to the branch go under their own heading at the end.

## Length

Aim for what colleagues wrote before agents did. Testing comments run 21
to 43 words. Past that, cut. A recent agent-written one in Polaris ran 606
words.

These figures come from Testing comments in the sibling Polaris project
in 2023. pyremap has too few of its own to measure: eleven before 2025.
Use them as they are; there is no need to measure again.

## Enough

A remapping run, compared across formats (#48):

> ## Testing
>
> I made mapping files for 4 meshes using the ESMF mesh format and 2 using
> the SCRIP format. Results with ESMF and SCRIP were identical for the EC
> mesh (in the eyeball norm).

A run in another package (#35):

> ## Testing
>
> With this branch, a run of MPAS-Analysis with system ESMF on Chrysalis
> succeeds (running with `srun -n 1`), where it failed with the last
> `pyremap` release.

A docs build (#119):

> ## Testing
>
> I built the documentation locally and verified that the anchor is no
> longer erroneously showing up as plain text.

When the result is worth pasting, paste it and stop (#129):

> ## Testing
>
> I was able to run the compass `quwisc240_for_e3sm` suite (except for an
> unrelated error) on Chrysalis after switching the parallel executable to
> `srun --mpi=pmi2`. I am able to see the expected calls, e.g.:
> ```
> running: srun --mpi=pmi2 -n 256 ESMF_RegridWeightGen --source ...
> ```

## Too much

An agent-written comment in Polaris put the table in, then said the same
thing again in prose:

> Every task now runs to completion. The five diffs are all of the form
> `File ... does not exist`: `main` crashed before writing those outputs,
> so there is nothing to compare against. Every comparison that had a file
> on both sides passed. A clean like-for-like comparison for those five
> tasks needs a fresh baseline once this lands.
