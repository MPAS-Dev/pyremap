---
name: plan-documents
description: Write a plan for work not yet started, for a colleague or the user to approve before implementation begins.
---

# Plan documents

The reader is deciding whether to let you proceed.

- Open questions and anything needing a decision go at the top.
- The steps, in order, one line each.
- Do not justify each step. Do not list the files you will touch. Do not
  restate the codebase back.
- If a step needs a paragraph to explain, it is an open question. Settle
  it before planning the rest.

## Enough

Plans are approved in conversation rather than committed, so there is no
human example to copy. The following is constructed, after #191.

> **Open:** should `prepare_map()` also work with `use_tmp=True`, or
> require the caller to keep the files?
>
> 1. Split writing the SCRIP files and building the tool's command out of
>    `build_map()`.
> 2. Add `Remapper.prepare_map()`, which returns that command without a
>    parallel launcher.
> 3. Make `build_map()` call it.
> 4. Tests of the commands for ESMF and MOAB at one and two tasks.
> 5. Add `prepare_map()` to the API reference.
