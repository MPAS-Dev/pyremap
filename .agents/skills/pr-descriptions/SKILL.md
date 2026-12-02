---
name: pr-descriptions
description: Write or update a pull request description. Use when opening a pull request or editing its body.
---

# Pull request descriptions

The reader is deciding whether to review.

- What changed and why, in a few sentences. Not how.
- Anything needing a reviewer decision goes in its own short list near the
  top, never mid-paragraph.
- A list of changed behaviours is fine. A list of files, or a trace of the
  mechanism, is not.
- Say when the public API changes or breaks.
- A version bump gets one line at the end.
- No commit list. No testing; that goes in a separate `Testing` comment.
- Link the issue or upstream pull request that gives context.
- Several fixes usually means several pull requests.

## Length

Aim for what colleagues wrote before agents did. Descriptions run 23 words
at the median, 39 at the seventy-fifth percentile, 76 at the ninetieth,
and 131 at the longest. Past the ninetieth percentile, cut. A Copilot
description here ran 282 words, more than twice the longest a colleague
has written.

These figures come from the 57 non-empty descriptions of pull requests
opened by people from 2019 to 2024. Use them as they are; there is no need
to measure again.

## Enough

A bug fix, stated and done (#17):

> If `nCells` from the mapping file and the time series don't match, the
> error message was getting messed up by an incorrectly formatted argument.

A feature, what it is for and how to use it (#57):

> This capability can be used on the destination mesh as part of
> conservative remapping in order to provide smoothing as part of the
> remapping process. The smoothing can either be over a fixed distance
> (`expandDist` in meters) or by a factor (`expandFactor`).

A larger change, with the goals as a list and the break flagged (#4):

> This is a major write of `pyremap`. The goals are:
> * that more content is in the `MeshDescriptor` base class so each
>   derived class has a lot less to do
> * to include Cartesian coordinates as well as lon/lat in anticipation of
>   `TempestRemap` support (#2)
> * to better support CF-compliant coordinates in output meshes
> * to handle transposing coordinates so that `ncremap` works without issue
>
> To accomplish all of this, the API has been completely restructured so
> things are not backwards compatible to earlier releases.

## Too much

A Copilot-generated description (#109) listed every file it touched, each
with the same change:

> * `pyremap/descriptor/lat_lon_2d_grid_descriptor.py`: Moved the
>   `expand_scrip` call to occur after setting grid attributes.
> * `pyremap/descriptor/lat_lon_grid_descriptor.py`: Reordered the
>   `expand_scrip` call to ensure grid attributes are set before expansion.
> * `pyremap/descriptor/mpas_cell_mesh_descriptor.py`: Adjusted the
>   sequence of `expand_scrip` call to follow attribute setting.

It goes on for three more descriptors. One sentence would do: every
descriptor now expands cells after setting the grid attributes.

An agent-written description in the sibling Polaris project traced a
mechanism:

> `polaris.ocean.conservation` gained a module-scope import of
> `polaris.ocean.model.time`, which runs
> `polaris/ocean/model/__init__.py`, which imports the step classes, which
> import `polaris.ocean.conservation` back.

Someone deciding whether to review does not need the cycle traced. One
sentence would do; the rest belongs in the commit message.
