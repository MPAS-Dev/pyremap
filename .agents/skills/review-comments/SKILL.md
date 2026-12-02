---
name: review-comments
description: Write a review comment, review findings, or a reply to review feedback on a GitHub pull request. Use when reviewing code, reporting what testing someone else's branch turned up, or answering a reviewer's question.
---

# Review comments

The reader is deciding what to change. The reader also wants
justification for code changes that are conceptually substantive, either
in the pull request, in docstrings near the changes, or in the
documentation.

- Put each finding as an inline comment on the line it concerns, one point
  each. That is where colleagues put them, and it is why their review
  bodies are short.
- The review body summarizes: what you ran, and the verdict. Two or three
  sentences.
- Use a list in the body only for requests that span files.
- No section on what already works. One line for all of it, if any.
- No summary of what the pull request does; the author knows.
- Say what you could not check.

## Length

Aim for what colleagues wrote before agents did. Review bodies run 14
words at the median, 55 at the ninetieth percentile, and 239 at the
longest. Inline comments run 22 to 32 words at the median and 170 at the
longest. Past 55 words for a body, or 170 for an inline comment, cut.

These figures come from review comments in the sibling Polaris project in
2023. pyremap has too few of its own to measure: eight review bodies and
eight inline comments before 2025. Use them as they are; there is no need
to measure again.

## Enough

Inline, one point and a suggestion (#65):

> ```suggestion
>           miniforge-variant: latest
> ```
> We don't want `Mambaforge` anymore. I'm basing this on:
> https://github.com/E3SM-Project/mache/blob/main/.github/workflows/build_workflow.yml#L90

Inline, what is wrong and what to do (#75):

> @altheaden, it seems this wasn't indented properly. It should be in
> strategy but not in matrix, see:
> https://github.com/E3SM-Project/mache/blob/main/.github/workflows/build_workflow.yml#L63
>
> Could you make a PR to fix this when you have a chance?

In the body, when several requests span the whole change (from Polaris):

> Thanks for putting this together and the overall system looks good.
> However, I think we need to make this a cleaner, simpler PR with the
> following changes:
>
> - For the CIME changes and YAKL submodule, I think we need to sync the
>   OMEGA repo so it's up to date with E3SM.
> - Can you please remove the logger and spdlog. This will need a separate
>   PR and discussion.

## Too much

A Copilot review of #102 ran 266 words and found nothing. It opened by
telling the author what the pull request does:

> This PR refines the documentation indexing and structure while adding
> guidance on generating and previewing docs. Key changes include
> switching legacy index syntax to standardized MyST index directives
> across multiple files, adding a new guide on building and previewing
> documentation, and updating the autosummary path in docs/conf.py to
> correctly reference the API documentation.

A table describing each changed file followed. With no findings, the body
is one line.

An agent-written review in Polaris spent its first 444 words on "How this
was reviewed", "What the previous review asked for" and four paragraphs of
"What works", then traced each finding's mechanism.
