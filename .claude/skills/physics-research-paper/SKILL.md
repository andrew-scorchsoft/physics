---
name: physics-research-paper
description: Prepare, revise or render a physics repository research manuscript or working-paper PDF. Apply the repository's established LaTeX house style, preserve exact equations and scope, and verify the manuscript, attribution, reproducibility and rendered pages before handing it back. Not a publication or submission workflow.
---

# Physics research papers

Read the repository’s CLAUDE.md and PUBLISHING.md first. This skill supports drafting, revising and rendering; it never authorizes publication, registry promotion, Zenodo deposits, emails or merging to main.

## Scientific readiness and provenance

- Decide whether the result is standalone and useful: an independently reproducible new result or method, a carefully scoped extension, a genuinely informative counterexample, or a specialist-facing correction. Check prior art and existing repo work, including the actual primary papers. Separate known/rediscovered results from proved extensions, numerical evidence and conditional physical identifications. Do not infer priority from an unsuccessful search.
- Distinguish a working manuscript in explorations from a registered paper under papers/. Do not invent a paper number, claim peer review, or promote a draft unless authorized and the repository’s readiness requirements are met.
- Pin the research commit and relevant source equations, state assumptions, exact conclusions and limitations, give executable check commands and their actual results, and list concrete open questions. Preserve false results and significant audit objections. Compare the manuscript with independent review and original source; do not imply a test rerun or specialist review that did not happen.
- Credit Andrew Ward’s research direction/conceptualisation and the actual AI systems doing derivations, code and audit, based on the source record. Leave unknown attribution uncertain. Do not create fictitious human authorship, affiliations, peer-review or release status.

## House style

Use `papers/gravity/gravity-49/style.tex` and its `manuscript.tex` as the reference for layout, or the existing paper’s own style when revising. A4, 11pt Latin Modern, navy ink #153348, teal #006967, rust #A14226, mist #EAF4F2; large navy sans-serif title, teal section accents and links, sober math typography. First page has category and actual paper/direction identifier, title, author, version/date and accurate AI/specialist-review status, with teal rule. Subsequent pages have short author/title header, identifier, version/date/draft footer, right-aligned page number. No Scorchsoft branding, invented paper IDs, generic cover pages, or generic report layout. Keep tables and figures within margins. A `Dnnn` direction label is appropriate for unregistered drafts.

For a LaTeX manuscript, copy/adapt the existing style and title block rather than guessing. For an existing Markdown working draft, the supplied renderer provides the same house layout without editing the source:

```sh
python .claude/skills/physics-research-paper/scripts/render.py path/to/draft.md \
  --out /tmp/paper-review \
  --id D440 --short-title "Spectral-cut regulator continuity" \
  --date "2 January 2027" --version 1
```

Add `--repo-path` and `--ref` together when resolving relative repository links to an immutable GitHub commit for a portable PDF. The renderer uses Pandoc and XeLaTeX (including the fvextra package for wrapping long code lines); Poppler previews are optional with `--preview`. It recognizes GitHub fenced math blocks as display equations instead of code, and keeps ordinary code fences distinct. If a generated equation is overwide or an AMS tag is inside a split/aligned environment, repair the line wrapping or tag placement in a rendering copy without changing the mathematical content. For an existing LaTeX paper use its normal build, not this converter.

## Quality gate

Inspect the generated PDF, not merely the Markdown: every page, first-page block and running headers/footers, links, references, equations, superscripts, table columns, missing characters, overfull boxes, empty pages and awkward short final pages. Use the same version/date/ID across the source and PDF; reformatting alone is not a new scientific revision. Fix rendering problems on a copy or in the LaTeX source, never by silently changing mathematics. Retain pinned source links and explicit draft status. Compile twice; inspect log and text extraction; verify relative links and all math/table representations manually. A successful compile is not a scientific audit.

Provide the PDF in chat on request; for repository work, preserve editable source, checks and provenance. Only open a PR if authorized. Nothing in this skill grants authority to merge or publish.
