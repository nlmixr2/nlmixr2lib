# The YAML registers, and how branch work reaches them

Created: 2026-12-27
OBSOLETE WHEN: no unmerged branch edits `inst/references/*.md` any more and
those files are deleted.

## The markdown is frozen; it is never merged again

`inst/references/*.md` holds the registers as they stood at the migration and
does not change. `tests/testthat/test-registers-frozen.R` fails if it does, and
`.gitattributes` marks the three files `merge=ours` so a fold cannot take a
branch's side (the driver needs `git config merge.ours.driver true` once per
clone).

This is the point of the migration. A markdown register is one contiguous
document, so two branches editing neighbouring entries conflict, and the
consolidation resolved every conflict in the incoming branch's favour -- which
reverted whatever the base had accumulated in the same region. The repair cost
a full working session per fold. The YAML is one file per entry, so two
branches adding entries create two files and git merges them with no conflict
at all.

## Folding a branch that edited the markdown

```sh
Rscript data-raw/convert-registers/convert-branch.R origin/claude/<task-id>            # dry run
Rscript data-raw/convert-registers/convert-branch.R origin/claude/<task-id> --apply    # write the YAML
Rscript -e 'devtools::load_all("."); source("data-raw/build-registers.R"); buildAllRegisters()'
```

It reads the branch's markdown and writes the entries it ADDED or CHANGED as
YAML. It never merges the markdown.

The comparison is three-way and the baseline is the branch's OWN merge-base,
not the frozen file. A branch is older than the tip, so entries that later
branches changed differ between it and the frozen copy although this branch
never touched them; comparing against the frozen copy reported 686 such entries
as edits for a branch that had in fact changed none.

An entry the branch changed that has ALSO been edited in YAML since the freeze
is reported as a CONFLICT and left alone. That is the one case worth a human,
and it is exactly the case the old markdown pipeline resolved silently and
wrongly.

## Rebuilding everything from the markdown

`convert.R` still converts all three registers wholesale. It is how the YAML
was first produced and is useful for re-deriving it, but it is not part of
folding a branch -- it would overwrite anything authored in YAML since the
freeze.

## What is here

| File | Role |
|---|---|
| `parse-markdown.R` | a complete reader -- every field, every sub-bullet, in order |
| `to-yaml.R` | field mapping, reproducing the markdown's alias-reservation rules |
| `convert.R` | whole-register conversion; `collectRegisters()` converts in memory |
| `convert-branch.R` | one branch's delta, three-way, for folding |
| `to-markdown.R` | YAML -> markdown, for the equivalence proof only |
| `verify.R` | the proof: every consumer-visible name set, rebuilt and compared |

## Ordering is computed, never stored

`buildYamlDb()` derives the order from the entries: category by how many entries
it holds, largest first, then entry by the readable form, then the name. An
alias claimed by two canonicals belongs to whichever entry is read last, so the
order has a consequence -- but a source alias is deliberately allowed to be
ambiguous, since it is the spelling a paper used. A name a MODEL writes is not,
and `tests/testthat/test-registers-one-meaning.R` enforces that.
