# Converting the markdown registers to YAML

Created: 2026-12-27
OBSOLETE WHEN: every task branch and queued task that edits `inst/references/*.md`
has merged, the markdown is deleted, and the YAML becomes the authored form.
Until then this is a STANDING PIPELINE STEP, not a one-shot migration.

## Why it stays

Branches still in flight edit the markdown, so the markdown is still the
authored form and the YAML is generated from it. Run the conversion whenever a
branch that touches `inst/references/` is folded in:

```sh
Rscript data-raw/convert-registers/convert.R                       # markdown -> data-raw/registers/*/*.yaml
Rscript -e 'devtools::load_all("."); source("data-raw/build-registers.R"); buildAllRegisters()'
```

The second step compiles the YAML into the package data the readers use, the
same way `buildModelDb()` compiles `inst/modeldb/`.

Forgetting the first step used to be silent and is now not: the package reads
the compiled registers, so an unconverted markdown edit would never register
its canonical and `checkModelConventions()` would then reject the model the
branch added it for. `tests/testthat/test-registers-current.R` re-converts the
markdown in memory and fails if any committed YAML file is behind it. That test
retires with the markdown.

## What is here

| File | Role |
|---|---|
| `parse-markdown.R` | a complete reader -- every field, every sub-bullet, in order |
| `to-yaml.R` | field mapping, reproducing today's alias-reservation rules exactly |
| `convert.R` | the driver; `collectRegisters()` converts in memory for the gate |
| `to-markdown.R` | YAML -> markdown, for the equivalence proof only |
| `verify.R` | the proof: every consumer-visible name set, rebuilt and compared |

`to-markdown.R` exists so the conversion can be checked by regenerating the
markdown and re-reading it with the package's own parsers. It is not a way to
keep a markdown copy alive.

## Ordering is load-bearing

An alias claimed by two canonicals belongs to whichever entry is read LAST, and
216 spellings are claimed more than once. `convert.R` records each register's
document order in `data-raw/registers/<register>/_order.yaml` and
`buildYamlDb()` reads entries in that order, so the compiled register answers
exactly as the markdown does. Plain file order would hand `ADA` to
`CONC_ADA_NGML` rather than `ADA_POS`. The ordering file, and the
last-writer-wins rule it preserves, retire together with the markdown.
