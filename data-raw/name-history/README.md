# Name history

The record of every parameter, state, output and covariate name that a clean-up
of the naming registers changed in a model file.

- `steps.tsv` -- one row per clean-up step: `step`, `date`, `title` and the
  `rule` the step applied.
- `renames.tsv` -- one row per renamed name per model: `step`, `commit`, `model`,
  `kind` (parameter, state, output, random effect, covariate or model variable),
  `from`, `to` and `reason` (what the quantity is, or why the name changed,
  where the step recorded it). `commit` names the commit that applied the
  rename for the steps imported after the fact; where it is empty, the commit is
  the one that added the row (`git log -S` or `git blame` finds it).

Each register entry that a renamed parameter, state or output now belongs to
carries the same information as `former_names`: the old spelling, the spelling
in use, how many models were renamed, and the step. Those lists are generated
from `renames.tsv` by `data-raw/name-history.R --former-names`; names that a
model declares for itself (`paper_specific_parameters`) have no entry, so their
history is in `renames.tsv` alone.

A rename is recorded when it is made: after `data-raw/rename-names.R` has
applied a map, and before the commit,

```
Rscript data-raw/name-history.R --record <step> <map.tsv>
Rscript data-raw/name-history.R --former-names
```

The first seven steps were imported from the maps kept while the work was done,
each row checked against the commit that applied it: 11,487 of 11,513 recorded
renames were found in the history and are listed; the other 26 were never
applied or were overtaken by a later rename in the same commit.

A row states what one clean-up step did, not where a name ended up: a name
renamed twice has two rows, and following `to` into the next `from` for the
same model gives the chain.
