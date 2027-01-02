# Qualifier words

The words that follow a quantity or a place in a parameter or state name and are not themselves a place, a species or a stratum level. A place word is an entry of `data-raw/registers/compartments/`; a drug or metabolite word is an entry of `data-raw/registers/metabolite-suffixes/`; a subgroup level is an entry of `data-raw/registers/stratum-levels/`. This register holds the rest, so that a combination such as `lcl_liver_influx` or `brain_isf_unbound` is read from its words and needs no entry of its own.

## Slots

Each entry states its slot in `type_qualifier`:

- `process` -- what a rate, clearance or fraction refers to (`degradation`, `uptake`, `kill`).
- `direction` -- `in`, `out`, `on`, `off`.
- `pathway` -- the route of an elimination (`renal`, `hepatic`, `biliary`). The place it happens in is the compartment word (`kidney`, `liver`, `bile`): a clearance is `lcl_renal`, a volume is `v_kidney`.
- `binding-state` -- `unbound`, `bound`, `total`.
- `sub-place` -- a part of a place that is not a compartment name on its own (`vascular`, `lumen`, `wall`).

## Rules

- A word is written in full. A short spelling a paper used goes in `source_aliases`.
- Word order in a parameter or state name: the place comes before the species; two species are parent then metabolite, and alphabetical when they are of equal standing; a conversion is written from, then to. A binding state follows what it qualifies and is written last.
- Covariate columns order their words differently on purpose: drug, then matrix, then units (`CONC_ATICAPRANT_BRAIN_NGG`).
- A word enters this register when two or more papers use it.
