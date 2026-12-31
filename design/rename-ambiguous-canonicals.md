# Canonicals that carry two meanings, and what to rename them to

Created: 2026-12-27

A name a model writes -- a parameter, a covariate, a compartment -- means one
thing across the library. A **source alias** is exempt and always will be: it
is the spelling a paper used, so `ACS` is acute chest syndrome in a sickle-cell
model and acute coronary syndrome in a cardiac one. Standard PK compartment
names (`depot`, `central`, `peripheral`, ...) are exempt too: they legitimately
describe different things in different models.

The inventory is NOT this file. It is `KNOWN_AMBIGUOUS` in
`tests/testthat/test-registers-one-meaning.R`, which fails when a name is
registered in two registers and is not listed, and fails again when a listed
name no longer collides. This file holds the part a test cannot: what each side
should be renamed to. Policy is to rename BOTH sides to disambiguated forms,
not to keep one and move the other.

Blast radius is deliberately left blank. The grep-level counts taken when this
was written disagreed with the registers -- `TT` showed eight apparent
declarations while its entry lists no example models -- so each row needs the
registry's own parameter and compartment extraction before it is scheduled, not
a `grep`.

| Name | Meaning A | Meaning B | Proposed |
|---|---|---|---|
| `hep` | hepatic mechanism (parameter) | serum hepcidin PD output (compartment) | `hepatic_*` qualifier on the parameters; `hepcidin` for the output |
| `sc` | sieving coefficient (parameter) | subcutaneous route (stratum level) | `sieving_coefficient`; `subcutaneous` |
| `capsule` | implanted encapsulated-cell count (compartment) | capsule formulation (stratum level) | `encapsulated_cells`; `capsule_formulation` |
| `bw` | reference body weight, an input (parameter) | modelled body-weight PD state (compartment) | `bw_reference`; `body_weight` |
| `TT` | total testosterone | thrombin time | `testosterone_total`; `thrombin_time` |
| `papp_ab`, `papp_ba` | apparent permeability as a compartment | the same quantity as a parameter | one of the two; it is a duplicate registration rather than two meanings |
| `WBC`, `PLT`, `RBC`, `FEV1` | measured covariate | modelled PD state of the same quantity | keep the covariate; give the state the lower-case spelling models already use |

## Notes per row

**`TT` is free.** Its entry lists no example models, so splitting it touches
nothing. Do this one first.

**`papp_ab` / `papp_ba` are not ambiguous**, they are registered twice for one
concept -- once as a compartment, once as a parameter. Decide which it is and
delete the other entry.

**The last row is the subtlest.** The covariate and the PD state are the SAME
quantity, one observed and one modelled, so a model that needs a measured
baseline and a modelled state cannot name them apart. `RBC` shows the shape of
the fix: the compartment is registered `RBC` but the three models that have it
write `d/dt(rbc)`, so the lower-case spelling is already the de-facto state
name and the register is what is out of step.
