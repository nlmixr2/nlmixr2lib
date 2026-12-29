# Canonical compartment and metabolite-suffix names

This file is the authoritative register of compartment / state names and metabolite-suffix tokens used in nlmixr2lib models. Every compartment that appears in a model's `model` block (and every metabolite / sibling-drug suffix used to derive a compartment / parameter / residual-SD name) is expected to match one of the canonical entries below -- or to fit one of the regex constants documented in the header section.The register is extended extended whenever a new paper introduces a state that isn't yet registered.

## How to use this register

1. **Before adding a compartment / state to a new model**, search this file (by canonical name and by source alias) for the concept you need.
2. **If the canonical name exists**, use it exactly. Document the source-paper rename in a code comment if the paper used a different name.
3. **If the source paper uses an alias listed under an existing canonical name**, prefer the canonical name. Aliases are documented for cross-reference, not as a free pass to introduce the deprecated form in new models.
4. **If the state is not in this register at all**, propose a new entry with a canonical name, type, role, source aliases, and example models. Verify with the maintainers before committing. The addition is part of the model's PR.
5. **Do not modify existing model files when you discover a missing entry**; simply register the canonical here. Retrofitting existing models is a separate effort.
6. **Never add a second entry for a name that already has one at the same `Type`.** Extend the existing block instead -- add your source alias and example model to it. A name may appear twice only when the two entries carry *different* `Type` values (`col`, `complex`, `dap`, `lzd`, `mer`, `mero`, `plasma` and `van` are each both a bare `compartment` and a `metabolite-suffix`). This register is resolved in document order, last one wins, so a same-`Type` repeat silently discards the earlier block along with any alias or example recorded only there. `buildModelDb` fails the build on one.

## Entry schema

Each canonical entry is an H3 heading whose first whitespace-separated token (before the parenthetical) is the canonical name. Required fields:

```yaml
- name: <CANONICAL_NAME>
  type: compartment | metabolite-suffix
  role: <one-sentence description of mechanistic role>
  source_aliases:
    - <ALIAS_NAME> -- used in <model.R>
example_models:
    - <model.R>
notes: <free text>
```

The `Type:` field is the routing tag the runtime parser uses to assign the entry to the appropriate static vector:

- `compartment` → `compartments` (used by `.matchesCompartment()` and the compartment-name validator)
- `metabolite-suffix` → `registeredMetabolites` (used by `.endsWithMetabolite()` and the `<canonical>_<suffix>` compartment / parameter / residual-SD checks)

A single token can appear under both Types (e.g., `lzd` is both a bare drug-state PK compartment and a metabolite suffix for linezolid). In that case the file carries two H3 entries with the same canonical name but distinct `Type:` fields; the runtime parser routes each entry to its respective list.

## Regex constants (kept in R, not migrated)

The following pattern constants remain hard-coded in `R/conventions.R::.nlmixr2libConventionsStatic` because they are structural regular expressions rather than name lists:

- `compartmentRegex = "^(bile_transit|transit|effect|precursor|lat|depot|erythrocytes|reticulocytes|mch|moderator|caseum|hb|lumped|prol)(_slow|_fast)?[0-9]+$"` -- numbered-chain compartments: bile-duct delay chains of enterohepatic-recycling models (`bile_transit1`, `bile_transit2`, ...), transit absorption chains (`transit1`, `transit2`, ...), effect-compartment chains (`effect1`, `effect2`, ...), precursor pools for delayed-feedback IDR (`precursor1`, `precursor2`, ...), latent chains (`lat1`, ...), parallel-absorption depots (`depot1`, `depot2`, ...), erythrocyte age-transit chains (`erythrocytes1`, ..., `erythrocytes4`), the reticulocyte age-transit chain that feeds them (`reticulocytes1`, `reticulocytes2`, ...), the paired corpuscular-hemoglobin chain (`mch1`, ..., `mch4`), Gabrielsson-Hjorth moderator / tolerance chains (`moderator1`, `moderator2`, ...), the concentric caseum rings of a tuberculosis granuloma (`caseum1`, ..., `caseum6`), hemoglobin age-transit chains (`hb1`, ..., `hb4`) that carry hemoglobin concentration per red-cell age bin, the aggregate states of a proper-lumped linear system (`lumped1`, `lumped2`, ...), and parallel Friberg proliferating sub-pools of different drug sensitivity (`prol1`, `prol2`, ...). Numeric suffix is required (a model that lumps the structure into one state uses the bare canonical `effect` / `depot` / `erythrocytes` / `reticulocytes` / `mch` / `moderator` / `caseum` / `hb` / `bile_transit` / `lumped` / `prol`).
- `darCompartmentRegex = "^dar[0-9]+_(central|peripheral[0-9]?)$"` -- DAR-numbered ADC isoform compartments (`dar0_central`, `dar4_peripheral1`, ...).
- `targetLocationRegex = "^(target|complex)_(csf|isf|peripheral[0-9]?)$"` -- target species in physiologic / numbered-peripheral compartments (`target_csf`, `target_isf`, `target_peripheral`, `target_peripheral1`, `complex_peripheral`, ...).
- `pbpkSubCompartmentRegex = "^(bc|eu|eb|fr|is|int|mrna|luc|bound|memvas|memvasfr1|memvasfr2|memvasns|memint|memintfr1|memintfr2|memintns|endoearly|endoearlyfr1|endoearlyfr2|endosort|endosortfr1|endosortfr2|endorecyc|endorecycfr1|endorecycfr2|fcrnmemvas|fcrnmemint|fcrnendoearly|fcrnendosort|fcrnendorecyc)_(liver|lung|kidney|spleen|heart|muscle|skin|adipose|bone|brain_globus_pallidus|brain_olfactory_bulb|brain_cerebellum|brain|pituitary|small_intestine|large_intestine|pancreas|thymus|portal|remainder|other|hepatic|fat|rapidly_perfused|slowly_perfused|venous|arterial|urine|gut|tumor|stomach|lnode)$` -- membrane-limited PBPK sub-compartments: vascular blood cells (`bc_`), endosomal unbound (`eu_`), endosomal FcRn-bound (`eb_`), endosomal free FcRn (`fr_`), interstitial space (`is_`), intracellular (`int_`), mRNA pool (`mrna_`), luciferase reporter (`luc_`), saturable bound / protein-complexed pool (`bound_`). See the "Saturable bound tissue pools" section below for `bound_`, and the Jones 2019 pH-resolved endothelial-transcytosis family (`memvas_`, `memint_`, `endoearly_`, `endosort_`, `endorecyc_`, their `fr1` / `fr2` FcRn-complex and `ns` non-specifically bound variants, and the `fcrn<location>_` free-FcRn pools). See the "pH-resolved endothelial transcytosis sub-compartments" section below for that family. Longer organ alternatives are listed before the prefixes they extend so the anchored alternation matches `brain_globus_pallidus` rather than stopping at `brain`.
- `pbpkSubCompartmentRegex = "^(bc|eu|eb|fr|is|int|cell|mrna|luc|bound|memvas|memvasfr1|memvasfr2|memvasns|memint|memintfr1|memintfr2|memintns|endoearly|endoearlyfr1|endoearlyfr2|endosort|endosortfr1|endosortfr2|endorecyc|endorecycfr1|endorecycfr2|fcrnmemvas|fcrnmemint|fcrnendoearly|fcrnendosort|fcrnendorecyc)_(liver|lung|kidney|spleen|heart|muscle|skin|adipose|bone|brain_globus_pallidus|brain_olfactory_bulb|brain_cerebellum|brain|pituitary|small_intestine|large_intestine|pancreas|thymus|portal|remainder|other|hepatic|fat|rapidly_perfused|slowly_perfused|venous|arterial|urine|gut|tumor|stomach)$` -- membrane-limited PBPK sub-compartments: vascular blood cells (`bc_`), endosomal unbound (`eu_`), endosomal FcRn-bound (`eb_`), endosomal free FcRn (`fr_`), interstitial space (`is_`), intracellular (`int_`), parenchymal cellular transcytosis pool (`cell_`), mRNA pool (`mrna_`), luciferase reporter (`luc_`), saturable bound / protein-complexed pool (`bound_`). The `cell_<organ>` prefix is the parenchymal cellular pool a transcytosis-limited whole-body PBPK reaches by endocytosis / exocytosis across the vascular endothelium (phage taken into and released from parenchymal cells, then degraded intracellularly); it is distinct from `int_<organ>`, which in the phage PBPK models carries the saturable tissue-macrophage / mononuclear-phagocyte (MPS) host-response pool. A model that resolves both a general parenchymal cellular space and a separate saturable host-response pool uses `cell_` for the former and `int_` for the latter (founding example `Sharma_2026_mycobacteriophage_mouse_pbpk.R`). See the "Saturable bound tissue pools" section below for `bound_`, and the Jones 2019 pH-resolved endothelial-transcytosis family (`memvas_`, `memint_`, `endoearly_`, `endosort_`, `endorecyc_`, their `fr1` / `fr2` FcRn-complex and `ns` non-specifically bound variants, and the `fcrn<location>_` free-FcRn pools). See the "pH-resolved endothelial transcytosis sub-compartments" section below for that family. Longer organ alternatives are listed before the prefixes they extend so the anchored alternation matches `brain_globus_pallidus` rather than stopping at `brain`.
- `rbcCompartmentRegex = "^rbc_[a-z0-9]+$"` -- intracellular drug / active-metabolite pools inside red blood cells, carried as ODE states in concentration units (`rbc_mtx`, `rbc_tgn`). Deliberately kept out of `registeredMetabolites` because the analyte is frequently the *parent* drug (methotrexate), and recording a parent drug in the metabolite register would mislead later readers of that list. See the "Intracellular red-cell analyte pools" section below for the naming rule and the per-analyte entries.
- `slabCompartmentRegex = "^[a-z][a-z_]*_slab[0-9]+$"` -- method-of-lines spatial discretisation slabs of a single tissue (`buccal_slab1`... `buccal_slab20`). The `<tissue>_slab<n>` stem states explicitly that the numbering indexes numerical discretisation elements of one tissue, not distinct anatomical structures. See the "Method-of-lines spatial discretisation slabs" section below.
- `vascularGenerationRegex = "^[a-z][a-z_]*_(vas|ec)_gen[0-9]+$"` -- vessel-branching generations of an organ's vasculature (`lung_vas_gen1`... `lung_vas_gen32`, `lung_ec_gen1`...). Each generation of a bifurcating vascular tree carries a vascular pool (`vas` suffix) and an endothelial-cell bound pool (`ec` suffix); `gen` states that the index is a branching generation, not a compartment ordinal. See the "Vessel-branching generations" section below.
- `compartmentRegex` and the four extension patterns above are extended only when a new paper introduces a structurally new shape. Adding a new spelled-out organ to the `pbpkSubCompartmentRegex` is a routine extension; introducing a new chain prefix is a naming-audit decision.


## Standard drug-disposition compartments



The `brain_<region>` namespace was adopted 2026-05-28 to disambiguate brain-anatomical compartments from same-named non-brain compartments (e.g., the bare `cortex` and `renal_cortex`). Each state holds the extracellular drug concentration in the named region; total brain concentration including residual plasma is derived as `Cbrain_<region>` in `model`. Bare region names (`cerebellum`, `hippocampus`, `striatum`, `choroid_plexus`, `brain_ecf`) are deprecated in favour of the prefixed forms.


Adopted 2026-08-06 with the first lactation model in the library (`Wattanakul_2024_primaquine.R` / `Wattanakul_2024_primaquine_motherinfant.R`; PMC11078975; ratified by the maintainers).

A lactation-transfer model has two structurally distinct sides. The maternal side is an ordinary popPK model plus one breast-milk compartment per analyte; that compartment is a physiologic matrix like `csf` or `isf`, so it gets the bare canonical `milk` (metabolite forms `milk_<metab>`). The infant side is a *second person's* complete PK model carried inside the same model object, so bare compartment names would collide with the mother's: `central` would be ambiguous between the two members of the dyad. The `infant_<canonical>` prefix resolves this the same way `brain_<region>` resolves the bare-`cortex` collision -- every canonical compartment name may be prefixed with `infant_` to denote the breastfed-partner copy of that state, and metabolite suffixes compose normally (`infant_central_<metab>`).

The corresponding derived observation variables are `Cmilk` / `Cmilk_<metab>` and `Cinfant` / `Cinfant_<metab>`. Infant-partner covariates are `WT_INFANT` and `AGE_INFANT` (see `covariate-columns.md`); the milk-transfer parameters are `lq_milk`, `kp_milk`, `cfcap`, and `kmilkinf` (see `parameter-names.md`).




The Cao 2013 mAb mPBPK family uses paper-anatomical compartment names that are an explicit exception to the standard `central` / `peripheral1` / `peripheral2` convention. The physiological meaning of plasma / tight / leaky / lymph is load-bearing and would be lost under the generic `peripheralN` renaming. Codified 2026-05-28 per the naming audit.





The three canonicals below describe the drug-target-effector-cell mass-action binding equilibrium at the tumor microenvironment used by CD3 (and analogous immune-effector) bispecific / trispecific QSP models. Each compartment holds an accessible-void concentration (nM) in the tumor extracellular space; the "free" (unbound) target concentrations enter the mass-action rate law after being divided by the tumor void fraction `void_frac`. Companion parameters `kon_cd3`, `koff_cd3`, `kon_pcad`, `koff_pcad` and receptor densities `cd3_receptors`, `mpcad`, `tumor_cells_g` live in `parameter-names.md`.




The MTP framework partitions the bacterial population into three states. The original Clewe series uses the `*bugs` form; later Svensson / Wicha rifampicin papers use the bare `fast` / `slow` / `nonm` form. Both are canonical under the MTP exception, registered 2026-05-28 per the naming audit.

















These four outputs are the component scores of the NASH Clinical Research Network (Kleiner) histology system, read from a liver biopsy. Each is an ORDINAL grade, not a continuous quantity: a model of one of them is a proportional-odds model (`logite0` plus `logitstep<m>` thresholds) whose observation is the rxode2 ordinal endpoint `<score> ~ c(p0, p1, ...)`, so the simulated value is a category (category `k` is grade `k - 1`) and the per-grade probabilities `p0`, `p1`, ... are the outputs to summarise. A source that reports the score on a different range (some trials grade steatosis or ballooning 0-4) is a different scale; say which scale a model uses in its `units` and do not mix ranges under one name.


A continuous-time Markov model (CTMM) of a categorical status written as ODEs carries one state per category whose value is the PROBABILITY of being in that category, not an amount: `d/dt(s_<a>) <- -k_ab * s_<a> + k_ba * s_<b>`, with the states summing to 1 and initialised from the subject's observed status at baseline. The `s_` prefix marks such an occupancy state. The observed category is then an ordinal / binary rxode2 endpoint (`<status> ~ c(p0, ...)`) built from the state probabilities.





PBPK organ-amount compartments used by mass-balance whole-body PBPK extractions. Each state holds the drug amount in the named organ. Spelled-out organ vocabulary; abbreviated organ names (e.g., `a_li`, `a_ki`) are deprecated.


Tissue-binding PBPK models split each tissue's burden into a **free** pool, which is what
diffuses across the cell membrane and drives toxicity, and a **bound** pool held on a finite
number of intracellular sites (metal-binding proteins, enzyme cofactor sites, storage
organelles). Name the bound pool `bound_<organ>`, alongside the canonical free-pool name for
that organ:

```
lung                 # free amount
bound_lung           # saturably bound amount
lung_vas             # organ vascular sub-pool (registered `vas` suffix)
```

Rules for using the family:

- **The bound pool is capacity-limited and the free-site term must be shared.** Write the free
  capacity as `bmax_<organ> - bound_<organ>` (minus any labelled-tracer bound pool, see `mn54`),
  never as a fixed constant -- saturation of that capacity is the whole point of the structure
  and is what produces the nonlinear dose response.
- **Exception: linear binding at a fixed site concentration.** When the source fixes the
  unoccupied-site concentration as a constant, so the bound pool never saturates and only
  sets a fast free/bound equilibrium (`kon = koff * (1/fu - 1) / cprot`), `bound_<organ>` still
  names the bound pool; no `bmax_<organ>` is carried. Founding example:
  `Hopkins_2015_leflunomide_pbpk.R` (`bound_liver_teriflunomide`, CPROT 4500 mg/L fixed).
- **Bound is not `deep`.** The registered `deep` suffix is a *kinetically* deep, slowly
  exchanging pool (`liver_deep` in Ayyar 2024 givosiran). `bound_<organ>` is a *capacity*-limited
  pool that may exchange very rapidly -- in Campbell 2023 the association/dissociation half-lives
  are minutes. Choose by whether the defining property is slow exchange (`deep`) or a finite
  number of sites (`bound_`).
- **Report the equilibrium constant, not just the rates.** `KD = kd/ka` is the quantity that
  transfers across tissues and species, so state it in the model file even when the paper
  parameterises the pair.


The Shah and Betts 2012 platform (`eu_` / `eb_` / `fr_`) gives each organ ONE endosomal space.
Jones 2019 resolves the endothelial cell further: antibody taken up by pinocytosis passes a
vascular-side membrane, three pH-specific endosomes in series (early pH 7.4, sorting pH 6.0,
recycling pH 7.4) and an interstitial-side membrane. At each of those five locations the antibody
is free, in a 1:1 complex with FcRn, or in a 2:1 complex, and FcRn itself is free. The two
membranes also carry a non-specifically bound pool driven by the AC-SINS polyspecificity score.
All members combine with the `pbpkSubCompartmentRegex` organ list (`memvas_liver`,
`endosortfr2_skin`, `fcrnmemint_other`) and take the registered `_igg` suffix when the same
location holds endogenous IgG (`endoearly_liver_igg`).

| Location | Free antibody | 1:1 FcRn complex | 2:1 FcRn complex | Non-specifically bound | Free FcRn |
|---|---|---|---|---|---|
| Vascular-side membrane (paper `VM`) | `memvas_` | `memvasfr1_` | `memvasfr2_` | `memvasns_` | `fcrnmemvas_` |
| Early endosome, pH 7.4 (paper `E7`) | `endoearly_` | `endoearlyfr1_` | `endoearlyfr2_` | -- | `fcrnendoearly_` |
| Sorting endosome, pH 6.0 (paper `E6a`) | `endosort_` | `endosortfr1_` | `endosortfr2_` | -- | `fcrnendosort_` |
| Recycling endosome, pH 7.4 (paper `E7b`) | `endorecyc_` | `endorecycfr1_` | `endorecycfr2_` | -- | `fcrnendorecyc_` |
| Interstitial-side membrane (paper `ISM`) | `memint_` | `memintfr1_` | `memintfr2_` | `memintns_` | `fcrnmemint_` |

- **Type:** compartment (the 22 prefixes are admitted through `pbpkSubCompartmentRegex`, not
  enumerated as H3 entries).
- **Source aliases:** the location indices of the deposited Jones 2019 Berkeley Madonna listing
  (Supplementary Model Code): dosed antibody `C_EXG[1, i, loc]` with `loc` = `VM`, `E7`, `E6a`,
  `E7b`, `ISM` (free), `Bound_VM` ... `Bound_ISM` (1:1), `Bound2_VM` ... `Bound2_ISM` (2:1) and
  `Bound_VM_mem` / `Bound_ISM_mem` (non-specifically bound); endogenous IgG `C_EDG[i, loc]` over the
  same free / `Bound` / `Bound2` indices; free FcRn `C_FcRn_VM`, `C_FcRn_E7`, `C_FcRn_E6a`,
  `C_FcRn_E7b`, `C_FcRn_ISM`.
- **Founding example:** `Jones_2019_mab_human_pbpk.R`.
- **Notes:** Use this family only when a model resolves the endosome into pH-specific stages or
  splits the apical and basolateral membranes; a single-endosome model keeps `eu_` / `eb_` / `fr_`.
  The names are spelled out rather than copied from the paper's `E7` / `E6a` / `E7b` labels because
  `e7b` (the recycling endosome) and an `e7` + `b1` stoichiometry infix read almost identically.
  `fr1` / `fr2` count FcRn molecules per complex: a 2:1 state is one antibody carrying two FcRn
  (formed when a 1:1 complex binds a second FcRn), so weight it by 1 when summing antibody and by 2
  when summing FcRn. The
  vascular and interstitial spaces of the same organs keep the existing `vp_<organ>` and
  `is_<organ>` names.


Some mechanistic papers describe transport through a tissue with a **partial** differential equation -- most commonly Fick's second law, `dC/dt = D d2C/dx2`, across an epithelium or membrane of finite thickness. rxode2 solves ODEs only, so such a model is encoded as a *method of lines*: the spatial coordinate is divided into `N` equal slabs and each slab's drug amount becomes one ODE state, with diffusive fluxes between neighbours.

Name those states `<tissue>_slab<n>`, numbered from the boundary at which drug enters (slab 1) toward the far boundary (slab N). The `_slab` element is deliberately explicit: it tells a reader that slab 7 is a numerical discretisation element of a single tissue, not a seventh anatomical structure. The family composes with any tissue stem, so a later nasal, skin or airway-epithelium permeation model reuses it directly (`nasal_slab<n>`, `skin_slab<n>`,...) without registering a new chain prefix.

Rules for using the family:

- **Only when the spatial profile is load-bearing.** If the diffusion time across the tissue is short relative to the timescale of interest, the tissue is well mixed and a single canonical compartment is the right encoding. Justify the chain by comparing the diffusion time `l^2/D` with the exposure duration.
- **Report the convergence check.** State the slab count adopted and the evidence that it converged (e.g. a table of a summary metric against `N`). The count is a numerical choice, not a property of the paper, so it must be auditable.
- **Pair with a perfused compartment.** The slabs are the unperfused diffusion medium; the drug they deliver has to arrive somewhere. Feed the sink-face flux into a canonical perfused compartment (`a_buccal`, `a_skin`,...).


A PBPK model can resolve each organ's vasculature into the generations of a bifurcating vessel tree instead of one well-mixed vascular pool. Each generation then carries its own vascular pool and its own endothelial-cell bound pool, while the organ keeps one tissue pool fed from every generation.


PBPK organ-vascular concentration compartments used by membrane-limited PBPK extractions where each organ vascular volume is a distinct state. Spelled-out organ vocabulary; abbreviated forms (`vp_li` / `vp_lu` / `vp_ki` / `vp_sp` / `vp_he` / `vp_ht` / `vp_mu` / `vp_sk` / `vp_ad` / `vp_bo` / `vp_br` / `vp_si` / `vp_lr` / `vp_pa` / `vp_th` / `vp_po` / `vp_re` / `vp_ot`) are deprecated.


States of an extracorporeal blood circuit -- continuous renal replacement therapy (CRRT), extracorporeal membrane oxygenation (ECMO / ECLS), apheresis, haemoperfusion -- carried as *structure* rather than as a covariate on clearance. The namespace is deliberately **modality-neutral** (`circuit_`, not `crrt_` / `ecmo_`) so that a later ECMO oxygenator or apheresis column reuses these names instead of minting a parallel set; the modality lives in the model's `description` and filename, not in the state names.

The `reservoir_*` pair is the closed-loop blood pool of an *ex vivo* bench circuit. When the same circuit module is grafted onto a body model, the reservoir states are replaced by that model's venous blood compartment and only the `circuit_*` states remain -- which is exactly the ex-vivo-then-in-vivo workflow the founding paper describes.

Do **not** use these for a model that represents the circuit only as an additive clearance term on a body compartment (e.g. `Kim_2026_midazolam_ecmo.R`, which carries the circuit as the covariate `Q_ECMO` on clearance and has no circuit states at all). This namespace is for models that carry circuit mass as ODE states.

Ratified 2026-09-02 (PMC13274749).


The two well-mixed media of a transwell (Boyden-chamber) permeation assay, in which a cell monolayer grown on a porous insert membrane separates an upper and a lower culture-medium chamber. The names are the anatomical sides of the polarised monolayer, matching the `papp_ab` / `papp_ba` observables ("apical-to-basolateral"). They name the chamber by its side, not by its role in a given run: in a basolateral-to-apical experiment the dosed chamber is still `basolateral`. The paired volumes are `v_apical` and `v_basolateral` (`parameter-names.md`), and the barrier between them is typically a `monolayer_slab<n>` method-of-lines chain.

Ratified 2026-12-10 (PMC10675510), in preference to the direction-neutral `donor` / `receiver` (which would also cover Franz diffusion cells) and to `medium_apical` / `medium_basolateral` (which would tie the pair to the unregistered `medium` state of other in-vitro models).


States and observables that describe the drug while it is still in the prepared infusion container (bottle, bag or syringe-driver reservoir), before it reaches the patient. Used when a model couples chemical instability of the infusion solution to systemic PK.



These are internationally standardised clinical abbreviations registered as canonical compartments / output-state names so single-output PD models using them pass the relaxed `Cc` rule.



Outputs of empirical steady-state dose-concentration models, in which the dependent variable is the dose rate rather than a concentration. These models have no compartments and no dose events: the measured steady-state concentration is supplied as a covariate column, and the model predicts the dose that sustains it.


Each entry below is a paper-mechanistic PD endpoint registered as a canonical compartment / output-state name so single-output PD models that use them pass the relaxed `Cc` rule.

One family in this section is validated by shape rather than by enumeration -- see `prob_<endpoint>` immediately below. Its per-endpoint entries are retained as documentation of what each endpoint means, but `checkModelConventions()` no longer requires an entry to exist before accepting the name.



Central-compartment drug states named after the drug INN abbreviation. Sibling to (and accepted alongside) the `central_<drug>` canonical-with-metab-suffix form used by Chen 2017 TB MTP-GPDI mouse and similar.


Lowercase / uppercase casing variants and mutation suffixes used by combination-antibiotic time-kill models.


Semi-mechanistic time-kill / hollow-fiber-infection-model (HFIM) PD models (Bulitta / Wicha / Landersdorfer life-cycle growth lineage) partition the bacterial population by antibiotic-resistance phenotype. The canonical scheme spells the phenotype out so the resistance status of each subpopulation is self-documenting in the state name, rather than using the terse single-letter `s` / `i` / `r` source labels:

- **Single-drug models** name each subpopulation `bact_<phenotype>`, where `<phenotype>` is one of the spelled-out resistance phenotypes `susceptible`, `intermediate`, or `resistant`.
- **Combination-therapy (N-drug) models** name each subpopulation by its joint per-drug status as a spelled-out compound `bact_<drug1pheno>_<drug2pheno>[_<drug3pheno>...]` (one phenotype token per drug, in the model's drug order; e.g., for a meropenem + ciprofloxacin model `bact_resistant_intermediate` is the meropenem-resistant / ciprofloxacin-intermediate subpopulation, and for a polymyxin B + meropenem + fosfomycin model `bact_intermediate_resistant_resistant` is the polymyxin B-intermediate / meropenem-resistant / fosfomycin-resistant subpopulation). The token count is not capped at two: a model with three or more drugs carries one token per drug.
- An **optional trailing digit** indexes the Bulitta / Wicha two-state bacterial life cycle: `1` = vegetative / resting state, `2` = replicating state (the state-2 cells replicate back into state-1 daughter cells). Subpopulations without a life-cycle split carry no trailing digit.

These states are **not** registered as individual H3 entries; they are matched at runtime by the `bacterialSubpopRegex` constant in `R/conventions.R`:

```
^bact_(susceptible|intermediate|resistant)(_(susceptible|intermediate|resistant))*[0-9]*$
```

(The regex is a structural pattern and lives in R alongside the other `*Regex` compartment constants documented in the "Regex constants" header section, not as a name list in this file.)

- **Example models:**
  - `Garonzik_2016_daptomycin.R` -- single-drug: `bact_susceptible1` / `bact_susceptible2`, `bact_intermediate1` / `bact_intermediate2`, `bact_resistant1` / `bact_resistant2` (three subpopulations of decreasing daptomycin susceptibility, each with the two-state life cycle).
  - `Rees_2018_meropenem_ciprofloxacin.R` -- two-drug (meropenem + ciprofloxacin): `bact_susceptible_susceptible1` / `2`, `bact_resistant_intermediate1` / `2`, `bact_intermediate_resistant1` / `2`.
  - `Landersdorfer_2018_imipenem_tobramycin.R` -- two-drug (imipenem + tobramycin): same `bact_<drug1pheno>_<drug2pheno>` compound scheme with the two-state life-cycle digit.
  - `Mahadevan_2026_polymyxinB_meropenem_fosfomycin_BRKP61.R` (and its five isolate siblings) -- founding **three-drug** example (polymyxin B + meropenem + fosfomycin, tokens in that order): `bact_intermediate_resistant_resistant1` / `2` paired with `bact_resistant_intermediate_intermediate1` / `2`; other isolates use `bact_intermediate_intermediate_intermediate1` / `2`, `bact_resistant_resistant_resistant1` / `2` and `bact_resistant_resistant_intermediate1` / `2`.

---


Physiological state variables of the Magosso / Ursino respiratory and cerebrovascular control model with the Mann 2022 opioid-induced-ventilatory-depression and cardiac-arrest extensions (`Mann_2022_respiratory_physiology.R`). The CAR (fraction of mu receptors bound by an opioid agonist) input from the binding layer drives reductions in the ventilatory drives.


Indirect-response state variables of the Xiang 2018 baicalein anti-inflammatory cellular PD cascade (`Xiang_2018_baicalein.R`): a TNF-alpha -> {IL-6, iNOS -> NO} indirect-response chain in LPS-stimulated RAW264.7 macrophages.


State variables specific to the Cardilin combination radiation + radiosensitizer tumor-growth-inhibition models (`Cardilin_2018_radiation_radiosensitizer_mouse.R`, short-term; `Cardilin_2019_radiation_radiosensitizer_mouse.R`, long-term), where linear-quadratic radiation kill routes proliferating cells into an irradiated-cell chain that divides at most once more before dying.


Airway interstitial-fluid (ISF) species of the Rymut 2023 mechanistic anti-tryptase mAb (MTPS9579A) PK/PD model (`Rymut_2023_anti_tryptase.R`), where free mAb and mAb-monomer complex are delivered from the systemic circulation to the airway ISF via lymph flow.


Population body-composition / disease-risk PD output states from the Oniki 2018 elderly-Japanese health-screening companion models.




States for an endogenous ligand (or drug) that binds plasma proteins or an intracellular receptor explicitly, by reversible mass-action kinetics, inside a location-resolved whole-body PBPK model. Free binding-protein pools are named `<protein>_<location>`; the ligand-protein complex is `complex_<protein>_<location>`, extending the registered `complex` root with a two-token qualifier (cf. `complex_monomer_isf`, `complex_bonemarrow`). Free receptor pools use the three-token target form `target_<receptor>_<location>` of `target_cd3_central`, and the complex is `complex_<receptor>_<location>`. These are explicit entries: `targetLocationRegex` admits only `csf` / `isf` / `peripheral<n>` locations. The free-ligand state in the same location keeps its bare canonical name (`venous`, `arterial`, `liver`, `gonads`).


Standard clinical-biomarker / endogenous-output compartments. Widely-recognised clinical lab values, endogenous biomarkers, immune-cell populations, and standard organ-anatomy compartments used as PD output states.



Naming rule: `rbc_<analyte>`, where `<analyte>` is the lowercase name of the species measured inside the erythrocyte (`mtx` for methotrexate / methotrexate polyglutamates, `tgn` for 6-thioguanine nucleotides). The state holds a **concentration** (typically umol/L), not an amount, because red-cell metabolite assays are reported per unit of red-cell volume (or per mmol hemoglobin, converted).

Validated by `rbcCompartmentRegex = "^rbc_[a-z0-9]+$"` in `R/conventions.R`, NOT by the `<canonical>_<metabolite-suffix>` machinery. The distinction is deliberate: for methotrexate the intracellular analyte is the *parent* drug, so listing `mtx` in `registeredMetabolites` would record a parent drug in the metabolite register and mislead anyone reading that list. The regex lets any new red-cell analyte follow without further register edits, while keeping `registeredMetabolites` semantically clean.

Use `rbc_<analyte>` when the model carries the red-cell pool as an ODE state with its own influx / efflux kinetics. When a paper instead models red-cell drug **algebraically** as a fixed proportion of plasma (e.g. `Crbc <- slprbc * Cc` in `Gastonguay_2005_efaproxiral.R`, or the saturable whole-blood binding in `Storset_2014_tacrolimus.R`), no compartment is needed and no `rbc_` state should be introduced.

The corresponding transport parameters are `lkinf_rbc` / `lkeff_rbc` (first-order influx / efflux rate constants) and `lvmax_rbc` / `lkm_rbc` (saturable influx); see `parameter-names.md`.

---


Naming rule: `plt_<analyte>`, where `<analyte>` is the lowercase short name of the drug held by circulating platelets (`afl` for aflibercept). The namespace mirrors `rbc_<analyte>` for a second blood-cell pool. It is an enumerated family: each member gets its own H3 entry, and no regex validates new members.

Two differences from the red-cell family should be recorded in every member's entry. First, **units**: the founding member holds an amount (mg), not a concentration, because the source writes its ODEs in amounts. Second, **saturation form**: in the founding example the uptake saturates in the accumulated pool amount, not in the plasma concentration. So `km_plt` is a half-saturation amount of the pool, not a Michaelis constant on the driving concentration as `km_rbc` is.

The corresponding parameters are `lvmax_plt`, `lkm_plt` and `lkel_plt`; see `parameter-names.md`.

---


Semi-mechanistic erythropoiesis models carry the marrow-to-blood maturation cascade explicitly: an erythroid precursor pool (`precursor1`) feeds reticulocytes that mature and are released into blood, which in turn feed an erythrocyte age-transit chain. The four reticulocyte states below cross the two axes the cascade needs -- maturity (immature, RNA-rich vs mature) and location (bone marrow vs blood) -- because the observed reticulocyte count and the immature reticulocyte fraction (IRF) are both computed from the two *blood* states, so all four are load-bearing rather than bookkeeping.

The chain members `erythrocytes<n>`, `reticulocytes<n>` and `mch<n>` are validated by `compartmentRegex`, not by an entry per numbered state; register the bare canonical and let the numbering follow (as for `transit<n>` / `precursor<n>`).

Two distinct decompositions of the reticulocyte pool are registered, and a model uses one or the other, never both. The four `ret_*` canonicals below cross **maturity x location** (immature / mature, marrow / blood) and are used when the source needs the immature reticulocyte fraction as an observable. `reticulocytes<n>` instead partitions the pool into equal-transit-time **age bins**, and is used when the source writes reticulocyte maturation as a transit chain whose bin sum is the observed count.




The Ait-Oudhia 2012 canakinumab IL-1beta -> CRP transit cascade: `crp1` / `crp2` / `crp3` are the three CRP transit compartments feeding the acute-response level `acrl`.






The Li 2015 taspoglutide MBMA model maintains separate placebo and drug arms for each clinical endpoint. The placebo arm captures the background placebo response; the drug arm carries the drug-driven delta.


A recurring device in placebo-controlled PD modelling is to give the placebo response its own *hypothetical* kinetic system: a dimensionless dummy dose is administered at each dosing time into a depot, transferred at an onset rate constant into a second state, and lost from that state at an offset rate constant. The contents of the second state are the driver of the placebo term of the effect model. The pair below names those two states. They are amounts of a dimensionless dummy dose, not concentrations of anything measurable, so `compartmentData` records them with `specimen = "not applicable"`. Distinct from the MBMA `<endpoint>_placebo` arms above, which are *output* states holding a clinical endpoint in its own units; and distinct from a K-PD `depot_kpd`, which holds an amount of real administered drug.



The `depot_<route>` pattern distinguishes parallel dosing routes when a model carries more than one. Sibling of the canonical `depot` / numbered `depot1`, `depot2` forms.


K-PD (kinetic-pharmacodynamic) models treat dose as entering a hypothetical body-amount compartment with first-order elimination and no measured drug concentration; the effect of the dose is driven by the amount in that compartment. The canonical K-PD virtual drug compartment is `depot_kpd`, with elimination rate constant `lkel` (log-transformed) / `kel` (bare) -- the same canonical pair used by single-rate-constant PK elimination. Combination K-PD models with two or more parallel K-PD compartments use the drug-suffixed form `depot_kpd_<drug>` (with paired `lkel_<drug>` / `kel_<drug>` rates), where `<drug>` is registered as a metabolite-suffix token below.


The Frohlich 2018 multi-experiment NLME single-cell mRNA-transfection model (npj Syst Biol Appl 4:42) introduces three mechanistic states for an in-vitro gene-expression assay and one log-fluorescence observation. The bare names are short to match the source code (`transfection_ribo_syms.m` in the authors' Zenodo deposit doi:10.5281/zenodo.1228899) and the paper's symbol set (m, GFP, R, r-m complex).


The Muliaditan 2025 translational minimal-PBPK (mPBPK) model for transferrin-receptor (TfR)-mediated brain delivery of monoclonal antibodies introduces a membrane-limited, FcRn-recycling brain-distribution scheme with its own `<location>_<subtype>` compartment namespace. All states hold an antibody **amount** (nmol); concentrations are derived in `model` as `c_<state> = <state> / v_<volume>`. The two models also use the already-canonical `central` (plasma), `brain_vascular`, `csf`, and `lymph` states, which are not re-registered here.

The namespace has two families:

1. **Membrane-limited sub-compartments** `<location>_<subtype>` where location is `tissue` (lumped peripheral tissue), `bbb` (blood-brain-barrier endothelium), or `bcsfb` (blood-CSF-barrier / choroid-plexus epithelium), and subtype is `vasc` (vascular space), `endo_u` (endosomal unbound drug), `endo_b` (endosomal FcRn-bound drug), `isf` (interstitial fluid), or `fcrn` (free FcRn receptor pool); plus `brain_isf` (brain parenchymal ISF). This is the inverse-ordering analogue of the existing `<subtype>_<organ>` `pbpkSubCompartmentRegex` (Shah 2012 / Parhiz 2024).
2. **TfR-binding bookkeeping states** tracking the drug-TfR complex (`complex_<location>`) and the unbound-TfR pools at each barrier face (luminal `_lum` = blood side, abluminal `_abl` = brain / CSF side), plus the neuronal TfR sink. `delta_utfr_<barrier>` carries the deviation of luminal unbound TfR from its baseline so the luminal level is `utfr0 + delta`.


These tokens may appear as a trailing `_<suffix>` on a canonical compartment, parameter, or residual-SD name to denote a non-parent species tracked alongside the parent. Examples: `central_mmae` (MMAE payload central compartment), `lcl_lesn` (lesinurad clearance in the Hill-McManus dual-urate-lowering-therapy model), `propSd_dxd` (Dxd payload residual proportional SD). The suffix matches via `endsWith(name, "_<suffix>")`; the prefix must be canonical under the relevant validator's check.


Cell-type suffixes used with Friberg-style `circ_<celltype>` myelosuppression compartments and `precursor1_<celltype>`... `precursorN_<celltype>` maturation chains for paired-output multi-cell models.


Parent-drug suffixes used with `urine_<X>` (or `central_<X>`) excretion compartments in parent + metabolite renal-elimination models where the parent itself is also tracked in urine.


Sibling-drug suffixes for the Hill-McManus 2017 dual-urate-lowering-therapy PKPD model, where febuxostat and lesinurad are co-administered and neither is the "parent". Both PK subsystems use canonical compartment / PK-param names with the drug suffix.


Sibling-drug suffixes for models that fit dexamethasone alongside another corticosteroid (such as betamethasone), as part of a multi-drug combination regimen, or as a co-administered K-PD agent alongside a primary oncology drug, so neither drug can claim the bare canonical names. Full INN names (lowercase), following the `dapagliflozin` / `empagliflozin` / `canagliflozin` and `capecitabine` / `docetaxel` precedent. Note `dex` is already registered for dexrazoxane, so dexamethasone always uses the full INN suffix. A standalone model of dexamethasone keeps the bare names.


Sibling-drug suffix for the Kleijn 2011 sugammadex-mediated reversal of rocuronium-induced neuromuscular blockade PK-PD model, where sugammadex (the reversal agent, mentioned first in the paper title) is the unsuffixed parent and rocuronium (the substrate aminosteroid NMBA) carries the `roc` suffix throughout. The model also uses the existing `complex` registered suffix for the sugammadex-rocuronium inclusion complex compartments (with PK set equal to free sugammadex), so all three species coexist as separate compartment chains.


Sibling-drug suffix for the Yang 2024 mechanistic opioid-induced-respiratory-depression (OIRD) reversal models, where the opioid agonist is the unsuffixed parent and the co-administered antagonist naloxone carries the `naloxone` suffix throughout. Opposite orientation to the Kleijn 2011 `roc` case: there the reversal agent is the parent, here the substrate opioid is, because Yang 2024 pairs one shared naloxone auto-injector PK layer against four different opioids (buprenorphine, morphine, fentanyl, carfentanil). Suffixing naloxone once therefore replaces four separate opioid suffixes, and keeps `lcl` / `lvc` / `central` / `effect` meaning "the opioid this file is about" in every one of the four files.


Sibling-drug suffix for co-formulated levodopa products, where levodopa is the unsuffixed parent and the peripheral dopa-decarboxylase inhibitor dosed with it carries its own suffix. Levodopa keeps the bare canonical names because it is the therapeutic analyte and the one whose disposition the inhibitor modifies.


Suffix for a second analyte that is co-administered with the parent as part of a
single named diagnostic test, where the *contrast* between the two analytes -- not
either concentration alone -- is the read-out. The parent keeps the unsuffixed
canonical names; the co-analyte carries the suffix throughout.



Sibling-drug suffix for anthracycline + cardioprotectant PK/TD models (e.g., Mody 2023 doxorubicin + dexrazoxane), where doxorubicin (the anthracycline responsible for the antitumor and cardiotoxic effect) is the unsuffixed parent and dexrazoxane (the FDA-approved cardioprotectant, iron chelator via ADR-925 and Top2 catalytic inhibitor) carries the `dex` suffix.


Per-paper metabolite / sibling-drug suffix additions discovered during the 2026-05-28 naming-audit eta + residual-SD cleanup pass. Each is the canonical lowercase abbreviation used by its source paper for a non-parent species tracked alongside the parent.


Favie 2020 (doi:10.1002/cpt.1917) fits seven drugs and five metabolites from the PharmaCool cohort in ONE jointly-estimated model with a shared clearance random effect. Morphine, the reference compound for that shared effect, keeps the bare canonical names; every other drug and metabolite takes a suffix. `m3g`, `m6g`, `1ohm` and `megx` were already registered; the full-INN tokens below complete the set. Full INNs are used rather than contractions because none of these drugs had a registered short form and the INN cannot collide with an existing token.


Perpetrator (inhibitor) drug suffixes used when an endogenous-biomarker or
victim-drug model carries the perpetrator's own PK as coupled ODE states in the
same file, rather than importing its concentration as a time-varying covariate.
Each suffix drives `central_<drug>` / `depot_<drug>` compartments, the matching
`lcl_<drug>` / `lvc_<drug>` / `lka_<drug>` PK parameters, the `Cc_<drug>`
concentration output, and the `propSd_<drug>` / `addSd_<drug>` residuals.


TB-treatment drug suffixes used in combination-antibiotic `central_<drug>` / `depot_<drug>` / `peripheral1_<drug>` PK subsystems. Each suffix is the canonical drug INN lowercase abbreviation.


Antibiotic combination-PK drug suffixes (linezolid, vancomycin, meropenem long form, colistin, daptomycin) for bare drug-state and combination-stratified PD models.



A post-translational modification of a therapeutic protein (deamidation, glycoform, oxidation, pyroglutamate formation, ...) splits the drug into an original and a modified form that may differ in clearance and that may interconvert in vivo. The modified form is tracked as a suffixed species alongside the parent (`central_<attr>`, `peripheral1_<attr>`, `Cc_<attr>`), and the percentage of the total that carries the modification, the quantity an LC-MS peptide map reports, as `pct_<attr>`. Each attribute takes its own token so that a model of one attribute is not read as a model of another; a new attribute adds its own entry here (for example `oxid` for methionine oxidation or `pyroglu` for N-terminal pyroglutamate).


Minimal-PBPK models that resolve each organ into a rapid-equilibrium pool (vascular + interstitial, taken to be in instantaneous equilibrium with blood) and a slow-equilibrium cellular pool use the `<organ>_extracellular` / `<organ>_cellular` suffix pair. The two suffixes are complements of each other and must be used together: an organ carrying one without the other is a naming error, because the pair's whole point is that the organ's total concentration is the amount-weighted sum of exactly these two pools divided by the organ volume.

The names are spelled out in full. In particular, do **not** shorten the rapid-equilibrium pool to `<organ>_rap`: that would read as a per-organ analogue of the existing `a_rapidly_perfused` compartment, which means something different (a lumped rapidly-perfused ORGAN GROUP, not an intra-organ sub-pool).



PBPK organ sub-compartment suffixes used by Ayyar 2024 givosiran whole-organ extractions. The `<organ>_endo` / `<organ>_deep` / `<organ>_vas` shape lets each organ carry endosomal, sequestered-deep, and vascular pools alongside the existing `vp_<organ>` membrane-limited form.


L- and D-enantiomer suffixes for stereoselective popPK models that simultaneously track both isomers of a racemic drug. The `_l` and `_d` suffixes attach to canonical compartments (`depot_l`, `central_d`, `peripheral1_l`, etc.), canonical parameters (`lcl_l`, `lvc_d`, `ltmax_abs_l`, etc.), and observation outputs (`Cc_l`, `Cc_d`). The `_rac` suffix denotes the racemic-sum observation output `Cc_rac = Cc_l + Cc_d` and its residual SD; it has no associated state compartment.


Permeability-limited whole-body PBPK subcompartment suffixes. Each tissue carries four subcompartments -- residual blood cells, residual plasma, extracellular water and intracellular water -- with passive permeation between adjacent pairs and active uptake / efflux transporters on the cell membrane between the two water spaces. The same `_plasma` / `_bc` pair also describes the blood compartments (`venous_plasma`, `arterial_plasma`, `portal_plasma` and their `_bc` partners), which have no extracellular or intracellular water. This is the inverse-ordering analogue of the `<subtype>_<organ>` `pbpkSubCompartmentRegex` and extends the `<organ>_<suffix>` shape founded by Ayyar 2024, so the two families compose.



Baseline-normalised reservoirs of a *consumable co-substrate* that a drug's own
metabolism draws down (or, as published in the founding example, drives), making
elimination time-varying over a treatment course. Structurally these are the
mirror image of the enzyme-induction reservoirs above: both are dimensionless
states initialised at 1 that multiply a clearance term, but an induction pool is
driven by a *concentration* signal through an indirect-response loop, whereas a
co-substrate pool is driven by *metabolic flux* -- the amount of drug actually
turned over. Name the state for the co-substrate, not for the drug.


Four-compound whole-body PBPK models of the CYP1A2 methylxanthine network carry every state and every compound-specific parameter with a short drug token, because no compound can claim the bare canonical names: theophylline and caffeine are simultaneously substrate, product and mutual inhibitor, and ciprofloxacin is a perpetrator that is also a substrate. The tokens are the abbreviations the source paper itself uses throughout its text, tables and figures.


States for reduced coagulation-cascade models of thrombin generation, such as the calibrated automated thrombogram fitted by Ruiz 2025, and for the larger systems-biology cascades those models simplify. All hold molar concentrations (nM) in plasma (assay plasma for an in vitro thrombogram). Distinct from the clotting-time outputs `PT` / `INR` / `aPTT` / `ECT` / `TT` / `dTT` and from the activity output `PCA`, which are laboratory read-outs rather than protein species.



Clinician-rated ordinal scores of eyebrow and eyelash hair loss used in alopecia areata trials. Each is a four-level numeric rating scale, 0 = none, 1 = minimal, 2 = moderate, 3 = normal (Wang 2025 Section 2.2), so a model of one of them is an ordinal (cumulative-probit or proportional-odds) model whose observation is the rxode2 ordinal endpoint `<score> ~ c(p0, p1, p2)`: the simulated value is a category (category `k` is score `k - 1`) and the per-score probabilities `p0`-`p3` are the outputs to summarise. Higher is better, the opposite direction from a hair-loss severity score. The scalp counterpart, the continuous Severity of Alopecia Tool (SALT) score, is not an ordinal output and is not covered here.





Suffixes for models that carry several insulin products at once, each with its own absorption depot and, where the products differ in disposition, its own central compartment. A disposition suffix names an insulin molecule (`glar`, `hum`, `lis`); a formulation suffix names one product of that molecule whose absorption differs (`regu100`, `regu500`, `nph`, `ilps`). Founded by `Tham_2017_insulin.R`.




Analyte suffixes for hypothalamic releasing hormones that a model carries alongside the pituitary hormone they stimulate. The pituitary hormone keeps the unsuffixed states when it is the dosed or observed parent (`central`, `pituitary`); the releasing hormone takes the suffix (`central_ghrh`, `pituitary_ghrh`).


Whole-blood flow-cytometry readouts in which blood drawn from a dosed subject is stimulated ex vivo with a cytokine and the phosphorylated STAT protein is stained and measured. The stimulus selects the JAK pair being read out, so the output name carries both the phospho-protein and the cytokine: `phospho_<stat>_<cytokine>`. Values are in arbitrary fluorescence units (AU) and are not comparable across assays or laboratories.


Sibling-drug suffix for models that carry an immunomodulatory imide drug (IMiD) such as pomalidomide as a co-administered PK or K-PD arm alongside a primary therapeutic antibody, so neither co-medication collides with the unsuffixed primary drug or with another co-administered K-PD agent. Full INN name (lowercase). A standalone model of pomalidomide keeps the bare names.


