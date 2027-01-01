# Compartment naming for nlmixr2lib models

> **This file is the naming CONVENTIONS, not the list of registered names.** The list is
> `data-raw/registers/compartments/`, one YAML file per entry, which is what
> `checkModelConventions()` enforces. A name absent from this file may still be
> registered, so check the register before concluding a name is new:
> `grep -rl '^- <name>$' data-raw/registers/compartments/`. The names below appear only
> to illustrate a rule.

**Machine-readable source of truth:** `data-raw/registers/compartments/` and `data-raw/registers/metabolite-suffixes/` in the `nlmixr2lib` package -- one YAML file per entry, validated against each directory's `_schema.yaml`. `buildYamlDb()` compiles them into the `compartmentRegister` and `metaboliteSuffixRegister` package data, which seed the canonical `compartments` and `registeredMetabolites` lists used by `checkModelConventions()`. New canonical compartments and metabolite suffixes MUST be added there. This skill reference is the user-facing summary of them. Companion references: `vignettes/create-model-library.Rmd` (narrative). When in doubt, prefer the machine-readable register; if this file conflicts with `create-model-library.Rmd`, raise the conflict with the user.

**Stop-and-ask gate (Phase 1 pre-flight + Phase 3 drafting):** If the model you are extracting needs a compartment role that is NOT in this document, file a sidecar BEFORE writing the model file. Propose the canonical role-based name, its source-paper local name(s), and any cross-precedent in existing registered models. Wait for operator approval. Never introduce numbered placeholders like `cmt1` / `compartment_3` / `c1` silently — those are red flags that the role hasn't been canonicalised. Trivial casing differences (the paper's `Central` → canonical `central`) translate silently and do NOT need a sidecar.

## Compartments

Lower case. Snake case only when combining concepts.

- `depot` — extravascular dosing compartment (oral, SC, IM).
- `depot_kpd` — kinetic-pharmacodynamic (K-PD) body amount compartment. Dose lands here and first-order elimination drives a downstream PD effect; there is no measured plasma concentration to fit against. Suffix `_kpd` disambiguates from the absorption `depot`. Use canonical parameter `lkel` (= log K-PD elimination rate) for the rate constant rather than introducing a parallel `lke_kpd`. Founding example: `deVriesSchultink_2018_anthracycline_troponinT.R` (anthracycline K-PD driving troponin T direct effect).
- `central` — IV / central sampling compartment.
- `peripheral1`, `peripheral2` — peripheral compartments for 2- and 3-compartment models.
- `effect` — effect compartment for PK/PD models.
- `transit1`, `transit2`, … — transit-compartment absorption chains.
- `precursor1`, `precursor2`, … — precursor / maturation chains (e.g., platelet maturation in Petrov 2024 romiplostim).
- `lat0`, `lat1`, `lat2`, … — latency chains (e.g., CSF/BBB delay in LeTilly 2021 trastuzumab).
- `moderator1`, `moderator2`, … — Gabrielsson–Hjorth moderator (tolerance) chains: a first-order delay cascade driven by a system state with **no mass transfer**, whose terminal member scales the production rate it modulates. Use this rather than overloading `precursor<n>` (which `Ahlstrom_2010_nicotinicAcid_rat.R`, predating the canonical, does). Founding example: `Rognas_2025_bitopertin.R`.
- `caseum1`, `caseum2`, … — concentric rings of the **necrotic caseous core** of a tuberculosis granuloma, connected in series (catenary chain) and numbered **outward-to-inward** from the outer caseum edge; each state holds a concentration. This is the shape laser-capture ring-dissection data arrives in (fixed-width annuli, each assayed separately) — put the ring width in the description prose, not in the name. Distinct from `lesion`, the *cellular* macrophage-rich rim, which a model may carry alongside the chain; and from `<tissue>_slab<n>`, which is a method-of-lines numerical mesh. An outer caseum in instantaneous equilibrium with `caseum1` is a derived observable, not a state. Founding example: `Karakitsios_2025_bedaquiline_mouse_pbpk.R`.
- `ret_imm_marrow`, `ret_mat_marrow`, `ret_imm_blood`, `ret_mat_blood` — reticulocyte pools crossed by maturity (immature / mature) and location (bone marrow / blood) in semi-mechanistic erythropoiesis models. The two blood states give the observed reticulocyte count and the immature reticulocyte fraction (IRF). Founding example: `Rognas_2025_bitopertin.R`.
- `erythrocytes` — erythrocyte (red-cell) **count** pool. Numbered `erythrocytes1`, `erythrocytes2`, … form an age-transit chain whose equal transit times sum to the erythrocyte lifespan and whose bin sum is the observed RBC count. Never use this for a drug accumulating *inside* red cells — that is the `rbc_<analyte>` family.
- `mch1`, `mch2`, … — mean corpuscular hemoglobin content (pg/cell), paired elementwise with `erythrocytes<n>`, so total hemoglobin is `sum(erythrocytes<n> * mch<n>)`. Distinct from `hb` / `thb`, which are hemoglobin *concentration* PD outputs.
- `target` — free (unbound) target species in explicit-binding TMDD models.
- `complex` — drug–target complex in explicit-binding TMDD models (Mager & Jusko 2001).
- `total_target` — total (free + bound) target in QSS / MM TMDD approximations where the bound species is not carried as a separate state (Gibiansky et al. 2008).
- `liver`, `kidney`, `renal_cortex`, `csf`, `isf`, `cumhaz` — semi-physiologic / hazard compartments registered in `R/conventions.R`. Use `liver` / `kidney` (full English names) — never `liv` / `kid`.
- `vagina`, `cervix`, `rectum` — mucosal-tissue (biopsy) compartments of HIV-PrEP tissue PK models; the anabolite in the same tissue is `<tissue>_<metab>` (`vagina_tfvdp`). Not lumen states (`colon`, `transit<n>`). Founding examples: `Leung_2023_tenofovir.R`, `Leung_2023_emtricitabine.R`.
- `circ` — terminal circulating-cell compartment in Friberg-style
  myelosuppression chains (Friberg 2002 paclitaxel and derivatives).
  Replaces a paper-naming `central` for circulating neutrophils /
  platelets / lymphocytes when the model is a maturation
  `precursor1 ... precursorN -> circ` chain rather than a
  classical-PK central compartment.
- `circ_<celltype>` — paired-output Friberg chains: `circ_anc`,
  `circ_plt`, `circ_wbc`, etc. Use the celltype suffix when a single
  model produces more than one circulating-cell output.
- `urine` — single urinary excretion compartment for renally cleared drugs.
- `urine_<metab>` — per-metabolite urinary excretion compartment
  (e.g., `urine_apap`, `urine_gluc`, `urine_sulf`, `urine_m3g`,
  `urine_m6g`) for parent + metabolite renal-elimination models. The
  `<metab>` suffix must be a registered metabolite from
  `R/conventions.R::registeredMetabolites`.
- `bwloss`, `hba1cred`, `nausea` — % body-weight loss, absolute HbA1c reduction (% points) and nausea prevalence (%) as integrated response states, positive = improvement / prevalence; `damage`, `repair`, `frailty`, `bioagegap` — the four arbitrary-unit states of a damage-repair aging model; `cysc`, `leptin` — cystatin C and leptin biomarker states. Founding example: `Goryanin_2026_semaglutide_aging_qsp.R`.
- `tumor_tissue` — total drug concentration in a tumour treated as one well-stirred space (no extracellular / intracellular split), filled by `kin_tumor` and emptied by `kout_tumor`; output `Ctumor`. Not `tumor` (TGI size), `is_tumor` / `int_tumor` (PBPK split) or `ecf` (microdialysis fluid). Founding example: `Jiang_2024_daraxonrasib_mouse.R`.
- `dusp6` — tumour DUSP6 mRNA indirect-response biomarker state (per-biomarker family with `vegf`, `skit`, `inos`, `cysc`, `leptin`). Founding example: `Jiang_2024_daraxonrasib_mouse.R`.
- Therapeutic-area or mechanism-specific compartments: open a GitHub issue before adding new names.

### Paper-specific compartments

When a model has genuinely paper-mechanistic compartments that do not
fit any canonical pattern (e.g. Bizzotto 2016 glucose-insulin phase
compartments `X` / `Z` / `xHL1` / `xPER1..4`, Yuan 2019 concizumab
TFPI mPBPK target/complex chain, FehlingKaschek 2019 trastuzumab QSP
cell-binding states, Schindler 2016/2017 oncology lesion-stratified
states, Bizzotto / Lu / VegaVilla QSP states, Chen 2016 nucleotide
triphosphate intracellular pools, etc.), declare them via a
`paper_specific_compartments` metadata field at the top of the model
function body (analogous to the `depends` field for upstream-imported
covariates):

```r
my_model <- function() {
  description <- "..."
  reference <- "..."
  paper_specific_compartments <- c("X", "Z", "xHL1", "xPER1", "xPER2")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  ...
}
```

A regex form is also accepted for chain-prefix patterns:

```r
  paper_specific_compartment_pattern <- "^bact_"
```

`checkModelConventions()` subtracts these from the compartment-warning
set so the author can explicitly document a model's per-paper named
states. New extractions should prefer canonical names whenever
possible; the `paper_specific_compartments` field is for legitimately
paper-mechanistic states that do not generalise.

### Brain-region compartments (`brain_<region>` namespace)

Mechanistic brain-PBPK / brain-distribution models use a `brain_<region>`
namespace (underscore, not dot) for anatomically distinct CNS
compartments. Each state holds the extracellular drug concentration in
the named region; total brain concentration including residual plasma is
derived as `Cbrain_<region>` in `model()`.

Registered brain regions:

- `brain_cerebellum`
- `brain_hippocampus`
- `brain_striatum`
- `brain_cortex`
- `brain_choroid_plexus`
- `brain_csf` — cerebrospinal-fluid compartment (formerly `brain_ecf`).
- `brain_deep` — deep-brain extravascular compartment (e.g., Xie 2000
  morphine rat-brain microdialysis model).

Add new regions only via this register — never introduce bare
`cerebellum` / `hippocampus` / etc. without the `brain_` prefix, even if
the source paper uses the bare name. Note that `renal_cortex` (renal
cortex accumulation; aminoglycoside nephrotoxicity models) is a
**separate** non-brain compartment and is not subject to the `brain_`
prefix rule.

### mPBPK exception: Cao 2013 mAb mPBPK family

The mAb mPBPK series (Cao 2013 et seq.: `Cao_2013_*`, `Yuan_2019_concizumab`,
and any minimal-PBPK extensions following the same parameterisation)
uses paper-anatomical compartment names that are an **explicit exception**
to the standard `central` / `peripheral1` / `peripheral2` convention:

- `plasma` — central plasma compartment (instead of `central`).
- `tight` — tight-tissue distribution compartment.
- `leaky` — leaky-tissue (vascular-permeable) distribution compartment.
- `lymph` — lymphatic recycling compartment.

This exception is codified to preserve alignment with the published
mPBPK literature; the physiological meaning of each compartment is
load-bearing and would be lost under the generic `peripheralN` renaming.
Use this naming pattern only for genuinely mPBPK-class models; do not
import it into 2-compartment / 3-compartment classical-PK extractions.

The associated **vascular reflection coefficients** that gate
plasma-to-tight and plasma-to-leaky transport must use the
names `reflection_vascular_tight` and `reflection_vascular_leaky` (or
`lreflection_vascular_tight` / `lreflection_vascular_leaky` when
log-transformed) — never `sigma1` / `sigma2` or any other `sigma_<x>`: a
parameter name does not lead with a Greek letter, and `sigma` also reads as
the NONMEM residual-error `$SIGMA` block.

The `target` / `complex` / `total_target` names follow the convention proposed by @iamstein in review of PR #60 and are standard in the TMDD literature.

### Numbered compartments and chain prefixes

Generic numbered compartments (`central1`, `central2`, `cmt1`, `comp_a`) are
**forbidden** — use the canonical `central` / `peripheral1` / `peripheral2`
names. The only numeric suffixes the conventions allow are:

1. The blessed chain prefixes: `transit<n>`, `effect<n>`, `precursor<n>`, `lat<n>`, `depot<n>` (for parallel-absorption / IOV models with multiple absorption routes — `depot` + `depot2` is the common idiom), `erythrocytes<n>` / `mch<n>` (paired erythrocyte-age and corpuscular-hemoglobin chains), `moderator<n>` (Gabrielsson–Hjorth tolerance chains), `caseum<n>` (concentric rings of a TB granuloma's necrotic caseous core), and `bile_transit<n>` (bile-duct delay chain of enterohepatic-recycling models — Bischoff 1971 / Harrison and Gibaldi 1977; use this, not `transit<n>`, so it cannot collide with an oral absorption chain in the same model).
2. DAR-numbered ADC isoforms: `dar<n>_<base>` (e.g., `dar0_central`, `dar3_peripheral1`). Each `dar<n>` represents a biologically distinct drug-antibody-ratio isoform of the parent ADC, not arbitrary numbering.
3. Metabolite-suffixed compartments: `<canonical>_<metab>` (see § Parent drug + metabolite below).
4. Target species in physiologic compartments: `target_<location>` / `complex_<location>` where `<location>` is `csf` or `isf` (the `targetLocationRegex` in `R/conventions.R`).

### Parent drug + metabolite compartments (ADCs and similar)

For models that track a parent drug AND one or more metabolites
(antibody-drug conjugates with payload, mAbs that release a small
molecule, etc.), the **parent uses the canonical names** and the
**metabolite carries a lowercase suffix** drawn from the registered
metabolite list:

```
# Parent ADC
central
peripheral1
peripheral2

# MMAE metabolite (suffix at end)
central_mmae
peripheral1_mmae
```

Registered metabolite suffixes are defined in `R/conventions.R::registeredMetabolites` (`mmae`, `dxd`, `sn38`, `dm4`, `medm4`, `mcmmaf`, `complex`, `ige`, `tab`, `nab`, `dar0..dar8`, and many more). Add a new metabolite by editing `R/conventions.R::registeredMetabolites`; do not introduce ad hoc prefixes (`adc_central`, `mmae_central`).

### Do not declare compartment order

Do **not** add explicit `cmt(depot)`, `cmt(central)`, … declarations at the top
of `model()`. rxode2 / nlmixr2 infer compartment order from the order the
`d/dt(...)` lines appear, and user data can set the compartment via the `cmt`
column on dose rows. Explicit `cmt()` declarations are almost never needed; they
clutter the model and can mask ordering bugs. Only add them when the source
paper *requires* a specific numeric order that isn't what the ODE declarations
would imply (very rare) and flag the reason in a comment.

## Observation variable

- `Cc` — concentration in the central compartment. Use even with `linCmt()`: `Cc <- linCmt()`.
- Multi-output PK metabolite outputs use `Cc_<metab>` (e.g., `Cc_mmae`, `Cc_dxd`, `Cc_sn38`, `Cc_tab`, `Cc_dar0`, `Cc_dm4`). Do **not** use the deprecated `C<metab>` form (`Cmmae`, `Cdxd`).
- Non-PK multi-output variables (e.g., `tumorSize`, `freeIgE`, `totalIgE`, `Cbrain_cerebellum`, `Ccsf`) are paper-named and exempt from the `Cc_<metab>` rule.
- Apply residual error to each output by name. Multi-output residual error uses parameter-name-then-output-suffix: `propSd_<output>` / `addSd_<output>` / `expSd_<output>` (parent `Cc` uses the bare suffix-free form `propSd` / `addSd` / `expSd`).
- `prob_<endpoint>` -- event probability in `[0, 1]` output by a landmark (static, no time dimension) exposure-response model, typically a logistic regression of a clinical event on a scalar exposure metric plus baseline covariates: `prob_<endpoint> <- expit(logit_<endpoint>)`. The endpoint token is the paper's clinical endpoint in lowercase snake_case (`prob_roc`, `prob_teae_grade3`, `prob_orr_central`). Do **not** rename a probability to `Cc` -- `Cc` names the central-compartment drug concentration, and renaming would falsify the `units$concentration` metadata. Accepted as an **observation variable only**, never as a compartment: these models carry no ODE state, so the shape does not license `d/dt(prob_x)`.

### `prob_<endpoint>` is shape-validated -- no sidecar, but still document the endpoint

This family is the one exception to the "stop and ask before introducing a new canonical output name" rule. `checkModelConventions()` validates it with `conv$probOutputRegex` (`^prob_[a-z](_?[a-z0-9]+)*$`), **not** against an enumerated list, so a well-formed `prob_<endpoint>` passes the moment you write it. Do not file a sidecar to propose one.

**The absence of a gate is not permission to skip the documentation.** Still write a per-endpoint entry to `data-raw/registers/compartments/` in the same PR as the model file, exactly as you would for any other new canonical output. The entry records what the endpoint *means* clinically and how it differs from a same-named measured state (`prob_anemia` is the probability of crossing a toxicity-grade threshold, not a hemoglobin concentration) -- information the regex cannot carry and a reviewer cannot reconstruct from the name. Enumeration previously drifted to 31 registered endpoints against 9 unregistered ones precisely because the gate, not the value of the documentation, was what people were responding to.

The regex is strict about token shape: `prob_`, `prob_roc_`, `prob__roc` and `prob_ROC` are all **non**-canonical. Operator ruling 2026-09-11.
