# Canonical covariate columns

This file is the authoritative register of covariate column names used in nlmixr2lib models. Every covariate referenced inside a model's `model` block must have an entry here. The register is seeded from a full audit of `inst/modeldb/` and extended whenever a new paper introduces a covariate that isn't yet registered.

## How to use this register

1. **Before adding a covariate to a new model**, search this file (by canonical name and by source alias) for the concept you need.
2. **If the canonical name exists**, use it exactly. Document any source-paper rename in the model's `covariateData[[name]]$source_name` field.
3. **If the source paper uses an alias listed under an existing canonical name**, use the canonical name and note in `covariateData[[name]]$notes` whether the values must be transformed (e.g., `SEXM -> SEXF` inverts values; the effect coefficient sign / reference category must be inverted as well).
4. **If the covariate is not in this register at all**, propose a new entry with a canonical name, description, units, type, scope, and source aliases. Verify with the maintainers before committing. The addition is part of the model's PR.
5. **Do not modify existing model files when you discover an alias**; simply document the mapping in the register. Retrofitting existing models is a separate effort.

## Scope: general vs specific

Each entry has a `Scope:` field declaring whether it is **general** (any model may use it without warning) or **specific** (only the models listed under `Example models` may use it; other usage is flagged by `checkModelConventions`). This prevents accidentally reusing a covariate name whose meaning is tied to a particular paper.

- **Scope: general** -- the covariate has a stable, paper-independent meaning and any future model may use it. Examples: `WT`, `AGE`, `SEXF`, `CREAT`, `ADA_POS`, `CRP`, `CRCL`.
- **Scope: specific** -- the covariate's semantics depend on a particular study's design (a specific study indicator, a drug-product variant, a composite race grouping, a tumor-type decomposition, etc.). If a new paper needs the same concept with different semantics, register a new canonical name; if the concept matches, extend the `Example models` list (and consider promoting to general).

When adding or updating an entry, choose the most conservative scope: if in doubt, start with `specific` and promote when a second model legitimately ratifies the name.

## Case convention

Covariate column names are **ALL CAPS** by default. `checkNamingRegisters()` enforces this mechanically: any `###` canonical in this file that is not all caps and is not listed below is reported as a `case-convention` issue, and any name listed below that no longer has an entry is reported as `stale-case-exemption`. The list is therefore the complete and current set of exceptions -- it cannot drift out of date the way the hand-maintained sentence it replaced did (that sentence named two exceptions when there were ten).

An exception is only for a name whose case is **load-bearing**: upper-casing it would change or destroy the meaning. "The source paper spelled it that way" is not a reason -- source spellings belong in `Source aliases:` and in the model's `source_name` field, not in the canonical. The six legacy lower-case canonicals that were carried for that reason (`dilution`, `nonECZTRA`, `ooc1`-`ooc4`) were renamed on 2026-09-09, along with `CONMED_RTV_AUC_12h`, whose `h` was an ordinary unit initialism rather than a case-significant one.

To add an exception, add the name as a nested bullet here **and** say why in the entry's own `Notes:` field.

- **Case-significant unit suffix** -- the trailing unit is only unambiguous in mixed case (picomolar `pM` is not `PM`, which is a different quantity):
  - `L_ANTAGONIST_pM`
  - `L_OPIOID_pM`
- **Case-significant proper noun** -- a construct, reagent, or gene-product name whose published spelling carries the meaning:
  - `STUDY_d2eGFP`

## Entry schema

```yaml
- name: <CANONICAL_NAME>
  description: <one-sentence definition>
  units: <the unit alone, or one of the dimensionless tokens below>
  type: continuous | binary | categorical | count
  scope: general | specific
  reference_category: <the 0 group for binary/categorical, or NULL>
  titre: yes            # only for dilution-titre columns; see below
  source_aliases:
    - <ALIAS_NAME> (<transformation if any>) -- used in <model.R>
example_models:
    - <model.R>
notes: <free text>
```

**Continuous references are read from the equations, not stored.** The reference of a continuous covariate (the 70 in `(WT / 70)^cov_wt_cl`) is returned by `covariateReferences(<model>)` in the covariate's input units, one row per effect; do not copy it into `covariateData` (`reference_category` stays `NULL` on a continuous or count entry). A model's `notes` may still state the reference with its source ("Reference 70 kg, Table 2 footnote") -- it must agree with the equation.

`checkModelConventions()` reports an error for an effect whose form it cannot read, unless the entry says why the covariate has no reference: `no_reference = "<why>"` (a physiological input to PBPK organ volumes, an input to an in-model fat-free mass or creatinine clearance, a clock time for a circadian rhythm). A `no_reference` on an entry whose effects are all readable is also an error. A value to use when simulating without the covariate (a PBPK species body weight, an individual lag of 0) goes in `default_value`, a number in the entry's `units`. A `covariateData` entry may carry only `description`, `units`, `type`, `source_name`, `source_alias`, `notes`, `reference_category`, `negative_value`, `no_reference` and `default_value`.

**Titre columns** (`Titre: yes`) carry one extra field in each model's `covariateData` entry: `negative_value`, the number an antibody-negative record carries in that model's units. The encodings differ between papers (0, 0.5, 1, a reference titre), and `checkModelConventions()` reports an error when a titre effect is not neutral at the declared value.

## Units

A `Units` field here, and a `units` field in a model's `covariateData`, holds the unit alone: `kg`, `mL/min/1.73 m^2`, `10^9 cells/L`, `ng*h/mL`. Write the unit as the source states it; do not convert it. Everything else -- a range (`0-100`), a scale definition (`0 = no pain, 100 = worst pain`), a coding convention (`0 = ADA-negative`), an equivalence (`= uM`), or provenance (`the paper prints g/dL`) -- goes in the model's `covariateData[[<name>]]$notes`, or here in the entry's `Description`.

A dimensionless quantity uses one of these tokens, parentheses included:

- `(binary)` -- a 0/1 indicator.
- `(categorical)` -- an integer-coded category or ordinal stage (occasion index, disease stage, assay code).
- `(count)` -- a non-negative integer count (alleles, prior events, swollen joints).
- `(score)` -- a clinical or questionnaire score, including ordinal grades.
- `(ratio)` -- a quotient of two like quantities (INR, fold change, relative expression).
- `(fraction)` -- a quotient on the 0-1 scale (fraction unbound, fraction of baseline).
- `(reciprocal dilution)` -- an antibody titre.
- `(unitless)` -- any other dimensionless quantity (z-score, log ratio, relative activity).
- `(not stated)` -- the source does not state the unit.

A register entry whose unit is chosen per model (a dose whose unit differs by drug, a laboratory value reported in mg/dL or mmol/L) writes `(model-specific)` and says what the models use in its `Description`. A model always states its own unit, so a model's `covariateData` never uses `(model-specific)`.

`checkModelConventions()` reports a covariate `units` value that is neither a token nor a unit alone, and a package test applies the same rule to every `Units` field in this file. The rule is a prose detector, so a new physical unit needs no registration here.

---

## Demographics



In a dyad model the modelled SUBJECT is the mother, so the general `WT`, `AGE`, and `PAGE` canonicals already denote her. Describing the breastfed infant with those same names would put two different people's demographics on one record under one canonical name, and nothing in the column name would say which person it referred to. The `_INFANT` suffix marks a column as belonging to the dyad PARTNER rather than to the modelled subject. It parallels the `infant_<canonical>` compartment namespace in `compartment-names.md`.

Use these columns only in a genuine dyad model, i.e. one that carries maternal and infant quantities simultaneously. A standalone paediatric popPK model whose subject is the infant uses the plain `WT` / `AGE` / `PAGE` canonicals, because there is no second person to disambiguate against.






All RRT-related canonicals follow the `RRT_<MODALITY>_<KIND>` shape, where `MODALITY` is the specific RRT type (`HEMODIAL` for intermittent hemodialysis, `CRRT` for continuous / extended modalities, `PERIT_DIAL` for peritoneal dialysis) and `KIND` is `STATUS` for subject-level treatment-status indicators (time-fixed within the analysis window) or `ACTIVE` for per-time-point session gates (time-varying within subject, 1 only during an active session). `KIND` may also name a measured circuit quantity rather than an indicator, in which case it spells the quantity out (`EFFLUENT_FLOW`); the shape and the modality slot are unchanged, and such a member is continuous rather than binary. The 2026-06-19 canonical-register standardization audit renamed the prior `HEMODIAL`, `HEMODIALYSIS`, and `CRRT_STATUS` canonicals into this family to make the modality + kind contrast explicit at the column name; pre-2026-06-19 names are preserved as `source_aliases` so existing data CSVs continue to work for one release cycle.







Single-analyte microRNA or messenger-RNA expression levels measured by qPCR or sequencing. Name an entry `<ANALYTE>_<MATRIX>` (analyte first, then the specimen it was measured in), because expression of the same microRNA in urine, plasma and tissue is not interchangeable. Composite multi-gene signature scores belong in the Interferon / biomarker panels section above (for example [[BGENE21]]), not here.


Relative abundance of one bacterial genus in a stool sample, as the percentage of classified 16S rRNA gene reads (or shotgun metagenomic reads) assigned to that genus. Name an entry `GUT_<GENUS>_PCT`: the `GUT_` prefix names the specimen (stool / faecal microbiome), the genus is spelled out in capitals with any sub-cluster suffix kept (e.g. `CLOSTRIDIUM_XIVB` for *Clostridium* cluster XIVb), and `_PCT` marks the percent scale (0-100). A paper that reports a 0-1 fraction must be multiplied by 100 on ingestion. The assay (16S region and primers, or shotgun), the taxonomy database and the sequencing depth change the measured abundance, so record them in each model's `covariateData[[...]]$notes`. Relative abundances are compositional and strongly right-skewed, often spanning two or more orders of magnitude, so simulate them on the log scale or resample observed values.


Centred-log-ratio (CLR) transformed relative abundance of one bacterial species in a stool sample: the natural log of the species' relative abundance minus the mean natural log of all taxa in the panel the transform was computed over, after zero replacement. Name an entry `GUT_<GENUS>_<SPECIES>_CLR`: the `GUT_` prefix names the specimen as in the `GUT_<GENUS>_PCT` family, genus and species epithet are spelled out in capitals, and `_CLR` marks the log-ratio scale. A CLR value is unitless and is NOT comparable across panels: it depends on which taxa were kept, how zeros were replaced, and on the sequencing and profiling pipeline. Each model's `covariateData[[...]]$notes` must therefore state the panel (number of taxa and the prevalence / abundance filter), the zero-replacement rule and the pipeline, and a user must recompute the CLR the same way before using the model. CLR values of different species in one sample are compositionally dependent, so simulate a cohort by resampling whole observed profiles rather than drawing species independently. A percent-scale abundance of the same species is a different covariate (`GUT_<GENUS>_<SPECIES>_PCT`, not yet registered).


Per-subject concentration of one protein (transporter, enzyme) measured by proteomics in a tissue sample from that subject, typically a biopsy. Name an entry `<TISSUE>_<PROTEIN>_ABUNDANCE`: the tissue prefix names the specimen (`LIVER_`, as in `LIVER_IRON_BL`), the protein is its common name in capitals (`OATP1B1`, `NTCP`, `CYP3A4`), and `_ABUNDANCE` spells out the quantity. The unit lives in the Units field, not the name. Abundances per mg TOTAL tissue protein (global label-free proteomics with the Total Protein Approach) and per mg MICROSOMAL or MEMBRANE protein are not interchangeable, so the entry fixes the denominator and a model whose source uses another denominator needs a new entry or an explicit conversion recorded in its `covariateData[[...]]$notes`. Proteomics-informed models use the abundance as an in vitro-in vivo scaling factor (tissue abundance over the abundance in the in vitro expression system), so the covariate enters a clearance linearly.







These columns are specific to count / Markov / time-to-event PD models that
fit per-record event counts (e.g., daily or monthly seizure counts) with
optional dependence on the previous-period count. Register names retain
their source-paper conventions where those names are unambiguous and
readable.


**Canonical pattern: `RACE_<GROUP>`.** Use one indicator per race/ethnicity group the source models. Reference category is the implicit 0 = all other groups; document explicitly which groups are in the reference. When the source uses composite groups (e.g., "Black or Other"), name them accordingly (`RACE_BLACK_OTHER`) and list the components in `notes`. The base `RACE_<GROUP>` indicators are scope: general; composite groupings are scope: specific because the grouping is tied to the study's analysis plan.


Geographical study-site region indicators. Distinct from race / ethnicity (`RACE_*`), which describe subject ancestry; these describe the geographical location of the clinical trial site that enrolled the subject. Used in multi-regional studies (typically those including bridging analyses for Japan or East Asia) to capture region-specific clinical-practice or unmeasured-environment effects on PK that remain after accounting for body weight, race, and laboratory covariates. Encoded as a set of mutually exclusive binary indicators with US as the implicit reference category (all indicators = 0). When a paper groups some non-US regions with US (e.g., Hong 2025 groups US and Japan as the DXd CL reference), the model code uses only the indicators that distinguish the non-reference groups; the data column for the grouped region (e.g., `REGION_JAPAN`) is still recorded so the same dataset can serve other parameters that do separate that group.






Binary indicators flagging that a participant is currently experiencing a specific treatment-emergent adverse event, used where the event itself perturbs the drug's pharmacokinetics (most often gastrointestinal events altering oral absorption or bioavailability). Naming follows `AE_<EVENT>`, where `<EVENT>` is the MedDRA-style preferred term in upper case.

These are deliberately **not** registered under the `DIS_<CONDITION>` family. `DIS_*` entries describe the participant's underlying disease or comorbid state -- the reason they are in the trial -- and are almost always time-fixed. An `AE_*` entry describes a drug-caused, typically transient and time-varying event occurring *during* treatment. The distinction matters because both can appear in the same model on the same parameter: `Darwish_2025a_trofinetide.R` carries `DIS_RETT` (the disease under study) and `AE_DIARRHEA` (the drug's most common adverse event) simultaneously, and conflating them would obscure which effect is disease-driven and which is treatment-emergent. Record per model in `covariateData[[AE_<EVENT>]]$notes` whether the source carried the flag per record (time-varying) or per subject (ever-experienced).


Baseline morphology and laterality descriptors of a geographic atrophy (GA) lesion secondary to age-related macular degeneration, as graded on fundus autofluorescence imaging of the study eye. All members are time-fixed per subject and are graded on the study eye; the fellow (non-randomised) eye carries no covariate in the models that use these columns. Distinct from the `TUM*` oncology lesion-burden family (`TUM_SLD`, `TUMSZ`, `NTARGET_GE3`), which describes solid-tumour burden under RECIST, and from `BCVA_ETDRS` (a functional visual-acuity score rather than an anatomic lesion descriptor).


Baseline seizure-severity indicators derived from a pre-trial seizure count (typically the number of seizures in the 3 months before study entry, decomposed by the source paper into severity bins). The count itself is decomposed into a set of mutually-exclusive binary indicators per the maintainers' standing policy for count covariates ("count covariate -> decomposed binary indicators, not a single integer count"). Members are jointly restricted to at most one being = 1 for any subject; the reference category is 2-6 seizures in the previous 3 months (all indicators = 0 selects the reference).





Study-arm-level immunogenicity readouts from preventive-vaccine trials, expressed as the ratio of the vaccine arm's response to the concurrent placebo arm's response on the original (untransformed) scale. The placebo correction is what makes these comparable across trials that used different assays, laboratories and units: the assay-specific scale cancels in the ratio, so a fold-rise from one sponsor's platform can be pooled with another's. A value of `1` means no vaccine-induced rise over placebo and is the natural null for every member of the family.

Members are named `<ANALYTE>_RATIO`, where `<ANALYTE>` is the measured immune marker. The family is deliberately distinct from the absolute-concentration canonicals of the same analytes (`IFNG` in pg/mL, `ADA_TITER` as a reciprocal dilution): a ratio is unit-free, is defined only relative to a concurrent control arm, and is a study-arm summary rather than a per-subject measurement. It is also distinct from anti-drug-antibody immunogenicity (`ADA_POS`, `ADA_TITER`, `CONC_ADA_NGML`), which measures an *undesirable* host response *against a therapeutic*; these columns measure the *intended* protective response *against a pathogen*.

**Log base is per-model, not per-column.** The register fixes the column as the ratio on the original scale; each model applies whatever transform its source specifies and documents it in `covariateData[[...]]$notes`. The founding paper uses two different bases in one model (base 2 for `SNA_RSVA_PBORATIO`, natural log for `IFNG_PBORATIO`), which is exactly why the transform is not baked into the column.


Serum neutralizing (SN) titre readouts from vaccine model-based meta-analyses that are **not** placebo-corrected (so they are distinct from the `<ANALYTE>_RATIO` placebo-corrected family above). Two reference frames appear in this literature: the SN titre expressed on an absolute (log2) scale, and the SN titre normalized to a same-assay geometric-mean human convalescent serum (HCS) titre. Normalizing to HCS cancels the assay-specific scale across trials, exactly as placebo-correction does for the `_RATIO` family, but the reference is a convalescent-serum panel rather than a concurrent placebo arm. The founding paper (Kandala 2022) relates these immunogenicity axes to protection (viral-load reduction in rhesus macaques) and to clinical vaccine efficacy.







**`TRTPH_<phase>` -- canonical family for protocol-defined treatment-phase / treatment-block indicators.** Mutually exclusive binary indicators identifying which named phase (block, course, element) of a multi-phase treatment protocol a record falls in. Time-varying per record. Intended for regimens whose protocol is divided into named blocks that differ materially in concomitant therapy, intensity, or physiological state -- most commonly pediatric and adult oncology protocols (ALL, AML, lymphoma), but the concept generalises to any multi-block regimen. Source papers normally report this as a single multi-level categorical covariate ("treatment phase", "protocol element", "treatment block") with one row per level in the parameter table; decompose it into one `TRTPH_<phase>` binary per non-reference level, following the register's decomposed-binary convention for multi-level categoricals (`ICU_ADM_*`, `RACE_*`, `TUMTP_*`). The protocol's induction (or first) phase is the reference category and is encoded as all indicators 0, so no `TRTPH_` column is registered for it.

Each model MUST document the protocol name and the phase-to-column mapping in `covariateData[[TRTPH_<phase>]]$notes`, because the same phase word ("maintenance", "intensification") means different things across protocols. A future paper using a different protocol registers its own members under this prefix; if two protocols use the same phase word with materially different therapy, qualify the member with the protocol (`TRTPH_ALL11_MAINT`) rather than overloading the bare name. Distinct from `TRT_PHASE`, which is a binary double-blind active-treatment-on / off gate for placebo-controlled PD models, NOT a multi-level protocol-block categorical. Distinct from `CYCLE` (an integer dose-number / cycle counter within a single regimen) and from `OCC` (a sampling-occasion index for inter-occasion variability). Distinct from the `CONMED_<INN>` family: a `TRTPH_<phase>` column deliberately stands in for the entire concomitant-chemotherapy block of that phase, which is the right encoding when the individual agents are co-administered and cannot be separated -- Kloos 2021 tested doxorubicin and methotrexate as individual covariates on top of the treatment phase and rejected both in backward elimination.



**Canonical pattern: `SNP_<GENE>_<RSID>`.** Use one binary indicator per SNP genotype that the source paper tests as a model covariate. The `SNP_` prefix makes the category unambiguous; the gene symbol disambiguates rsIDs grouped by gene; the rsID provides a globally unique identifier. Encoding follows the most common pharmacogenomic convention (also used by Papachristos 2020): `1` = mutant allele present (heterozygous or homozygous mutant); `0` = homozygous wild-type. When a paper uses a different encoding (e.g., per-allele dosage `0/1/2`, dominant model with mutant homozygotes only, or recessive model), document the encoding explicitly in `covariateData[[<COL>]]$notes` and consider registering a separate canonical name. SNP indicators default to scope: specific because the parameter on which they act and the encoded reference category are tied to the source paper's analysis plan; promote to general when a second paper ratifies identical semantics.

**Protein-change sub-shape: `SNP_<GENE>_<p.change>`.** The rsID is the anchor whenever the source publishes one (or names a variant whose rsID is unambiguous, as `SNP_LRRK2_RS34637584` does for p.G2019S). When the source names a germline missense variant only by its protein change and gives no rsID, the anchor is the HGVS protein change in one-letter amino-acid codes, written without the `p.` prefix: `SNP_F8_N637S` for F8 p.Asn637Ser. Use the HGVS numbering the source uses and state it in the H3 (for F8 the HGVS position includes the 19-residue signal peptide; the legacy mature-protein numbering is 19 lower). For an X-linked gene in a male cohort the indicator is hemizygous carriage (1 = the patient's variant is this one). Ratified by the maintainers for the F8 variants of `Cloesmeijer_2026_desmopressin.R`.







Methodology papers demonstrate an estimator on synthetic data, and their covariates are
frequently *meaning-free by construction* -- a standard-normal draw with no clinical
referent, present only so the method has something to estimate a coefficient for. Such a
column has no clinical concept to name it after, so it cannot be mapped onto any of the
demographic, laboratory or disease-state canonicals above.

The `SIMCOV_<role>` family covers exactly this case. The `<role>` suffix records **how the
column enters the model**, not what it measures (there is nothing to measure) and not
whether the data column itself varies with time:

- `SIMCOV_TI` -- enters the model directly, as a time-invariant effect.
- `SIMCOV_TV` -- enters the model through a time-varying transform.

Reach for this family only when the source covariate is genuinely semantically empty. A
synthetic covariate that still denotes a real physical quantity -- a simulated AUC, a
simulated body weight -- takes the ordinary canonical for that quantity, or a `specific`-scope
sibling such as `AUC_BAST_FW`.




Registered with the `Yang_2026_copd_fev1_adipd_mbma` / `Yang_2026_copd_fev1_ipd`
extraction. The first group are combined aggregated-data + individual-patient-data
(ADIPD) meta-analysis infrastructure columns that are not specific to COPD and are
expected to recur in any combined-evidence model; the rest are COPD-specific.


Logic-based / Boolean signaling-network models (CellNOptR, CNORode, MaBoSS and
relatives) are trained on perturbation panels in which a cultured cell line is
exposed to combinations of ligands and targeted kinase inhibitors. Two families
of per-condition covariate come out of that design: a `STIM_<ligand>_<units>`
member per applied ligand, and an `INH_<target>` member per pharmacologically
inhibited network node. Neither is a PK-driven exposure -- there is no
absorption, distribution or elimination anywhere in these models; the covariate
is the experimental condition itself, held constant for the whole solve.

Anatomic dimensions of the eye measured by optical biometry or ultrasound A-scan. Recorded per eye: the value belongs to the treated (injected or study) eye, and a subject with both eyes in the data set carries one value per eye record. Distinct from the geographic-atrophy lesion descriptors below (`DIS_GA_*`, `DRUSEN_GT20`), which grade disease rather than anatomy, and from `BCVA_ETDRS` (a functional visual-acuity score).

