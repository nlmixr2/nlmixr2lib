# Canonical parameter names

This file is the authoritative register of structural and paper-mechanistic parameter names used in nlmixr2lib models. Every parameter referenced inside a model's `ini` and `model` blocks is expected to match one of the canonical names below (or, for covariate effects, the documented `cov_<cov>_<param>` shape — see `R/conventions.R::covEffectPattern`).The register is extended extended whenever a new paper introduces a parameter that isn't yet registered.

## How to use this register

1. **Before adding a parameter to a new model**, search this file (by canonical name and by source alias) for the concept you need.
2. **If the canonical name exists**, use it exactly. Document any source-paper rename in a code comment or in the model's `description` block.
3. **If the source paper uses an alias listed under an existing canonical name**, prefer the canonical name. Aliases are documented for cross-reference, not as a free pass to introduce the deprecated form in new models.
4. **If the parameter is not in this register at all**, propose a new entry with a canonical name, type, role, source aliases, and example models. Verify with the maintainers before committing. The addition is part of the model's PR.
4. **If the parameter is not in this register at all**, decide first whether it belongs here. A concept another paper would also need is registered: propose a new entry with a canonical name, type, role, source aliases, and example models, verify with the maintainers before committing, and carry the addition in the model's PR. A constant that belongs to one paper's own mechanism and that no other model will reuse is **not** registered -- it is declared in that model's `paper_specific_parameters` (or `paper_specific_parameter_pattern`) metadata field, which `checkModelConventions()` accepts at `info` severity. Registering a name only one paper can ever match fills the register with entries nobody searches; leaving it undeclared is an `unregistered_parameter` error. A mechanistic QSP, PBPK or action-potential model routinely declares tens to hundreds of names, and that is the expected shape. An abbreviated place name or a numbered depot takes neither route: rename it, since a declaration does not lift an `abbreviated_parameter` error.
5. **Do not modify existing model files when you discover a missing entry**; simply register the canonical here. Retrofitting existing models is a separate effort.
6. **Never add a second entry for a name that already has one at the same `Type`.** Extend the existing block instead -- add your source alias and example model to it. A name may appear twice only when the two entries carry *different* `Type` values. This register is resolved in document order, last one wins, so a same-`Type` repeat silently discards the earlier block along with any alias or example recorded only there. `buildModelDb` fails the build on one.

## Entry schema

Each canonical entry is an H3 heading whose first whitespace-separated token (before the parenthetical) is the canonical name. Required fields:

```yaml
- name: <CANONICAL_NAME>
  type: log-transformed-pk | bare-pk | paper-named-param | model-family-param | stratum-level
  role: <one-sentence description of mechanistic role>
  source_aliases:
    - <ALIAS_NAME> -- used in <model.R>
example_models:
    - <model.R>
notes: <free text>
```

The `Type:` field is the routing tag the runtime parser uses to assign the entry to the appropriate static vector:

- `log-transformed-pk` -> `pkParams` (used by `.isPkParam` and the `l<base>` convention check)
- `bare-pk` -> `pkBareParams` (used by `.isPkBareParam`, the bare-counterpart check, and covariate-effect shared-exponent detection)
- `paper-named-param` -> `paperNamedParams` (paper-mechanistic parameters that fall outside the standard `ka`/`cl`/`vc` shape but recur across published models)
- `model-family-param` -> matched exactly (mechanism constants that the papers of one model lineage share, such as `k_t1_act` of the tumour-immunity models; the entry covers the names it lists and never `<name>_<suffix>`)
- `stratum-level (<stratifier>)` -> `stratumLevels` (a subgroup token appended to a registered name; see [Stratum-suffixed parameters](#stratum-suffixed-parameters))

## Regex constants (kept in R, not migrated)

The following pattern constants remain hard-coded in `R/conventions.R::.nlmixr2libConventionsStatic` because they are structural regular expressions rather than name lists. They are documented here for cross-reference:

- `covEffectPattern = "^cov_[A-Za-z0-9]+(_[A-Za-z0-9]+){1,5}$"` — canonical shape of a covariate-effect parameter name: a leading `cov_`, a covariate token, and one to five additional tokens (final token is the affected PK parameter, optional middle tokens carry metabolite / shared-exponent / CL-component context).
  - `cov_wt_<param>` is the body-weight member of that family and is the canonical spelling for an **allometric exponent**. The deprecated `allo_<param>` / `allovc` / `dCLdWT` / `dVdWT` spellings are rewritten onto it by the rename map in `R/conventions.R` (`allo_vc` -> `cov_wt_vc`, `allo_cl` -> `cov_wt_cl`, ...), so `checkModelConventions()` will reject `allo_vc` and name `cov_wt_vc` as the fix.
  - `cov_wt_<param>` (and any power-form `cov_<cov>_<param>`) is the exponent on the parameter itself: `(WT / ref)^cov_wt_cl`. A source exponent on a per-kg parameter is stored with the +1 folded into the value, `cov_wt_cl <- 1 + (-0.313)`, never as `(WT / ref)^(1 + cov_wt_cl)`; `checkModelConventions()` reports a constant offset inside the exponent as an error (`offset_covariate_exponent`). `WT * (WT / ref)^(cov_wt_cl - 1)` equals `ref * (WT / ref)^cov_wt_cl` and is accepted (`Redhi_2026_berzosertib_human.R`). Founding examples of the folded form: `Frymoyer_2017_infliximab.R`, `Kim_2025_infliximab_fasanmade_combined.R`.
  - When a paper states a **single** exponent that it applies to every rate constant at once, rather than one exponent per named parameter, use the generic token `cov_wt_k` for that shared exponent. Founding examples: `Biliouris_2018_nusinersen.R` (`cov_wt_k` = -0.08, applied to all rate constants) and `Siebinga_2024_lu177psmaIT.R` (`cov_wt_k` = -0.25 across all nine rate constants, alongside `cov_wt_vc` = 1). Ratified 2026-08-05 with the Siebinga 2024 extraction. Prefer a specific `cov_wt_<param>` whenever the paper does report per-parameter exponents.
- `clComponents = c("ss", "time", "renal", "nonrenal", ..., "tmdd")` — suffix tokens permitted on multi-component CL parameters (e.g., `cl_renal + cl_nonrenal`).
- `transformPrefixes = c("l", "logit", "probit")` — accepted parameter-name transform prefixes.
- Within-subject random-effect levels, matched by `R/checkModelConventions.R::.isIOVEtaSuffix`: `etaiov_<param>_<occ>` for inter-occasion variability and `etabvv_<param>_<visit>` for between-visit variability, where `<param>` is an existing fixed-effect parameter (bare, or with an `l` / `ltv` / `lv` prefix) and the trailing integer is the occasion / visit index. The two prefixes are kept separate because a paper can fit both levels at once on different parameters -- `Abdelgawad_2024_linezolid.R` carries five-occasion IOV on `ka` and `mtt` alongside a two-visit BVV on `vmax`, and folding them into one prefix would lose the published random-effect hierarchy. NONMEM `$OMEGA BLOCK(1) SAME` repeats map to `~ fix(<variance>)` on every index after the first.
- `residualError = c("propSd", "addSd", "expSd")` — canonical residual-error SD names. `propSd` / `addSd` are the proportional and additive SDs for the standard `~ prop(...)`, `~ add(...)`, and combined `~ prop(...) + add(...)` forms. `expSd` is the log-scale residual SD used with `~ lnorm(...)`.
- `deprecatedResidualError`, `deprecatedIivPrefixes`, `deprecatedVolumeNames`, `deprecatedVmaxNames`, `deprecatedParentSuffix` — deprecation lists also remain in R.

## Covariate-expression shape tokens

Most published covariate models are multiplicative and need exactly one
coefficient per (covariate, parameter) pair, which `cov_<cov>_<param>` covers.
Machine-learned covariate models (symbolic regression, equation learning,
sparse neural networks) instead produce low-order **polynomials and ratios of
polynomials**, so one pair can carry several coefficients that must be told
apart by name. The tokens below are the canonical way to do that. They are
shape tokens on the existing `cov_<cov>_<param>` family and on bare
`<param>_<token>` names -- not new PK parameters -- so no `Type:` entry is
required for them, and `covEffectPattern` already admits the `cov_` forms.

- `_quad` -- coefficient of a **squared** normalised covariate, appended as the
  final token: `cov_wt_vc_quad` is the coefficient of `(WT/ref)^2` on `vc`. The
  unsuffixed `cov_wt_vc` remains the linear coefficient. Precedent:
  `cov_pdl1_orr_pd1_quad` / `cov_pdl1_orr_pd1_lin` in
  `Franzese_2026_pdl1_nsclc_mbma.R`. Prefer leaving the linear term unsuffixed
  over writing `_lin`, because `_lin` already means "linear clearance
  component" elsewhere in the library.
- `_num` / `_den` -- position within a **rational** covariate expression of the
  form `(a*C1 + b*C2 + c) / (d*C1 + e*C2 + f)`, inserted before the final
  parameter token would be for a bare name and appended for an `cov_` name:
  `cov_age_k12_num` and `cov_age_k12_den` are the two age coefficients of the k12
  ratio. Use these **only** when the numerator and denominator have no
  pharmacological identity of their own. When they do -- a saturable / Hill
  function of a covariate, where the numerator is an asymptote and the
  denominator a half-max -- name the sub-parameter instead and attach the
  covariate effect to it (`cov_sexf_lmax` vs `cov_pnpla3_cg_bmi50` in
  `Oniki_2018_nafld_risk.R`; `crcl50_cl_renal` / `hill_cl_renal` in
  `Ganesan_2023_tebipenem.R`). That idiom is preferred wherever it applies.
- `cov_<cov1>_<cov2>_<param>` -- coefficient of a **covariate-by-covariate
  interaction**, covariates in the order they are printed in the source:
  `cov_age_wt_vc` multiplies `(AGE/ref) * (WT/ref)` on `vc`. Distinct from
  covariate-by-stratum effects, which put the stratum in the middle token
  (`cov_pdl1_orr_pd1`, `cov_fed_ktr_tab`).
- `<param>_int` -- **signed additive intercept** of a covariate expression, for
  the case `l<param>` cannot express: a negative intercept, or a rational
  expression with no single intercept (`vc_int`, `k12_num_int`). When the
  intercept is positive and the expression is `intercept + covariate terms`,
  use the canonical log form instead (`lkel`, `lk21`, `lk31` with
  `kel <- exp(lkel) + cov_wt_kel * wtn`), as in
  `McLachlan_1996_fluconazole.R` and `Blair_2004_raltitrexed.R`. Precedent for
  the bare form: `b1_int` / `b2_int` in `Sherer_2012_AAA.R`.
- `_bdecoef` / `_bdeexp` -- the coefficient `a` and the power `b` of a
  **power-function body-weight-dependent exponent** (BDE), appended to the
  `cov_<cov>_<param>` name of the effect whose exponent varies with the
  covariate: `cl <- tvcl * (WT / ref)^((cov_wt_cl_bdecoef * WT)^cov_wt_cl_bdeexp)`.
  `_bdecoef` carries 1 / covariate units, `_bdeexp` is unitless and usually
  negative, so both stay on the linear scale. Use them instead of a plain
  `cov_wt_cl` when the source estimates the exponent as a function of the
  covariate; the sigmoidal Emax-type BDE (Wang 2013 morphine: `lkmin`,
  `lkdec`, `lkhal`, `lhill`) is a different, four-parameter form.
  `R/conventions.R::.classifyCovEffect()` classifies both tokens as `"bde"`.
  Founding example: `Admiraal_2019_alemtuzumab.R` (`cov_wt_cl_bdecoef = 0.038`
  1/kg, `cov_wt_cl_bdeexp = -0.79`; the exponent falls from 3.7 at 5 kg to 0.41
  at 80 kg). Ratified 2026-10-02.
  The Bartelink 2012 busulfan form puts the coefficient OUTSIDE the power,
  `cl <- tvcl * (WT / ref)^(cov_wt_cl_bdecoef * WT^cov_wt_cl_bdeexp)`; the same two
  tokens are used, with `_bdecoef` then carrying kg^-b. The two forms are exact
  reparameterisations of each other (`a = coef^(1/b)`), so keep whichever the
  source prints and write the formula out in `model()`. Example:
  `Langenhorst_2020_busulfan.R` (`cov_wt_cl_bdecoef = 1.04`, `cov_wt_cl_bdeexp =
  -0.14`, reference 43 kg).

- Non-mechanistic function of a driving concentration, on a bare
  `<param>_<drug>` stem (the drug whose parameter it is): `_int` the
  intercept or asymptote, `_amp` the amplitude of an exponential or sigmoid
  term, `_kconc` the exponential decay constant per unit of the driving
  concentration (`ic50_bepridil_int + ic50_bepridil_amp * exp(-ic50_bepridil_kconc * C)`),
  `_c50` and `_hill` the half-change point and exponent of a sigmoid term, and
  `_slope` / `_quad` / `_cub` the first-, second- and third-power coefficients
  of a polynomial (`hill_bepridil_int + hill_bepridil_slope * C +
  hill_bepridil_quad * C^2 + hill_bepridil_cub * C^3`). The linear term is
  suffixed here, unlike the unsuffixed linear term above, because an
  unsuffixed `hill_<drug>` would read as that drug's own Hill coefficient,
  which the same models also carry; it is `_slope` rather than `_lin` because
  `_lin` means a linear clearance component. Founding examples: the eight
  `Xu_2024_*Up_*Down.R` two-way pharmacodynamic models, where the downstream
  drug's IC50 and Hill coefficient are functions of the upstream drug's
  concentration. Ratified by the maintainers 2026-12-10.

Founding example: `Wahlquist_2024_propofol.R` (symbolic-regression network
covariate model on all four inter-compartmental rate constants, the
elimination rate constant and the central volume).

---

## Stratum-suffixed parameters

Some papers estimate the *same quantity once per subgroup* inside a single fit:
a typical clearance for each sex, a central volume for each route, a clearance
for each tumour type, a residual SD for each study phase. The model keeps that
parameterisation -- one parameter per subgroup, not a reference value plus an
`cov_` effect -- and names each parameter by the registered name it estimates
followed by a **stratum level** (maintainers' ruling 2026-12-01). The suffix is
parseable: `R/conventions.R::.parseStratifiedName()` splits a name into its
stem, level and stratifier, and `checkModelConventions()` classifies such a
fixed effect as `"stratified"` and accepts such a residual-error name.

Grammar:

- **Typical value:** `<stem>_<level>`, where `<stem>` is a registered name of
  any `Type` (`lcl`, `lvc`, `lfdepot`, `cl_time_max`, `lcl_time_hill`,
  `lcl_exp_kdes`, ...), a metabolite-suffixed one (`lcl_m1`), or a covariate
  effect `cov_<cov>_<param>`. Examples: `lcl_female` / `lcl_male`, `lvc_iv` /
  `lvc_sc`, `lcl_ada_neg` / `lcl_ada_pos`, `lcl_hcc`, `cl_time_max_mono` /
  `cl_time_max_combo`, `lfdepot_micp220`, `cov_wt_cl_iv`. The eta follows the
  ordinary rule (`etalcl_female`).
- **Residual error:** `<err>_<output>_<level>`, where `<err>` is `propSd`,
  `addSd`, `expSd` or `powExp` and `<output>` is `Cc` for the parent (whose
  unstratified SD stays the bare `propSd`) or the output suffix the
  unstratified name would carry (`m1` for `Cc_m1`, `tumor_vol`). Examples:
  `propSd_Cc_iv` / `propSd_Cc_sc`, `expSd_Cc_im`, `propSd_Cc_phase1`. When
  model() switches between the subgroup values, the switched result keeps the
  canonical name (`propSd <- propSd_Cc_iv * ROUTE_IV + propSd_Cc_sc * (1 - ROUTE_IV)`;
  `Cc ~ prop(propSd)`).
- **A multiplier is an effect, not a level value.** When the paper estimates
  one residual SD and a factor that scales it in a subgroup, the factor is a
  covariate effect `cov_<level>_<sd>` on the SD it scales, not a stratified SD:
  `cov_phase12_sd` multiplies the saturable residual SD `W` in the phase 1/2
  studies (`Ide_2022_elotuzumab.R`, `W <- (...) * cov_phase12_sd^(1 - STUDY_PHASE3)`),
  as `cov_assay_osa_propsd` does for the one-stage assay in `Valke_2024_factorviii.R`.
- **The longest stem wins.** `lcl_time_hill_mcc` is `lcl_time_hill` + `mcc`. A
  name that is itself registered is never read as stratified: `lka_brain` is
  the nose-to-brain absorption rate constant, not `lka` in brain cancer.
- **Symmetric.** Every subgroup carries a level; none keeps the bare
  canonical, because a bare `lcl` silently meaning "the male value" is the
  ambiguity the suffix removes. Only suffix what the paper estimated per
  subgroup; anything the fit shares keeps its bare name.
- **Crossed strata.** When the paper estimates one value per cell of two
  stratifiers (a 2 x 2 cell-means table), the level is the two registered
  levels joined, in the order the stratifiers are listed in the source:
  `lksyn_gfrbirth_nrf_surv` / `lksyn_gfrbirth_arf_died` (renal status x
  survival, `Krzyzanski_2023_creatinine.R`). Each part must be a registered
  level and the two must come from different stratifiers;
  `.parseStratifiedName()` reports the stratifier as `"<s1> x <s2>"`.
- **A level is not a metabolite, CL component or covariate-effect token.**
  The level vocabularies below are disjoint from `registeredMetabolites`
  (compartment-names.md) and `clComponents`; `tests/testthat/test-conventions.R` enforces it.

Level vocabulary per stratifier:

| Stratifier | Levels | Source of the vocabulary |
|---|---|---|
| sex | `female`, `male` | entries below (`SEXF` = 1 / 0) |
| ADA status | `ada_pos`, `ada_neg` | entries below (`ADA_POS` = 1 / 0) |
| regimen | `mono`, `combo` | entries below (`COMBO_<drug>` = 0 / 1) |
| route | `iv`, `sc`, `im`, `oral`, and every `ROUTE_<X>` covariate as `<x>` | entries below plus covariate-columns.md |
| tumour type | every `TUMTP_<X>` covariate as `<x>` (`hcc`, `crc`, `nsclc_squam`, `mcc`, `scchn`, `lymph`, `other`), plus `nsclc_nonsquam` | covariate-columns.md plus the entry below |
| study or phase | every `STUDY_<X>` covariate as `<x>` (`micp220`, `ames`, `t08_t09`); complement study entries below (`cadmus`); paper-local `study<n>` (`study1`, `study101`, `study2b`); pooled phases `phase<n>` (`phase1`, `phase3`, `phase12`, `phase23`) | covariate-columns.md plus entries below and `R/conventions.R::stratumLevelPatterns` |
| population | `hv`, `patient` | entry below (`DIS_HEALTHY` = 1 / 0, or the paper's disease indicator) |
| assay or matrix | `elisa`, `eclia`, `lcms`, `immuno`, `ria`, `cmia`, `emit`, `dbs` | entry below |
| assay quantification-limit era | `loq05`, `loq5` | entry below (`ASSAY_LOQ5` = 0 / 1) |
| sampling design | `intensive`, `sparse` | entry below (`SAMPLE_INTENSIVE` = 1 / 0) |
| time window after dose | `early`, `late` | entry below |
| diabetes | `diab`, `nodiab` | entry below (`DIS_DIAB` = 1 / 0) |
| absorption shape | `splitpeak` | entry below (`ABS_SPLITPEAK` = 1) |
| CAH subtype | `salt_wasting` | entry below (`DIS_CAH_SALT_WASTING` = 1) |
| feeding state | `fasted`, `fed` | entry below (`FED` = 0 / 1) |
| renal status | `arf`, `nrf` | entry below (`DIS_ARF` = 1 / 0) |
| survival | `died`, `surv` | entry below (`DEATH_NEONATAL` or another `DEATH_` indicator = 1 / 0) |
| mixture class | `mix<n>`, the latent class of a mixture model (`expSd_Cc_mix1` / `expSd_Cc_mix2` in `Jonsson_2016_tanezumab.R`, `addSd_Cc_mix1` / `addSd_Cc_mix2` in `Kappelhoff_2005_ritonavir.R`) | `R/conventions.R::stratumLevelPatterns` |
| formulation | `odt`, `tablet`, `capsule`, `ir`, `sr`, and every `FORM_<X>` covariate as `<x>` | entries below plus covariate-columns.md |
| RECIST measurability | `measurable`, `nonmeasurable` | entry below (`RECIST_NONMEASURABLE` = 0 / 1) |
| TB outcome risk | `risk_low`, `risk_moderate`, `risk_high` | entry below (`TB_OUTCOME_RISK_LOW` / `TB_OUTCOME_RISK_HIGH`; moderate = both 0) |
| intervention period | `before`, `after` | entry below (the period indicator, e.g. `CONMED_ALBUMIN` = 0 / 1) |
| treatment arm | `drug`, `placebo` | entry below (`PLACEBO` = 0 / 1) |
| hyaluronidase co-administration | `hyaluronidase`, `nohyaluronidase` | entry below (`CONMED_HYALURONIDASE` = 1 / 0) |
| age band | `neonate`, `infant`, `child`, `adult` | entry below (patient age band, or the age band an extracorporeal device is sized for; e.g. `CIRCUIT_SIZE_*`) |
| circuit coating | `pmea`, `nopmea` | entry below (`CIRCUIT_COATING_PMEA` = 1 / 0) |
| species | `human`, `mouse` | entry below |
| dose level | `dose<N><unit>`, a fitted dose level carrying its unit token (`lfdepot_dose10mgkg` / `lfdepot_dose15mgkg` / `lfdepot_dose20mgkg` / `lfdepot_dose40mgkg` in `Ernest_2023_rifampicin_mouse.R`, `lfdepot_dose3mgkg` in `Ernest_2023_delamanid_mouse.R`; the unit token is required so a 50-unit dose level cannot collide with the dose-axis constant `<param>_dose50`, and a decimal dose uses `p` as in `dose2p5mgkg`) | `R/conventions.R::stratumLevelPatterns` |
| IV administration mode | `ivpush`, `ivinf` | entry below (`REGIMEN_IVPUSH` = 1 / 0) |
| comedication | every `CONMED_<X>` covariate as `<x>` (`azithromycin` in `ElTahtawy_2008_ivermectin.R`, `propSd_Cc_azithromycin` beside the bare `propSd` of the arm without it) | covariate-columns.md |
| CRRT circuit state | `crrt_on`, `crrt_off` | entry below (`RRT_CRRT_ACTIVE` = 1 / 0) |
| treatment cycle | `cycle<n>`, the n-th treatment cycle of a multi-cycle regimen, selected by the `OCC` occasion column (`propSd_kidney_cycle1` / `propSd_kidney_cycle2` in `Budiansah_2026_lu177psma617.R`) | `R/conventions.R::stratumLevelPatterns` |
| HIV x pregnancy status | `hiv_neg_antepartum`, `hiv_neg_postpartum`, `hiv_pos_antepartum`, `hiv_pos_postpartum` | entry below (`HIV_POS` and `PREG`) |
| device configuration | `cytosorb`, `oxiris` | entry below (`HEMOADSORB_ACTIVE` / `FILT_ADSORPTIVE` select the configuration) |

A level derived from a covariate family is the lower-cased remainder of the
canonical indicator name, so the parameter and the indicator that selects it
read together (`lcl_hcc` with `TUMTP_HCC`, `lfdepot_micp220` with
`STUDY_MICP220`, `lka_odt` with `FORM_ODT`). Ratifying a new tumour type,
route, study or formulation covariate therefore also ratifies its level. A
level for the complement of an indicator (`male`, `ada_neg`,
`nsclc_nonsquam`, `im`, `adult`, `nopmea`) or for a stratifier with no
`STUDY_MICP220`, `propSd_Cc_azithromycin` with `CONMED_AZITHROMYCIN`).
Ratifying a new tumour type, route, study or comedication covariate therefore
also ratifies its level. The comedication stratifier was ratified 2026-12-24. A level for the complement of an indicator
(`male`, `ada_neg`, `nsclc_nonsquam`, `im`) or for a stratifier with no
covariate family takes a `stratum-level` entry here. The population, assay,
sampling-design, time-window and mixture-class stratifiers were ratified
2026-12-02; the diabetes and feeding-state stratifiers 2026-12-07. A level that names a
further assay of the same kind (another immunoassay or chromatographic method)
joins the assay entry. A new **stratifier** -- age band, centre, formulation,
sampling site (venous vs capillary) -- is a new family and needs a maintainers' ruling
2026-12-02, the feeding-state stratifier 2026-12-07, and the CRRT
circuit-state, treatment-cycle and device-configuration stratifiers
2026-12-24. A level that names a further assay of the same kind (another
immunoassay or chromatographic method) joins the assay entry. A new
**stratifier** -- age band, centre, formulation, sampling site (venous vs
capillary), feeding state -- is a new family and needs a maintainers' ruling
before use; `checkModelConventions()` will not read a level it does not know.
Treatment arm, hyaluronidase co-administration, RECIST measurability, TB
outcome risk, intervention period, renal status and survival were ratified
2026-12-10, and formulation, age band, circuit coating, species and the
dose-level stratifier (`dose<N><unit>`, selected by the corresponding
`DOSE_<DRUG>_<UNITS>` covariate) 2026-12-19, so those are registered families
rather than names awaiting a ruling.
`plasma` cannot be a level: it is already a registered output suffix
(`Cc_plasma`), so a plasma-vs-blood split names its outputs instead.


The `l<base>` convention denotes a population mean estimated on the log scale (`ini` carries `l<base> <- log(typical_value)`; `model` declares `<base> <- exp(l<base> + eta_<base>)`). Use the log-transformed form whenever the parameter is strictly positive and the source paper reports an exponential typical-value form.


The bare counterparts of the log-transformed parameters above. Used when the source paper estimates the parameter directly on the linear scale, or when the parameter appears in the `model` block as the exponentiated form `<base> <- exp(l<base> + eta_<base>)`.


Parameters that don't fit the standard `ka` / `cl` / `vc` shape but recur across published models. Each entry is treated as a canonical bare name; the log-transformed form (`l<name>`) is acceptable wherever the parameter is strictly positive and the source paper reports an exponential typical-value form. Add to this list rather than introducing a new ad-hoc pattern.


model in this library to carry a second hierarchical level of random effects.
This section documents a naming pattern, not a canonical parameter, so it has
no H3 entries and contributes nothing to the runtime name vectors.

When a paper fits a **second hierarchical level** of random effects on top of
the per-subject etas -- a between-study, between-site or between-centre random
effect whose draw is shared by every subject in that group -- name the nested
eta `eta<lparam>_<level>`, where `<lparam>` is the same transformed parameter
name the subject-level eta uses and `<level>` is a short lowercase token naming
the grouping level. Declare it in `ini` with rxode2's native nesting syntax,
piping the grouping column after the variance:

```r
etalcl ~ 0.112896 # subject-level IIV on CL/F
etalcl_study ~ 0.066049 | SIDN # study-level (nested) random effect on CL/F
```

and add it to the same log-scale sum as the subject-level eta in `model`:

```r
cl <- exp(lcl + etalcl + etalcl_study) * (WT / ref_wt)^cov_wt_cl
```

Founding example: `Qi_2024_vosoritide.R` (`etalcl_study` and `etalvc_study`,
nested on the `SIDN` study-identity column; Qi 2024 Sect. 2.4 eta6 / eta7).

A drug-level super-level -- a class model fitted across several drugs whose
NONMEM `$LEVEL` draws one random effect per drug -- uses the level token
`drug` and the `DIDN` nesting column: `etalcl_drug ~ 1.28 | DIDN`
(`Jung_2026_pcab_mbma.R`, `$LEVEL DRUG=(9:13[4])` on KA, CL, V, Sd and SCALE).

**The grouping column is a covariate register entry of its own** (see `SIDN` in
`covariate-columns.md`), not a parameter. It is consumed by the `ini()`
nesting syntax rather than by any `model()` expression;
`checkModelConventions()` counts it as a used covariate all the same, so it
needs a `covariateData` entry like any other data column.

**Distinct from inter-occasion variability.** IOV indexes occasions *within* a
subject (`OCC`, decomposed `etalcl_oc1..N` sharing one variance -- see
`Jonsson_2011_ethambutol.R`, `Chen_2023_nemonoxacin.R`); a nested level groups
*across* subjects, so every record of a subject shares one draw.

**Two rxode2 simulation constraints apply** (verified against rxode2 5.1.3).
The event table must contain at least two distinct grouping-column values --
with only one level `rxSolve` fails with `The following parameter(s) are
required for solving: THETA[2], THETA[1]`, an error naming thetas the model does
not have and giving no hint that the nesting is the cause. And `omega` must be
passed explicitly (`omega = mod$omega`), because a nested omega is a *list* of
matrices keyed by level rather than a single matrix.

**MBMA trial-level random effects (`eta_study_<param>`, `eta_arm_<param>`).**
A model-based meta-analysis (MBMA) fitted to study-arm-level aggregates has no
subject-level eta at all: each record is an arm mean, so its random effects sit
on the trial hierarchy instead. Name them by level, with the transformed
parameter name after the level token:

- `eta_study_<param>` -- **between-study variability** (BSV, ISV, IIV-between-
  trials): one draw per study, shared by every arm and timepoint of that study.
- `eta_arm_<param>` -- **between-treatment-arm variability** (BTAV, IAV,
  inter-arm variability): one draw per treatment arm *within* a study, shared
  by every timepoint of that arm.
- `eta_drug_<param>` -- **between-drug variability** (BDV): one draw per
  drug, shared by every dose regimen and arm of that drug, for MBMAs whose
  grouping hierarchy is drug -> regimen rather than study -> arm. Howden 2025
  (`Howden_2025_antisecretory_mbma.R`) puts it on the logit-scale prediction
  itself (`eta_drug_mu`, the NONMEM `MU`), with variance fixed to 1 and the
  SD carried by an estimated structural term times the arm's `SE_ARM`; `mu`
  is a `model()` quantity, not an `ini()` parameter, so the checker's "no
  matching fixed effect" warning on that name is expected and is justified in
  the model's vignette.

`<param>` is the `ini()` fixed-effect name the eta acts on, spelled as in
`ini()` (`eta_study_e0` for `e0`, `eta_arm_emax_mrss` for `emax_mrss`,
`eta_study_lcl` for `lcl`). `checkModelConventions()` pairs both prefixes with
that fixed effect (`.isStudyEtaSuffix()`), so neither needs a
`paper_specific_etas` declaration.

Each simulated `id` is one study arm. When a paper has both levels, a single
`rxSolve()` draws them independently per `id`, so a simulation in which several
arms share one study draw must supply the `eta_study_*` values itself (or zero
them and keep `eta_arm_*`). Between-arm variance is commonly scaled by arm size
-- variance `gamma^2 / N` -- which is written in `model()` as
`eta_arm_<param> / sqrt(N_ARM)` with the arm size in the `N_ARM` covariate
column; the between-study variance is normally left unscaled. These are not
`rxode2` nested levels (`| SIDN`): no grouping column is involved, because each
arm is its own `id`.

Founding examples: `Chen_2025_methotrexate_das28_mbma.R` (`eta_study_emax`,
between-study only), `Zou_2026_pembrolizumab_qol_mbma.R` (`eta_study_e0`,
`eta_study_emax`, `eta_arm_e0`, `eta_arm_slp`; the `eta_arm_e0` term is divided
by `sqrt(N_ARM)`) and `Vaskeikina_2026_systemicSclerosis_mbma.R` (both levels on
each of two endpoint-specific additive Emax values, `eta_arm_*` divided by
`sqrt(N_ARM)`). Do not relabel these as `eta<lparam>`: that name claims
between-subject variability, which an arm-level MBMA does not estimate.


Every fixed-effect and residual-error parameter's `label()` ends in one
parenthesised **unit slot** that holds the unit and nothing else:

```r
lcl    <- log(4.2)  ; label("Apparent clearance at the 70 kg reference (L/h)")
lkon   <- log(0.31) ; label("Association rate constant; converted from 8.6e4 1/(M*s) (1/(nM*h))")
cov_wt_cl <- 0.75     ; label("Allometric exponent on CL (unitless)")
propSd <- 0.2       ; label("Proportional residual error; not reported by the source (fraction)")
lic50  <- log(3)    ; label("IC50 (not stated)")
```

The slot is the final balanced parenthesised group, preceded by a space.
`checkModelConventions()` reads it with `.labelUnitProblem()` (R/labelUnits.R)
and raises a `parameter_units` **error** when it is missing or does not parse,
so `buildModelDb()` aborts on it.

**What goes in the slot.**

- A unit built from symbols with `*`, `/`, parentheses and `^` exponents
  (integer or decimal): `L/h`, `1/(nM*h)`, `ug*h/mL`, `L/h/kg^0.75`,
  `1/(ng/mL)`. Symbols are listed in `.nlmixr2libConventionsStatic`:
  `labelUnitPrefixable` (g, L, mol, M, m, s, Da, Eq, osm, IU, U, V, A, Pa, Hz,
  cal, J, W, Gy, Bq, Ci) with one SI prefix from `labelUnitPrefixes`
  (f p n u m c d k M G; ASCII `u` for micro); `labelUnitUnprefixable` (min, h,
  day, week, month, year, mmHg, cmH2O, degC, ppm, TCID50, K); counted entities
  `labelUnitEntities` (cells, CFU, copies, molecules, receptors, virions,
  parasites, events, ..., count); and the generic templates' placeholders
  (`time_unit`, `vol_unit`, ...).
- A power of ten may scale a unit: `10^9 cells/L`, `1e-3/min`, `1e-6 cm/s`;
  a space is allowed only after such a number (`mL/min/1.73 m^2`).
- A logarithmic unit is `log10 <unit>` (`log10 CFU/mL`) or `ln <unit>`.
- Dimensionless: exactly one of `unitless`, `fraction` (bounded by 0 and 1:
  probabilities, bioavailabilities, unbound fractions) or `%`. Logit,
  log-odds and probit terms, log fold changes, fractional and multiplicative
  effects, exponents, ratios, scores and arbitrary assay units are `unitless`.
- `not stated` when neither the source nor the model's own units fix a
  dimensioned unit. Never guess one.

**What does not go in the slot.** Notes ("not reported", "Table S2"), scale
words ("log scale", "unitless logit"), parameter symbols (`CL`, `Ka`, the
convention since PR #510), a value ("7 days"), or a reference body size
(`L/h/70 kg` is `L/h` with "at the 70 kg reference" in the description; the
checker rejects `/<number> kg`). Notes go in the description before the slot,
usually after `; `.

**Transformed parameters.** The unit is that of the back-transformed
quantity: `lcl` is labelled `(L/h)`, not `(log L/h)`; `logitfdepot` is
`(unitless)`. A slope "per X" has unit `1/(X)` times the unit of what it
changes: a logit change per ng/mL is `1/(ng/mL)`, a linear age effect on
`lcl` is `1/year`.

**Residual errors.** An additive SD has the unit of its endpoint, a
proportional SD is `fraction`, an SD on log-transformed data is `unitless`
(or `log10 <unit>` when the endpoint is written in log10 units).

**Spelling.** Canonical spellings follow the `units` block (next section):
`h`, `min`, `day`, `week`, `year`, `ug`. The checker names the canonical
form of a known alias (`'hr' is a non-canonical spelling of 'h'`).

**Agreement with `checkUnits()` (PR #528).** The grammar accepts what
udunits-2 parses once PR #528's custom units are installed, with three
exceptions that PR would need to handle before it reads label units: decimal
exponents (`kg^0.75`, which `units` cannot represent), the `log10` / `ln`
logarithmic forms, and the entity and placeholder symbols it does not install
(`cell`, `receptors`, `virions`, `count`, `time_unit`, ...). A `count`,
`molecule` or `cell` in a SimBiology-derived model is an amount of 1/N_A mol.


The machine-readable `units` block wrote the same time
unit three ways -- `"hour"` in 643 models, `"h"` in 208, `"hr"` in 28 -- so a
consumer parsing `units$time` could not canonicalise without its own spelling
table. Same for `"minute"` vs `"min"` and `"microgram"` vs `"ug"`.

Canonical spellings live in `conventions$timeUnitSpellings` and
`conventions$doseUnitSpellings`; `checkModelConventions()` raises an
**error** for a non-canonical spelling and `buildModelDb()` aborts on it.

**Spelling is normalised; dimension is never converted.** `min` and `h` are
both canonical and are never conflated -- rewriting one as the other would
misstate every value in the model. The check only maps alternative spellings
of the *same* unit onto one form.

Generic structural models (`PK_1cmt`, `PK_2cmt`,...) are dimensionless by
design and declare `"time_unit"` / `"dose_unit"`; `Beal_2001_iv1cmt_bql`
expresses time in half-lives. These are listed in
`conventions$placeholderUnits` and are exempt -- they are correct, not
unnormalised.


Vocabulary for permeability-limited whole-body PBPK models, in which each tissue is resolved into residual blood cells, residual plasma, extracellular water and intracellular water (compartment suffixes `_bc` / `_plasma` / `_ew` / `_iw`; see `compartment-names.md`). Two conventions define the family. First, system physiology is carried as *fractions* -- `fvol_<organ>` of body weight and `fq_<organ>` of cardiac output -- so that a published table of percentages transcribes directly and both columns can be checked to sum to 100%. Second, every permeability-surface-area product and every clearance is expressed as a **fold-multiple of the compartment's own plasma flow** (`fold_*`), which is how these papers parameterise their what-if scenarios: one multiplier per mechanism, swept around the tissue blood flow.


Prescription, geometry and transport parameters of an extracorporeal blood circuit carried as *structure* (see the `circuit_*` / `reservoir_*` compartment namespace in `inst/references/compartment-names.md`). Like that namespace these names are modality-neutral, so an ECMO oxygenator or an apheresis column reuses them. The five `q*` flows are the settings a clinician dials into the machine and are exposed as fixed `ini()` entries so a user can re-point a circuit model at a different prescription with `rxSolve(params = ...)` rather than editing the model. Registered 2026-09-02 alongside the compartment family (PMC13274749).


Parameters of a mechanism that several papers of one group carry over from model to model. Each entry is of type `model-family-param`: it registers exactly the names it lists, not `<name>_<suffix>`, and another paper's spelling is not compared with them. A quantity that papers of different groups use belongs in a `paper-named-param` entry instead.

