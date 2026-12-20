# Canonical parameter names

This file is the authoritative register of structural and paper-mechanistic parameter names used in nlmixr2lib models. Every parameter referenced inside a model's `ini` and `model` blocks is expected to match one of the canonical names below (or, for covariate effects, the documented `e_<cov>_<param>` shape — see `R/conventions.R::covEffectPattern`).The register is extended extended whenever a new paper introduces a parameter that isn't yet registered.

## How to use this register

1. **Before adding a parameter to a new model**, search this file (by canonical name and by source alias) for the concept you need.
2. **If the canonical name exists**, use it exactly. Document any source-paper rename in a code comment or in the model's `description` block.
3. **If the source paper uses an alias listed under an existing canonical name**, prefer the canonical name. Aliases are documented for cross-reference, not as a free pass to introduce the deprecated form in new models.
4. **If the parameter is not in this register at all**, propose a new entry with a canonical name, type, role, source aliases, and example models. Verify with the maintainers before committing. The addition is part of the model's PR.
5. **Do not modify existing model files when you discover a missing entry**; simply register the canonical here. Retrofitting existing models is a separate effort.
6. **Never add a second entry for a name that already has one at the same `Type`.** Extend the existing block instead -- add your source alias and example model to it. A name may appear twice only when the two entries carry *different* `Type` values. This register is resolved in document order, last one wins, so a same-`Type` repeat silently discards the earlier block along with any alias or example recorded only there. `buildModelDb` fails the build on one.

## Entry schema

Each canonical entry is an H3 heading whose first whitespace-separated token (before the parenthetical) is the canonical name. Required fields:

```yaml
- name: <CANONICAL_NAME>
  type: log-transformed-pk | bare-pk | paper-named-param | stratum-level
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
- `stratum-level (<stratifier>)` -> `stratumLevels` (a subgroup token appended to a registered name; see [Stratum-suffixed parameters](#stratum-suffixed-parameters))

## Regex constants (kept in R, not migrated)

The following pattern constants remain hard-coded in `R/conventions.R::.nlmixr2libConventionsStatic` because they are structural regular expressions rather than name lists. They are documented here for cross-reference:

- `covEffectPattern = "^e_[A-Za-z0-9]+(_[A-Za-z0-9]+){1,5}$"` — canonical shape of a covariate-effect parameter name: a leading `e_`, a covariate token, and one to five additional tokens (final token is the affected PK parameter, optional middle tokens carry metabolite / shared-exponent / CL-component context).
  - `e_wt_<param>` is the body-weight member of that family and is the canonical spelling for an **allometric exponent**. The deprecated `allo_<param>` / `allovc` / `dCLdWT` / `dVdWT` spellings are rewritten onto it by the rename map in `R/conventions.R` (`allo_vc` -> `e_wt_vc`, `allo_cl` -> `e_wt_cl`, ...), so `checkModelConventions()` will reject `allo_vc` and name `e_wt_vc` as the fix.
  - `e_wt_<param>` (and any power-form `e_<cov>_<param>`) is the exponent on the parameter itself: `(WT / ref)^e_wt_cl`. A source exponent on a per-kg parameter is stored with the +1 folded into the value, `e_wt_cl <- 1 + (-0.313)`, never as `(WT / ref)^(1 + e_wt_cl)`; `checkModelConventions()` reports a constant offset inside the exponent as an error (`offset_covariate_exponent`). `WT * (WT / ref)^(e_wt_cl - 1)` equals `ref * (WT / ref)^e_wt_cl` and is accepted (`Redhi_2026_berzosertib_human.R`). Founding examples of the folded form: `Frymoyer_2017_infliximab.R`, `Kim_2025_infliximab_fasanmade_combined.R`.
  - When a paper states a **single** exponent that it applies to every rate constant at once, rather than one exponent per named parameter, use the generic token `e_wt_k` for that shared exponent. Founding examples: `Biliouris_2018_nusinersen.R` (`e_wt_k` = -0.08, applied to all rate constants) and `Siebinga_2024_lu177psmaIT.R` (`e_wt_k` = -0.25 across all nine rate constants, alongside `e_wt_vc` = 1). Ratified 2026-08-05 with the Siebinga 2024 extraction. Prefer a specific `e_wt_<param>` whenever the paper does report per-parameter exponents.
- `clComponents = c("ss", "time", "renal", "nonren", ..., "tmdd")` — suffix tokens permitted on multi-component CL parameters (e.g., `cl_renal + cl_nonren`).
- `transformPrefixes = c("l", "logit", "probit")` — accepted parameter-name transform prefixes.
- Within-subject random-effect levels, matched by `R/checkModelConventions.R::.isIOVEtaSuffix`: `etaiov_<param>_<occ>` for inter-occasion variability and `etabvv_<param>_<visit>` for between-visit variability, where `<param>` is an existing fixed-effect parameter (bare, or with an `l` / `ltv` / `lv` prefix) and the trailing integer is the occasion / visit index. The two prefixes are kept separate because a paper can fit both levels at once on different parameters -- `Abdelgawad_2024_linezolid.R` carries five-occasion IOV on `ka` and `mtt` alongside a two-visit BVV on `vmax`, and folding them into one prefix would lose the published random-effect hierarchy. NONMEM `$OMEGA BLOCK(1) SAME` repeats map to `~ fix(<variance>)` on every index after the first.
- `residualError = c("propSd", "addSd", "expSd")` — canonical residual-error SD names. `propSd` / `addSd` are the proportional and additive SDs for the standard `~ prop(...)`, `~ add(...)`, and combined `~ prop(...) + add(...)` forms. `expSd` is the log-scale residual SD used with `~ lnorm(...)`.
- `deprecatedResidualError`, `deprecatedIivPrefixes`, `deprecatedVolumeNames`, `deprecatedVmaxNames`, `deprecatedParentSuffix` — deprecation lists also remain in R.

## Covariate-expression shape tokens

Most published covariate models are multiplicative and need exactly one
coefficient per (covariate, parameter) pair, which `e_<cov>_<param>` covers.
Machine-learned covariate models (symbolic regression, equation learning,
sparse neural networks) instead produce low-order **polynomials and ratios of
polynomials**, so one pair can carry several coefficients that must be told
apart by name. The tokens below are the canonical way to do that. They are
shape tokens on the existing `e_<cov>_<param>` family and on bare
`<param>_<token>` names -- not new PK parameters -- so no `Type:` entry is
required for them, and `covEffectPattern` already admits the `e_` forms.

- `_quad` -- coefficient of a **squared** normalised covariate, appended as the
  final token: `e_wt_vc_quad` is the coefficient of `(WT/ref)^2` on `vc`. The
  unsuffixed `e_wt_vc` remains the linear coefficient. Precedent:
  `e_pdl1_orr_pd1_quad` / `e_pdl1_orr_pd1_lin` in
  `Franzese_2026_pdl1_nsclc_mbma.R`. Prefer leaving the linear term unsuffixed
  over writing `_lin`, because `_lin` already means "linear clearance
  component" elsewhere in the library.
- `_num` / `_den` -- position within a **rational** covariate expression of the
  form `(a*C1 + b*C2 + c) / (d*C1 + e*C2 + f)`, inserted before the final
  parameter token would be for a bare name and appended for an `e_` name:
  `e_age_k12_num` and `e_age_k12_den` are the two age coefficients of the k12
  ratio. Use these **only** when the numerator and denominator have no
  pharmacological identity of their own. When they do -- a saturable / Hill
  function of a covariate, where the numerator is an asymptote and the
  denominator a half-max -- name the sub-parameter instead and attach the
  covariate effect to it (`e_sexf_lmax` vs `e_pnpla3_cg_bmi50` in
  `Oniki_2018_nafld_risk.R`; `crcl50_cl_renal` / `hill_cl_renal` in
  `Ganesan_2023_tebipenem.R`). That idiom is preferred wherever it applies.
- `e_<cov1>_<cov2>_<param>` -- coefficient of a **covariate-by-covariate
  interaction**, covariates in the order they are printed in the source:
  `e_age_wt_vc` multiplies `(AGE/ref) * (WT/ref)` on `vc`. Distinct from
  covariate-by-stratum effects, which put the stratum in the middle token
  (`e_pdl1_orr_pd1`, `e_fed_ktr_tab`).
- `<param>_int` -- **signed additive intercept** of a covariate expression, for
  the case `l<param>` cannot express: a negative intercept, or a rational
  expression with no single intercept (`vc_int`, `k12_num_int`). When the
  intercept is positive and the expression is `intercept + covariate terms`,
  use the canonical log form instead (`lkel`, `lk21`, `lk31` with
  `kel <- exp(lkel) + e_wt_kel * wtn`), as in
  `McLachlan_1996_fluconazole.R` and `Blair_2004_raltitrexed.R`. Precedent for
  the bare form: `b1_int` / `b2_int` in `Sherer_2012_AAA.R`.
- `_bdecoef` / `_bdeexp` -- the coefficient `a` and the power `b` of a
  **power-function body-weight-dependent exponent** (BDE), appended to the
  `e_<cov>_<param>` name of the effect whose exponent varies with the
  covariate: `cl <- tvcl * (WT / ref)^((e_wt_cl_bdecoef * WT)^e_wt_cl_bdeexp)`.
  `_bdecoef` carries 1 / covariate units, `_bdeexp` is unitless and usually
  negative, so both stay on the linear scale. Use them instead of a plain
  `e_wt_cl` when the source estimates the exponent as a function of the
  covariate; the sigmoidal Emax-type BDE (Wang 2013 morphine: `lkmin`,
  `lkdec`, `lkhal`, `lhill`) is a different, four-parameter form.
  `R/conventions.R::.classifyCovEffect()` classifies both tokens as `"bde"`.
  Founding example: `Admiraal_2019_alemtuzumab.R` (`e_wt_cl_bdecoef = 0.038`
  1/kg, `e_wt_cl_bdeexp = -0.79`; the exponent falls from 3.7 at 5 kg to 0.41
  at 80 kg). Ratified 2026-10-02.
  The Bartelink 2012 busulfan form puts the coefficient OUTSIDE the power,
  `cl <- tvcl * (WT / ref)^(e_wt_cl_bdecoef * WT^e_wt_cl_bdeexp)`; the same two
  tokens are used, with `_bdecoef` then carrying kg^-b. The two forms are exact
  reparameterisations of each other (`a = coef^(1/b)`), so keep whichever the
  source prints and write the formula out in `model()`. Example:
  `Langenhorst_2020_busulfan.R` (`e_wt_cl_bdecoef = 1.04`, `e_wt_cl_bdeexp =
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
`e_` effect -- and names each parameter by the registered name it estimates
followed by a **stratum level** (maintainers' ruling 2026-12-01). The suffix is
parseable: `R/conventions.R::.parseStratifiedName()` splits a name into its
stem, level and stratifier, and `checkModelConventions()` classifies such a
fixed effect as `"stratified"` and accepts such a residual-error name.

Grammar:

- **Typical value:** `<stem>_<level>`, where `<stem>` is a registered name of
  any `Type` (`lcl`, `lvc`, `lfdepot`, `cl_time_max`, `lcl_time_hill`,
  `lcl_exp_kdes`, ...), a metabolite-suffixed one (`lcl_m1`), or a covariate
  effect `e_<cov>_<param>`. Examples: `lcl_female` / `lcl_male`, `lvc_iv` /
  `lvc_sc`, `lcl_ada_neg` / `lcl_ada_pos`, `lcl_hcc`, `cl_time_max_mono` /
  `cl_time_max_combo`, `lfdepot_micp220`, `e_wt_cl_iv`. The eta follows the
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
  covariate effect `e_<level>_<sd>` on the SD it scales, not a stratified SD:
  `e_phase12_sd` multiplies the saturable residual SD `W` in the phase 1/2
  studies (`Ide_2022_elotuzumab.R`, `W <- (...) * e_phase12_sd^(1 - STUDY_PHASE3)`),
  as `e_assay_osa_propsd` does for the one-stage assay in `Valke_2024_factorviii.R`.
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
| study or phase | every `STUDY_<X>` covariate as `<x>` (`micp220`, `ames`); paper-local `study<n>` (`study1`, `study101`, `study2b`); pooled phases `phase<n>` (`phase1`, `phase3`, `phase12`, `phase23`) | covariate-columns.md plus `R/conventions.R::stratumLevelPatterns` |
| population | `hv`, `patient` | entry below (`DIS_HEALTHY` = 1 / 0, or the paper's disease indicator) |
| assay or matrix | `elisa`, `eclia`, `lcms`, `immuno`, `ria`, `cmia`, `emit`, `dbs`, `rco`, `gpib` | entry below |
| sampling design | `intensive`, `sparse` | entry below (`SAMPLE_INTENSIVE` = 1 / 0) |
| time window after dose | `early`, `late` | entry below |
| renal status | `arf`, `nrf` | entry below (`DIS_ARF` = 1 / 0) |
| survival | `died`, `surv` | entry below (`DEATH_NEONATAL` or another `DEATH_` indicator = 1 / 0) |
| mixture class | `mix<n>`, the latent class of a mixture model (`expSd_Cc_mix1` / `expSd_Cc_mix2` in `Jonsson_2016_tanezumab.R`, `addSd_Cc_mix1` / `addSd_Cc_mix2` in `Kappelhoff_2005_ritonavir.R`) | `R/conventions.R::stratumLevelPatterns` |
| formulation | `odt`, `tablet`, and every `FORM_<X>` covariate as `<x>` | entry below plus covariate-columns.md |

A level derived from a covariate family is the lower-cased remainder of the
canonical indicator name, so the parameter and the indicator that selects it
read together (`lcl_hcc` with `TUMTP_HCC`, `lfdepot_micp220` with
`STUDY_MICP220`, `lka_odt` with `FORM_ODT`). Ratifying a new tumour type, route,
study or formulation covariate therefore also ratifies its level. A level for
the complement of an indicator (`male`, `ada_neg`, `nsclc_nonsquam`, `im`) or
for a stratifier with no covariate family takes a `stratum-level` entry here.
The population, assay, sampling-design, time-window and mixture-class
stratifiers were ratified 2026-12-02; the formulation stratifier was ratified
2026-12-19. A level that names a further assay of the same kind (another
immunoassay or chromatographic method) joins the assay entry. A new
**stratifier** -- age band, centre, sampling site (venous vs capillary),
feeding state -- is a new family and needs a maintainers' ruling before use;
`checkModelConventions()` will not read a level it does not know.
`plasma` cannot be a level: it is already a registered output suffix
(`Cc_plasma`), so a plasma-vs-blood split names its outputs instead.

### female, male (**sex stratum levels**)
- **Type:** stratum-level (sex)
- **Role:** Subgroup of a parameter estimated separately for female (`SEXF` = 1) and male (`SEXF` = 0) subjects.
- **Source aliases:** `F` / `M` and `_f` / `_m` suffixes in source parameter tables.
- **Example models:** `Kim_2025_infliximab_aubourg.R` (`lcl_female` / `lcl_male`, `lvc_female` / `lvc_male`), `Kim_2025_infliximab_ternant.R` (`lvc_female` / `lvc_male`).
- **Notes:** Spelled out rather than `f` / `m`, which collide with bioavailability and metabolite tokens.

### ada_pos, ada_neg (**anti-drug-antibody stratum levels**)
- **Type:** stratum-level (ADA status)
- **Role:** Subgroup of a parameter estimated separately in ADA-positive (`ADA_POS` = 1) and ADA-negative (`ADA_POS` = 0) subjects or records.
- **Source aliases:** `ATI positive` / `ATI negative`; `AVA+`.
- **Example models:** `Kim_2025_infliximab_ternant.R` (`lcl_ada_neg` / `lcl_ada_pos`), `Okamoto_2021_vedolizumab.R` (`lcl_ada_pos`, the AVA-positive linear clearance beside the AVA-negative `lcl`).

### mono, combo (**regimen stratum levels**)
- **Type:** stratum-level (regimen)
- **Role:** Subgroup of a parameter estimated separately on monotherapy and on combination therapy; the combination partner is named by the selecting `COMBO_<drug>` covariate.
- **Source aliases:** `monotherapy` / `combination therapy`.
- **Example models:** `Hwang_2022_tremelimumab.R` (`cl_time_max_mono` / `cl_time_max_combo`, `cl_time_hill_mono` / `cl_time_hill_combo`, selected by `COMBO_DURVA`).

### iv, sc, im, oral, intranasal, rectal (**route stratum levels**)
- **Type:** stratum-level (route)
- **Role:** Subgroup of a parameter or residual error estimated separately for intravenous, subcutaneous, intramuscular, oral, intranasal or rectal administration. Every other `ROUTE_<X>` covariate in covariate-columns.md supplies the level `<x>` without an entry here.
- **Source aliases:** `IV` / `SC` / `IM` / `PO` suffixes (`CcpropSdIv`, `expSdIm`).
- **Example models:** `FiedlerKelly_2019_fremanezumab.R` (`lvc_iv` / `lvc_sc`, `propSd_Cc_iv` / `propSd_Cc_sc`, `addSd_Cc_sc`), `Wang_2021_pertuzumab.R` (`propSd_Cc_iv` / `propSd_Cc_sc`), `Clegg_2024_cilgavimab.R` and `Clegg_2024_tixagevimab.R` (`expSd_Cc_im` / `expSd_Cc_iv`), `Thoueille_2024_rilpivirine.R` (`propSd_Cc_im`, `addSd_Cc_oral`), `PerezRuixo_2020_esketamine.R` (`lka_oral`), `Kaikousidis_2023_donepezil_combined_mouse.R` (`addSd_Cc_oral` / `addSd_Cc_intranasal`), `Jayachandran_2021_tenofovir.R` (`propSd_Cc_oral` / `propSd_Cc_rectal`).
- **Notes:** `oral`, not `po`.

### nsclc_nonsquam (**non-squamous NSCLC tumour-type stratum level**)
- **Type:** stratum-level (tumour)
- **Role:** Non-squamous non-small-cell lung cancer, the complement of `TUMTP_NSCLC_SQUAM` within NSCLC; the other tumour-type levels come from the `TUMTP_<X>` covariates.
- **Source aliases:** `nsqNSCLC`, `non-sq NSCLC`.
- **Example models:** `Wang_2026_serplulimab.R` (`lcl_nsclc_nonsquam` beside `lcl_nsclc_squam`, `lcl_hcc`, `lcl_crc`, `lcl_sclc`, `lcl_escc`, `lcl_other`).

### hv, patient (**population stratum levels**)
- **Type:** stratum-level (population)
- **Role:** Subgroup of a parameter or residual error estimated separately in healthy volunteers (`hv`, `DIS_HEALTHY` = 1) and in patients (`patient`). `patient` is the disease population of the paper, whichever disease it is; the indicator that selects it (`DIS_HEALTHY`, `DIS_MM`, `DIS_RA`, a study indicator) names the disease.
- **Source aliases:** `HV` / `HNP` / `healthy` / `Hv`; `PT` / `Pat` / `patients`, or the disease (`PAH`, `MM`, `RA`, `Disease`).
- **Example models:** `Li_2017_CC292.R`, `Ly_2023_cabozantinib.R`, `Mao_2012_vernakalant.R`, `Marathe_2023_belzutifan.R` (`propSd_Cc_hv` / `propSd_Cc_patient`), `Du_2025_repotrectinib.R` and `Maleki_2024_brepocitinib.R` (`propSd_Cc_hv`, `addSd_Cc_hv`, `propSd_Cc_patient`, `addSd_Cc_patient`), `Hughes_2022_brepocitinib.R`, `Walker_2023_efzofitimod.R`, `Li_2015_pomalidomide.R`, `Purohit_2023_ritlecitinib.R` (`expSd_Cc_hv` / `expSd_Cc_patient`), `Senek_2018_levodopa_carbidopa.R` (also `propSd_carbidopa_hv` / `propSd_carbidopa_patient`), `Pohl_2022_linzagolix_e2.R` (`expSd_e2_hv` / `expSd_e2_patient`).
- **Notes:** Ratified 2026-12-02. `hv` rather than `healthy`, matching the commonest source spelling; a population split that is not healthy vs diseased (morbidly obese vs normal weight, adult vs paediatric, a healthy animal) is not this stratifier.

### elisa, eclia, lcms, immuno, ria, cmia, emit, dbs, rco, gpib (**assay or sample-matrix stratum levels**)
- **Type:** stratum-level (assay)
- **Role:** Subgroup of a residual error (rarely a parameter) estimated separately for observations measured by different bioanalytical methods or in a different sample matrix: enzyme-linked immunosorbent assay (`elisa`), electrochemiluminescence immunoassay (`eclia`), liquid chromatography with (tandem) mass spectrometry (`lcms`), a non-radioactive immunoassay (`immuno`), radioimmunoassay (`ria`), chemiluminescent microparticle immunoassay (`cmia`), enzyme-multiplied immunoassay technique (`emit`), dried blood spot (`dbs`), and for von Willebrand factor activity the platelet-agglutination ristocetin cofactor assay (`rco`, VWF:RCo) versus the assays that measure binding to the platelet glycoprotein Ib receptor (`gpib`: the GPIb-binding-site monoclonal-antibody assay VWF:Ab and the gain-of-function GPIb assay VWF:GPIbM).
- **Source aliases:** `ELISA`, `ECL` / `ECLIA`, `LC-MS/MS`, `immunoassay`, `RIA`, `CMIA`, `EMIT`, `DBS`, `VWF:RCo`, `VWF:Ab` / `VWF:GP1bM` / `VWF:GPIbM` / `VWF:GPIbR`.
- **Example models:** `Andrews_2017_tacrolimus.R`, `Andrews_2019_tacrolimus.R`, `Andrews_2020_tacrolimus.R` (`propSd_Cc_immuno` / `propSd_Cc_lcms`, `addSd_Cc_immuno` / `addSd_Cc_lcms`), `Kyhl_2016_nalmefene.R` (`addSd_Cc_ria` / `addSd_Cc_lcms`), `Qi_2024_vosoritide.R` (`expSd_Cc_elisa` / `expSd_Cc_eclia`), `Valenzuela_2025_nipocalimab.R` and `Zhou_2026_nipocalimab.R` (`addSd_Cc_elisa` / `addSd_Cc_eclia`), `Ding_2026_vancomycin.R` (`propSd_Cc_cmia` / `propSd_Cc_emit`, `addSd_Cc_cmia` / `addSd_Cc_emit`), `Bukkems_2021_vwfFviii_humateP.R` (`propSd_Cc_rco` / `propSd_Cc_gpib`, selected by `ASSAY_VWF_RISTOCETIN_COFACTOR`).
- **Notes:** Ratified 2026-12-02. A level names the method class, not the vendor or laboratory; a split by kit or by site is a centre stratifier, which is not ratified. `plasma` is not a level (it is the registered `Cc_plasma` output suffix).

### intensive, sparse (**sampling-design stratum levels**)
- **Type:** stratum-level (sampling design)
- **Role:** Subgroup of a residual error estimated separately for intensively (rich, serial, full-profile) sampled observations and for sparse samples, usually selected by `SAMPLE_INTENSIVE`.
- **Source aliases:** `rich`, `serial`, `full profile`, `dense`; `sparse`.
- **Example models:** `Cosson_2025_crovalimab.R` (`addSd_Cc_intensive` / `addSd_Cc_sparse`), `Edlund_2022_acalabrutinib.R` and `Yao_2025_acalabrutinib.R` (`expSd_Cc_intensive` / `expSd_Cc_sparse`, `expSd_acp_intensive` / `expSd_acp_sparse`), `Gafar_2026_rifampicin.R`, `Macpherson_2015_rosuvastatin.R`, `Jadhav_2023_bempedoicAcid.R` (`propSd_Cc_intensive` / `propSd_Cc_sparse`), `Jia_2025_tak_071.R`, `Nguyen_2025_valbenazine.R`, `Ismaeil_2026_cariprazine.R`.
- **Notes:** Ratified 2026-12-02.

### early, late (**time-window stratum levels**)
- **Type:** stratum-level (time window)
- **Role:** Subgroup of a residual error estimated separately for samples taken early and late after a dose (or after the start of an infusion), split at a cut-off the paper states. The cut-off belongs in the parameter's label.
- **Source aliases:** `TAD <= x h` / `TAD > x h`; `TFDS < 5 h`.
- **Example models:** `Bukkems_2021_raltegravir.R`, `Vong_2021_tofacitinib.R`, `Xie_2019_tofacitinib.R` (`propSd_Cc_early` / `propSd_Cc_late`), `Chang_2024_tofacitinib.R` (`expSd_Cc_early` / `expSd_Cc_late`), `Lalovic_2020_lemborexant.R` and `Ou_2021_zanubrutinib.R` (proportional and additive), `Morcos_2023_copanlisib.R` (`expSd_Cc_early` for the first 20 min of an infusion beside `expSd_Cc_phase12` / `expSd_Cc_phase3`).
- **Time after infection.** The same levels also name the two windows of a rate that a bacterial-infection model switches at a stated day after the infecting inoculum: `lkgrow_early` / `lkgrow_late` in the `Ernest_2023_*_mouse.R` family carry the Kg up to and after day 4 after aerosol infection (maintainers' ruling 2026-12-10). The cut-off goes in the label as for the dose case.
- **Notes:** Ratified 2026-12-02. Not for the two asymptotes of a residual error that changes continuously with time (`propSd_early` / `propSd_late` in `SchaedeliStark_2024_balovaptan.R`), which is one function, not two subgroups.

### odt, tablet (**formulation stratum levels**)
- **Type:** stratum-level (formulation)
- **Role:** Subgroup of a parameter (typically absorption rate `lka` or bioavailability `lfdepot`) or residual error estimated separately for an orodispersible tablet (`odt`, `FORM_ODT` = 1) or conventional tablet (`tablet`, `FORM_TABLET` = 1, or the reference tablet comparator when `FORM_ODT` = 0). Every other `FORM_<X>` covariate in covariate-columns.md supplies the level `<x>` once `formulation = "FORM_"` is wired into `R/conventions.R::stratumCovariateFamilies`.
- **Source aliases:** `CHILD-IVITAB` / `STROMECTOL` (`ka0` / `ka1`, `F1` / `relF1`) -- Golhen 2024 Table 2 and Supplementary S10 Monolix code; `tablet` -- Knebel 2011 Table IV and Eq. 6.
- **Example models:** `Golhen_2024_ivermectin.R` (`lka_odt` / `lka_tablet`, `etalka_odt` / `etalka_tablet`, `lfdepot_odt` / `lfdepot_tablet`, `etalfdepot_odt`, selected by `FORM_ODT`), `Knebel_2011_pantoprazole.R` (`lka_tablet`, `lfdepot_tablet`, selected by `FORM_TABLET`).
- **Notes:** Ratified 2026-12-19 (`formulation` stratifier with levels derived from lower-cased `FORM_<X>` remainders). Listing `tablet` explicitly here also marks `tablet` as a formulation level ahead of the niraparib trial indicator `STUDY_TABLET` (`Gaffney_2026_niraparib.R`), which does not use a `_tablet` stratum suffix.

---

## Log-transformed structural PK parameters

The `l<base>` convention denotes a population mean estimated on the log scale (`ini` carries `l<base> <- log(typical_value)`; `model` declares `<base> <- exp(l<base> + eta_<base>)`). Use the log-transformed form whenever the parameter is strictly positive and the source paper reports an exponential typical-value form.

### lka (**canonical log-transformed absorption rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order absorption rate constant from the depot into the central compartment (1 / time).
- **Source aliases:** none.
- **Example models:** widespread across oral popPK extractions.
- **Notes:** Always paired with a `depot` compartment.

### lkaratio (**canonical log-transformed ratio of the absorption to the elimination rate constant**)
- **Type:** log-transformed-pk
- **Role:** Log of a unitless multiplier that sets the absorption rate constant relative to each subject's own elimination rate constant, `ka <- karatio * kel` with `kel <- cl / vc`. Used when the source fits ka as a multiple of kel, typically with a lower bound of 1 (`lkaratio` bound at 0 on the log scale) so that absorption is constrained to be faster than elimination and flip-flop kinetics are excluded. The bare counterpart inside `model` is `karatio`.
- **Source aliases:**
  - `THETA(1)` labelled `;KA` -- Silvola 2025 Data S1 / S2 control streams (`TVKA = THETA(1)*KE`, `$THETA (1, 7.67)`). The papers' tables then print the derived product as 'KA (h-1)', not this ratio.
- **Example models:** `Silvola_2025_gabapentin_mpr.R` (founding example; ratio 7.828 back-solved from Table 2 KA 0.43 h-1, CL/F 15.6 L/h, V2/F 284 L), `Silvola_2025_gabapentin_milkcmt.R` (ratio 9.904), `Thakre_2026_glecaprevir.R` (ratio 3.65, printed directly as the 'Absorption factor' in Thakre 2026 Table 2), `Thakre_2026_pibrentasvir.R` (ratio 2.47, Table 3).
- **Notes:** Not an alias of `lka`. With between-subject variability on `cl` and `vc`, the individual ka inherits each subject's kel, so the simulated absorption-phase spread differs from a free `lka` with the same typical value even though the typical-value profile is identical. When a source reports only the derived ka, back-solve the ratio as `ka / (cl / vc)` at the typical values and say so in the source-trace comment. Named `karatio` rather than `kakel` so that the name states the quantity is dimensionless without relying on concatenation to mean a quotient (maintainers' ruling 2026-09-11).

### lcl (**canonical log-transformed total clearance**)
- **Type:** log-transformed-pk
- **Role:** Apparent total drug clearance from the central compartment (volume / time).
- **Source aliases:** none.
- **Example models:** universal in popPK extractions with explicit clearance.
- **Notes:** When clearance is decomposed (steady-state / time-varying / renal / non-renal), use the multi-component forms `lcl_ss`, `lcl_time`, `lcl_renal`, `lcl_nonren`.

### lvc (**canonical log-transformed central volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of distribution of the central compartment (volume).
- **Source aliases:** none.
- **Example models:** universal in popPK extractions.
- **Notes:** Replaces the deprecated bare-volume names `v`, `v1`, `lv`, `lv1` (see `deprecatedVolumeNames`).

### lvc_wtslope (**canonical log-transformed body-weight-proportional component of an additive central volume**)
- **Type:** log-transformed-pk
- **Role:** Volume per unit of normalised body weight in an ADDITIVE central-volume model, `vc <- exp(lvc_wtslope + etalvc_wtslope) * (WT / ref) + <weight-independent component>`: the central volume a subject of the reference weight carries in proportion to weight, in litres. Each component may carry its own eta (`etalvc_wtslope`).
- **Source aliases:**
  - `THETA5` -- Ternant 2008 infliximab, as re-fitted in Kim 2025 Data S1 model #3 (`Vc = THETA5*(WT/67) + THETA_sex`).
- **Example models:** `Kim_2025_infliximab_ternant.R` (founding example; 1.7 L at 67 kg, beside the sex-stratified intercepts `lvc_female` / `lvc_male`).
- **Notes:** Ratified 2026-12-02. A volume, not an exponent: the allometric exponent of a multiplicative `vc * (WT / ref)^e` is `e_wt_vc`, which this name must not be confused with. The `wtslope` token keeps the name from parsing as a covariate (`_wt`) or a stratum level. For another parameter, substitute its stem (`lcl_wtslope`).

### lvp (**canonical log-transformed first peripheral volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the first peripheral compartment in 2- and 3-compartment models (volume).
- **Source aliases:** none.
- **Example models:** any 2-compartment or higher popPK extraction.
- **Notes:** Pairs with `peripheral1` compartment and inter-compartmental clearance `lq`.

### lvp_ratio (**canonical log-transformed ratio of peripheral to central volume**)
- **Type:** paper-named-param
- **Role:** Log of the factor by which the individual central volume is multiplied to give the first peripheral volume, `vp <- vc * exp(lvp_ratio)` (unitless). Used when the source estimates V2 as a fraction or multiple of V1 rather than as a free volume, so any IIV and covariate effects on `vc` carry through to `vp` unchanged.
- **Source aliases:**
  - `V2 = V1 * THETA(3)` -- Admiraal 2019 control stream; Table 2 'V2,pop (factor of V1)'.
  - `Ratio Vp/F and Vc/F` -- van den Berg 2021 Table 2.
- **Example models:** `vandenBerg_2021_finerenone.R` (`lvp_ratio = fixed(log(1))`, peripheral volume held equal to central volume), `Admiraal_2019_alemtuzumab.R` (`lvp_ratio = log(0.7)`, estimated to stabilise an otherwise poorly identified two-compartment fit).
- **Notes:** Use `lvp` instead whenever the source estimates the peripheral volume as its own parameter; re-expressing a ratio as an absolute `lvp` would drop the propagation of the `vc` random effect and covariates to `vp`. Ratified 2026-10-02 with the Admiraal 2019 extraction.

### lvp2 (**canonical log-transformed second peripheral volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the second peripheral compartment in 3-compartment models (volume).
- **Source aliases:** none.
- **Example models:** any 3-compartment popPK extraction.
- **Notes:** Pairs with `peripheral2` compartment and inter-compartmental clearance `lq2`.

### lvp3 (**canonical log-transformed third peripheral volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the third peripheral compartment in 4-compartment models (volume).
- **Source aliases:** none.
- **Example models:** `Schmitt_2018_vinflunine.R`, `Li_2017_brentuximab.R`, `Weatherley_2009_maraviroc_iv.R`.
- **Notes:** Pairs with `peripheral3` compartment and inter-compartmental clearance `lq3`.

### lvparea (**canonical log-transformed apparent peripheral volume, V_area minus Vc**)
- **Type:** log-transformed-pk
- **Role:** Apparent peripheral volume in a two-compartment model parameterised by (CL, Vc, alpha, V_area - Vc): the volume that, added to the central volume, gives the terminal-phase volume `V_area = V_z = CL / lambda_z`, so `lambda_z = cl / (vc + vparea)` (volume). Bare form inside `model()` is `vparea`. It is **not** the micro-constant peripheral volume `vp = vc * k12 / k21`; the two differ whenever distribution is not instantaneous (Paioni 2021 typical 4-kg patient: `vparea` = 0.840 L vs derived `vp` = 0.667 L).
- **Source aliases:**
  - `V2'` -- Paioni 2021 Section 2.3 and Table 3 ("apparent peripheral volume of distribution"), defined through `lambda_z = CL / (V1 + V2')`.
- **Example models:** `Paioni_2021_gentamicin.R` (founding example; `V2'` = exp(-0.174) = 0.840 L at 4 kg, with its own IIV `etalvparea` and weight exponent `e_wt_vparea`).
- **Notes:** Ratified 2026-09-29 with the Paioni 2021 extraction (PMC8541459). Use `lvparea` only when the source fits this apparent volume as a parameter (it carries its own IIV and covariates, so re-expressing it as `lvp` would change the model); derive `vp`, `q`, `k12` and `k21` from it inside `model()` via `k21 = alpha * lambda_z / kel` (Paioni 2021 Equation 3) and `k12 = alpha + lambda_z - kel - k21`. Pairs with `lalpha` for the distribution-phase rate constant.

### lvelf (**canonical log-transformed epithelial-lining-fluid compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the canonical `elf` compartment, used to convert the ELF drug amount to the ELF concentration `Celf <- elf / velf` (volume). Applies both to a plasma-plus-ELF popPK model in which `elf` is a distribution compartment sampled by bronchoalveolar lavage, and to a single-compartment model fitted directly to ELF concentrations, where the value is an apparent volume that also absorbs bioavailability (the paper's `Vc/F`).
- **Source aliases:**
  - `VELF`, `V ELF`, `V_ELF` -- Abouelhassan 2024 Results and Parmar 2023 Table 2.
  - `Vc/F` -- Abouelhassan 2024 Table 2, for the murine one-compartment ELF fit whose only disposition compartment IS the ELF.
- **Example models:** `Abouelhassan_2024_sulbactam_human.R` (VELF = 2.44 L in a plasma + peripheral + ELF model), `Abouelhassan_2024_sulbactam_mouse.R` (apparent ELF Vc/F = 0.5125 L/kg).
- **Notes:** Member of the `lv<compartment>` family that names a volume after the canonical compartment it scales, following the existing `lvcsf` / `lvcns` precedent in `Luu_2017_nusinersen.R`. Distinct from `lvc`: `lvelf` never scales a plasma concentration. `Parmar_2023_spectinamide_1599_mouse_pbpk.R` carries the same quantity as a hardcoded physiologic constant `v_elf` inside `model` rather than as an `ini` parameter, which is correct for a PBPK model where the volume is anatomy rather than a fitted parameter.

### lvcsf (**canonical log-transformed CSF / CNS compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the canonical `csf` compartment, used to convert the CSF drug amount to the CSF concentration `Ccsf <- csf / vcsf` (volume). Applies to plasma-plus-CSF popPK models in which `csf` is a lumbar-puncture-sampled distribution compartment. When the source paper writes the volume as `V/F` or `Vcns/F` the value is apparent and also absorbs bioavailability; say so in the `label` and the source-trace comment.
- **Source aliases:**
  - `V_CSF` -- Luu 2017 Table 2.
  - `Vcns`, `Vcns/F` -- Stott 2023 Table 1, where the paper names the compartment "CNS" but samples it by lumbar puncture and reports the observation as a CSF concentration.
- **Example models:** `Luu_2017_nusinersen.R` (V_CSF = 0.433 L, intrathecal antisense oligonucleotide), `Stott_2023_flucytosine.R` (apparent Vcns/F = 41.73 L, oral flucytosine), `Chiang_2024_ondansetron_male_rat.R` and `Chiang_2024_ondansetron_female_rat.R` (VCSF = 0.25 mL fixed, cisterna-magna CSF).
- **Notes:** Member of the `lv<compartment>` family that names a volume after the canonical compartment it scales, alongside `lvelf`. Distinct from `lvc`: `lvcsf` never scales a plasma concentration. Pairs with `k_central_csf` / `k_csf_central` when the CSF leg is parameterised by rate constants rather than by an inter-compartmental clearance.

### lvmilk (**canonical log-transformed breast-milk compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the canonical `milk` compartment when it is an estimated parameter, used to convert the milk drug amount to the breast-milk concentration `Cmilk <- milk / vmilk` (volume). For an oral popPK fit the value is apparent (`Vb/F`) and has no physiologic reading as the volume of milk in the breast. When the milk volume is instead derived from infant intake and feed frequency, write it as a `model()` quantity `vmilk` rather than an `ini` parameter (`Wattanakul_2024_primaquine_motherinfant.R`).
- **Source aliases:**
  - `Vb`, `Vb/F` -- Bustinduy 2020 Methods output equation `Y(2) = X(4) / Vb` and Table 2.
- **Example models:** `Bustinduy_2020_praziquantel.R` (Vb/F = 612.130 L, oral praziquantel).
- **Notes:** Member of the `lv<compartment>` family alongside `lvelf` and `lvcsf`. Pairs with `k_central_milk` / `k_milk_central`.

### lk12, lk21, lk13, lk31 (**canonical log-transformed inter-compartmental rate constants**)
- **Type:** log-transformed-pk
- **Role:** The `ini` forms of the canonical bare `k12` / `k21` / `k13` / `k31` rate constants -- first-order distribution between `central` and `peripheral1` (`lk12` / `lk21`) or `peripheral2` (`lk13` / `lk31`), in 1 / time. Used as the primary estimated quantities when a source paper parameterises distribution by rate constants rather than by an inter-compartmental clearance and a peripheral volume, which is what NONMEM ADVAN4 / ADVAN11 and Pmetrics / ADAPT models typically report, and which is forced when the dependent variable is an amount so peripheral volumes are not identifiable.
- **Source aliases:**
  - `k_23` / `k_32` -- Marier 2002 Table 1, under the depot = 1, central = 2, peripheral = 3 numbering.
  - `K24` / `K42` -- Stott 2023 Table 1, under the gut = 1, central = 2, CNS = 3, peripheral = 4 numbering.
  - `kcp` / `kpc` -- Kovalenko 2021 Table 1 (central-to-peripheral / peripheral-to-central); the four `Kovalenko_2021_dupilumab_*.R` and three `Kovalenko_2020_dupilumab*.R` models, renamed from `lkcp` / `lkpc` 2026-12-01. Not the cell-transfer `lkcp_cell` / `lkpc_cell`.
- **Example models:** `Marier_2002_tobramycin_rat_liposomal.R`, `Marier_2002_tobramycin_rat_conventional.R`, `Stott_2023_flucytosine.R`, `Blair_2004_raltitrexed.R`, `Ekhart_2008_carboplatin.R`.
- **Notes:** Bare counterparts of `k12` / `k21` / `k13` / `k31`; see those entries for the topology each index is bound to. The canonical nlmixr2 numbering treats `central` as 1 and the peripherals as 2 / 3 after the depot is split out, so a source paper's own subscripts must be re-mapped rather than transcribed -- `k_23` and `K24` both become `lk12` in the example models above. Prefer a role-based `k_<from>_<to>` name (or `kin_<tissue>` / `kout_<tissue>`) whenever the compartment at the far end is anatomically named rather than a generic `peripheral<n>`.

### lalpha (**canonical log-transformed distribution-phase hybrid disposition rate constant**)
- **Type:** log-transformed-pk
- **Role:** Log of the fastest hybrid rate constant `alpha` / `lambda1` of a two- or three-compartment disposition (1 / time). For a two-compartment disposition it is the larger eigenvalue satisfying `alpha + beta = kel + k12 + k21` and `alpha * beta = kel * k21`; for a three-compartment (tri-exponential) disposition it is the largest of the three, with `lbeta` the second and `lgamma_disp` the terminal exponent. Bare form inside `model()` is `alpha`. Used when a source estimates the model on its macro (bi- or tri-exponential) scale rather than by `cl` / `vc` / `q` / `vp`; the micro-constants are then derived inside `model()`.
- **Source aliases:**
  - `Alpha` -- Zhang 2025 Supplementary Table S2.
  - `lambda1` / `l1` -- Paioni 2021 Section 2.3 and Table 3 ("apparent rate constant of distribution").
- **Example models:** `Zhang_2025_cefiderocol.R` (alpha = 0.845 1/h, with the terminal sibling `lbeta` = log(0.271 1/h)), `Paioni_2021_gentamicin.R` (lambda1 = exp(3.644) 1/d = 1.59 1/h, paired with `lvparea`), `Kinsale_2024_islatravir_rat.R` (alpha = 1.21 1/h, paired with `lbeta`, `lvc` and `lk21`), `Reed_2024_fentanyl_horse.R` (alpha = 17.8 1/h, fastest exponent of a tri-exponential with `lbeta`, `lgamma_disp` and `lmacro_a` / `lmacro_b` / `lmacro_c`).
- **Notes:** Ratified 2026-09-29 with the Paioni 2021 extraction (PMC8541459); `Zhang_2025_cefiderocol.R` shipped the same name and meaning earlier without an entry. The terminal-phase sibling is `lbeta` (Zhang 2025), which is distinct from the registered `lbeta_cl` (exponential-nonlinear-clearance slope). Distinct from `lkdist` (Braem 2026), which is numerically the same fast exponent but decays an additive distribution-phase flux in a model with no peripheral state.

### lbeta (**canonical log-transformed second hybrid disposition rate constant**)
- **Type:** log-transformed-pk
- **Role:** Log of the second-fastest hybrid rate constant `beta` / `lambda2` of a two- or three-compartment disposition (1 / time). For a two-compartment disposition it is the terminal exponent, the smaller eigenvalue satisfying `alpha + beta = kel + k12 + k21` and `alpha * beta = kel * k21`; for a three-compartment (tri-exponential) disposition it is the intermediate exponent and the terminal one is `lgamma_disp`. Bare form inside `model()` is `beta`. The sibling of `lalpha`, used with it when a source reports the model on its macro (bi- or tri-exponential) scale.
- **Source aliases:**
  - `Beta` -- Zhang 2025 Supplementary Table S2.
  - `beta`, `alpha2` -- Kinsale 2024 Supplementary Table S1 / Figure 2 inset, and Section 3.2 (unit impulse response).
- **Example models:** `Zhang_2025_cefiderocol.R` (beta = 0.271 1/h), `Kinsale_2024_islatravir_rat.R` (beta = 0.103 1/h), `Reed_2024_fentanyl_horse.R` (beta = 2.12 1/h, intermediate exponent of a tri-exponential).
- **Notes:** Distinct from `lbeta_cl` (exponential-nonlinear-clearance slope) and from the Weibull shape terms `lbeta1` / `lbeta2` of `Bonner_2015_gastric_emptying.R`. When a source reports the macro coefficients A and B rather than a volume, the canonical encoding derives `lvc` (Dref / (A + B) for coefficients at a reference dose Dref) and `lk21` ((A beta + B alpha) / (A + B)) in `ini()`, as in `Kinsale_2024_islatravir_rat.R`, rather than introducing coefficient parameters. The exception is a source that puts between-subject variability on the coefficients themselves: then the coefficients are kept on the source's scale as `lmacro_a` / `lmacro_b` / `lmacro_c` (see that entry), since folding them into `lvc` / `lk21` would change the random-effect structure.

### lmacro_a, lmacro_b, lmacro_c (**canonical log-transformed macro-constant coefficients of a multi-exponential disposition**)
- **Type:** log-transformed-pk
- **Role:** Log of the intercepts A, B and C of a bi- or tri-exponential disposition `C(t) = A exp(-alpha t) + B exp(-beta t) + C exp(-gamma t)`, each paired with the exponent of the same rank (`lalpha`, `lbeta`, `lgamma_disp`). Units are concentration, either per unit dose or at a stated reference dose; the model file divides by the reference dose inside `model()` and derives `vc` (= dose / (A + B + C)) and the micro-constants from the coefficients and exponents. Bare forms inside `model()` are `macro_a`, `macro_b`, `macro_c`.
- **Source aliases:**
  - `A`, `B`, `C` / `tvA`, `tvB`, `tvC` -- Reed 2024 Table 2 (Phoenix NLME macro-constant parameterisation, pg/mL at a 2 mg IV dose).
- **Example models:** `Reed_2024_fentanyl_horse.R` (A = 12,661.7, B = 6,613.1, C = 528.6 pg/mL at 2 mg, each with its own IIV).
- **Notes:** Ratified by the maintainers 2026-12-10. Use these only when the source estimates the coefficients as parameters with their own between-subject variability; when they are fixed-effect only, derive `lvc` and `lk21` (and `lk31`) in `ini()` instead, as the `lbeta` entry describes. The `macro_` prefix keeps the single-letter coefficient names clear of the many bare `a` / `b` / `c` shape terms elsewhere in the register.

### lgamma_disp (**canonical log-transformed terminal hybrid disposition rate constant of a three-compartment disposition**)
- **Type:** log-transformed-pk
- **Role:** Log of the slowest (terminal-phase) hybrid rate constant `gamma` / `lambda3` of a three-compartment (tri-exponential) disposition (1 / time), the smallest of the three exponents whose sum is `kel + k12 + k21 + k13 + k31`. Bare form inside `model()` is `gamma_disp`. Used with `lalpha` and `lbeta` when a source reports the model on its macro (tri-exponential) scale.
- **Source aliases:**
  - `Gamma` / `tvGamma` -- Reed 2024 Table 2.
- **Example models:** `Reed_2024_fentanyl_horse.R` (gamma = 0.375 1/h).
- **Notes:** Ratified by the maintainers 2026-12-10. The `_disp` suffix keeps the disposition exponent clear of `lgamma` (Friberg myelosuppression feedback and TGI growth exponents) and of `lwgamma` (Weibull time exponent).

### lq (**canonical log-transformed first inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance between central and first peripheral compartment (volume / time).
- **Source aliases:**
  - `PSD` -- Chakraborty 2012 Table IV, a permeability-surface-area product entering as the flow `(peripheral1 / vp - central / vc) * q`; `Chakraborty_2012_canakinumab.R`, renamed from `lpsd` 2026-12-01.
- **Example models:** universal in 2-compartment+ popPK extractions.

### lq2 (**canonical log-transformed second inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance that feeds the second peripheral compartment (volume / time). In the usual parallel (mammillary) layout the flow originates in `central`.
- **Source aliases:** `Q3` (third inter-compartmental clearance as numbered in Tuffal 2023, where `Q1` is not defined and the numbering follows the compartment index `V3` rather than the clearance index) -- used in `Tuffal_2023_avalglucosidase_alfa.R`.
- **Example models:** 3-compartment popPK extractions; `Tuffal_2023_avalglucosidase_alfa.R` for the series-chain case.
- **Notes:** Pairs with `peripheral2` and `lvp2`. **Series ("concatenated") peripheral chains:** some papers arrange the peripheral compartments in series, so `peripheral2` is fed from `peripheral1` rather than from `central`. `lq2` remains the correct canonical in that case -- it is still "the second inter-compartmental clearance, the one that feeds `peripheral2`", and the source compartment is read off the ODEs rather than inferred from the parameter name. Do not introduce a parallel inter-peripheral canonical (`lq_p1p2` or similar) for this shape. Example: `Tuffal_2023_avalglucosidase_alfa.R`, where the paper's fixed `Q3` = 1.87 L/h carries drug one-way from `peripheral1` into `peripheral2`. When such a chain also returns drug directly to `central`, that return flow is `lqpc`, not `lq2`.

### lqpc (**canonical log-transformed back-redistribution clearance**)
- **Type:** log-transformed-pk
- **Role:** One-way back-redistribution clearance returning drug from the terminal peripheral compartment of a series ("concatenated") peripheral chain directly to `central` (volume / time).
- **Source aliases:** `Qpc` (`Q_pc`, peripheral-to-central) -- used in `Tuffal_2023_avalglucosidase_alfa.R`.
- **Example models:** `Tuffal_2023_avalglucosidase_alfa.R` (founding example; Tuffal 2023 Table 2 `Qpc` = 0.0206 L/h).
- **Notes:** Use when a paper closes the peripheral chain into a cycle -- `central` <-> `peripheral1` -> `peripheral2` -> `central` -- rather than letting each peripheral compartment exchange bidirectionally with `central`. The flow is unidirectional by construction: it appears as `+ qpc * Cp2` in `d/dt(central)` and `- qpc * Cp2` in the terminal peripheral compartment, with **no matching reverse term**. The directionality is load-bearing, not incidental: Tuffal 2023 explicitly tested a bidirectional variant (Supplemental Digital Content 1 Table 2, rows "Q3 one way" vs "Q3 two ways") and rejected it with the comment "Markedly increased OFV". A slow `qpc` returning a marginal drug fraction is what generates a late secondary concentration rebound / second kinetic sequence. Distinct from `lq` / `lq2` (bidirectional `central` <-> peripheral exchange), from `lq3` (`central` <-> `peripheral3` in 4-compartment models, which pairs with `peripheral3` / `lvp3` -- neither of which exists in a 3-compartment series chain), and from `qp` (inter-compartmental clearance of a **target species** in TMDD models, not of the drug). Bare counterpart is `qpc`.

### lq3 (**canonical log-transformed third inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance between central and third peripheral compartment (volume / time) in 4-compartment models.
- **Source aliases:** none.
- **Example models:** `Schmitt_2018_vinflunine.R`, `Li_2017_brentuximab.R`, `Weatherley_2009_maraviroc_iv.R`.
- **Notes:** Pairs with `peripheral3` and `lvp3`.

### lq_p1_p2 (**canonical log-transformed one-way peripheral1-to-peripheral2 inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** One-way (unidirectional) inter-compartmental clearance carrying drug from `peripheral1` into `peripheral2` (volume / time), with no return flow along the same path.
- **Source aliases:**
  - `Q3` -- used in `Tiraboschi_2023_avalglucosidaseAlfa.R` for the one-way V2 -> V3 clearance.
- **Example models:** `Tiraboschi_2023_avalglucosidaseAlfa.R` (founding example).
- **Notes:** Deliberately NOT `lq2`. `lq` / `lq2` / `lq3` are mamillary canonicals -- bidirectional exchange between `central` and the first / second / third peripheral compartment. `lq_p1_p2` names a flow that neither starts nor ends at `central` and that runs in one direction only, so reusing `lq2` would overload a bidirectional canonical with a directional concept. Directional naming follows the register's existing practice of giving one-way flows their own names when direction is load-bearing (`kbm` biliary, `lcl_csf` one-way CSF-to-plasma). Pairs with `lq_p2_c` to close a catenary / cyclic topology `central <-> peripheral1 -> peripheral2 -> central`. The source-to-destination token pattern `_<from>_<to>` (`p1`, `p2`, `c` for `peripheral1`, `peripheral2`, `central`) is available to future catenary models.

### lq_p2_c (**canonical log-transformed one-way peripheral2-to-central back-redistribution clearance**)
- **Type:** log-transformed-pk
- **Role:** One-way (unidirectional) inter-compartmental clearance returning drug from `peripheral2` to `central` (volume / time) -- the "back-redistribution" limb that closes a catenary / cyclic distribution loop.
- **Source aliases:**
  - `Qpc` / `QPC` -- used in `Tiraboschi_2023_avalglucosidaseAlfa.R` for the low one-way V3 -> V1 clearance.
- **Example models:** `Tiraboschi_2023_avalglucosidaseAlfa.R` (founding example).
- **Notes:** Not an alias of `lq2` (bidirectional `central` <-> `peripheral2`), of `qp` (target inter-compartmental clearance), or of `lqbile` (one-way plasma-to-gut biliary transfer). Typically much smaller than the forward limb, so it governs the terminal phase: in the founding example Qpc = 0.0157 L/h against Q3 = 1.87 L/h. Pairs with `lq_p1_p2`; see that entry for the `_<from>_<to>` token pattern.

### lk_p1_p2, lk_p2_p1 (**canonical log-transformed peripheral1 <-> peripheral2 rate constants of a catenary model**)
- **Type:** log-transformed-pk
- **Role:** The `ini` forms of the first-order rate constants linking `peripheral1` and `peripheral2` in a catenary (in-series) distribution chain `central <-> peripheral1 <-> peripheral2` (1 / time): `lk_p1_p2` carries drug from `peripheral1` into `peripheral2` and `lk_p2_p1` returns it. The bare forms `k_p1_p2` / `k_p2_p1` are used inside `model()`; IIV is `etalk_p1_p2` / `etalk_p2_p1`.
- **Source aliases:**
  - `K34` / `K43` -- Kvitne 2023 Supplementary Table S3 and Kvitne 2022 Pmetrics code (`XP(3)`, `XP(4)`), under the gut = 1, central = 2, peripheral = 3, deep peripheral = 4 numbering.
- **Example models:** `Kvitne_2023_midazolam.R` (founding example; K34 = 23.6 1/h, K43 = 1.8 1/h).
- **Notes:** Deliberately NOT `lk23` / `lk32`: in registered models a bare `k23` is mostly a metabolite-formation or liver-to-central constant, so a numeric index would be ambiguous. The `_<from>_<to>` token pattern (`p1`, `p2`, `c`) is the one introduced by `lq_p1_p2` / `lq_p2_c`, applied here to a rate-constant parameterisation. Exchange between `central` and `peripheral1` in the same model keeps the mammillary `lk12` / `lk21`.

### lfdepot (**canonical log-transformed depot fraction**)
- **Type:** log-transformed-pk
- **Role:** Log-scale parameter for the fraction of dose absorbed via the depot (e.g., parallel-absorption oral models with a fast/slow depot split).
- **Source aliases:** none.
- **Example models:** parallel-absorption oral PK models.

### lfcentral (**canonical log-transformed bioavailability of doses into the central compartment**)
- **Type:** log-transformed-pk
- **Role:** Log-scale relative bioavailability applied to doses entering `central` (`f(central) <- exp(lfcentral)`), the central-compartment counterpart of `lfdepot`. Usually `fixed(log(1))` as the reference, carrying an eta or a covariate effect that moves the available fraction of an intravenous (or directly-central) dose -- e.g. a manufacturing-process effect or an albumin effect on F1.
- **Source aliases:**
  - `F1` -- NONMEM `$PK` notation when compartment 1 is the central compartment.
- **Example models:** `Hayato_2022_lecanemab.R`, `Majid_2024_lecanemab.R` (Process A reference, eta and `e_processb_f` for Process B), `Carrothers_2023_dalbavancin.R` (`e_alb_fcentral`), `Richardson_2025_ribociclib.R`, the `OlssonGisleskog_2021_nicotine_*.R` family, `Abdelgawad_2025_rifampicin.R`, `Wright_2025_colchicine.R`.
- **Notes:** Registered 2026-12-01 to document a spelling sixteen shipped models already use for exactly this role (stem `lf` plus a compartment name, as `lfdepot`); the models are not modified.

### lffo (**canonical log-transformed first-order absorption-site fraction**)
- **Type:** log-transformed-pk
- **Role:** Log-scale parameter for the fraction of the bioavailable dose routed to the fast (first-order, `ka1`) site of a parallel two-site absorption model, the remainder going to the slow site.
- **Source aliases:**
  - `Frapid` -- used in `Winter_2024_oxytetracycline_cattle.R` (Winter 2024 Table 1 `tvFrapid`).
- **Example models:** `Winter_2024_oxytetracycline_cattle.R`, `Wang_2022b_mycophenolic_acid.R` (Monolix `F` = 0.553 with log-normal IIV SD 0.513 on a parallel first-order / zero-order input; about 12% of simulated subjects have `ffo > 1`).
- **Notes:** The log-scale sibling of the existing `logitffo` canonical (`Baverel_2015_tralokinumab.R`, `Cirincione_2017_exenatide.R`, `Lacy_2018_cabozantinib.R`, `PerezRuixo_2008_epoetinAlfa.R`), sharing the same `ffo` bare root. Use `logitffo` whenever the source paper estimates the fraction on the logit scale, which is the safer encoding because it cannot leak above 1. Use `lffo` only when the source explicitly parameterises the fraction multiplicatively with exponential IIV, as Winter 2024 does (`stparm(Frapid = tvFrapid * exp(nFrapid))` in its Phoenix control stream); in that case the published parameterisation genuinely admits values above 1 in the tails, and re-encoding it on the logit scale would silently change the model.

### lvmax (**canonical log-transformed Michaelis-Menten Vmax**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum metabolic rate for saturable (Michaelis-Menten) elimination (amount / time).
- **Source aliases:** none.
- **Example models:** TMDD models, saturable-elimination popPK extractions.
- **Notes:** Replaces the deprecated `vm` / `lvm` names (see `deprecatedVmaxNames`).

### lk0_elimination (**canonical log-transformed zero-order elimination rate**)
- **Type:** log-transformed-pk
- **Role:** Log of a constant-rate (zero-order) ELIMINATION from the central compartment (amount / time), entering the central ODE as `- k0_elimination` beside any linear or saturable clearance. The elimination counterpart of the zero-order INPUT rates `lr_<cmt>`, and the zero-order limit of `lvmax` (a Michaelis-Menten arm far above its `km`). IIV is `etalk0_elimination`.
- **Source aliases:**
  - `K0`, `k0` -- Grisic 2020 Table 2 / Equation 6 ("0.EL", zero-order elimination).
- **Example models:** `Grisic_2020_cetuximab_lcl_zo.R` (K0 = 0.0472 mg/h beside a linear clearance of 0.0206 L/h; eta K0 150.3% CV).
- **Notes:** Registered 2026-12-08 (sidecar oasweep_PMC7679074 request-001, operator ratification 2026-12-07). The spelled-out `_elimination` suffix keeps it clear of the zero-order input rates `lr_<cmt>` (whose source aliases also include `K0`) and of `lk0` in the PFOS / F-53B PBPK models, which is a first-order stomach absorption rate constant. A constant-rate sink has no guard as the amount approaches zero; encode it as the source printed it and say so in the vignette.

### lbmax (**canonical log-transformed maximum binding capacity**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum binding capacity of a saturable binding site or tissue -- the ceiling on bound drug (or bound radioligand), expressed in the units of the state it saturates (amount or concentration). Distinct from `lvmax`, which is a maximum *rate*: `lbmax` is a maximum *amount*.
- **Source aliases:**
  - `BMAX` / `Bmax` -- upper-case source-paper forms; the canonical bare name is `bmax`.
- **Example models:** `Siebinga_2023_lu177psma617.R` (Bmax 40.4 MBq for saturable [177Lu]Lu-PSMA-617 binding in the salivary glands, Table 2), plus the wider `lbmax` / `bmax` population in `inst/modeldb/` (`GonzalezSales_2024_imetelstat.R`, `Nielsen_2011_*.R`, `Svensson_2016_rifampicin.R`, `Sikma_2020_tacrolimus_unbound_plasma.R`, `deWinter_2009_mycophenolic_acid.R`, ...).
- **Notes:** Analyte- or site-suffixed variants (`lbmax_c`, `lbmax_p`, `lbmax_rbc`, `lbmax_albumin`) are permitted on the standard suffix pattern when a model carries more than one binding pool.

### lthalf_off (**canonical log-transformed dissociation half-time**)
- **Type:** log-transformed-pk
- **Role:** Log-scale dissociation half-time (`T2off`) of a reversible binding process, related to the first-order dissociation rate constant by `koff = log(2) / thalf_off` (and to the association rate constant via `kon = koff / kd`). Bare form [[thalf_off]]. Use when the source paper estimates or tabulates the dissociation half-time rather than the rate constant `k2` / `koff`.
- **Source aliases:**
  - `T2off` -- O'Hanlon 2024 Equations 1-2, Table 3, Table 6, Data S1 (`POP_T2OFF_*`).
- **Example models:** `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R` (`lthalf_off_pmea`, `lthalf_off_nopmea`, `lthalf_off_albumin`, `lthalf_off_van_pmea`, `lthalf_off_van_nopmea`).
- **Notes:** Ratified by the maintainers 2026-12-19. Keeps estimated parameters on the scale reported by the source; `model()` derives the rate constants (`koff = log(2) / thalf_off`, `kon = koff / kd`) as in the published equations.

### lthalf_abs (**canonical log-transformed first-order absorption half-time**)
- **Type:** log-transformed-pk
- **Role:** Log-scale half-time (`Tabs`) of a first-order absorption or depot-to-central input process, related to the first-order absorption rate constant by `ka = log(2) / thalf_abs`. Bare form [[thalf_abs]]. Use when the source paper estimates and reports an absorption half-time directly rather than `ka`.
- **Source aliases:**
  - `Tabs` -- O'Hanlon 2024 Table 6 (printed 'Tables' in row header, defined 'Tabs, absorption half-time' in footnote) and Data S1 (`TABS_11`).
- **Example models:** `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R` (`lthalf_abs_van` = log(1.15 h) for the gravity/hand-administered depot input in run APRV).
- **Notes:** Ratified by the maintainers 2026-12-19. Distinct from [[lka]] (rate constant, 1/time) and `lmtt` (mean transit time of a transit chain).

### ltmax_abs (**canonical log-transformed saturable absorption Vmax**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum rate of saturable Michaelis-Menten ABSORPTION from the depot / absorption compartment into central (amount / time). Distinct from `lvmax`, which is MM ELIMINATION from central.
- **Source aliases:**
  - `Tmax` -- used in `Jansson_2008_eflornithine_rat.R` for the saturable-absorption Vmax. The paper symbol Tmax is not a time-to-Cmax descriptor but the maximum absorption rate.
- **Example models:** `Jansson_2008_eflornithine_rat.R`.
- **Notes:** Paired with `lkt_abs` (half-saturation amount). The `_abs` suffix disambiguates from `lvmax` (MM elimination).

### lkt_abs (**canonical log-transformed saturable absorption half-saturation amount**)
- **Type:** log-transformed-pk
- **Role:** Log-scale amount of drug in the depot / absorption compartment at which the saturable absorption rate equals half its maximum (amount). Functionally a `km` but expressed in amount-in-compartment units rather than concentration.
- **Source aliases:**
  - `Kt` -- used in `Jansson_2008_eflornithine_rat.R`.
- **Example models:** `Jansson_2008_eflornithine_rat.R`.
- **Notes:** Paired with `ltmax_abs`. The amount-in-compartment formulation differs from a concentration `km` because the absorption compartment may not have a well-defined volume.

### lcl_ss (**canonical log-transformed steady-state clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Steady-state component of a time-varying clearance decomposition `CL_total(t) = CL_ss + CL_time(t)`.
- **Source aliases:** none.
- **Example models:** time-varying-clearance popPK extractions (e.g., mAb induction-decay disposition); `Lee_2023_patritumab.R` (asymptotic nonspecific clearance `CL_inf`, beside a transient exponential arm `cl_exp_component` and a sigmoidal excess `lcl_time_emax`).

### lcl_time (**canonical log-transformed time-varying clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Time-decay component of a time-varying clearance decomposition (paired with `lcl_ss`).
- **Source aliases:** none.
- **Example models:** time-varying-clearance popPK extractions.

### lcl_time_emax (**canonical log-transformed magnitude of a sigmoidal-in-time clearance change**)
- **Type:** log-transformed-pk
- **Role:** Natural logarithm of the positive magnitude of a sigmoidal-in-time clearance
  change, for a source that estimated that logarithm. The sign of the change is applied in
  `model()`, e.g. `cl_time_max_i <- -exp(lcl_time_emax + etalcl_time_emax)` for a clearance
  that falls with time, which then enters the same
  `exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))` (or linear
  `1 + cl_time_max_i * f(t)`) form as [[cl_time_max]]. Unitless.
- **Scale:** maintainers' ruling 2026-12-01: use this name ONLY when the source estimated the
  log of the magnitude (`IMAX = -EXP(THETA(n))`, a parameter table reporting `exp(theta)` or
  a log-scale value); a source that estimated the signed magnitude itself uses the bare
  `cl_time_max`. `e_<cov>_cl_time_emax` names a covariate effect on this log-scale magnitude.
- **Source aliases:**
  - `lcl_time_max` -- the retired spelling (2026-12-01); see [[cl_time_max]].
- **Example models:** `FernandezTeruel_2024_capivasertib.R` (Imax = -1.54 enters the paper's Eq. (e) as `e^Imax`, the maximal fractional inhibition 0.214; dose and paclitaxel effects multiply the log value, `e_dose_cl_time_emax`, `e_pacl_cl_time_emax`, as does the exponential eta), `FernandezTeruel_2025_capivasertib.R` (Imax = -1.87), `Lee_2023_patritumab.R` (poster Table 4 `exp(theta7)` = 0.603, the excess of the nonspecific clearance over its asymptote at t = 0, entering as `1 + cl_time_max * t50^h / (t50^h + t^h)`).

### lcl_ada (**canonical log-transformed maximum of an ADA-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum of an additional clearance arm that switches on with anti-drug antibodies and develops over time on treatment, e.g. the logistic onset `cl_ada(t) = ADA_POS * cl_ada_max / (1 + exp(-cl_ada_kslope * (t - cl_ada_t50)))` (volume / time). The arm adds to the drug's own clearance rather than scaling it. Its onset is carried by [[lcl_ada_t50]] and [[lcl_ada_kslope]]; IIV is `etalcl_ada`.
- **Source aliases:**
  - `CLADAMAX`, `TVCLADAMAX` -- Yoshida 2024 Supplement S2.3.1 (mrgsolve `[PARAM]`).
- **Example models:** `Yoshida_2024_fazpilodemab.R` (founding example; `lcl_ada = log(3.39)` L/day, variance 5.21 on `etalcl_ada`).
- **Notes:** Maintainers' ruling 2026-12-02 (sidecar maint-tvcl-names request-001 q2). The `cl_ada` stem names the ADA-driven ARM; a model whose typical clearance is simply stratified by ADA status uses an ADA covariate effect (`e_ada_cl`) or the stratified spellings instead. The onset members reuse the time-family role tokens `_t50` (as `cl_t50`, `ec50_t50`) and `_kslope`.

### lcl_ada_t50 (**canonical log-transformed onset midpoint of an ADA-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Log-scale time on treatment at which an ADA-mediated clearance arm reaches half of its maximum [[lcl_ada]] (time). IIV is `etalcl_ada_t50`.
- **Source aliases:**
  - `T50ADA`, `TVT50ADA` -- Yoshida 2024 Supplement S2.3.1.
- **Example models:** `Yoshida_2024_fazpilodemab.R` (founding example; `lcl_ada_t50 = log(46.6)` days, variance 0.155 on `etalcl_ada_t50`).
- **Notes:** Ruling 2026-12-02 with [[lcl_ada]]. `checkModelConventions()` accepts a time-dependent clearance line that uses `cl_ada_t50` as a registered time-varying form.

### lcl_ada_kslope (**canonical log-transformed onset rate of an ADA-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Log-scale rate constant of the logistic onset of an ADA-mediated clearance arm, the steepness of `1 / (1 + exp(-cl_ada_kslope * (t - cl_ada_t50)))` (1 / time).
- **Source aliases:**
  - `KADA`, `TVKADA` -- Yoshida 2024 Supplement S2.3.1.
- **Example models:** `Yoshida_2024_fazpilodemab.R` (founding example; `lcl_ada_kslope = log(0.195)` 1/day, no IIV).
- **Notes:** Ruling 2026-12-02 with [[lcl_ada]]. A logistic rate in time, not a Hill coefficient: it carries units of 1 / time.

### ltclchange (**canonical log-transformed clearance-step breakpoint time**)
- **Type:** log-transformed-pk
- **Role:** Log-scale time, measured from treatment initiation, at which a piecewise-constant ("step") time-varying clearance switches from its early arm to its late arm (time).
- **Source aliases:**
  - `TCLchange` -- Park 2025.
  - `tNab` -- Yoneyama 2017 (an onset time gating a covariate effect on CL/F, the same MTIME construction).
- **Example models:** `Park_2025_efineptakin_alfa.R`, `Yoneyama_2017_emicizumab.R` (onset time of the neutralising-antibody effect on CL/F, 33.4 days; the step switches a covariate effect on rather than a separate late clearance arm).
- **Notes:** For the piecewise-constant form `cl <- cl_early * (t < tclchange) + cl_late * (t >= tclchange)`, which is a switch between two mutually exclusive arms and NOT the additive decomposition that `lcl_ss` / `lcl_time` describe. The naming of that form is deliberately asymmetric: **the early arm is carried by the plain canonical `lcl`**, so there is no `lcl_early`, and a covariate acting before the breakpoint takes the ordinary two-token shape (`e_sexf_cl`). Only the post-breakpoint arm needs its own name (`lcl_late`). In NONMEM this structure is written with MTIME. Use `lcl_t50` instead when the time-course is a smooth sigmoid rather than a step.

### lcl_late (**canonical log-transformed post-breakpoint clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Clearance in force after the breakpoint of a piecewise-constant time-varying clearance (volume / time). Paired with `ltclchange`; the pre-breakpoint arm is the plain `lcl`.
- **Source aliases:**
  - `CL>TCLchange` -- Park 2025.
- **Example models:** `Park_2025_efineptakin_alfa.R`, `Yusuff_2026_voriconazole.R` (late arm of a SMOOTH logistic transition `cl_early + (cl_late - cl_early) / (1 + exp(-0.1 * (t - cl_t50)))`, with the early arm on `lcl` and the midpoint on `lcl_t50`, as the `ltclchange` Notes direct for a smooth sigmoid).
- **Notes:** Only the LATE arm carries a suffix, because the early arm is an ordinary clearance already covered by `lcl`. Covariates may act on the two arms independently -- in the founding example sex acts on `lcl` only and the late arm is sex-independent.

### ltclchange2 (**canonical log-transformed second clearance-step breakpoint time**)
- **Type:** log-transformed-pk
- **Role:** Log-scale time, measured from treatment initiation, of the SECOND breakpoint of a piecewise-constant clearance that steps more than once (time). Numbered extension of `ltclchange`, following the registry's established numbering idiom for repeated roles (`lq` / `lq2` / `lq3`, `lvp` / `lvp2`).
- **Source aliases:**
  - `SSWK6` -- Salinger 2019 supplemental Table S3, where the indicator is formed as `IF(STUDYNO.EQ.201.AND.STWEEK.GE.6) SSWK6 = 1`.
- **Example models:** `Salinger_2019_pretomanid.R` (`fixed(log(1008))`, i.e. 6 weeks after the first dose, and active only for Nix-TB subjects).
- **Notes:** Use only for a genuine THIRD constant arm, i.e. a clearance with two breakpoints and three levels; a single breakpoint remains `ltclchange` alone. The arms stay asymmetric in the same way `ltclchange` documents: the earliest arm is the plain `lcl`, the first post-breakpoint arm is `lcl_late`, and the second is `lcl_late2`. A breakpoint that applies to only part of the population is gated by multiplying the step indicator by the relevant covariate rather than by introducing a stratum-suffixed name -- Salinger 2019 writes `clStep2 <- STUDY_NIXTB * (tafdNow >= tclchange2)`. Breakpoints are usually structural (fixed from the source's own `MTIME` / study-day conditional) rather than estimated, so expect `fixed()`. Distinct from `lcl_t50`, which is the half-time of a SMOOTH sigmoidal transition rather than a step, and from the additive `lcl_ss` / `lcl_time` decomposition.

### lcl_late2 (**canonical log-transformed second post-breakpoint clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Clearance in force after the SECOND breakpoint of a piecewise-constant time-varying clearance (volume / time). Paired with `ltclchange2`; the preceding arms are `lcl_late` and, earliest, the plain `lcl`.
- **Source aliases:**
  - `THETA(2) + THETA(11) + THETA(38)` -- Salinger 2019 supplemental Table S3, which writes the three arms additively inside a single logarithm as `LOG(THETA(2) + SSD*THETA(11) + SSWK6*THETA(38))`.
- **Example models:** `Salinger_2019_pretomanid.R` (`log(3.30 + 0.175 + 0.466)`; the Nix-TB week-6 arm).
- **Notes:** A source that reports its later arms as additive INCREMENTS on the first arm -- as Salinger 2019 does, tabulating 0.175 L/h for "SS CL" and 0.466 L/h for "CL NIX WK >= 6" rather than the attained totals -- must be transcribed as the SUM, because this canonical names an attained clearance level and not an increment. Record each reported increment and its confidence interval in the in-file source-trace comment, since the summed level has no published interval of its own. Encoding an increment here would understate the clearance by the value of every earlier arm, the same class of error the `lemax` / `lrmax_<output>` boundary guards against. Only the post-breakpoint arms carry suffixes; there is no `lcl_early`.

### lcl_renal (**canonical log-transformed renal clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Renal (glomerular-filtration / tubular-secretion) component of an additive renal + non-renal clearance decomposition `CL_total = CL_renal + CL_nonren`.
- **Source aliases:** none.
- **Example models:** `Jonckheere_2019_cefepime.R`.

### lcl_tmdd (**canonical log-transformed target-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Target-mediated (nonlinear, target-level-driven) component of drug clearance in an additive decomposition `cl = cl + cl_tmdd`, where `cl_tmdd` scales with the level of the drug's target rather than being an explicit binding model. Bare name inside `model()`: `cl_tmdd`; covariate effects follow it (`e_<cov>_cl_tmdd`).
- **Source aliases:**
  - `CLNL`, `lclnl` -- Brossard 2025 Table 1 / Table S2 (IFN-gamma-dependent clearance of emapalumab).
- **Example models:** `Brossard_2025_emapalumab.R` (0.121 L/h per 70 kg at IFN-gamma = 1e6 pg/mL, power exponent `e_ifng_cl_tmdd` 0.542, `e_mas_cl_tmdd` = -1 fixed), renamed from `lclnl` 2026-12-02.
- **Notes:** Registered 2026-12-02 (operator ruling, sidecar maint-mab-canonical-renames q3, option A); `tmdd` was added to `clComponents` in `R/conventions.R`. Not `lcl_target`, which is the clearance OF a soluble target species.

### lcl_last (**canonical log-transformed additional clearance out of the last compartment of a transit chain**)
- **Type:** log-transformed-pk
- **Role:** Extra first-order clearance (volume / time) that acts only on the LAST compartment of a serial transit chain whose compartments share one volume and each lose the base clearance [[lcl]]: the last compartment is eliminated at `(cl + cl_last) / vc`. In de-PEGylation models of PEGylated proteins the chain stands for stepwise loss of PEG, and `cl_last` is the faster clearance of the fully de-PEGylated enzyme. Bare name inside `model()`: `cl_last`; covariate effects follow it (`e_<cov>_cl_last`).
- **Source aliases:**
  - `CLlast` -- Dam 2024 Supplementary 2, Table S1 and Figure S1.
  - `CLinduced` -- Dam 2024 main-text Results; Wurthwein 2017 (Eur J Drug Metab Pharmacokinet 42:955), the structure Dam 2024 extends.
- **Example models:** `Dam_2024_pegasparaginase.R` (founding example; 198 L/day at 70 kg, RSE 60.6%, beside `lcl` = 0.202 L/day out of each of the ten compartments).
- **Notes:** Named by POSITION rather than mechanism because the paper uses both 'last' and 'induced' for it and 'induced' collides with enzyme-induction clearance (`Wang_2014_vatalanib.R` CL_induced; `LohyDas_2018_artemether.R` computes `cl_induced <- cl * enzyme`). Ratified by the maintainers 2026-12-10 (sidecar oasweep_PMC10997509 q1, option A) over `lcl_induced`. Models in which the terminal-compartment loss equals the transit clearance itself (`Wurthwein_2021_pegasparaginase.R`, `Siebel_2022_pegasparaginase.R`, where the source set CLinduced = Qtr) need no `lcl_last`.

### lcl_nonren (**canonical log-transformed non-renal clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Non-renal (hepatic / metabolic / extra-renal) component of an additive renal + non-renal clearance decomposition.
- **Source aliases:** none.
- **Example models:** `Jonckheere_2019_cefepime.R`.

### lcl_residual (**canonical log-transformed residual body clearance during extracorporeal therapy**)
- **Type:** log-transformed-pk
- **Role:** The patient's own clearance that persists while an extracorporeal circuit is running, in a model that carries circuit removal as explicit structure (the `circuit_*` states and the `k_<from>_<to>` circuit constants) rather than as an additive clearance arm. Replaces the off-therapy body clearance `lcl` while the gate is on: `cl <- cl_off * (1 - RRT_CRRT_ACTIVE) + cl_residual * RRT_CRRT_ACTIVE`.
- **Source aliases:**
  - `CL residual` / `CL_CRRT` -- Reed 2025 Table 2 and Results Equation 1 respectively (the same quantity).
- **Example models:** `Reed_2025_meropenem_vaborbactam.R` (founding example; meropenem 2.1 L/h, vaborbactam 1.15 L/h).
- **Notes:** Ratified by the maintainers 2026-09-11 (PMC12217465). Deliberately NOT `lcl_crrt`, which names the extracorporeal clearance ARM itself (`Zurawska_2026_piperacillin.R`) -- here the circuit clearance lives in the ODE states, so `lcl_crrt` would name the opposite quantity. Also not `lcl_nonren`: the residual clearance includes whatever native renal function remains. Distinct from `cl_other`, which is a subtraction residue of a route-decomposed total clearance, not a gated replacement for the body clearance.

### lcl_hemodialysis (**canonical log-transformed dialysis-active clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Extracorporeal renal-replacement-therapy clearance arm contributed by an active hemodialysis (or hemofiltration / hemodiafiltration) session. Paired with the canonical body-CL parameter `lcl` (and the per-time-point `RRT_HEMODIAL_ACTIVE` covariate) to express total apparent clearance as a SINGLE assignment to `cl`: `cl <- exp(lcl + etalcl) * <covariate terms> + RRT_HEMODIAL_ACTIVE * cl_hemodialysis`. Do NOT route the gated sum through a separate `cl_total` variable -- that shape silently disables the dialysis arm in some models; see the encoding rule in the `RRT_HEMODIAL_ACTIVE` entry of `covariate-columns.md` and the mechanical gate `tests/testthat/test-modeldb-active-gate.R`. The `cl_hemodialysis` arm is added to the body baseline only while a session is running.
- **Source aliases:**
  - `CL_HD` -- Veinstein 2013 paper notation (the hemodialysis-arm clearance estimated as a primary structural THETA with its own IIV; gated by the per-time-point hemodialysis-active indicator).
  - `CLHD`, `CL_HF`, `CL_HDF`, `CL_dialysis` -- variant abbreviations used in adjacent ESRD / CRRT popPK literature.
- **Example models:** `Veinstein_2013_gentamicin.R` (primary `ini()` parameter with IIV; the dialysis arm is estimated as a structural THETA gated by `HEMODIALYSIS`), `Dohmann_2025_piperacillin.R` (additive arm, no IIV), `Tsai_2023_ceftriaxone.R` and `Duke_2024_cefazolin.R` (REPLACEMENT rule -- see Notes).
- **Notes:** **Two composition rules exist, and the value means different things under each -- read the source's own conditional before transcribing.** Under the ADDITIVE rule (the majority, and the one the Role above describes) the estimate is the *increment* dialysis contributes on top of the body baseline. Under the REPLACEMENT rule the source writes a conditional such as the Pmetrics `&IF (HDx.EQ.1) CL=CLHD`, so the estimate is the *total* clearance while a session runs and the body-CL arm (with any covariate acting on it) is switched out entirely; encode it as a single assignment to `cl`: `cl <- (1 - RRT_HEMODIAL_ACTIVE) * <off-therapy arm> + RRT_HEMODIAL_ACTIVE * cl_hemodialysis` (as `Lee_2024_gentamicin_teigen.R` does), never as a separate `cl_total` variable. Reading a replacement-rule estimate as an additive arm double-counts the body clearance. Replacement-rule precedents, both from the same Alice Springs group and both Pmetrics NPAG fits: `Tsai_2023_ceftriaxone.R` (CLHD 8.76 vs CLnHD 0.83 L/h) and `Duke_2024_cefazolin.R` (CLHD 16.36 vs CLnHD 0.40 L/h). Distinct from `lcl_renal` (= residual renal CL, an intrinsic-body component) and `lcl_nonren` (= non-renal intrinsic-body CL). `Liesenfeld_2013_dabigatran.R` derives an equivalent dialysis-arm quantity from the Michaels equation (a function of blood flow rate, dialysate flow rate, and a hemodialyzer mass-transfer-area coefficient) as a derived `cl_dialysis` expression in `model()` rather than a primary `ini()` parameter, so its file does not include `lcl_hemodialysis`. Covariate-effect names on this arm follow the standard shape `e_<cov>_cl_hemodialysis`.

### lclmax_hemoadsorption (**canonical log-transformed maximum extracorporeal-hemoadsorption clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Log-scale MAXIMUM clearance of an extracorporeal hemoadsorption (hemoperfusion) cartridge -- the adsorption clearance at zero cartridge load, before any saturation has occurred. Paired with the canonical body-CL parameter `lcl` and with the per-time-point `HEMOADSORB_ACTIVE` covariate to express total clearance, where the time-varying arm decays from its maximum as the sorbent fills: `cl_hemoadsorption <- HEMOADSORB_ACTIVE * clmax_hemoadsorption * (1 - adsorbed / amax_hemoadsorption)`. The `Leber_2023_*_sheep.R` models compose the total inside the derivative itself -- `d/dt(central) <- ka * depot - (cl + cl_hemoadsorption) * central / vc`, with the same arm feeding `d/dt(adsorbed)` -- and their gate is verified live by `tests/testthat/test-modeldb-active-gate.R`. Do NOT instead route the gated sum through a separate `cl_total` variable and eliminate via `cl_total / vc`: for some model shapes rxode2 solves the linear system analytically from variables named `cl` and `vc` and discards the explicit `d/dt()`, which silently disables the gated arm. See the encoding rule in the `RRT_HEMODIAL_ACTIVE` entry of `covariate-columns.md`. The `max` element is load-bearing and must not be dropped to a bare `lcl_hemoadsorption`: the `ini()` value is the ceiling of a saturating arm, not the arm's typical value, and naming it `lcl_hemoadsorption` would misreport it as a constant clearance.
- **Source aliases:**
  - `CLmax` -- Leber 2023 Eq. 2 and Supplementary Table 2 notation (`CLmax CytoSorb [L/h]`).
  - `CL_HP`, `CL_HA`, `CLmax_HP` -- variant abbreviations used in adjacent hemoperfusion / hemoadsorption PK literature.
- **Example models:** `Leber_2023_tacrolimus_sheep.R` (4.02 L/h), `Leber_2023_ciclosporin_sheep.R` (2.80 L/h), `Leber_2023_mycophenolateMofetil_sheep.R` (3.71 L/h), `Leber_2023_everolimus_sheep.R` (3.23 L/h), `Leber_2023_methylprednisolone_sheep.R` (8.21 L/h; the paper notes this estimate exceeds the 7.2 L/h extracorporeal blood flow though its confidence interval covers it).
- **Notes:** Joins the established `lcl_*` clearance-arm family (`lcl_ss`, `lcl_time`, `lcl_renal`, `lcl_nonren`, `lcl_hemodialysis`, `lcl_dialysis`, `lcl_crrt`, `lcl_tsnet`, ...) as another additive arm of the central clearance, with `hemoadsorption` registered in `R/conventions.R::clComponents` so covariate effects classify as `e_<cov>_clmax_hemoadsorption`. Deliberately device-generic: hemoadsorption is a distinct extracorporeal modality from intermittent hemodialysis (`_hemodialysis`) and continuous RRT (`_crrt`) -- it removes solute by sorbent binding rather than by diffusion or convection across a membrane, so it saturates, has no dialysate or effluent flow, and a coefficient calibrated on one modality does not transfer to another. Paired with `lamax_hemoadsorption` (the cartridge capacity) and the `adsorbed` state.

### lamax_hemoadsorption (**canonical log-transformed extracorporeal-cartridge adsorption capacity**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum drug amount an extracorporeal hemoadsorption cartridge can adsorb (Amax, an amount in mg). Registered by the maintainers' ruling 2026-09-05 (PMC10623319) as the `_hemoadsorption` sibling of `lclmax_hemoadsorption`, naming the MODALITY rather than the generic process, so a future plasma-exchange or a second hemoperfusion arm gets its own sibling instead of colliding on a bare `adsorption`. Closely related to `lbmax` (**canonical log-transformed maximum binding capacity**): a sorbent cartridge is a saturable binding site and `Amax` is a ceiling on bound drug in the units of the state it saturates (`adsorbed`, mg). The modality-suffixed name was preferred over a `lbmax_<site>` variant so that the capacity and the clearance ceiling of one extracorporeal arm carry the same suffix and read as a pair.
- **Source aliases:**
  - `Amax` -- Leber 2023 Eq. 2 and Supplementary Table 2 notation (`Amax CytoSorb [mg]`).
  - `A_max`, `Qmax` -- variant abbreviations used in the sorbent / adsorption-isotherm literature.
- **Example models:** `Leber_2023_tacrolimus_sheep.R` (0.040 mg), `Leber_2023_ciclosporin_sheep.R` (1.15 mg), `Leber_2023_mycophenolateMofetil_sheep.R` (4.17 mg), `Leber_2023_everolimus_sheep.R` (0.0163 mg), `Leber_2023_methylprednisolone_sheep.R` (53.4 mg).
- **Notes:** Distinct from `lvmax`, which is a maximum RATE; `lamax_hemoadsorption` is a maximum AMOUNT, and the two appear together in any saturable-adsorption model. The paper's own `A_half` glossary entry (drug amount at half the maximum adsorption capacity) belongs to the Emax-shaped alternative sub-model Leber 2023 did not retain, and is therefore not registered; a future paper that selects that form would pair `lamax_hemoadsorption` with a half-saturation amount on the `lkt_abs` pattern.

### lcl_tsnet (**canonical log-transformed net-tubular-secretion clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Net renal tubular-secretion component of a renal clearance decomposition `CL_renal_total = GFR + CL_tsnet`, where the filtration arm is carried by the model's glomerular-filtration parameter (in the founding model, the co-administered iohexol probe's `cl`) and this arm carries the transporter-mediated secretory flux *net of tubular reabsorption*. The `tsnet` token keeps the NET qualifier deliberately: the quantity published under this name is secretion minus reabsorption, so a later model that resolves the two separately still has both gross-secretion and reabsorption names available. Applied with an analyte suffix when the model tracks more than one species (`lcl_tsnet_creatinine`).
- **Source aliases:**
  - `nCTS` -- Chen 2025 paper notation ("net creatinine tubular secretion", Table 3 row `nCTS (mL/min)` = 39.7).
  - `CL_SEC` -- Chen 2025 NONMEM control-stream `$PK` symbol (`TVCL_SEC = THETA(2)`).
- **Example models:** `Chen_2025_iohexol_creatinine.R` (founding example; `lcl_tsnet_creatinine = log(2.38177)` L/h, the OCT2/MATE-mediated secretory arm of creatinine clearance, ~31% of total CrCL in healthy adults).
- **Notes:** Joins the established `lcl_*` clearance-arm family (`lcl_ss`, `lcl_time`, `lcl_renal`, `lcl_nonren`, `lcl_hemodialysis`, `lcl_met`, `lcl_nonmet`, `lcl_form`, `lcl_ugt`) rather than being registered under the paper's own `ncts` acronym: net tubular secretion is another arm of the same additive clearance decomposition, and `nCTS` has "creatinine" baked into the acronym, so it could never generalise to the other OCT2/MATE and OAT substrates (metformin, cimetidine, trimethoprim) whose papers report the same quantity. Distinct from `lcl_renal`, which is a *lumped* renal arm opposed to `lcl_nonren`; `lcl_tsnet` decomposes *within* the renal arm and is paired with a filtration term, not with a non-renal term. The token is also registered in `R/conventions.R::clComponents` so covariate effects classify as `e_<cov>_cl_tsnet`.

### lcl_met (**canonical log-transformed metabolic-formation clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Metabolite-formation component of an additive metabolic + non-metabolic clearance decomposition `CL_parent_total = CL_met + CL_nonmet` in parent + metabolite popPK models where the source paper estimates both elimination arms of the parent separately (the formation flux into the metabolite compartment, and the non-formation loss out of the system). Distinct from `lqm` (paper-specific NONMEM `Qm` formation-rate symbol used by Kunarajah 2017) and from `lcl_<metab>` (which is the metabolite's own elimination clearance, not the parent-to-metabolite formation rate). Used in the parent's `d/dt(central)` total-loss term `-(cl_met + cl_nonmet)/vc * central` and the metabolite's `d/dt(central_<metab>)` input term `+cl_met/vc * central`. Parallel to `lcl_renal` / `lcl_nonren`.
- **Source aliases:**
  - `CL_met` -- Lehr 2010 paper notation (the formation clearance of M1 from tesofensine).
- **Example models:** `Lehr_2010_tesofensine.R` (paper Table I: CL_met/F = 0.416 L/h, no IIV; formation of M1 from tesofensine).

### lcl_nonmet (**canonical log-transformed non-metabolic-formation clearance arm**)
- **Type:** log-transformed-pk
- **Role:** Non-formation (renal / non-metabolite-forming hepatic / other) component of an additive metabolic + non-metabolic clearance decomposition (paired with `lcl_met`). Used in the parent's `d/dt(central)` total-loss term `-(cl_met + cl_nonmet)/vc * central` to account for parent elimination not captured by the metabolite-formation flux.
- **Source aliases:**
  - `CL_non-met` -- Lehr 2010 paper notation.
- **Example models:** `Lehr_2010_tesofensine.R` (paper Table I: CL_non-met/F = 1.31 L/h, IIV 42.2% CV; carries the parent CL IIV).

### lcl_form (**canonical log-transformed metabolite formation clearance**)
- **Type:** log-transformed-pk
- **Role:** Formation (parent-to-metabolite) clearance parameter for parent + metabolite popPK models in which each metabolite's formation flux is estimated as a distinct clearance rather than as a fraction of the parent's total CL. Applied with a metabolite suffix as `lcl_form_<metab>` (e.g., `lcl_form_m3g`, `lcl_form_m6g`, `lcl_form_dnef`). The apparent-clearance form absorbs the fraction metabolised and the metabolite bioavailability into a single positive coefficient, so the metabolite ODE is simply `d/dt(central_<metab>) <- cl_form_<metab> * central / vc - cl_<metab> * central_<metab> / vc_<metab>`. Distinct from `lcl_met`: `lcl_met` presupposes a `CL_parent_total = CL_met + CL_nonmet` decomposition of the parent's total elimination (single-metabolite systems), whereas `lcl_form_<metab>` is used when the parent's total CL (`lcl`) is estimated as a separate parameter or when multiple parallel formation clearances co-exist (multi-metabolite systems).
- **Source aliases:**
  - `Qm` -- paper-named formation-rate symbol (Kunarajah 2017 doxorubicin), when the source parameterises the metabolite input as a Q-analogue in mass / volume units.
  - `K13` -- paper-named apparent clearance of metabolisation (Djerada 2014 nefopam Figure 1B; nefopam -> desmethyl-nefopam).
- **Example models:** `Knibbe_2009_morphine.R` (PNA-stratified `lcl_form_m3g_le10` / `lcl_form_m3g_gt10` and `lcl_form_m6g_le10` / `lcl_form_m6g_gt10` for the morphine -> M3G and morphine -> M6G glucuronidation arms), `Franken_2015_morphine.R` (`fm_m3g * cl`, `fm_m6g * cl` derived within `model` from fixed fractions), `deHoogd_2017_morphine.R`, `Hennig_2015_rifabutin.R`, `Djerada_2014_nefopam.R` (`lcl_form_dnef` = log(K13); the apparent metabolic clearance of nefopam to desmethyl-nefopam).
- **Notes:** The `lcl_form_<metab>` pattern predates the parameter-names.md register (in use since at least Knibbe 2009); formalised on 2026-06-21 alongside the Djerada 2014 nefopam extraction so the convention is discoverable to future extractions. The `lcl_form_<metab>` form does not require a companion `lcl_nonform_<metab>` parameter (mass balance is enforced only when the parent's total CL is independently estimated); use `lcl_met` / `lcl_nonmet` in place of `lcl_form` when the source paper explicitly decomposes total parent CL into formation + non-formation arms with mass balance.

### lcl_2b6 (**canonical log-transformed CYP2B6-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** CYP2B6-mediated metabolic clearance arm of a parent + metabolite popPK decomposition. When the parent drug induces CYP2B6, the time-varying enzyme amount in `enzyme_2b6` multiplies this arm to produce the dynamic CL contribution. Combined with metabolite suffixes (`lcl_2b6_8oh`) to express the same isoenzyme-mediated arm on a metabolite.
- **Source aliases:**
  - `CL-EFV,2B6` -- Heathman 2024 paper notation (parent EFV cleared via CYP2B6 forming 8-OH EFV).
- **Example models:** `Heathman_2024_efavirenz.R`.
- **Notes:** Founding example: `Heathman_2024_efavirenz.R` (parent CL-EFV,2B6 = 3.64 L/h; modulated dynamically by `enzyme_2b6(t)` and by CYP2B6 IM / PM phenotype reductions).

### lcl_2a6 (**canonical log-transformed CYP2A6-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** CYP2A6-mediated metabolic clearance arm of a parent + metabolite popPK decomposition. When the parent drug induces CYP2A6, the time-varying enzyme amount in `enzyme_2a6` multiplies this arm to produce the dynamic CL contribution.
- **Source aliases:**
  - `CL-EFV,2A6` -- Heathman 2024 paper notation (parent EFV cleared via CYP2A6 forming 7-OH EFV).
- **Example models:** `Heathman_2024_efavirenz.R`.
- **Notes:** Founding example: `Heathman_2024_efavirenz.R` (parent CL-EFV,2A6 = 0.0947 L/h; modulated dynamically by `enzyme_2a6(t)`).

### lcl_2c9 (**canonical log-transformed CYP2C9-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** CYP2C9-mediated metabolic clearance arm of a total clearance decomposed by metabolic route. Sibling of `lcl_2b6` / `lcl_2a6`, and the arm a CYP2C9 diplotype or a CYP2C9 inhibitor / inducer acts on. In a genotype-aware model the entry holds the arm in the reference diplotype and the genotype effect enters as a multiplicative relative activity (`e_cyp2c9_<diplotype>_cl`), so the arm itself stays a single canonical parameter.
- **Source aliases:**
  - `fm,CYP2C9` -- the usual reporting form is a fraction metabolised rather than an absolute arm; multiply by the total clearance before use (Huth 2019 Table 5 section 4: fm CYP2C9 = 0.804 against CL = 3.12 L/h).
- **Example models:** `Huth_2019_siponimod.R` (2.508 L/h in the CYP2C9*1/*1 reference diplotype; scaled by a diplotype relative activity running from 1 to 0.021 and by the relative CYP2C9 activity of a coadministered dual perpetrator).
- **Notes:** Registered 2026-09-24 with the Huth 2019 siponimod extraction, as the direct isoform sibling of the already-registered `lcl_2b6` and `lcl_2a6`. Distinct from `fm_cyp2c9`-style fraction parameters: this arm is in flow units and the arms sum to the total clearance, whereas an `fm_<pathway>` is a unitless share. Use the arm form when a perpetrator or genotype must scale one route while the others stay fixed, which is what makes the total clearance respond non-proportionally.

### lcl_3a4 (**canonical log-transformed CYP3A4-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** CYP3A4-mediated metabolic clearance arm of a total clearance decomposed by metabolic route. Sibling of `lcl_2b6` / `lcl_2a6` / `lcl_2c9`. In a CYP2C9-genotype model this arm is genotype-invariant, and that invariance is what converts a table of per-genotype fractions metabolised into per-genotype total clearances.
- **Source aliases:**
  - `fm,CYP3A4` -- reported as a fraction metabolised; multiply by the total clearance before use (Huth 2019 Table 5 section 4: fm CYP3A4 = 0.175 against CL = 3.12 L/h).
- **Example models:** `Huth_2019_siponimod.R` (0.546 L/h, genotype-invariant; scaled by the relative CYP3A4 activity of each of seven coadministered perpetrators, back-solved from the published AUC ratios), `Tian_2025_pirtobrutinib.R` (0.676 L/h CYP3A4 arm of the systemic clearance; used the name before it had a register entry).
- **Notes:** Registered 2026-09-24 with the Huth 2019 siponimod extraction, backfilling a name `Tian_2025_pirtobrutinib.R` already shipped with the same meaning. The bare counterpart is `cl_3a4`. Do not confuse with the covariate column `CYP3A4` (an individual metabolic-activity score) registered in `covariate-columns.md`.

### lcl_ugt (**canonical log-transformed UGT-mediated clearance arm**)
- **Type:** log-transformed-pk
- **Role:** UGT (uridine-diphosphate glucuronosyltransferase, typically UGT2B7) -mediated metabolic clearance arm of a parent + metabolite popPK decomposition. Not autoinduced by the drugs in the founding example (EFV does not induce UGT2B7 in Heathman 2024); the arm is constant in time.
- **Source aliases:**
  - `CL-EFV,UGT` -- Heathman 2024 paper notation (parent EFV cleared via UGT2B7).
  - `CL-8OH,UGT` -- Heathman 2024 paper notation when applied to the 8-OH metabolite (in that role the canonical name is `lcl_ugt_8oh`).
- **Example models:** `Heathman_2024_efavirenz.R`; `Levitt_2023_bilirubin.R` (`lcl_ugt` = RGlu, hepatocyte glucuronidation of unconjugated bilirubin, a clearance acting on the cell concentration).
- **Notes:** Founding example: `Heathman_2024_efavirenz.R` (parent CL-EFV,UGT = 0.0504 L/h; constant in time).

### lcl_bile, cl_bile (**canonical biliary secretion clearance**)
- **Type:** log-transformed-pk
- **Role:** First-order clearance (volume / time) that moves a species from a hepatocyte or liver pool into bile and out of the model: the flux is `cl_bile * <liver concentration>`. Written as a clearance, so its units are volume per time.
- **Source aliases:**
  - `RBile` -- Levitt 2023 eq. 6 and Table 2 (2082 dL/day; the paper calls it a rate constant but gives it in dL/day).
- **Example models:** `Levitt_2023_bilirubin.R` (founding example; biliary secretion of hepatocyte conjugated bilirubin).
- **Notes:** Distinct from `lkbile`, a first-order rate constant (1 / time). Use `lcl_bile` when the source parameterises biliary excretion as a clearance acting on a concentration, `lkbile` when it acts on an amount. Ratified 2026-12-10 with the Levitt 2023 extraction.

### lps_<tissue>, ps_<tissue> (**canonical bidirectional passive permeability clearance between plasma and a tissue**)
- **Type:** log-transformed-pk
- **Role:** Passive (diffusive) permeability-surface-area clearance (volume / time) between plasma and the named tissue, applied to the concentration gradient in both directions: the net flux into the tissue is `ps_<tissue> * (C_plasma - C_tissue)`. `<tissue>` must be a canonical compartment.
- **Source aliases:**
  - `P` -- Levitt 2023 eq. 2 and Table 2 (passive UB permeability, 151 dL/day).
- **Example models:** `Levitt_2023_bilirubin.R` (founding example; `lps_liver`, passive unconjugated-bilirubin exchange between plasma and hepatocyte alongside OATP uptake).
- **Notes:** One clearance acting on a gradient, unlike the `lclin_<tissue>` / `lclef_<tissue>` pair whose two legs are independent. Shares the `ps_` token with `ps_bc_plasma`. Ratified 2026-12-10 with the Levitt 2023 extraction.

### ld1 (**canonical log-transformed zero-order absorption duration**)
- **Type:** log-transformed-pk
- **Role:** Duration of the zero-order input rate into the depot (or central) compartment for sequential zero+first-order or pure zero-order absorption models. Applied via `dur(depot) <- d1` or `dur(central) <- d1` inside `model`; the dose mass is delivered uniformly over `[0, d1]`.
- **Source aliases:**
  - `D1` -- common NONMEM / paper notation (Aouri 2017, Goggin 2004, Heathman 2024, Gupta 2016).
  - `lduration` -- Gupta 2016 paper notation; an equivalent log-transformed entry.
  - `D0`, `ld0` -- Baverel 2015 Table 3: the single zero-order duration of a parallel zero- plus first-order SC input (`dur(depot2) <- d1`); `Baverel_2015_tralokinumab.R`, renamed from `ld0` 2026-12-01.
- **Example models:** `Aouri_2017_rilpivirine.R` (pure zero-order absorption directly into central; D1 = 4 h), `Goggin_2004_emfilermin.R` (zero-order SC absorption, D1 = 0.84 h), `Heathman_2024_efavirenz.R` (sequential zero-order then first-order; D1 = 1.74 h followed by KA = 0.165/h).

### lr_depot, lr_central, lr_transit1 (**canonical log-transformed zero-order input rate, named for the compartment it feeds**)
- **Type:** log-transformed-pk
- **Role:** Log of a zero-order input RATE (amount / time), named `lr_<cmt>` for the compartment the input feeds: applied as `rate(<cmt>) <- r_<cmt>` with `rate = -1` on the dose records, or as an explicit zero-order flux into `<cmt>` in the ODEs. The rate counterpart of the zero-order DURATION `ld1` (a model estimates one or the other). Bare names inside `model()` are `r_depot`, `r_central`, `r_transit1`; the family extends to any compartment name.
- **Source aliases:**
  - `R1`, `K0`, `k0`, `K0/F` -- NONMEM / paper notation for a zero-order input rate.
  - `lr1` -- the positional spelling eleven models used before this entry; retired 2026-12-02 (operator ruling, sidecar maint-mab-canonical-renames q1: name the compartment, not a number).
- **Example models:** `lr_depot`: `Sager_2023_sotrovimab.R`, `Lin_2021_asparaginaseErwiniaRecombinant.R`, `Lin_2023_asparaginaseErwiniaRecombinant.R`, `Brekkan_2018_pegfilgrastim.R`, `Wang_2022_aripiprazole.R`; `lr_central`: `Wojciechowski_2022_abrocitinib.R`, `Wojciechowski_2022_abrocitinib_platelets.R`, `Fu_2022_nifedipine.R`, `Hughes_2025_ervogastat.R`, `Ibrahim_2019_oral2cmt_zeroorder_mm.R`; `lr_transit1`: `Juul_2019_somapacitan.R` (a zero-order flux from `depot` into `transit1`, `r_transit1 * depot / (depot + 1e-5)`).
- **Notes:** Registered 2026-12-02. Operator ruling: avoid compartment numbering in parameter names; name a zero-order rate for the compartment it feeds. The registered durations `ld1` / `ld2` keep their numbered spelling for now (a follow-up was proposed). Distinct from `lk0` in the PFOS / F-53B PBPK models, which is a first-order stomach absorption rate constant.

### r_depot, r_central, r_transit1 (**canonical bare zero-order input rate, named for the compartment it feeds**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lr_depot`, `lr_central`, `lr_transit1`: the zero-order input rate (amount / time) into the named compartment, used as `rate(<cmt>) <- r_<cmt>`.
- **Source aliases:** `r1` (retired 2026-12-02, see `lr_depot`).
- **Example models:** see `lr_depot`.

### ld2 (**canonical log-transformed second-process zero-order absorption duration**)
- **Type:** log-transformed-pk
- **Role:** Duration of the zero-order input rate of the **second** process of a multi-phase zero-order release input function, the direct partner of `ld1`. Applied via `dur(depot2) <- d2` (dual-depot dual-input models) or `dur(central) <- d2` (a zero-order arm running in parallel with a first-order arm), and normally paired with `logitfrel` / `frel`, which splits the dose across the two processes. The bare counterpart inside `model` is `d2`.
- **Source aliases:**
  - `D2` -- the usual NONMEM `$PK` and paper notation (Jeon 2013, Kim 2017, Wang 2024, Laffont 2024).
  - `dT2` -- Gasthuys 2023 paper notation ("duration of zero-order input into dosing compartment 2"), paired with that paper's `dT1`.
- **Example models:** `Gasthuys_2023_paracetamol_human.R` (dual input function: `frel` of the dose released over `d1 = 0.22 h` into `depot`, the remaining `1 - frel` released over `d2 = 2.73 h` into a lagged `depot2`), `Jin_2014_simvastatin.R` (the same dual-depot `dur(depot2) <- d2` idiom), `Jeon_2013_interferonAlfa2a.R` (D2 = 20.2 h, with IIV `etald2`), `Kim_2017_fimasartan.R` (virtual duration of the zero-order arm of a parallel mixed input, D2 = 0.583 h), `Wang_2024_risperidone_consta.R` (immediate-release zero-order duration into central, D2 = 0.0467 day), `Laffont_2024_nalmefene.R` (D2 = 0.302 h), `Choi_2018_metformin.R` (D2 = 4.49 h).
- **Notes:** Registered here to document a spelling that thirteen shipped models already use for exactly this role; per the register's standing rule those files are not modified. Follows the same maintainers' ruling recorded under `lra2` / `lgam2`: a two-process release input is the existing single-process machinery applied twice, so it takes the registered stem plus a numbered second-process partner rather than a parallel family. A third process would continue the numbering (`ld3`). This numbered form is confined to the *parallel multi-phase release* case and is not a licence for bare ordinals generally -- see the `lka_early` / `lka_late` entry, which deliberately rejects `lka1` / `lka2` because a bare ordinal there would encode only sequence and not which time window the rate belongs to. Distinct from `dge` (duration of a post-prandial gallbladder-emptying gate), which is not an absorption input.

### lamt_fo (**canonical log-transformed first-order absorbed-amount cap**)
- **Type:** log-transformed-pk
- **Role:** Log of the maximum amount of a dose (dose units) absorbed by the first-order arm of a parallel zero-/first-order absorption model. Inside `model` the bare `amt_fo` sets the first-order fraction `ffo = min(1, amt_fo / dose)`; the remaining `1 - ffo` of the bioavailable dose enters central zero-order (usually at a rate `r1`). Small doses are therefore absorbed entirely first-order and only the excess over `amt_fo` is zero-order.
- **Source aliases:**
  - `AK1` -- Wojciechowski 2022 Table 2 ('AK1, mg') and Online Resource 2 (`POPAK1`, `POPFK1 = POPAK1/DOSE`, capped at 1).
- **Example models:** `Wojciechowski_2022_abrocitinib.R` (founding example; `amt_fo = 121 mg` for tablets, scaled by formulation and high-fat-meal effects).
- **Notes:** An amount, not a fraction: distinct from `logitffo` / `lffo` (a dose-independent fraction to the first-order site), `ld1` / `ld2` (zero-order durations) and `lr1` (zero-order rate). Needs the per-administration dose as a covariate column because the split is evaluated at the dose.

### lkel (**canonical log-transformed elimination rate constant (K-PD)**)
- **Type:** log-transformed-pk
- **Role:** First-order elimination rate constant, in either of two settings: (a) K-PD or single-rate-constant elimination forms where no explicit `vc` is estimated, and (b) rate-constant-parameterised disposition models that DO estimate an explicit `lvc` alongside it, i.e. the source paper fits `ke` and `V/F` as two separate parameters rather than fitting a clearance. Case (b) must not be silently reparameterised to `lcl` + `lvc`: when the paper places independent random effects on `ke` and on `V`, the algebraically equivalent clearance form would require `etalcl = etalkel + etalvc`, a correlated eta block the authors did not fit, so the reparameterisation would change the model. This mirrors the register's existing acceptance of rate-constant parameterisations at `k12` / `k21`.
- **Source aliases:**
  - `lke` -- legacy name; replaced 2026-05-28 by the naming audit.
  - `lkde` -- paper-named (Mazzocco 2015 / Shoji 2017 KDE) form; replaced 2026-05-30 by the K-PD canonical-name retrofit.
  - `lkp` -- paper-named (van Hasselt 2015 KP) form; replaced 2026-05-30 by the K-PD canonical-name retrofit.
  - `k10`, `lk10` -- Lioger 2017 notation; `Lioger_2017_rituximab.R` (case (b), with `lvc`), renamed from `lk10` 2026-12-01.
- **Example models:** `Mazzocco_2015_temozolomide.R`, `Shoji_2017_fosdagrocorat_oc.R`, `Shoji_2017_fosdagrocorat_p1np.R`, `vanHasselt_2015_eribulin.R` (all case (a), no explicit `vc`); `Baklouti_2026_amoxicillin.R` (case (b), `ke = 0.31 1/h` estimated alongside `V/F = 82.38 L`, each with its own eta).
- **Notes:** Canonical `lkel` adopted 2026-05-28 per the naming audit. Role broadened 2026-09-02 to cover rate-constant-parameterised disposition models that also estimate an explicit volume (maintainers' ruling, PMC13206287); the entry already carried the paper symbol `ke` as an alias, so registering a separate `lk10` would have duplicated it.

### lkel_exp_kdes (**canonical log-transformed decay-rate constant of a time-varying elimination rate constant**)
- **Type:** log-transformed-pk
- **Role:** Log-scale rate constant governing how fast a time-varying elimination rate constant relaxes from its value at t = 0 toward its asymptote, in the exponential form `kel(t) = kel * (1 + kel_exp_famp * (1 - exp(-kel_exp_kdes * t)))` (1 / time). `log(2) / kel_exp_kdes` is the half-life of the change.
- **Source aliases:**
  - `ln(kappa_k)` -- used in `Schreib_2024_busulfan.R` (paper `theta_kappa_k`).
- **Example models:** `Schreib_2024_busulfan.R` (`lkel_exp_kdes = -2.965`, giving 0.0516 1/h and a 13.4 h half-life for the decline in busulfan `k` and `CL` over a conditioning course).
- **Notes:** The `kel` counterpart of the registered `cl_exp_kdes` role in the time-varying-clearance family; reuses the `_kdes` role token deliberately so both families are found by the same stem.

### lemax_exp_kdes (**canonical log-transformed decay-rate constant of a time-varying maximal drug effect**)
- **Type:** log-transformed-pk
- **Role:** Log-scale rate constant at which a maximal drug effect relaxes from its value at the first dose toward its asymptote, in the exponential form `emax(t) = emax * (1 + emax_exp_famp * (1 - exp(-emax_exp_kdes * t)))` (1 / time, `t` = time after the first dose). `log(2) / emax_exp_kdes` is the half-life of the change; with `emax_exp_famp = -1` it is the half-life of tachyphylaxis.
- **Source aliases:**
  - `kTCPX` -- Wojciechowski 2022 (Br J Clin Pharmacol) Equation 7 and Table 2 'Half-life of tachyphylaxis (kTCPX; days)' = 151, printed as a half-life, so `lemax_exp_kdes = log(log(2) / (151 * 24))` in 1/h.
  - `Kon` -- Xu 2016 (Clin Transl Sci) Eq. 3, 'onset rate constant', `Emax,t = Emax,drug * (1 - exp(-Kon * t))`, Table 2 'Kon (1/day)'. An ONSET form in which the effect starts from zero rather than from `emax`; see Notes.
- **Example models:** `Wojciechowski_2022_abrocitinib_platelets.R` (founding example; the Emax of abrocitinib on platelet proliferation wanes with a 151-day half-life, 32% lost by week 12), `Xu_2016_nnrti_mbma.R`, `Xu_2016_insti_mbma.R` (onset of the class Emax of antiretroviral monotherapy viral-load decline, 0.0986 and 0.129 1/day).
- **Notes:** The Emax member of the `<param>_exp_famp` / `<param>_exp_kdes` time-varying-parameter family (`lkel_exp_kdes`, `lcl_exp_kdes`), reusing the `_kdes` role token so all members are found by the same stem. Distinct from an effect-compartment or tolerance-compartment model, where the waning follows a state rather than a closed form in time. The same rate constant also serves the pure ONSET form `emax(t) = emax * (1 - exp(-emax_exp_kdes * t))`, where `emax` is the asymptote and the effect is zero at the first dose (Xu 2016); that form carries no `emax_exp_famp`, and the model's `model()` block shows which form applies.

### ltlag (**canonical log-transformed absorption lag time**)
- **Type:** log-transformed-pk
- **Role:** Log-scale absorption lag time before drug enters the depot (time).
- **Source aliases:**
  - `lalag` -- legacy.
  - `llag` -- legacy.
- **Example models:** delayed-absorption oral PK models.
- **Notes:** Replaces the legacy `lalag` / `llag` forms.

### ldtlag2 (**canonical log-transformed increment of the second absorption arm's lag time over the first**)
- **Type:** log-transformed-pk
- **Role:** Log-scale increment by which the lag time of the second arm of a parallel two-arm absorption model exceeds the lag time of the first arm (time). Inside `model` the bare `dtlag2` gives the second arm's lag as `tlag2 <- tlag + dtlag2`, which is then applied with `alag()` to the second arm's dosed compartment.
- **Source aliases:**
  - `diffTlag2` -- Monolix notation in Wang 2022 (EC-mycophenolate sodium), `Tlag2 = Tlag1 + diffTlag2`.
- **Example models:** `Wang_2022b_mycophenolic_acid.R` (founding example; diffTlag2 = 5.78 h with log-normal IIV SD 0.941 over Tlag1 = 8.45 h, the zero-order arm lagging the first-order arm); `Kaikousidis_2024_ropinirole.R` (diffTlag2 = 11.985 h over the mean transit time Mtt1 of a transit-compartment first arm, `tlag2 <- mtt + dtlag2`).
- **Notes:** Not an alias of `ltlag2`, which in shipped models is the second arm's lag time itself. Use `ldtlag2` only when the source estimates the increment as the parameter (with its own IIV), which guarantees the second arm starts after the first; a paper that estimates both lag times directly takes `ltlag` and `ltlag2`. When the first arm is delayed by a transit chain rather than a lag time, the increment is taken over the first arm's mean transit time (`tlag2 <- mtt + dtlag2`), as the source defines it.

### lka_early (**canonical log-transformed absorption rate constant before a sequential-absorption switch**)
- **Type:** log-transformed-pk
- **Role:** Log-scale first-order absorption rate constant applying from the dose until the sequential-absorption switch time `tkacut` (1/time).
- **Source aliases:**
  - `Ka1` -- used in `vanSchaick_2016_prucalopride_pediatric.R` (van Schaick 2016 Table 3; the paper's "absorption rate at time less than MTIME").
- **Example models:** `vanSchaick_2016_prucalopride_pediatric.R`.
- **Notes:** Paired with `lka_late` and `tkacut` for papers describing absorption as two *sequential* first-order processes. The window suffix names the window, not the paper's ordinal symbol: `lka1` / `lka2` are deliberately NOT canonical here, because a bare ordinal encodes only sequence and not which time window the rate belongs to, and `lka2` already denotes an IV-conversion rate in `Kumpulainen_2010_flurbiprofen.R`. A second PARALLEL path is named for the compartment it drains (`lka_depot2`). When a paper reports three or more stages whose boundaries are study-design windows rather than a reported parameter, prefer the boundary-labelled form used by `Othman_2007_carvedilol.R` (`lka_cr_0to2` / `lka_cr_2to4` / `lka_cr_gt4`, boundaries as literals in `model()`) and omit `tkacut`.

### lka_late (**canonical log-transformed absorption rate constant after a sequential-absorption switch**)
- **Type:** log-transformed-pk
- **Role:** Log-scale first-order absorption rate constant applying after the sequential-absorption switch time `tkacut` (1/time).
- **Source aliases:**
  - `Ka2` -- used in `vanSchaick_2016_prucalopride_pediatric.R` (van Schaick 2016 Table 3; the paper's "absorption rate at time greater than MTIME").
- **Example models:** `vanSchaick_2016_prucalopride_pediatric.R`.
- **Notes:** See `lka_early` for the family rationale and for when to prefer the boundary-labelled `Othman_2007_carvedilol.R` form instead.

### tkacut (**canonical sequential-absorption switch time**)
- **Type:** paper-named-param
- **Role:** Time after dose at which absorption switches from one first-order rate to the next, in the model's time unit (time).
- **Source aliases:**
  - `MTIME` -- used in `vanSchaick_2016_prucalopride_pediatric.R` (van Schaick 2016 Table 3, "cut-off time between first and second absorption rate"; the symbol comes from the NONMEM model-event-time mechanism used to implement the switch).
- **Example models:** `vanSchaick_2016_prucalopride_pediatric.R` (`tkacut <- fixed(0.734)` h, with `lka_early` = log(0.792 /h) before and `lka_late` = log(3.87 /h) after).
- **Notes:** Carried on the LINEAR scale, so a held-constant value is written `tkacut <- fixed(0.734)`; use `ltkacut` if a future paper estimates the switch time on the log scale. Named `tkacut` rather than `mtime` to avoid colliding with rxode2's `mtime()` model-event-time function. Apply inside `model()` by assigning the early rate first and letting the late window over-write it, switching on time after dose so the sequence resets at every administration: `ka <- exp(lka_early + etalka_early); if (tad(depot) >= tkacut) ka <- exp(lka_late + etalka_late)`. Note that when the two windows carry different IIVs the conditional assignment is not mu-referenced and rxode2 warns accordingly; that is expected and affects re-estimation, not simulation. Reach for `tkacut` only when the switch time is itself a reported parameter -- for study-design window boundaries use literals as in `Othman_2007_carvedilol.R`.

### ltacro (**canonical log-transformed acrophase**)
- **Type:** log-transformed-pk
- **Role:** Log-scale peak-time (acrophase) parameter for circadian-IDR templates (time of day at which the rhythm peaks).
- **Source aliases:**
  - `ltz` -- legacy name for the same circadian peak-time parameter.
- **Example models:** circadian indirect-response templates; `Guan_2020_oxitriptan.R` (`ltacro = fixed(log(11.5))`, the clock hour on which both the 8-h cosine and the linear daytime trend of the serum-cortisol baseline are centred, with log-normal IIV `etaltacro`).
- **Notes:** Replaces the legacy `ltz` form. Semantically distinct from a lag-time even though both denote a time-shift parameter (maintainers' clarification, 2026-05-28).

### lclabs (**canonical log-transformed absorption clearance from a luminal segment**)
- **Type:** log-transformed-pk
- **Role:** Log-scale absorption clearance (volume / time) that moves drug out of a luminal gastrointestinal segment into the systemic circulation, in a model that states absorption as a clearance against an explicit luminal fluid volume rather than as a rate constant. The per-segment first-order rate is `clabs / v_lumen` (1 / time).
- **Source aliases:**
  - `Ka` -- Prado-Velasco 2020 Table 3, "Ka (ml/h) absorption constant", acting on the small-intestine fluid volume Vsi = 0.13 x 475 mL of a CAT3 chain (`kta = Ka / Vsi`).
- **Example models:** `PradoVelasco_2020_tacrolimus.R` (founding example; `lclabs = log(13.8)` mL/h, `kabs = clabs / vsi * fw` with `vsi = 61.75` mL).
- **Notes:** Ratified by the maintainers 2026-12-07 (PMC7200804). Distinct from `lka`, which is already a rate constant (1 / time), and from the `lka_<segment>` family (`lka_duodenum`, `lka_small_intestine`), which are also rate constants; here the parameter carries volume / time units and only becomes a rate after division by the segment volume. Deliberately not spelled `lcl_abs` or `lcl_absorption`, because `lcl_<arm>` names an arm of the systemic clearance.

### lcirc_night_ratio (**canonical log-transformed night-to-day ratio of a trapezoidal circadian multiplier**)
- **Type:** log-transformed-pk
- **Role:** Log-scale value of the nocturnal plateau of a 24-h periodic trapezoidal circadian multiplier, as a fraction of its diurnal plateau (which is 1). The multiplier `fw` is 1 over the diurnal phase, ramps linearly to `circ_night_ratio`, holds there over the nocturnal phase and ramps back to 1; it multiplies every rate the source makes circadian.
- **Source aliases:**
  - `rchr` -- Prado-Velasco 2020 Table 3 ("thetarchr", circadian reduction factor), shared by CL and the absorption constant Ka.
- **Example models:** `PradoVelasco_2020_tacrolimus.R` (founding example; `lcirc_night_ratio = log(0.29)`, with 2-h ramps at 10-12 h and 22-24 h after the waveform origin).
- **Notes:** Ratified by the maintainers 2026-12-07 (PMC7200804). Follows the registered `circ` token for periodic structure. Distinct from `cl_circ_famp_night`, which is a signed fractional amplitude of a piecewise sine (`cl * (1 - famp)` at the trough) rather than a plateau ratio, and from `lamp`, which is an absolute amplitude in the state's own units. The multiplier is not attached to one parameter, so the name carries no `<param>_` prefix; when a future model applies separate trapezoidal ratios to different parameters, prefix the parameter (`cl_circ_night_ratio`).

### ltcirc_shift (**canonical log-transformed time shift of a circadian waveform**)
- **Type:** log-transformed-pk
- **Role:** Log-scale time (time units) by which the start of the diurnal phase of a 24-h periodic circadian waveform is shifted relative to the model time origin; the waveform is evaluated at `t - tcirc_shift`.
- **Source aliases:**
  - `tchr` -- Prado-Velasco 2020 Table 3 ("thetatchr", 0.7 h, fixed), the circadian phase shift relative to the morning dose.
- **Example models:** `PradoVelasco_2020_tacrolimus.R` (founding example; `ltcirc_shift = fixed(log(0.7))` h).
- **Notes:** Ratified by the maintainers 2026-12-07 (PMC7200804). Distinct from `ltacro`, the time of day at which a rhythm PEAKS: a trapezoidal waveform has a plateau, not a peak, and `tcirc_shift` marks where the waveform's own phase origin falls. Pairs with [[lcirc_night_ratio]].

### lclin (**canonical log-transformed plasma-to-tissue influx clearance**)
- **Type:** log-transformed-pk
- **Role:** Influx clearance from plasma central to a tissue extracellular-fluid compartment (volume / time). Drives unbound-drug delivery into brain / tumor ECF in physiological CNS-distribution popPK models.
- **Source aliases:** none.
- **Example models:** `Campagne_2019_cyclophosphamide_mouse.R` (CNS penetration popPK).
- **Notes:** Paired with `lclef` (efflux) and an `ecf` compartment.

### lclef (**canonical log-transformed tissue-to-plasma efflux clearance**)
- **Type:** log-transformed-pk
- **Role:** Efflux clearance from a tissue extracellular-fluid compartment back to plasma central (volume / time). Paired with `lclin`.
- **Source aliases:** none.
- **Example models:** `Campagne_2019_cyclophosphamide_mouse.R`.

### lclin_<tissue>, lclef_<tissue>, clin_<tissue>, clef_<tissue> (**canonical destination-suffixed permeation clearance pair**)
- **Type:** log-transformed-pk
- **Role:** Influx / efflux permeation clearance pair across a membrane INSIDE a resolved tissue, i.e. between two named sub-spaces of one organ rather than between plasma and a tissue (volume / time). Destination-suffixed members of the bare `lclin` / `lclef` pair, added for the same reason the `lq_<destination>` family exists: bare `lclin` / `lclef` are scoped to "plasma central to a tissue ECF compartment", so a transfer whose donor is itself a tissue sub-space needs its own token or a reader will mis-assign the donor compartment.
- **Source aliases:** `fb*PSinf` (influx), `fu*PSeff` (efflux) -- Yoshii 2016 Table I and eqs. (3), (4).
- **Example models:** `Yoshii_2016_acotiamide_rat_pbpk.R` (`lclin_stomach` = `fb*PSinf` = 0.174 mL/min fixed from the authors' earlier integration-plot analysis; `lclef_stomach` = `fu*PSeff` = 0.00600 mL/min fitted); `Dias_2026_vildagliptin_rat.R` and `Dias_2026_vildagliptin_human.R` (plasma-to-tissue use: `lclin_muscle` / `lclef_muscle` = Qin,muscle / Qout,muscle and `lclin_liver` / `lclef_liver` = Qin,liver / Qout,liver, Dias 2026 Table 1, with `lv_muscle` / `lv_liver` for the tissue volumes). `Levitt_2023_bilirubin.R` (`lclef_liver` = RMRP, hepatocyte-to-plasma MRP efflux of conjugated bilirubin, used without an `lclin_liver` partner because hepatic uptake is saturable OATP transport, `lvmax` / `lkm_cb`).
- **Notes:** The two legs are independent, not a single clearance applied in both directions -- in the founding example influx exceeds efflux by a factor of 29, which is what makes the drug accumulate in the organ. A permeation clearance of this kind is typically a *permeability-surface-area product multiplied by a free fraction*, so it is blood-flow independent; that independence is the usual published evidence for carrier-mediated rather than perfusion-limited uptake, and it is why such a model carries this pair ALONGSIDE `lq_<organ>` rather than instead of it. **Second use: plasma central to more than one named tissue.** A compartmental model in which plasma `central` exchanges with two or more named tissue compartments, each through its own influx and efflux clearance (typically microdialysis models sampling several tissues), cannot use the bare `lclin` / `lclef` pair, which names only one tissue. There the suffix names the tissue compartment that exchanges with `central`: `clin_<tissue>` moves drug from `central` into `<tissue>` (`clin_<tissue> / vc * central`) and `clef_<tissue>` moves it back (`clef_<tissue> / v_<tissue> * <tissue>`). Read the donor of each leg off the model's ODEs: in this use it is always `central`, whereas in the founding PBPK use it is another sub-space of the same organ.

### lkamax (**canonical log-transformed Weibull-absorption asymptotic maximum rate constant**)
- **Type:** log-transformed-pk
- **Role:** Log of the maximum / asymptotic first-order absorption rate constant in a Piotrovskij-style time-dependent (Weibull) absorption model `ka(t) = kamax * (1 - exp(-(ra * tad)^gam1))` (1 / time). The bare counterpart inside `model` is `kamax`.
- **Source aliases:**
  - `KAMAX` -- NONMEM `$THETA` convention used in NONMEM 7-era Weibull-absorption control streams.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example).
- **Notes:** Distinct from `lka` (the single first-order rate constant of the simple zero-shape absorption model). Used together with `lra` and `lgam1` to parameterize Weibull / Piotrovskij time-dependent absorption.

### lra (**canonical log-transformed Weibull-absorption rate-scaling parameter**)
- **Type:** log-transformed-pk
- **Role:** Log of the rate-scaling parameter inside a Weibull absorption / release function (1 / time). Serves two related structures. (1) The Piotrovskij-style time-dependent ka, `ka(t) = kamax * (1 - exp(-(ra * tad)^gam1))`, where the product `(ra * tad)^gam1` drives the time-dependence of ka and larger `ra` shifts the ka rise earlier. (2) A prescribed Weibull *release* input function of the form `S(t) = exp(-(ra * t)^gam1)` giving the fraction of a depot dose still unreleased, whose hazard `h(t) = gam1 * ra * (ra * t)^(gam1 - 1)` empties a depot compartment. Both are the same one-parameter Weibull time scale. The bare counterpart inside `model` is `ra`.
- **Source aliases:**
  - `RA` -- NONMEM `$THETA` convention used in Weibull-absorption control streams.
  - `TD` -- release-function papers commonly report the **time to release 63.2%** of the dose rather than the rate scaler; the two are exact reciprocals, `ra = 1 / TD`, so a source reporting `TD = 117 h` becomes `lra <- log(1/117)`. Always spell the reciprocal out in the in-file comment, because the `ini` value is then not the number printed in the source table.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example, saturating-ka form), `Perlstein_2026_olanzapine_lai.R` (release-input form; `TD = 117 h` released as `ra = 1/117`).
- **Notes:** Distinct from `lka` (simple first-order absorption) and from any infusion-rate parameter. Used together with `lkamax` and `lgam1` in the saturating-ka form, and with `lgam1` alone (plus the second-process partners `lra2` / `lgam2`) in the release-input form.

### lgam1 (**canonical log-transformed Weibull-absorption shape parameter**)
- **Type:** log-transformed-pk
- **Role:** Log of the unitless Weibull shape (sigmoidicity) parameter paired with `lra`, in either the Piotrovskij-style time-dependent ka or the Weibull release-input function (see `lra` for both forms). Larger values make the rise more abrupt; `gam1 = 1` reduces the Weibull form to a simple saturating exponential in the ka form and to first-order release in the release form. The bare counterpart inside `model` is `gam1`.
- **Source aliases:**
  - `GAM1` / `GAMMA1` -- NONMEM `$THETA` convention used in Weibull-absorption control streams.
  - `SS` -- "sigmoidicity factor" in release-function papers (e.g. Perlstein 2026 Table 1). Note that `ss` on its own is a **reserved rxode2 symbol** (steady state) and cannot be used as a parameter or state name -- `rxode2` hard-errors with `'ss' cannot be a state or lhs expression` -- which is one reason a paper's `SS` / `SS1` notation must be renamed to `gam1` / `gam2`.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example, saturating-ka form), `Perlstein_2026_olanzapine_lai.R` (release-input form; `SS = 1.4`).
- **Notes:** Distinct from `lhill` (sigmoidal Emax / Imax exponent) and from `lgamma` (Friberg myelosuppression feedback / TGI growth exponents). The `gam1` suffix follows the NONMEM convention for Weibull-absorption sigmoidicity.

### lra2 (**canonical log-transformed second-process Weibull release rate-scaling parameter**)
- **Type:** log-transformed-pk
- **Role:** Log of the rate-scaling parameter of the **second** Weibull process in a multi-phase release input function (1 / time), the direct partner of `lra`. Used for long-acting-injectable depots whose in vivo release is described as a mixture of two parallel Weibull processes, `r(t) = frel * exp(-(ra * t)^gam1) + (1 - frel) * exp(-(ra2 * t)^gam2)`, where `r(t)` is the fraction of the dose still unreleased. The second process is typically the slower, more sigmoidal, sustained-release phase. The bare counterpart inside `model` is `ra2`.
- **Source aliases:**
  - `TD1` / `TD1_0` -- time to release 63.2% of the second process's dose fraction, the reciprocal of `ra2` (Perlstein 2026 Table 1). As with `lra`, spell the reciprocal out in the in-file comment.
  - `RA2` -- the natural NONMEM `$THETA` spelling when a control stream numbers the two processes.
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example; `TD1_0 = 323 h`, encoded as `lra2 <- log(1/323)`, with a linear dose effect `e_dose_ra2 = 0.0939 h/mg` applied on the reciprocal so the paper's printed additive form `TD1 = TD1_0 + TD1_1 * DOSE` is preserved exactly).
- **Notes:** The maintainers' ruling was explicit: a double-Weibull release input is the existing Weibull machinery applied twice, so it takes the registered `ra` / `gam1` stems plus numbered second-process partners, rather than a parallel `trel` / `ssrel` family. A third or later process would continue the numbering (`lra3` / `lgam3`). Distinct from `lkamax`, which has no analogue in the release-input form: a release mixture has no asymptotic rate constant, only a fraction split. Prior art with paper-local names: `Bonner_2015_gastric_emptying.R` implements the same double-Weibull mixture as `lgamma1` / `lbeta1` / `lgamma2` / `lbeta2` / `llogit_pr`; it is not retrofitted, per the register's standing rule that existing files are not migrated.

### lgam2 (**canonical log-transformed second-process Weibull release shape parameter**)
- **Type:** log-transformed-pk
- **Role:** Log of the unitless Weibull shape (sigmoidicity) parameter of the **second** release process, the direct partner of `lgam1` in the double-Weibull release input function described under `lra2`. The bare counterpart inside `model` is `gam2`.
- **Source aliases:**
  - `SS1` -- "sigmoidicity factor for the second process" (Perlstein 2026 Table 1). See the `lgam1` entry for why a paper's `SS` / `SS1` notation cannot be carried across literally.
  - `GAM2` / `GAMMA2` -- NONMEM `$THETA` convention.
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example; `SS1 = 3.25`, a markedly more sigmoidal second phase than the first process's `SS = 1.4`).
- **Notes:** Note the deliberate asymmetry in the numbering: the FIRST process keeps the unsuffixed-except-for-`1` NONMEM name `gam1` (which predates this entry) while its rate partner is the unnumbered `ra`, so a two-process release model reads `ra` / `gam1` then `ra2` / `gam2`. This is inherited from the Desai 2016 registration and is not worth churning existing files over.

### lra_<formulation>, lgam1_<formulation>, lra2_<formulation>, lgam2_<formulation>, logitfrel_<formulation> (**canonical formulation-suffixed fixed in vitro Weibull dissolution sets**)
- **Type:** log-transformed-pk
- **Role:** One fixed double-Weibull dissolution set per formulation, in a model that carries several formulations' in vitro release functions at once and picks one with `FORM_<drug>_<formulation>` indicators. Each member is the registered `lra` / `lgam1` / `lra2` / `lgam2` / `logitfrel` parameter with a lowercase formulation token appended; inside `model()` the selected set is assembled into the bare `ra` / `gam1` / `ra2` / `gam2` / `frel` (e.g. `ra <- exp(lra_slow) * form_slow + exp(lra_medium) * FORM_METHYLPHENIDATE_MEDIUM + ...`). Founding members: `lra_slow`, `lgam1_slow`, `lra2_slow`, `lgam2_slow`, `logitfrel_slow` and the `_medium` / `_fast` counterparts.
- **Source aliases:**
  - `TD`, `SS`, `TD1`, `SS1`, `FF` assigned per subject ID -- Gomeni 2019 NONMEM control stream (`IF(ID.EQ.1) THEN TD=0.186 ...`) and Table S2; `ra = 1 / TD`, `ra2 = 1 / TD1`.
- **Example models:** `Gomeni_2019_methylphenidate_ivivc.R` (founding example; Ritalin LA slow / medium / fast formulations, all fifteen values `fixed()` from the separate dissolution fit). Prior art: `Hopkins_2024_amisulpride.R` uses the same suffix pattern for a single Weibull per formulation (`lra_cr10`, `lra_ir`, ...).
- **Notes:** Ratified by the maintainers 2026-11-25 with the Gomeni 2019 extraction, together with the `FORM_<drug>_<formulation>` switches that select among the sets. Use this form when the formulations' sets are part of one fitted model (here, an IVIVC fitted jointly to all three formulations). A model of a single formulation, or one whose other formulations are hypothetical test products, keeps the unsuffixed names and documents the alternatives as `ini()` overrides (`Han_2023_budesonide_dissolution.R`). The formulation token is lowercase and names the product variant as the paper does (`slow`, `cr10`, `mups30`).

### livivc_tscale (**canonical log-transformed IVIVC time-scaling factor**)
- **Type:** log-transformed-pk
- **Role:** Log of the time-scaling factor `b2` of a Levy-type IVIVC time-scaling function, in which the in vivo release equals the in vitro release evaluated on a rescaled clock, `rvivo(t) = a1 + a2 * rvitro(tt)`, `tt = b1 + b2 * t^b3`. `b2` converts in vivo time into in vitro time: `b2 < 1` (with `b3 = 1`) means the in vivo release is slower than the dissolution test. Units are in vitro time per (in vivo time)^b3; dimensionless only when `b3 = 1`. The bare counterpart inside `model` is `ivivc_tscale`.
- **Source aliases:**
  - `b2`, `B2` -- Gomeni 2019 Eq. 3 / Eq. 10, Table S3 and NONMEM control stream ('time-scaling').
  - `Tscale` -- Kushwah 2021 Eq. 5 and Section 3.3.3 (Phoenix WinNonlin IVIVC Toolkit).
- **Example models:** `Gomeni_2019_methylphenidate_ivivc.R` (founding example; `B2 = 0.19` with `B3 = 2.24`), `Kushwah_2021_rivaroxaban.R` (`Tscale = 1.494` with a linear clock, `b3 = 1`).
- **Notes:** Ratified by the maintainers 2026-11-25 as part of the `ivivc_` family (`ivivc_int`, `ivivc_slope`, `ivivc_tshift`, `livivc_tscale`, `livivc_tshape`). The family keeps the general five-factor structure so a user can re-fit or override any factor; at `a1 = 0`, `a2 = 1`, `b1 = 0`, `b2 = 1`, `b3 = 1` the in vivo release equals the in vitro release. Distinct from `ra` / `ra2`, which scale time inside one Weibull process of the dissolution function itself; the IVIVC factor rescales the clock of the whole dissolution function.

### livivc_tshape (**canonical log-transformed IVIVC time-shaping exponent**)
- **Type:** log-transformed-pk
- **Role:** Log of the time-shaping exponent `b3` of the Levy-type IVIVC time-scaling function `tt = b1 + b2 * t^b3` (see `livivc_tscale`). `b3 > 1` makes the in vivo clock run slowly early and fast late relative to the dissolution test. Unitless. The bare counterpart inside `model` is `ivivc_tshape`.
- **Source aliases:**
  - `b3`, `B3` -- Gomeni 2019 Eq. 3 / Eq. 10, Table S3 and NONMEM control stream ('time-shaping factor').
- **Example models:** `Gomeni_2019_methylphenidate_ivivc.R` (founding example; `B3 = 2.24`), `Kushwah_2021_rivaroxaban.R` (`fixed(log(1))`: the Phoenix correlation is linear in time).
- **Notes:** Member of the `ivivc_` family ratified 2026-11-25; see `livivc_tscale`. Log-transformed because the exponent is strictly positive in any physical time scaling.

### ltpeak_invgauss1 (**canonical log-transformed peak time of the first inverse-Gaussian input density**)
- **Type:** log-transformed-pk
- **Role:** Log of the time (after the dose) at which the first inverse-Gaussian absorption input density reaches its maximum, in an input model written as a weighted sum of inverse-Gaussian densities, `IR(t) = Dose * (frel * IG1(t) + (1 - frel) * IG2(t))` with `IG(t) = sqrt(MAT / (2 * pi * CV^2 * t^3)) * exp(-(t - MAT)^2 / (2 * CV^2 * MAT * t))`. The density's mean absorption time follows from its peak time and dispersion, `MAT = tpeak / (sqrt(1 + 9/4 * CV^4) - 3/2 * CV^2)`. Bare counterpart inside `model` is `tpeak_invgauss1` (time).
- **Source aliases:**
  - `T1max`, `Tmax_1` -- Leven 2020 Table 3 and Appendix A MLXTRAN.
- **Example models:** `Leven_2020_roscovitine.R` (founding example; `T1max = 0.676 h`, shifted by `exp(0.680)` under concomitant proton-pump inhibitors).
- **Notes:** Parameterising each density by its peak time rather than its mean absorption time is the source paper's choice and is kept because the IIV and the covariate effect act on the peak time: `MAT` is a nonlinear function of `tpeak` and `CV` together, so re-expressing the model on `lmat` would change the published random-effect distribution. The `_invgauss<n>` suffix spells out the input family (not an abbreviation such as `_ig`) and numbers the density. Distinct from `ltmax_abs`, which is the maximum RATE of saturable Michaelis-Menten absorption and not a time, and from `lmat` / `lmtt`, which parameterise transit and mean-absorption-time models directly.

### ldtpeak_invgauss2 (**canonical log-transformed peak-time increment of the second inverse-Gaussian input density**)
- **Type:** log-transformed-pk
- **Role:** Log of the delay between the peaks of the first and the second inverse-Gaussian input densities, `tpeak_invgauss2 = tpeak_invgauss1 + dtpeak_invgauss2`. Encoding the second peak as a strictly positive increment keeps the two absorption phases ordered and non-overlapping. Bare counterpart inside `model` is `dtpeak_invgauss2` (time).
- **Source aliases:**
  - `dT2max`, `dTmax_2` -- Leven 2020 Table 3 and Appendix A MLXTRAN.
- **Example models:** `Leven_2020_roscovitine.R` (founding example; `dT2max = 1.04 h`).
- **Notes:** A third density would continue the numbering (`ldtpeak_invgauss3`, measured from the second peak).

### lcv_invgauss1, lcv_invgauss2 (**canonical log-transformed coefficients of variation of inverse-Gaussian input densities**)
- **Type:** log-transformed-pk
- **Role:** Log of the unitless coefficient of variation (relative dispersion) of the first and the second inverse-Gaussian absorption input densities; `CV^2` is the density's relative variance of absorption time. Larger values give a more skewed, longer-tailed input. Bare counterparts inside `model` are `cv_invgauss1` / `cv_invgauss2`.
- **Source aliases:**
  - `CV1` / `CV2`, `CV_1` / `CV_2` -- Leven 2020 Table 3 and Appendix A MLXTRAN.
- **Example models:** `Leven_2020_roscovitine.R` (founding example; `CV1 = 0.542`, `CV2 = 0.354`; the pre-systemic metabolite input shares `CV1`).
- **Notes:** Deliberately suffixed rather than a bare `lcv`, which would read as a generic coefficient of variation (for example of a random effect) rather than as a structural input-shape parameter.

### logitfrel (**canonical logit-transformed release-process fraction**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale encoding of the fraction of a dose entering the **first** process of a multi-phase release input function (unitless, bounded in (0, 1)); the remaining `1 - frel` enters the second process. Inside `model` the bare form is `frel = 1 / (1 + exp(-logitfrel_ind))` where `logitfrel_ind` collects the fixed effect, covariate shifts, and IIV on the logit scale -- so IIV is additive on the logit, not multiplicative. Collect the fixed effect and eta on their own line (`logitfrel_ind <- logitfrel + etalogitfrel`) so the term stays in a mu-referenced position; rxode2 otherwise warns that the eta defaulted to non-mu-referenced.
- **Source aliases:**
  - `FF` -- "fraction of the available dose released in the first process" (Perlstein 2026 Methods p. 4 and Table 1).
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example; `FF = 0.236`, encoded as `logitfrel <- log(0.236 / (1 - 0.236))`, with the rapid first process carrying 23.6% of the dose and the sustained second process the remaining 76.4%).
- **Notes:** The maintainers directed the **logit** scale specifically, rejecting a log-scale `lfrel`, for the reason already recorded under `logitfm` and `logitfdepot`: a log-scale encoding of a bounded quantity can leak above 1 under moderate eta or covariate values. Follows the `logit`-transform-prefix family (`logitffo`, `logitemax`, `logitfm`, `logitfdepot`). Distinct from `logitfdepot` / `lfdepot`, which is a **bioavailability** -- the fraction of the administered dose that reaches the depot at all -- whereas `logitfrel` splits an already-bioavailable dose between two parallel release kinetics; a model can legitimately carry both. Also distinct from `fr` ("fraction of MAT in transit delay"). Three or more processes would take `logitfrel2` etc., but a softmax / stick-breaking encoding should be considered at that point.

### lbeta_cl (**canonical log-transformed exponential-nonlinear-CL slope**)
- **Type:** log-transformed-pk
- **Role:** Log of the concentration-slope coefficient in an exponential-nonlinear-clearance function of the form `CL(C) = CL_0 * exp(beta_cl * C)`, where `CL_0` is the linear-scale clearance at C = 0 (encoded as the standard `lcl` parameter) and `C` is the observed drug concentration in the same units as the paper's Table. Used when the source paper describes a monotonically-increasing clearance-vs-concentration relationship arising from a saturable protein-binding buffer (e.g., FVIII / von Willebrand factor complex saturation at supraphysiological rFVIII doses). Larger `beta_cl` gives a steeper rise in CL with C; `beta_cl = 0` recovers linear elimination. The bare counterpart inside `model` is `beta_cl` (units of 1 / concentration).
- **Source aliases:**
  - `β` -- Greek letter used in Larsen 2018 Table 3 and Eq. 1.
- **Example models:** `Larsen_2018_factorviii_rat.R`, `Larsen_2018_factorviii_monkey.R` (founding examples; rat `beta_cl = 0.162 mL/IU`, monkey `beta_cl = 0.0355 mL/IU`, both fitting the exponential-nonlinear-CL form on total FVIII activity).
- **Notes:** Distinct from `lhill` (sigmoidal Emax / Imax exponent), `lgamma` (Friberg / TGI kinetic exponents), and `lvmax` / `km` (Michaelis-Menten saturable elimination — a different mathematical form). Choose `lbeta_cl` when the source paper explicitly parameterises CL as an exponential function of concentration; choose `lvmax` / `km` when the paper fits Michaelis-Menten saturation instead. The `_cl` suffix marks that the slope acts on clearance; parallel `beta_<param>` names are permitted for other parameters when a paper extends the exponential-nonlinear form to `V` or `Q`.

### lfhair (**canonical log-transformed fraction of plasma elimination deposited in hair**)
- **Type:** log-transformed-pk
- **Role:** Log of the unitless fraction of the drug eliminated from the central compartment that is deposited into a non-eliminating `hair` accumulation compartment, `d/dt(hair) <- fhair * kel * central`. The deposited fraction does not reduce plasma elimination (the hair term is a side branch of the elimination flux, not a separate clearance), so mass in `hair` is a running record of exposure. The bare counterpart inside `model` is `fhair`; covariate effects follow the standard `e_<cov>_fhair` shape.
- **Source aliases:**
  - `Frac` -- Ngara 2020 Equation 3 and Tables 3 / 5 ('amount of drug cleared into the hair as a proportion of the amount of drug in plasma at steady-state troughs').
- **Example models:** `Ngara_2020_atazanavir.R` (founding example; `lfhair = log(0.16)` with PsN-linear effects of occasion, adherence, BMI-for-age and caregiver), `Ngara_2020_ritonavir.R` (`lfhair = log(0.18)`, effects of occasion and adherence).
- **Notes:** Shares its shape with the `f<matrix>` family below (`lf<matrix>`, a secondary-matrix:plasma **concentration ratio** with no kinetics) but is a different quantity: `fhair` multiplies an elimination **flux** into a kinetic state, and the hair concentration is that state divided by `vhair`, not `fhair * Cc`. A paper that instead reports a hair:plasma concentration ratio as a time-invariant scale factor with no hair compartment belongs under `f<matrix>`, not here. Ngara 2020's own prose calls `Frac` a hair-to-plasma-trough ratio, but its Equation 3 makes it a fraction of the elimination flux, and the equation governs. Ratified by the maintainers with the Ngara 2020 extraction.

### lvhair (**canonical log-transformed apparent volume of the hair compartment**)
- **Type:** log-transformed-pk
- **Role:** Log of the apparent volume that converts the drug amount in the `hair` compartment into the observed hair concentration, `Chair <- hair / vhair`. The bare counterpart inside `model` is `vhair`.
- **Source aliases:**
  - `Vh` -- Ngara 2020 Equation 4 and Tables 3 / 5.
- **Example models:** `Ngara_2020_atazanavir.R`, `Ngara_2020_ritonavir.R` (founding examples; both `fixed(log(1))`, the paper fixing an estimate that was close to 1).
- **Notes:** With a single hair observation per occasion, `vhair` and `fhair` are not separately identifiable, which is why the founding paper fixed `vhair`. Its unit carries the hair-matrix unit bookkeeping (amount in the dose unit per volume, read against an assay reported per mass of hair), so record the conversion the paper assumes in the model's `units` field.

### lcmpr (**canonical log-transformed milk-to-plasma concentration ratio**)
- **Type:** log-transformed-pk
- **Role:** Log of the ratio of drug concentration in breast milk to the concentration in maternal plasma, used to derive a milk observable algebraically from the plasma compartment (`Cmilk <- cmpr * Cc`) when the source data are too sparse to support a separate milk compartment with its own transfer clearances. Unitless. May be estimated with IIV (`etalcmpr`) and may carry covariate effects, e.g. a power function of time postpartum during the colostrum period. The bare counterpart inside `model` is `cmpr`.
- **Source aliases:**
  - `MPRcon` -- Li 2023 ornidazole notation for the milk-to-plasma concentration ratio.
  - `MP` -- common lactation-literature shorthand for the milk:plasma ratio.
- **Example models:** `Li_2023_ornidazole.R` (founding example; `lcmpr = log(0.58)`, RSE 8.63%, IIV variance 0.327, power effect of time postpartum with exponent 1.37 centred on a back-solved median postpartum sampling time of 54 h).
- **Notes:** Distinct from the `lkp_<tissue>` partition-coefficient family (including `lkp_milk`) in that `cmpr` is an **estimated popPK parameter** fitted to paired maternal plasma and milk observations, whereas a `kp` is a physicochemically predicted or literature-fixed partition constant used inside a mechanistic distribution model. Use `cmpr` when the paper estimates a concentration ratio as a model parameter; use `kp_milk` when the paper supplies a milk:plasma partition coefficient as a mechanistic input to a milk compartment. Use an AUC-based ratio name only if the paper actually parameterises the model on an exposure ratio -- Li 2023 reports `MPRauc` as a derived simulation **output**, not a model parameter, and it is deliberately not encoded. Pair with the `Cmilk` observable and the `propSd_Cmilk` residual.

### lkp_adipose, lkp_brain, lkp_caseum_inner, lkp_caseum_outer, lkp_fat, lkp_heart, lkp_intestine, lkp_kidney, lkp_lesion, lkp_lesion_inner, lkp_lesion_outer, lkp_liver, lkp_lung, lkp_milk, lkp_muscle, lkp_other, lkp_rapidly_perfused, lkp_red_marrow, lkp_reproductive_organ, lkp_rest, lkp_skin, lkp_slowly_perfused, lkp_spleen, lkp_trachea, lkp_yellow_marrow (**canonical log-transformed tissue-to-plasma partition coefficients**)
- **Type:** log-transformed-pk
- **Role:** Log of the tissue-to-plasma (or tissue-to-blood) partition coefficient Kp for one named anatomical tissue, i.e. the equilibrium ratio of tissue concentration to plasma (or blood) concentration. Unitless. The family shape is `lkp_<tissue>`, where `<tissue>` is the same lowercase anatomical token used for the corresponding PBPK compartment name, so `lkp_liver` is the partition coefficient of the `liver` compartment. Each drives the perfusion- or permeability-limited distribution term for its tissue (e.g. `d/dt(liver) <- q_liver * (Cc - liver / vliver / kp_liver) -...`). The bare counterparts inside `model()` are `kp_<tissue>`, registered below. Usually fixed from the source paper's physicochemical predictions (Rodgers-Rowland, Poulin-Theil) or measured tissue:plasma ratios, but may be estimated when the paper fits them.
- **Source aliases:**
  - `Kp` -- near-universal PBPK notation, subscripted by tissue in the source tables.
  - `Kt` / `Ptp` -- tissue:plasma partition notation used by some perfusion-limited PBPK papers.
- **Example models:** `Levitt_2005_propofol_pbpk.R` (`lkp_adipose`, `lkp_brain`, `lkp_liver`, `lkp_intestine`, `lkp_rest`), `Mi_2023_cefquinome_pbpk.R` (`lkp_liver`, `lkp_kidney`, `lkp_lung`, `lkp_muscle`, `lkp_other`), `Kang_2023_artesunate_hamster_pbpk.R` and `Kang_2023_pyronaridine_hamster_pbpk.R` (`lkp_lung`, `lkp_trachea`, `lkp_other`, plus metabolite-suffixed `lkp_lung_dihydroart` etc.), `Tan_2021_cefadroxil_mouse_pbpk.R` and its rat / human siblings (thirteen tissues including `lkp_reproductive_organ`, `lkp_red_marrow` and `lkp_yellow_marrow`, the GastroPlus default tissues), `Amice_2021_nicotine_pbpk.R` (`lkp_fat`, `lkp_slowly_perfused`, `lkp_rapidly_perfused` for the `a_fat` / `a_slowly_perfused` / `a_rapidly_perfused` compartments, plus cotinine-suffixed `lkp_fat_cot` etc.).
- **Notes:** This entry formally registers a family that had been de-facto in use across the PBPK model files listed above since before the register existed; the members enumerated in the heading are those currently used, and a new anatomical tissue may be added to the heading without a fresh naming ruling so long as `<tissue>` matches the canonical compartment name in `compartment-names.md`. `lkp_milk` is the lactation member: the milk:plasma partition coefficient for mechanistic milk-compartment models. Distinct from `lkpu<n>`, which is a *cluster*-indexed unbound partition coefficient shared by several tissues rather than one named organ, and from `sf<n>`, which scales a predicted Kpu rather than replacing it. Distinct from `lcmpr` above, which is an estimated popPK milk:plasma **concentration ratio** rather than a mechanistic partition constant. Two existing names collide on prefix but are NOT members of this family and must not be read as partition coefficients: `lkp_f` and `lkp_hb` in `Li_2015_taspoglutide_mbma.R` are placebo-response rate constants for fasting plasma glucose and HbA1c, and `lkpin` / `lkpout` are precursor-pool turnover rate constants. Family registered 2026-08-05 alongside the Li 2023 ornidazole extraction; extended 2026-12-19 to tuberculosis lung-lesion penetration ratios (`lkp_lesion`, `lkp_lesion_outer`, `lkp_lesion_inner`, `lkp_caseum_outer`, `lkp_caseum_inner` alongside `lkp_lung` in `Strydom_2024_tbi223_combination.R` and `Strydom_2024_linezolid_combination.R`).

### lrate_lung, lrate_lesion, lrate_lesion_outer, lrate_lesion_inner, lrate_caseum, lrate_caseum_outer, lrate_caseum_inner (**canonical log-transformed plasma-to-site penetration rate constants**)
- **Type:** log-transformed-pk
- **Role:** Log of the first-order equilibration or penetration rate constant (1 / time) governing drug transfer into a non-depleting tuberculosis lung, cellular lesion, or caseum compartment (for example `d/dt(lesion) <- rate_lesion * (kp_lesion * Cc - lesion)`). The bare counterparts inside `model()` are `rate_<cmt>`, registered below.
- **Source aliases:**
  - `Rate cellular`, `Rate outer cellular`, `Rate inner cellular`, `Rate outer caseum`, `Rate inner caseum` -- Strydom 2024 Table 2.
- **Example models:** `Karakitsios_2024_rifampicin_rabbit_pbpk.R`, `Karakitsios_2024_rifampicin_human_fromRabbit_pbpk.R`, `Karakitsios_2024_moxifloxacin_rabbit_pbpk.R`, `Karakitsios_2024_moxifloxacin_human_fromRabbit_pbpk.R`, `Karakitsios_2024_pyrazinamide_mouse_pbpk.R`, `Karakitsios_2024_pyrazinamide_human_fromMouse_pbpk.R` (`lrate_lesion`, `lrate_caseum`), `Strydom_2024_tbi223_combination.R`, `Strydom_2024_linezolid_combination.R` (`lrate_lung`, `lrate_lesion`, `lrate_lesion_outer`, `lrate_lesion_inner`, `lrate_caseum_outer`, `lrate_caseum_inner`).
- **Notes:** Ratified 2026-12-19. Pairs with the `lkp_<cmt>` equilibrium penetration ratios for site-of-action lesion models.

### lfuA, lkfu, lfuB (**canonical log-transformed mono-exponentially decaying free fraction**)
- **Type:** log-transformed-pk
- **Role:** Three-parameter description of a plasma free (unbound) fraction that decays exponentially after each dose towards a non-zero floor, the shape produced by irreversible, time-dependent plasma protein binding. `lfuA` is the log amplitude of the time-decaying component (unitless), `lkfu` the log first-order rate constant of the binding decay (1 / time), and `lfuB` the log time-independent, asymptotic free fraction (unitless). The bare counterparts inside `model` are `fuA`, `kfu` and `fuB`, combined as `fu <- fuA * exp(-kfu * tad(<cmt>)) + fuB`, so the free fraction starts each dosing interval at `fuA + fuB` and decays towards `fuB`. The decay clock is time **after the last dose**, so it must be driven by `tad(<cmt>)` rather than by `t`.
- **Source aliases:**
  - `fp0_A`, `alpha`, `fp0_B` -- used in `Yamada_2025_oxaliplatin.R` (Yamada 2025 Article Equation b, `fp = fp0_A * exp(-alpha * TALD) + fp0_B`, where `fp` is the free fraction of platinum in plasma and `TALD` is time after the start of infusion of the last dose).
- **Example models:** `Yamada_2025_oxaliplatin.R` (simultaneous free + total plasma platinum after oxaliplatin; `fp = 0.194 * exp(-0.0393 * TALD) + 0.0318`, all three estimated, with IIV on `fp0_A` and `fp0_B` but none on `alpha` -- founding example).
- **Notes:** Distinct from `lbfu` (not itself a canonical in this register), which is the **linear** time-varying unbound-fraction slope of the form `fu = fu_ref + bfu * (t - t_ref)` anchored to a study-level reference time and usually fixed from literature. Choose between the two by the source paper's own printed equation, not by convenience: `lbfu` for a linear drift with a literature-fixed slope, this family for an estimated exponential decay re-started by each dose. Unlike `lbfu`, these three are normally estimated, because a paper that fits free and total concentrations simultaneously identifies them directly from the free:total ratio. Characteristic of platinum drugs, whose binding to plasma protein is irreversible and time dependent rather than a rapid reversible equilibrium; do not reuse this family for concentration-dependent (saturable) binding, which needs a capacity/affinity parameterisation instead.

### lkst (**canonical log-transformed gastric emptying rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for gastric emptying (1 / time): transit of gastric contents out of the stomach. Usually the contents are drug, moving out of a `stomach` compartment into the first intestinal segment / intestinal lumen in oral PBPK models that resolve the gastric and intestinal lumen as explicit states. The same name covers the emptying of any other gastric contents, such as a meal emptying from a `food` state (`d/dt(food) <- -kst * food`, `Jung_2026_pcab_mbma.R`). The bare counterpart inside `model` is `kst`. Founding member of the lumped gastrointestinal transit family below.
- **Source aliases:**
  - `Kst` -- used in `Ai_2024_ractopamine_goat_pbpk.R`; also Sun 2026 Table 2 ("gastric emptying rate constant", 0.8 /h) and the Supporting Information Berkeley Madonna listing (`RAST = RDOSEoral - Kst * AST`).
  - `kst`, `k_st`, `KST` -- generic acslX / Berkeley-Madonna spellings.
  - `Kg`, `KG` -- Jung 2026 Table 2 No. 6 ('K g (1/h)', gastric emptying of food) and the Data S2 control stream (`DADT(4) = -KG*A(4)`).
- **Example models:** `Ai_2024_ractopamine_goat_pbpk.R` (`Kst` = 0.0910 1/h, gastric contents into gut lumen in goats; founding example), `Yang_2025_matrine_pig_pbpk.R` (`kst` = 0.8545 1/h, reconstructed gastric depot into the sampled intestinal lumen in pigs), `Sun_2026_tilmicosin_pbpk.R` (`Kst` = 0.8 1/h in swine), `Maskawa_2025_vancomycin_mouse_firstorder.R` (`k_a` = 0.32 1/h, mouse stomach into `cecum`), `Jung_2026_pcab_mbma.R` (`Kg` = 1.82 1/h, gastric emptying of a meal from the `food` state, which drives a food stimulus on intragastric pH).
- **Notes:** Distinct from `lka`, which moves drug from a depot into the *systemic* circulation; `lkst` moves drug between two luminal compartments and is not an absorption term. Precedent existed in the repository before ratification -- `Ai_2024_ractopamine_goat_pbpk.R` already carried `lkst` in `ini()`, and `Luo_2024_*_pbpk.R`, `Back_2018_fenofibrate.R` and `Guiastrennec_2016_gastric_emptying.R` carried the same concept as `model()` literals named `kt_sto` / `kg`. Register the constant in `ini()` rather than burying it as a `model()` literal whenever the source paper optimised it, so that half of one optimisation is not hidden from the reader.

### lk0 (**canonical log-transformed body-weight-scaled stomach absorption rate constant of a PFAS PBPK model**)
- **Type:** log-transformed-pk
- **Role:** Log of the body-weight-scaled first-order rate constant `K0C` (1 / h / kg^-0.25) for absorption of drug from the `stomach` lumen into the liver in the Loccisano / Chou / Zhang family of PFAS whole-body PBPK models. `model()` rebuilds the bare constant `K0C <- exp(lk0)` and scales it by body weight, `K0 <- K0C * WT^(-0.25)`, so the stomach loses drug by absorption and by gastric emptying in parallel: `d/dt(stomach) <- -K0 * stomach - GE * stomach`, with `K0 * stomach` entering the liver.
- **Source aliases:**
  - `K0C` -- the Berkeley Madonna / acslX parameter name in the Chou 2021 and Zhang 2024 code and tables (`K0C` scaled, `K0` per individual).
- **Example models:** `Chou_2021_pfos_human_prepregnant_pbpk.R` (founding example; `K0C` = 1 fixed, Table 2), `Chou_2021_pfos_human_gestational_pbpk.R`, `Chou_2021_pfos_human_lactational_pbpk.R`, `Chou_2021_pfos_rat_prepregnant_pbpk.R`, `Chou_2021_pfos_rat_gestational_pbpk.R`, `Chou_2021_pfos_rat_lactational_pbpk.R`, `Zhang_2024_f53b_human_pbpk.R` (`K0C` = 0.774), `Zhang_2024_f53b_human_prepregnancy_pbpk.R` (0.827), `Zhang_2024_f53b_mouse_pbpk.R` (5.42, calibrated).
- **Notes:** Registered 2026-12-09, recording a name already in use in these nine models. **A first-order rate, despite the `0`**: the `0` is the source's compartment index for the stomach, not a zero-order marker. A zero-order input rate is `lr_<compartment>` and a zero-order production rate is `lkin`. Distinct from `lka_<segment>` (a plain 1 / time absorption rate constant): `lk0` is per kg^-0.25 and needs the body-weight scaling in `model()`. Distinct also from `lk0_elimination`, the zero-order elimination rate of the Grisic 2020 cetuximab model. Not for zero-order cell production: `Park_2025_cd19_cart_sle_qsp.R` used `lk0_<state>` for that and was renamed to `lkin_<state>` 2026-12-11 (maintainers' ruling 2026-12-10), so `lk0` has only the PFAS meaning.

### lkt_duodenum (**canonical log-transformed duodenal transit rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for luminal transit out of the `duodenum` into the next small-intestinal segment (1 / time).
- **Source aliases:**
  - `Kd` -- Sun 2026 Table 2 ("duodenal transit rate constant", 2.2 /h) and the Supporting Information listing (`RDI = Kst * AST - Kd * ADI - Ka1 * ADI + Rmet`).
- **Example models:** `Sun_2026_tilmicosin_pbpk.R` (founding example).
- **Notes:** Paired with `lka_duodenum`, which drains the same compartment by absorption rather than by transit; the two compete for the duodenal amount and must not be conflated. Named `lkt_<segment>` (transit out of the named segment) so the family extends to any resolved luminal segment.

### lkt_ileocolic (**canonical log-transformed ileocolic transit rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for luminal transit across the ileocolic junction, i.e. out of the small intestine into the large intestine (1 / time).
- **Source aliases:**
  - `Kint` -- Sun 2026 Table 2 ("ileocolic transit rate constant", 2.0 /h) and the Supporting Information listing (`ROSI = Kdm * ADI - Ka2 * AOSI - Kint * AOSI`).
- **Example models:** `Sun_2026_tilmicosin_pbpk.R` (founding example).
- **Notes:** Named for the anatomical junction it crosses rather than for the donating segment, following the source paper's own term, so the name stays correct whether the donor is a lumped `a_small_intestine` or a resolved `ileum`.

### lka_duodenum (**canonical log-transformed duodenal absorption rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for absorption of drug out of the `duodenum` lumen into the systemic or portal circulation (1 / time). Segment-resolved counterpart of `lka`.
- **Source aliases:**
  - `Ka1` -- Sun 2026 Table 2 ("duodenal absorption rate constant", 0.8 /h) and the Supporting Information listing (`RAO = Ka1 * ADI + Ka2 * AOSI`).
- **Example models:** `Sun_2026_tilmicosin_pbpk.R` (founding example).
- **Notes:** Use the segment-suffixed `lka_<segment>` form only when the model resolves more than one absorbing luminal segment with distinct rate constants; a single-site oral model keeps the plain `lka`.

### lka_gluteal, lka_thigh, lfdepot_thigh (**canonical site-resolved intramuscular absorption parameters**)
- **Type:** log-transformed-pk
- **Role:** `lka_gluteal` and `lka_thigh` are the first-order absorption rate constants (1 / time) out of the compartments `depot_im_gluteal` and `depot_im_thigh`; `lfdepot_thigh` is the bioavailability of a thigh injection relative to a gluteal one. Bare forms inside `model()` are `ka_gluteal`, `ka_thigh` and `f(depot_im_thigh)`. The suffix is the bare site token: the `im_` infix of the compartment names is dropped, as `lka_duodenum` drops the `a_` of `a_duodenum`.
- **Source aliases:**
  - `KA gluteal` / `KA2`, `KA thigh` / `KA3`, `F thigh/gluteal` / `F3` -- Han 2024 Table 2 and Supplemental Table.
- **Example models:** `Han_2024_cabotegravir.R` (founding example; `lka_gluteal = fixed(log(0.000733))`, `lfdepot_thigh = log(0.899)`, with the oral route on `lka_oral` / `lfdepot_oral`). That model has no `lka_thigh` in `ini()`: its typical thigh rate is the typical gluteal rate PLUS an increment `dka_thigh` (Supplemental Table `TV_KA3 = TV_KA2 + THETA1`), which has no log-scale form, so the thigh eta keeps the name `etalka_thigh`.
- **Notes:** The gluteal depot is the bioavailability reference of the apparent parameters in the founding example, so there is no `lfdepot_gluteal`. Ratified by the maintainers 2026-09-11.

### lka_brain, ka_brain (**canonical log-transformed absorption rate constant out of the nose-to-brain depot**)
- **Type:** log-transformed-pk
- **Role:** First-order absorption rate constant (1 / time) out of the canonical intranasal direct-to-brain depot `depot_brain` into the `brain` compartment. A site-resolved member of the constant-`ka` shape, named by the compartment it drains in the way `lka_gluteal` / `lka_thigh` are; the bare form `ka_brain` is used inside `model()`.
- **Source aliases:**
  - `ka` ("brain absorption constant") -- Kaikousidis 2023 Tables 3 and 4, the rate out of the 'Abs' compartment at the end of the delayed nose-to-brain transit chain (Figure 4).
- **Example models:** `Kaikousidis_2023_donepezil_intranasal_meandata_mouse.R` (`ka = 0.173 1/min`), `Kaikousidis_2023_donepezil_intranasal_rawdata_mouse.R`, `Kaikousidis_2023_donepezil_combined_mouse.R`.
- **Notes:** Distinct from `lka`, the systemic (gut-to-blood) absorption rate, which a model with both routes carries alongside it. `Stevens_2012_remoxipride.R` encodes the same depot-to-brain step as the paper-named `lk24`.

### lka_small_intestine (**canonical log-transformed lumped small-intestinal absorption rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for absorption out of the lumped post-duodenal small intestine (`a_small_intestine`) into the systemic or portal circulation (1 / time). Sibling of `lka_duodenum`.
- **Source aliases:**
  - `Ka2` -- Sun 2026 Table 2 ("remaining small intestinal absorption rate constant", 0.007 /h) and the Supporting Information listing (`RAO = Ka1 * ADI + Ka2 * AOSI`).
- **Example models:** `Sun_2026_tilmicosin_pbpk.R` (founding example).
- **Notes:** Segment suffix matches the compartment it drains, so it is `_small_intestine` (lumped) rather than `_jejunum` / `_ileum` (resolved).

### lka_rectum (**canonical log-transformed transfer rate constant from the gut lumen into rectal tissue**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant (1 / time) moving unabsorbed drug from the last stage of a gut-transit chain into the `rectum` mucosal-tissue compartment, in parallel with `kel_gut` (loss out of the body). The bare form `ka_rectum` is used inside `model()`. The suffix names the receiving compartment, as `lka_brain` does for the nose-to-brain route.
- **Source aliases:**
  - `Kga` -- Leung 2023 Table 1 and Figure 1 ("transfer rate of drug from gut to rectal compartment").
- **Example models:** `Leung_2023_tenofovir.R` (0.0589 1/h), `Leung_2023_emtricitabine.R` (1 1/h, fixed).
- **Notes:** Ratified by the maintainers 2026-11-06 with the Leung 2023 extraction (PMC10725258). Distinct from `lka_duodenum` / `lka_small_intestine`, which absorb out of a luminal segment into the circulation; here the destination is the rectal mucosa, not plasma.

### lka_postdosefast_inf (**canonical log-transformed absorption rate constant approached at long post-dose fasting**)
- **Type:** log-transformed-pk
- **Role:** Log of the asymptote (1 / time) that the oral absorption rate constant approaches as the post-dose fasting time `DUR_POSTDOSE_FAST` grows, in `ka = ((ka - ka_postdosefast_inf) * exp(-e_postdosefast_ka * (DUR_POSTDOSE_FAST - Tref)) + ka_postdosefast_inf) * exp(etalka)`, where the ordinary `lka` is the value at the reference fasting time `Tref`. The bare form `ka_postdosefast_inf` is used inside `model()`. The companion rate `e_postdosefast_ka` (1 / min) follows the `e_<covariate>_<parameter>` covariate-effect family.
- **Source aliases:**
  - `theta_ka,long.fast` -- Overgaard 2021 Eq. 1; ESM Table 1 row "Absorption rate at long-term fasting" (1.35 1/h).
- **Example models:** `Overgaard_2021_semaglutide.R` (founding example; ka 2.09 1/h at 30 min falling towards 1.35 1/h).
- **Notes:** Ratified by the maintainers 2026-12-07 with the Overgaard 2021 extraction (PMC8505367). The `postdosefast` token ties the name to the `DUR_POSTDOSE_FAST` covariate, and `_inf` marks the long-time asymptote as in `cl_exp_inf` / `fdepot_exp_inf`. Distinct from the `_exp_` family, whose asymptote is in time since the first dose rather than in a per-dose covariate.

### lkf (**canonical log-transformed faecal excretion rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for excretion of drug from the terminal luminal compartment into faeces (1 / time). Drains `a_large_intestine` into the `a_feces` sink.
- **Source aliases:**
  - `Kf` -- Sun 2026 Table 2 ("fecal excretion rate", 0.05 /h) and the Supporting Information listing (`Rf = Kf * ALI`).
- **Example models:** `Sun_2026_tilmicosin_pbpk.R` (founding example).
- **Notes:** A transit constant out of the body, not a clearance: it multiplies a luminal *amount*, so it carries units of 1 / time rather than volume / time. Distinct from `lcl_nonren`, which is the hepatobiliary clearance feeding drug *into* the gut.

---

### lkfec (**canonical log-transformed faecal excretion rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for unabsorbed drug leaving the intestinal lumen as faeces, competing with absorption out of the same compartment (1 / time). The bare counterpart inside `model` is `kfec`.
- **Source aliases:**
  - `ke` -- used in `Yang_2025_matrine_pig_pbpk.R`.
  - `Kgut`, `kgut`, `kint`, `kF`, `k_e` -- generic spellings; note that `Kgut` / `kint` name the compartment or the interval, not the process.
- **Example models:** `Yang_2025_matrine_pig_pbpk.R` (`ke` = 0.007358 1/h, unabsorbed matrine leaving the pig intestinal lumen; founding example), `Maskawa_2025_vancomycin_mouse.R` (`k_e` = 0.41 1/h, non-absorbed vancomycin leaving the mouse cecum, which no absorption route competes with).
- **Notes:** `lkfec` was chosen over the alternative `lkgut` because it names the **process** -- excretion out of the gut lumen to faeces -- rather than the compartment; `lkgut` would read to a later user as a general gut-transit rate and could be misapplied to the absorption or the emptying step. `lkgut` remains in `Yang_2023_diclazuril_chicken_pbpk.R` and `Ai_2024_ractopamine_goat_pbpk.R` as an unregistered legacy spelling that predates this entry; use `lkfec` in new models. Do **not** mint a gut-specific absorption name for the competing route out of the same compartment -- that remains the ordinary canonical `lka`.

### lkbile (**canonical log-transformed biliary excretion rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for **parent drug** leaving the `liver` compartment by biliary excretion, either into `gut_lumen` (enterohepatic recirculation) or into a terminal faecal / bile sink (1 / time). The bare counterpart inside `model` is `kbile`.
- **Source aliases:**
  - `KbileC` -- used in `Zhang_2024_f53b_mouse_pbpk.R`.
  - `kbi` -- used in `Yang_2025_matrine_pig_pbpk.R`.
  - `kb` -- used in `OrtizZacarias_2018_fosfomycin_oral.R` (Table 1, "kb, rate constant biliary elimination").
  - `Kbile`, `k_bi` -- generic spellings.
- **Example models:** `Zhang_2024_f53b_mouse_pbpk.R` (`KbileC` = 0.00001, allometrically scaled terminal biliary elimination from liver to faeces; founding example), `Yang_2025_matrine_pig_pbpk.R` (`kbi` = 0.05835 1/h, liver back into the intestinal lumen, which is what produces the observed two-phase luminal decay), `OrtizZacarias_2018_fosfomycin_oral.R` (`kb` = 0.50 1/h; the first COMPARTMENTAL rather than PBPK example -- see Notes).
- **Notes:** Deliberately **not** `kbm`, and `kbm` must not be widened to cover this case: `kbm` is registered as the biliary-*metabolite* excretion rate constant, moving a **metabolite** out of a **plasma / central** compartment, whereas `lkbile` moves **parent drug** out of **`liver`**. Broadening `kbm` would silently change the meaning of an existing entry that `Hamren_2008_tesaglitazar.R` depends on. The two can coexist in one model: a parent drug excreted in bile via `lkbile` and its glucuronide returned via `kbm` / `kicv`. The **`liver` source compartment is a property of the PBPK founding examples, not a constraint on the canonical**: a classical compartmental model that carries no explicit hepatic state drains parent drug to bile straight out of `central`, and that is still `lkbile`. `OrtizZacarias_2018_fosfomycin_oral.R` is the founding example of that case; the parent-versus-metabolite boundary against `kbm` is unaffected, because the analyte there is still parent drug. When the model has no `liver` state, say so in the parameter's `label()` so a reader is not left looking for one.

### lkreab (**canonical log-transformed intestinal reabsorption rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for the **return leg** of enterohepatic recycling: drug moving out of `gut_lumen` back into the perfused `gut` tissue after biliary delivery, and thence into the systemic circulation (1 / time). The bare counterpart inside `model` is `kreab`. It is the competing route out of `gut_lumen` against faecal transit (`lkfec`), so a model carrying enterohepatic recycling normally carries both. Where the source tabulates a body-weight-scaling coefficient rather than a rate, `ini()` holds the coefficient and `model()` applies the exponent (Law 2017: `kreab = krac * BW^-0.3`).
- **Source aliases:**
  - `krac` / `k_ra` -- Law et al. (2017) Table 3 (rat) and Table 5 (human), Appendix eqs A6-A7; `krac` is the body-weight scaling coefficient of `k_ra`.
  - `kr` -- the spelling used in the `gut_lumen` entry of `compartment-names.md` and hard-coded as a `model()` constant in the `Ramachandran_2023_*_pbpk.R` family (`kr <- 0.17` in `Ramachandran_2023_rifampicin_pbpk.R` only; the ethambutol, isoniazid and pyrazinamide siblings carry `kr <- 0`, i.e. the recycling arm switched off).
- **Example models:** `Law_2017_egcg_rat_pbpk.R` (founding example; `krac` = 0.67 /min per kg^-0.3), `Law_2017_ecg_rat_pbpk.R` (0.41), `Law_2017_ec_rat_pbpk.R` (13.40), `Law_2017_egcg_human_pbpk.R`, `Law_2017_egc_human_pbpk.R`, `Law_2017_ec_human_pbpk.R` (0.18 /h per kg^-0.3).
- **Notes:** Registered by the maintainers' ruling 2026-09-21 (PMC5464336). The concept already existed in the library -- the `gut_lumen` compartment entry names it `kr` and the Ramachandran 2023 models hard-code it -- but had never been given a canonical, so it is named here rather than left to per-paper spelling. Distinct from `lka`, which is the **first-pass** absorption of the administered dose and is normally a different rate reached from `depot` rather than from `gut_lumen`; a model with enterohepatic recycling carries both, and collapsing them would erase the paper's distinction between the initial absorption site and the colonic reabsorption site. Distinct from `lkfec` (the competing exit) and from `lkbile` (the upstream hepatic step that fills the lumen). Pairs with `lmtt_bile` and the `bile_transit<n>` chain when the source imposes a bile-duct transport delay. A model whose source sets the reabsorption rate to exactly zero (three of the four `Ramachandran_2023_*` models do) should keep the `kr <- 0` constant in `model()` rather than migrate to `lkreab`, because `fixed(log(0))` is `-Inf` and not a usable `ini()` entry.

### lvbmax (**canonical log-transformed maximum fractional volume reduction from saturable binding**)
- **Type:** log-transformed-pk
- **Role:** Log-scale maximum fraction by which the central volume of distribution is reduced once the hypothetical saturable binding sites are fully occupied, in an *empirical binding* model that expresses `Vc` as a decreasing Emax function of the amount in the central compartment: `Vc = V0 * (1 - vbmax * Ac / (Ac + vba50))`. Dimensionless and bounded on (0, 1); the canonical `lvc` carries `V0`, the volume at zero central amount, and `V0 * (1 - vbmax)` is the fully saturated asymptote. The bare counterpart inside `model` is `vbmax`.
- **Source aliases:**
  - `VLmax` -- used in `SchaedeliStark_2024_balovaptan.R` (Table 2, Fig. 3).
- **Example models:** `SchaedeliStark_2024_balovaptan.R` (`VLmax` = 0.805; founding example).
- **Notes:** Paired with `lvba50`. The role-based spelling was chosen over the source symbol `VLmax` so that a reader who has not read the founding paper can tell what the parameter does. Distinct from `lbmax`, the maximum binding *capacity* of an explicit binding compartment with real mass transfer: the empirical binding model has **no** binding compartment and moves no mass, it only shrinks the volume the central amount is divided by. Distinct too from `limax` and the Emax / Imax family, which scale a *rate*; this scales a *volume*.

### lvba50 (**canonical log-transformed central amount at half the maximum saturable-binding volume reduction**)
- **Type:** log-transformed-pk
- **Role:** Log-scale amount of drug in the central compartment at which the empirical-binding volume reduction reaches half of `vbmax` (amount). Functionally an `A50`, but expressed in amount-in-compartment units rather than concentration because the volume it feeds is itself a function of that amount and so cannot be used to form a concentration without circularity. The bare counterpart inside `model` is `vba50`.
- **Source aliases:**
  - `VLA50` -- used in `SchaedeliStark_2024_balovaptan.R` (Table 2, Fig. 3).
- **Example models:** `SchaedeliStark_2024_balovaptan.R` (`VLA50` = 3.36 mg; founding example).
- **Notes:** Paired with `lvbmax`; same amount-versus-concentration reasoning as `lkt_abs`. Table 2 of the founding paper prints the unit as `ug`, but the value is in mg -- the ug reading saturates the term at every clinical dose and abolishes the non-linearity the model exists to describe. Recorded as an erratum in that model's vignette.

### lkgutex (**canonical log-transformed gut extraction rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant for first-pass gut-wall extraction (metabolism or efflux) of drug out of the oral absorption compartment, competing with absorption out of that same compartment and so reducing bioavailability (1 / time). The bare counterpart inside `model` is `kgutex`.
- **Source aliases:**
  - `Kgut` -- used in `SchaedeliStark_2024_balovaptan.R` (Table 2, Fig. 3).
- **Example models:** `SchaedeliStark_2024_balovaptan.R` (`Kgut` = 1.89 1/h, gated by a `moderator1` turnover pool so extraction is large on the first dose and negligible once repeated dosing suppresses the pool; founding example).
- **Notes:** Named for the **process**, following the same rule that produced `lkfec`, and deliberately distinct from all three of its neighbours. `lkfec` is faecal excretion of *unabsorbed* drug out of a `gut_lumen` compartment -- a different fate out of a different compartment. `lka` remains the name of the competing *absorptive* route out of the same compartment. `lkgut` is an unregistered legacy spelling (`Yang_2023_diclazuril_chicken_pbpk.R`, `Ai_2024_ractopamine_goat_pbpk.R`) that names the compartment rather than the process and must not be used in new models. `Kgut` is also listed as a source alias on `lkfec`; disambiguate by what the rate does -- extraction across the gut wall is `lkgutex`, excretion to faeces is `lkfec`.

---

### lratio_pbmc_central (**canonical log-transformed PBMC:central (whole-blood) concentration ratio**)
- **Type:** log-transformed-pk
- **Role:** Log of the fitted, unitless ratio of the drug concentration in peripheral blood mononuclear cells to the concentration in the central compartment, used to derive a PBMC observable algebraically when distribution into the cells is instantaneous (`Cpbmc <- ratio_pbmc_central * Cc`) and there is therefore no PBMC ODE state. May carry IIV (`etalratio_pbmc_central`, optionally Box-Cox transformed via `boxcox_lratio_pbmc_central`) and covariate effects. The bare counterpart inside `model` is `ratio_pbmc_central`.
- **Source aliases:**
  - `R_C:PBMC` -- Agergaard 2025 tacrolimus ('extent of tacrolimus distribution into PBMC').
- **Example models:** `Agergaard_2025_tacrolimus.R` (founding example; `lratio_pbmc_central = log(1.96)`, RSE 4.97%, for a CYP3A5 expresser carrying at least one NR1I2-25385 C allele; IIV 37.8% Box-Cox transformed with lambda -2.50; fractional shifts +0.424 for CYP3A5 non-expressers and +0.607 for NR1I2-25385 TT, and a 0.709 multiplier for erythrocyte-contaminated samples).
- **Notes:** Founds the `lratio_<numerator>_<denominator>` family, ratified by the maintainers on 2026-09-11: the name states both what is divided and what it is divided by, where `lcmpr` and `f<matrix>` leave the denominator implicit. `<numerator>` and `<denominator>` are canonical compartment stems (`pbmc`, `central`, ...). Future fitted concentration ratios between two matrices that are not kinetically distinct should follow the same shape. Overlaps in meaning with the older `f<matrix>` secondary-matrix scale factor (`fsaliva`, `fcortical`) and with the lactation-scoped `lcmpr`; those entries are left as they are. Distinct from `lkp_<tissue>` (predicted or literature-fixed partition constants feeding a tissue ODE) and from `lkinf_pbmc` (a rate constant into a PBMC ODE state, used when PBMC uptake is not instantaneous). Pair with the `Cpbmc` observable and a `propSd_Cpbmc` residual.

### lratio_plasma_central (**canonical log-transformed plasma:central concentration ratio, central = dried-blood-spot / whole blood**)
- **Type:** log-transformed-pk
- **Role:** Log of the fitted, unitless ratio that converts the concentration of a central compartment fitted to dried-blood-spot (capillary whole-blood) data into a venous plasma concentration, `Cc_plasma <- ratio_plasma_central * Cc`, with no separate plasma state. May carry IIV (`etalratio_plasma_central`). The bare counterpart inside `model` is `ratio_plasma_central`.
- **Source aliases:**
  - `Ratio in plasma to in DBS` -- Mukap 2025 amoxicillin Table 2.
- **Example models:** `Mukap_2025_amoxicillin.R` (founding example; 0.783, RSE 7%, IIV 47.7%; plasma = ratio x DBS encoded as the paper prints it, although its paired samples (DBS/plasma 0.48) indicate DBS = ratio x plasma -- see that model's vignette).
- **Notes:** Member of the `lratio_<numerator>_<denominator>` family founded by `lratio_pbmc_central`: numerator `plasma` (the `plasma` suffix of the paired `Cc_plasma` output), denominator the `central` compartment, whose matrix here is whole blood. Use it when a paper fits the PK model to DBS or whole blood and maps a secondary plasma sample through an estimated scale factor. A model that fits plasma and derives a DBS or whole-blood output would use the reverse orientation, `lratio_<blood-matrix>_central`. Distinct from a mechanistic blood-to-plasma ratio derived from haematocrit and red-cell partitioning, which is a physiologic constant rather than an estimated scale factor.

### lfdepot_exp_kdes (**canonical log-transformed decay-rate constant of a time-varying relative bioavailability**)
- **Type:** log-transformed-pk
- **Role:** Log-scale rate constant governing how fast a time-varying relative bioavailability relaxes from its value at the first dose toward its steady-state asymptote, in the `_exp_` family form `fdepot(t) = fdepot_exp_inf + fdepot_exp_component * exp(-fdepot_exp_kdes * t)` (1 / time), with `t` the time since the first dose (`T_FIRSTDOSE`). `log(2) / fdepot_exp_kdes` is the half-life of the transition.
- **Source aliases:**
  - `lambda` -- Tate 2018 Eq. 5 and Table 3 ('rate at which steady-state relative bioavailability is attained').
- **Example models:** `Tate_2018_abemaciclib.R` (founding example; `lfdepot_exp_kdes = log(0.00197)` 1/h, a 14.7-day half-life for the fall of abemaciclib Frel from 1 at the first dose to a dose-dependent steady-state value).
- **Notes:** The bioavailability counterpart of `cl_exp_kdes` and `lkel_exp_kdes`; the `_exp_` family transposed to `fdepot` by maintainers' ruling 2026-09-21. Bare form `fdepot_exp_kdes`. Distinct from the `T_FIRSTDOSE`-driven `k_tfirstdose` of `Eechoute_2012_imatinib.R`, which is shared between `ka` and `F` and is expressed per day.

### lvmax_exp_kdes (**canonical log-transformed decay-rate constant of a time-varying Michaelis-Menten Vmax**)
- **Type:** log-transformed-pk
- **Role:** Log-scale first-order rate constant at which a Michaelis-Menten maximum elimination rate decays multiplicatively toward zero, in the form `vmax(t) = vmax * exp(-vmax_exp_kdes * t)` consumed as `vmax(t) * Cc / (km + Cc)` (1 / time). `log(2) / vmax_exp_kdes` is the half-life of the saturable pathway.
- **Source aliases:**
  - `lambda1` -- used in `Ferl_2018_mosunetuzumab_cyno.R`, `Ferl_2018_mosunetuzumab_cyno_covariates.R`, `Ferl_2018_mosunetuzumab_human.R` (paper `V_max(t) = V_max^0 * exp(-lambda1 * t)`).
- **Example models:** `Ferl_2018_mosunetuzumab_cyno.R` (founding example; `lvmax_exp_kdes = log(0.144)`, a 4.8-day half-life of the saturable elimination of an anti-CD20/CD3 T-cell-dependent bispecific antibody in cynomolgus monkeys, alongside a separate `cl_exp_kdes = 10.1 1/day` on the decaying linear clearance), `Ferl_2018_mosunetuzumab_cyno_covariates.R`, `Ferl_2018_mosunetuzumab_human.R`.
- **Notes:** Third member of the `_exp_kdes` role-token family after `cl_exp_kdes` and `kel_exp_kdes`, ratified by the maintainers 2026-09-22. Distinct from `kel_exp_kdes`, which relaxes a rate *constant* toward a non-zero asymptote; here a maximum *rate* (amount / time) falls to zero, so the model needs no `_inf` / `_component` split and keeps the bare `vmax` as the value at t = 0. A model can carry `cl_exp_kdes` and `vmax_exp_kdes` together, as the founding example does, which is why the two decay constants must not share a name.

### lvmax_exp_finf (**canonical log-transformed asymptote-to-baseline ratio of a time-varying Michaelis-Menten Vmax**)
- **Type:** log-transformed-pk
- **Role:** Log-scale fraction of the baseline Michaelis-Menten maximum elimination velocity that remains as t -> infinity, in the form `vmax(t) = vmax * (vmax_exp_finf + (1 - vmax_exp_finf) * exp(-vmax_exp_kdes * t))`, the closed-form solution of `dVmax/dt = -vmax_exp_kdes * (Vmax - vmax_exp_finf * vmax)` with `Vmax(0) = vmax` (unitless).
- **Source aliases:**
  - `Rv`, `FV` -- Bravo Padros 2026 Table 2 ('Asymptotic Vmax (Vmax,asym) to Vmax,0 ratio, Rv') and Appendix S1 control stream (`FV = EXP(THETA(8) + COV_FV)`, `VMAXSS = FV * VMAXBL`).
- **Example models:** `BravoPadros_2026_odronextamab.R` (founding example; `lvmax_exp_finf = log(0.262)`, so the target-mediated Vmax of odronextamab falls to 26% of baseline, with fractional covariate effects -0.133 for follicular lymphoma and -0.292 for other B-NHL histologies applied as `(1 + e)`).
- **Notes:** The multiplicative counterpart of the signed `_exp_famp` role (`finf = 1 + famp`). Use `_exp_finf` when the source estimates the asymptote as a positive ratio on the log scale with multiplicative covariate effects, which `_exp_famp` cannot carry without re-parameterising the published estimates; use `_exp_famp` when the source estimates a signed fractional change. Unlike `lvmax_exp_kdes` alone (Ferl 2018), where Vmax decays to zero, this form keeps a non-zero asymptote while still leaving the bare `vmax` as the value at t = 0. The stem transposes to other parameters (`lcl_exp_finf`) by the same rule.

### lcl_exp_finf (**canonical log-transformed asymptote-to-baseline ratio of a time-varying clearance**)
- **Type:** log-transformed-pk
- **Role:** Log of the fraction of the clearance at t = 0 that remains as t -> infinity, in the form `cl(t) = cl * (cl_exp_finf + (1 - cl_exp_finf) * exp(-cl_exp_kdes * t))`, so `cl(0) = cl` and `cl(inf) = cl * cl_exp_finf` (unitless). The clearance transposition of [[lvmax_exp_finf]], which that entry pre-authorises.
- **Source aliases:**
  - `CLPCT` -- Gong 2025 Table S5 footnote a (`CL = CL0 * CLPCT + CL0 * (1 - CLPCT) * exp(-KDES * t)`).
- **Example models:** `Gong_2025_talquetamab.R` (`lcl_exp_finf = log(0.512)`, talquetamab clearance falling to 51.2% of its first-dose value with a 0.0229 1/day rate, log-normal IIV `etalcl_exp_finf`).
- **Notes:** Use this name where the source estimates the steady-state-to-baseline ratio as a positive quantity with a log-normal random effect or multiplicative covariates; use the signed [[cl_exp_famp]] (`finf = 1 + famp`) where it estimates a signed fractional change with additive terms.

### lcl_exp_thalf (**canonical log-transformed transition half-life of a time-varying clearance**)
- **Type:** log-transformed-pk
- **Role:** Log of the half-life with which a time-varying clearance relaxes from its value at t = 0 toward its asymptote in the `_exp_` family, `cl(t) = cl + (cl_exp_inf - cl) * (1 - exp(-log(2) / cl_exp_thalf * t))` (time). The half-life counterpart of the rate `lcl_exp_kdes`: `cl_exp_kdes = log(2) / cl_exp_thalf`.
- **Source aliases:**
  - `HLtrans` -- Bender 2024 Table 2 and Table S3 `$DES` (written there with 0.693).
- **Example models:** `Bender_2024_mosunetuzumab.R` (founding example; `lcl_exp_thalf = log(16.3)` days from CLbase 1.08 to CLss 0.584 L/day, with a BLOCK(2) IIV `etalcl_exp_inf + etalcl_exp_thalf ~ c(0.0343, -0.0892, 0.739)`).
- **Notes:** Maintainers' ruling 2026-12-02 (sidecar maint-tvcl-names request-001 q1). Use it where the source estimated the half-life, so the printed estimate, its IIV and any covariance with another eta keep the published values and signs; converting to `lcl_exp_kdes = log(log(2) / thalf)` gives the same curves but flips the sign of a covariance with the half-life eta. A source that estimated the rate uses `lcl_exp_kdes`, and a source that printed a half-life with no random effect on it may use either (Wojciechowski 2022 and O'Hanlon 2024 use `lcl_exp_kdes`).

### lvc_pna_kdes (**canonical log-transformed postnatal-age decay-rate constant of a birth excess in volume**)
- **Type:** log-transformed-pk
- **Role:** Log-scale first-order rate constant, per unit of POSTNATAL AGE, at which a fractional excess of the central volume present at birth decays toward the mature value: `vc(PNA) = vc * (1 + vc_pna_famp * exp(-vc_pna_kdes * PNA))` (1 / day of postnatal age in the founding model). `log(2) / vc_pna_kdes` is the half-time of the birth effect.
- **Source aliases:**
  - `TVOL` -- O'Hanlon 2024 Eq. 5 and 14 and Table 2 ('TVOL', days PNA; control stream `POP_TVOL_PNA`), printed as a half-time, so `lvc_pna_kdes = log(log(2) / TVOL)`.
- **Example models:** `OHanlon_2024_milrinone.R` (founding example; `lvc_pna_kdes = log(log(2) / 0.969)`, a 0.969-day half-time of the excess milrinone volume in neonates, with PNA converted from the canonical months to days inside `model()`).
- **Notes:** Ratified by the maintainers 2026-11-06. The `_pna_` anchor marks that the clock is the subject's postnatal age (as in `pna50`), not time on treatment, which is what the `_exp_kdes` family measures; the `_kdes` role token is reused so both families are found by the same stem. Distinct from the additive sigmoidal maturation family (`cl_pna0`, `cl_matspan`, `pna50`), which describes a RISE toward maturity rather than the decay of a birth excess, and from `age50_<param>`, a hyperbolic function of chronological age in years. Swap the parameter stem for another parameter (`l<param>_pna_kdes`); the same empirical form has been used for paracetamol volume (Anderson 2002). The paired amplitude is [[vc_pna_famp]].

### lkel_renal (**canonical log-transformed renal elimination rate constant arm**)
- **Type:** log-transformed-pk
- **Role:** Renal component of an additive renal + non-renal decomposition of the first-order elimination RATE CONSTANT, `kel = kel_nonren + kel_renal * (CRCL / ref)` (1 / time). The rate-constant-scale analogue of `lcl_renal`, for papers that estimate `ke` arms and an explicit volume rather than clearance arms. When the renal arm is scaled by a renal-function covariate, the estimate is the arm's value AT that covariate's reference.
- **Source aliases:**
  - `Ke0` -- Liu 2020 Table 2 and ESM equation 4, `Ke = (KeIntcpt + (CrCL/120) * Ke0) * (weight/70)^-0.25`.
- **Example models:** `Liu_2020_cefepime.R` (founding example; `Ke0` = 0.236 1/h at CrCL = 120 mL/min).
- **Notes:** Ratified by the maintainers 2026-09-26. Combines the base `kel` with the registered `_renal` component suffix. Do not reparameterise onto `lcl_renal` + `lvc`: when the paper puts independent random effects on the rate-constant arms and on V, the clearance arms are products of two of the paper's random effects and their variances are not published. The paper symbol `Ke0` must never be carried as `lke0`, which is the effect-compartment equilibration rate constant.

### lkel_nonren (**canonical log-transformed non-renal elimination rate constant arm**)
- **Type:** log-transformed-pk
- **Role:** Non-renal (intercept) component of an additive renal + non-renal decomposition of the first-order elimination rate constant (1 / time). The rate-constant-scale analogue of `lcl_nonren`; pairs with `lkel_renal`.
- **Source aliases:**
  - `KeIntcpt` -- Liu 2020 Table 2 and ESM equation 4.
- **Example models:** `Liu_2020_cefepime.R` (founding example; `KeIntcpt` = 0.506 1/h).
- **Notes:** Ratified by the maintainers 2026-09-26 together with `lkel_renal`; see that entry.

### lkel_gut (**canonical log-transformed loss rate constant out of the end of a gut-transit chain**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant (1 / time) eliminating unabsorbed drug from the last stage of a gut-transit chain out of the body (faecal loss), in parallel with any transfer out of that stage into a tissue. The bare form `kel_gut` is used inside `model()`.
- **Source aliases:**
  - `Kgr` -- Leung 2023 Table 1 and Figure 1 ("elimination rate of drug from gut").
- **Example models:** `Leung_2023_tenofovir.R`, `Leung_2023_emtricitabine.R` (founding examples; both fixed to 1 1/h).
- **Notes:** Ratified by the maintainers 2026-11-06 with the Leung 2023 extraction (PMC10725258); pairs with `lka_rectum`. Distinct from `lkf`, the faecal excretion rate constant of a model without a transit chain.

### lkassim (**canonical log-transformed assimilation rate constant from an external concentration**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant (1 / time) that multiplies an EXTERNAL exposure concentration (food, water or soil medium) to give the rate of increase of the internal (body) concentration, `d/dt(central) <- kassim * cfood - kel * central`, where the state is itself a body concentration. In a model whose rate constants step between stages, the plain `lkassim` is the FIRST stage, mirroring the `lcl` / `lcl_late` asymmetry.
- **Source aliases:**
  - `kA`, `kA1` -- Skip 2014 Table 1 ('assimilation rate constant', day^-1) and Tables 2-3.
  - `k1` -- the bioconcentration / OECD 305 literature's uptake rate constant (not used as the canonical because it reads as an ordinal and collides visually with micro-constants such as `k12`).
- **Example models:** `Skip_2014_cadmium.R` (founding example; kA1 = 0.0018 1/day), `Skip_2014_nickel.R` (kA1 = 0.0751 1/day), `Raths_2023_thiacloprid.R` (ku = 10.6 L/kg/day; water concentration in umol/L and body concentration in umol/kg, so `kassim` carries L/kg/day rather than 1/day), `Raths_2023_thiacloprid_dead.R` (ku = 5.7 L/kg/day, heat-killed animals).
- **Notes:** Ratified by the maintainers 2026-11-25 with the Skip 2014 extraction (PMC4182553). Distinct from `lka`, which moves an AMOUNT out of a dosing depot that it empties; `kassim` acts on an external concentration that the organism does not deplete, so there is no depot and no dose. Because both the input and the state are concentrations, `kassim / kel` is the dimensionless bioaccumulation factor and the steady-state body concentration is `cfood * kassim / kel`. Stage arms are `lkassim_late` (after an estimated switch time `tkchange` within exposure) and `lkassim_depur` (after transfer to clean medium at `tdepur`).

### lkassim_late (**canonical log-transformed assimilation rate constant after an estimated within-exposure switch**)
- **Type:** log-transformed-pk
- **Role:** Assimilation rate constant (1 / time) in force from the estimated switch time `tkchange` until the end of exposure. The pre-switch arm is the plain `lkassim`.
- **Source aliases:**
  - `kA2` -- Skip 2014 Table 3, model 3E2 (stage II).
- **Example models:** `Skip_2014_nickel.R` (founding example; 0.0132 1/day).
- **Notes:** Ratified 2026-11-25 with `lkassim`; see that entry.

### lkassim_depur (**canonical log-transformed assimilation rate constant during the depuration phase**)
- **Type:** log-transformed-pk
- **Role:** Assimilation rate constant (1 / time) in force after the organism is moved to uncontaminated medium at `tdepur` (the decontamination / depuration phase), applied to `cfood_depur`.
- **Source aliases:**
  - `kA2` -- Skip 2014 Table 2 (two-stage Cd model, decontamination phase).
  - `kA3` -- Skip 2014 Table 3, model 3E2 (stage III).
- **Example models:** `Skip_2014_cadmium.R` (founding example; 0.1115 1/day), `Skip_2014_nickel.R` (0.1916 1/day).
- **Notes:** Ratified 2026-11-25 with `lkassim`. The `_depur` arm is tied to the experimenter-defined phase boundary `tdepur`, whereas `_late` is tied to the estimated `tkchange`; a model with both switches carries all three arms.

### lkel_late (**canonical log-transformed elimination rate constant after an estimated within-exposure switch**)
- **Type:** log-transformed-pk
- **Role:** First-order elimination rate constant (1 / time) in force from the estimated switch time `tkchange` until the next phase boundary. The pre-switch arm is the plain `lkel`.
- **Source aliases:**
  - `kE2` -- Skip 2014 Table 3, models 3E1 and 3E2 (stage II).
- **Example models:** `Skip_2014_nickel.R` (founding example; 0.9497 1/day).
- **Notes:** Ratified 2026-11-25 with `lkassim`. Same asymmetric naming as `lcl` / `lcl_late`: there is no `lkel_early`.

### lkel_depur (**canonical log-transformed elimination rate constant during the depuration phase**)
- **Type:** log-transformed-pk
- **Role:** First-order elimination rate constant (1 / time) in force after the organism is moved to uncontaminated medium at `tdepur`.
- **Source aliases:**
  - `kE2` -- Skip 2014 Table 2 (two-stage Cd model, decontamination phase).
  - `kE3` -- Skip 2014 Table 3, model 3E2 (stage III).
- **Example models:** `Skip_2014_cadmium.R` (founding example; 0.321 1/day), `Skip_2014_nickel.R` (0.3311 1/day).
- **Notes:** Ratified 2026-11-25 with `lkassim`; see `lkassim_depur` for the `_depur` versus `_late` distinction.

### lk_peripheral1_peripheral2, lk_peripheral2_peripheral1 (**canonical log-transformed catenary transfer rate constants between peripheral1 and peripheral2**)
- **Type:** log-transformed-pk
- **Role:** First-order transfer rate constants (1 / time) connecting `peripheral1` to `peripheral2` (`lk_peripheral1_peripheral2`) and returning from `peripheral2` to `peripheral1` (`lk_peripheral2_peripheral1`) in a serial (catenary) three-compartment model where `peripheral2` exchanges only with `peripheral1` and not with `central`.
- **Source aliases:**
  - `k23`, `k32` -- Hahn 2024 Figure 1 and Supplementary Material Sections 3, 7, 9, 10, 13, 14, 15, and 18 (`tvk23`, `tvk32`).
- **Example models:** `Hahn_2024_crystalloid_1000_2000mL.R` (founding example; `k_peripheral1_peripheral2 = 0.01705 1/min`, `k_peripheral2_peripheral1 = 0.007256 1/min`), `Hahn_2024_crystalloid_2000_2700mL.R`, `Hahn_2024_crystalloid_fast.R`, `Hahn_2024_crystalloid_anaesthesia.R`, `Hahn_2024_crystalloid_haemorrhage.R`, `Hahn_2024_crystalloid_inflammation.R`.
- **Notes:** Ratified 2026-12-19 (PMC11387178). Follows the registered `k_<from>_<to>` directional-transfer family using full canonical compartment names (`peripheral1`, `peripheral2`). Distinct from `lk13` / `lk31` (mamillary `central <-> peripheral2`) and from `lk23` / `lk32` (whose numeric indices collide with legacy non-catenary compartment numbering). Bare counterparts: `k_peripheral1_peripheral2` and `k_peripheral2_peripheral1`.

## Bare structural PK parameters

The bare counterparts of the log-transformed parameters above. Used when the source paper estimates the parameter directly on the linear scale, or when the parameter appears in the `model` block as the exponentiated form `<base> <- exp(l<base> + eta_<base>)`.

### lwdist (**canonical log-transformed amplitude of a transient distribution-phase elimination flux**)
- **Type:** log-transformed-pk
- **Role:** Log-scale amplitude of an additive, dose-proportional elimination flux that is active immediately after a dose and decays exponentially with time after dose, standing in for a distribution phase in a model that carries no peripheral state: `d/dt(central) <- -kel * central - D * wdist * exp(-kdist * tad())`. Units 1 / time, since the flux is `dose * wdist`.
- **Source aliases:**
  - `w` -- Braem 2026 Equation 21 and Table S2.
  - `q` -- Braem 2026 Equation 20 (the same quantity; the paper switches symbol between the ODE and its explicit solution).
- **Example models:** `Bram_2026_biexponential.R` (`wdist = 0.1716832 1/h`, back-solved from the Table S2 macro-parameters).
- **Notes:** Ratified 2026-09-02 with the Braem 2026 extraction (PMC13291805). Deliberately **not** a member of the registered `cl_exp_` / `cl_time_` time-varying-clearance families: those name a decaying component **of a clearance** that multiplies the state, whereas this term is an additive, state-independent flux proportional to the dose. Recording it as a clearance would be a category error visible to anyone reading the register. The `dist` token names what the term means -- Braem 2026's own Discussion reads it as "an increased observed elimination from the central compartment which corresponds to a distribution process until equilibration is reached" -- and keeps it clear of the PD `hill` / `emax` namespace. Pairs 1:1 with `lkdist`. Because the term carries no memory of previous doses, a model using it is valid for multiple dosing only when each dose falls after the previous distribution phase completes; the pseudo-compartment repair is in Braem 2026 Figure S2.

### lkdist (**canonical log-transformed decay rate of a transient distribution-phase elimination flux**)
- **Type:** log-transformed-pk
- **Role:** Log-scale first-order rate constant at which the `wdist` transient distribution-phase flux decays with time after dose (1 / time). In the explicit solution it is the fast macro-exponent, i.e. the `alpha` of the equivalent two-compartment model.
- **Source aliases:**
  - `p` -- Braem 2026 Equations 20 and 21 and Table S2.
- **Example models:** `Bram_2026_biexponential.R` (`kdist = 0.46 1/h`, Table S2).
- **Notes:** Ratified 2026-09-02 with `lwdist` (same ruling). Not `lkel_exp_kdes`, which is the relaxation rate of a time-varying *elimination rate constant*; `kdist` decays a flux, not a rate constant. Not `lkde` / `lkel` either -- the ordinary first-order elimination of the same model is a separate parameter (`lkel`) and both appear together.

### lflnode (**canonical log-transformed lymphatic-absorption fraction**)
- **Type:** log-transformed-pk
- **Role:** Fraction of a subcutaneously absorbed dose that is routed through the `lnode` lymph-node compartment rather than entering `central` directly through the blood capillaries of the SC tissue (unitless, bounded in (0, 1)). The complementary fraction `1 - flnode` reaches plasma directly, so a single absorption rate constant `ka` empties the `depot` and the two destinations split its flux. The bare counterpart inside `model()` is `flnode`.
- **Source aliases:**
  - `Frc` -- Wu 2012 Table II and Eqs. (3), (5); Fig. 1 legend ("The fraction absorbed by the lymphatic compartment is given by Frc, and the fraction taken up by the blood capillaries is 1-Frc").
- **Example models:** `Wu_2012_bevacizumab_mouse.R` (`Frc` = 0.00964, CV 19.6%; founding example -- bevacizumab-IRDye 800CW after a 0.45 mg/kg footpad SC dose in SKH-1 mice).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC3326166). Named by DESTINATION COMPARTMENT, exactly as `fdepot` names the fraction routed to `depot`, so the name inherits the `lnode` token and stays synchronised with `lv_lnode` and `lk_lnode_central`. Deliberately **not** any `flymph` / `f_lymph` spelling: `f_lymph` is already in use in `Lindauer_2017_pembrolizumab.R` and `Michelet_2025_BI754111_mpbpk.R` for a **different** quantity -- lymph flow as a fraction of plasma flow -- and the two would be indistinguishable to a reader. Also deliberately not `lffo`, which is the fraction routed to the FAST site of a parallel two-site absorption model; the lymphatic route is the slow one (into the node at `ka`, out of it at the much smaller `k_lnode_central`), so `lffo` would assert the opposite of the mechanism. Held on the log scale to match the sibling fraction canonicals `lfdepot` / `lffo`; use the `logitflnode` spelling instead if a future source estimates the fraction on the logit scale or carries IIV on it, per the reasoning in the `logitfdepot` entry.

### lv_lnode (**canonical log-transformed lymph-node volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of distribution of the `lnode` lymph-node compartment, used to convert the node amount to the measured node concentration (`Clnode <- lnode / v_lnode`). The bare counterpart inside `model()` is `v_lnode`.
- **Source aliases:**
  - `VLN` -- Wu 2012 Table II, Eq. (7) (`ALN,sc = CLN,sc x VLN`) and Fig. 1 legend.
- **Example models:** `Wu_2012_bevacizumab_mouse.R` (`VLN` = 0.33 mL/kg, FIXED from the measured axillary-node weight at an assumed 1 g/mL specific density over mean SKH-1 body weight; founding example). Bare-form precedent that predates this entry: `Ramachandran_2023_rifampicin_pbpk.R`, `Ramachandran_2023_isoniazid_pbpk.R`, `Ramachandran_2023_ethambutol_pbpk.R`, `Ramachandran_2023_pyrazinamide_pbpk.R` (`v_lnode` = 0.274 L, a hardcoded physiological constant). `DeBonis_2025_il12_qsp.R` and its three IL-12 siblings (`V_L` = 33 mL FIXED, the lymphatic-system volume from Varkhede 2018).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC3326166). Member of the `lv_<space>` family founded by `lv_elf`, and registered for the same reason that entry gives: the bare volume canonicals `lvc` / `lvp` / `lvp2` / `lvp3` are reserved for the central and numbered peripheral compartments of a classical-PK model, and a lymph node is a named physiological space rather than a peripheral compartment. Preferred over the paper's own compact `lvln` spelling because `lv_lnode` carries the `lnode` compartment token, which is already established in this register by `kp_lnode` / `lkp_lnode`. Register it in `ini()` -- wrapped in `fixed()` when the source fixes it from anatomy, as Wu 2012 does -- rather than hardcoding it in `model()`, so the value stays visible to anyone refitting the model.

### lk_lnode_central (**canonical log-transformed lymph-node-to-central transfer rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant carrying drug out of the `lnode` lymph-node compartment into `central` (1 / time) -- the efferent-lymphatic return limb of a subcutaneous-absorption model. The bare counterpart inside `model()` is `k_lnode_central`.
- **Source aliases:**
  - `ka2` -- Wu 2012 Table II and Eqs. (3), (5); Fig. 1 legend ("ka2 is the first-order rate constant describing transfer from the lymphatic system to plasma").
- **Example models:** `Wu_2012_bevacizumab_mouse.R` (`ka2` = 0.723 /h, CV 9.64%; founding example), `DeBonis_2025_il12_qsp.R` and its three IL-12 siblings (`J_BL`, the normalised lymph flow from the lymphatic system to blood, 70 /day in the Motzer fit).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC3326166). Member of the registered `k_<from>_<to>` directional-transfer family (`k_central_elf` / `k_elf_central`, `k_central_milk` / `k_milk_central`, `k_csf_plasma`, `k_presystemic_central`), whose own note directs that the family be used whenever a transfer connects `central` to a named non-numbered compartment. Deliberately **not** `lka2`, even though that is the paper's literal symbol: this register states that `lka1` / `lka2` are not canonical because a bare ordinal encodes only sequence, and `lka2` is already in wide use (`Mauro_2025_nilotinib.R`, `Khwarg_2024_donepezil_im.R`, `Perlstein_2025_risperidone_tv46000.R`, `Qi_2024_vosoritide.R`) for absorption from a SECOND DEPOT. Also not `lka_lnode`: the site-labelled absorption family (`lka_duodenum`, `lka_small_intestine`) describes absorption from a lumen outside the body, whereas the node is a modelled internal state, so this is a transfer and not an absorption.

### lk_lung_central (**canonical log-transformed lung-to-central transfer rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant (1 / time) returning drug from the canonical `lung` tissue compartment to `central`. The bare counterpart inside `model()` is `k_lung_central`.
- **Source aliases:**
  - `Klc` -- Liu 2020 Table 4 ("Rate constant from the lung to central compartment") and Equations 1 and 4.
- **Example models:** `Liu_2020_hydroxychloroquine_monkey.R` (`Klc` = 0.159 1/h; founding example).
- **Notes:** A well-formed member of the registered `k_<from>_<to>` directional-transfer family (`k_central_elf` / `k_elf_central`, `k_lnode_central`), whose own note directs that the family be used whenever a transfer connects `central` to a named non-numbered compartment; compartment-derived names need no separate ruling. In the founding example the uptake leg is saturable (`vmax_lung` / `km_lung`), so there is no `k_central_lung` partner; a model whose uptake is first-order pairs this with `k_central_lung`.

### lka_fast, lka_slow (**canonical log-transformed rate constants of a PARALLEL two-route depot release**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constants (1 / time) of the fast and the slow route of a **simultaneous** (parallel) two-route release input function, in which a bolus is split across two depot compartments that empty at the same time at different rates. Bare forms inside `model()` are `ka_fast` and `ka_slow`; the dose split between them is `frel` / `logitfrel`. Both routes are active from the first dose onward -- this is the defining difference from the registered `lka_early` / `lka_late` pair, which is a **sequential** switch in which one rate replaces the other at a breakpoint `tkacut`.
- **Source aliases:**
  - `Ka1`, `Ka2` -- Snelder 2019 Tables 2 and S1.2 (the paper's positional numbering of the fast and slow routes).
  - `KAFAST`, `KASLOW`, `lkafast`, `lkaslow` -- Tornoe 2006 degarelix notation, an unregistered spelling of the same concept.
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `Ka1` = 1.57 /h for the fast leuprorelin-SR release depot and `Ka2` = 0.000361 /h for the constant-rate slow release class), `Snelder_2019_leuprorelin_4m.R` (`Ka1` = 0.480 /h; `Ka2` = 0.00464 /h with a 160 h `ltlag`).
- **Notes:** Ratified 2026-09-02 alongside the Snelder 2019 leuprorelin extraction (PMC6533438; ratified by the maintainers). The symmetric underscored pair was chosen over a positional `lka1` / `lka2`, which carries no mechanism, and over "bare `lka` for the fast route plus `lka_slow` for the slow one", which is exactly the "none keeps the bare canonical" ambiguity the stratum-suffix rule warns against. Reserve bare `lka` for genuine single-route absorption. `Tornoe_2006_degarelix.R` shipped `lkafast` / `lkaslow` before this entry existed and is a candidate for migration onto the canonical. A third parallel route named by its kinetics rather than its speed (a linearly ramping one, say) takes its own name -- see `lka_slope`.

### lka_depot2 (**canonical log-transformed absorption rate constant out of a second, parallel depot**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constant (1 / time) at which a SECOND depot compartment `depot2` drains into `central`, in a model with two parallel absorption paths (the first being `depot -> central` at `ka`), e.g. `depot -> (ktr) -> depot2 -> central`. Named for the compartment it drains, not by an ordinal. Bare name inside `model()`: `ka_depot2`.
- **Source aliases:**
  - `KA2`, `ka2`, `lka2` -- Yoshida 2024 S2.3.1 (`TVKA2`); the package's `addSecondAbsorption()` also names this rate `ka2` by default.
- **Example models:** `Yoshida_2024_fazpilodemab.R` (`ka_depot2` = 0.0687 /day after a transit delay `ktr` = 0.115 /day; direct path `ka` = 0.243 /day), renamed from `lka2` 2026-12-02.
- **Notes:** Registered 2026-12-02 (operator ruling, sidecar maint-mab-canonical-renames q2: avoid compartment numbering, name the rate for the compartment it drains). Distinct from `lka_fast` / `lka_slow`, where one bolus is split by `frel` across two depots that release at the same time, and from `lka_early` / `lka_late`, a sequential switch. About 59 other models spell some second absorption rate `lka2`; their meanings were not audited here (follow-up proposed), and `addSecondAbsorption()`'s default name is unchanged.

### ka_depot2 (**canonical bare absorption rate constant out of a second, parallel depot**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lka_depot2`.
- **Source aliases:** `ka2` (Yoshida 2024).
- **Example models:** `Yoshida_2024_fazpilodemab.R`.

### lka_fastabs, ka_fastabs (**canonical log-transformed absorption rate constant of the fast class of a MIXTURE on ka**)
- **Type:** log-transformed-pk
- **Role:** First-order absorption rate constant (1 / time) of the fast-absorption class of a two-class mixture on `ka`, selected per subject by the latent-class covariate `MIX_FAST_ABS`: `ka <- exp(lka + etalka) * (1 - MIX_FAST_ABS) + exp(lka_fastabs) * MIX_FAST_ABS`. The slow (reference) class keeps the bare `lka` and its IIV. Bare form inside `model()` is `ka_fastabs`.
- **Source aliases:**
  - `ka` of the fast absorption population -- Kruizinga 2022 Results 3.1 ("the fast absorption population had a fixed ka of 100/h"); not tabulated in Table 2 because it is fixed.
- **Example models:** `Kruizinga_2022_clonazepam.R` (founding example; `lka_fastabs = fixed(log(100))` 1/h, no IIV; the paper reports that fixing it to 10 or 250 1/h instead did not change the fit).
- **Notes:** NOT a member of the parallel two-route `lka_fast` / `lka_slow` pair: there every subject absorbs through both routes at once, whereas under a mixture each subject absorbs through one rate only. The suffix mirrors the `MIX_FAST_ABS` indicator so the two are read together. Ratified by the maintainers alongside the Kruizinga 2022 clonazepam extraction.

### lka_slope (**canonical log-transformed slope of a linearly time-ramping depot-release rate constant**)
- **Type:** log-transformed-pk
- **Role:** Slope of a first-order depot-release rate constant that grows **linearly with time after the first dose**, `k(t) = ka_slope * t`. Units are 1 / time^2, because the parameter is a d(rate constant)/dt rather than a rate constant. Bare form inside `model()` is `ka_slope`, applied as `k_ramp <- ka_slope * max(0, tafd())`; `max(0, ...)` returns 0 before the first dose in rxode2 and does not propagate `NA`, so pre-dose baseline observation rows are safe. Self-regulating in a repeated-dose depot: as `k(t)` grows, the depot amount falls in proportion, so the mass flux into central tracks the input rate and the plasma profile stays flat.
- **Source aliases:**
  - `Ka3_SLP`, `SLP` -- Snelder 2019 Table 2, Tables S1.1 / S1.2 and the Supplement 4 control stream (`K34 = SLP * TAD1 / 1E6`).
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `Ka3_SLP` = 0.331e-6 1/h^2 in the ramping mixture class of the leuprorelin-SR 6-month depot), `Snelder_2019_leuprorelin_1m.R` (9.83e-6 1/h^2), `Snelder_2019_leuprorelin_4m.R` (0.757e-6 1/h^2).
- **Notes:** Ratified 2026-09-02 alongside the Snelder 2019 leuprorelin extraction (PMC6533438; ratified by the maintainers). A linear ramp is a distinct release shape in the long-acting-injectable literature and is **not** a member of any registered absorption family: `lka` is a constant; `lkamax` / `lra` / `lgam1` are the Piotrovskij / Weibull *saturating* form `ka(t) = kamax*(1 - exp(-(ra*tad)^gam1))`; and `lka_early` / `lka_late` + `tkacut` are a *sequential switch*. Named for the slope rather than the ramp (`lka_ramp` was the rejected alternative) so the 1/time^2 units are visible in the name, following the register's name-by-functional-form principle (cf. `cl_time_` / `cl_exp_`). Note that rxode2 5.1.7's mu-reference pass fails with "mu-ref err: subscript out of bounds" when the ramp is inlined into a mixture expression such as `MIX * ka_slope * max(0, tafd()) + (1 - MIX) * ka_slow`; hold the ramp in its own symbol first.

### lka_excess (**canonical log-transformed elimination-anchored absorption-rate offset**)
- **Type:** log-transformed-pk
- **Role:** The fixed excess of the first-order absorption rate constant over the elimination rate constant, `ka = kel + ka_excess`, where `kel = cl / vc`. Units are 1 / time (a rate, not a ratio). Bare form inside `model()` is `ka_excess`, applied as `ka <- kel + exp(lka_excess)`. This is the standard NONMEM reparameterization (`KE = CL/V; TVKA = KE + THETA`) that enforces `ka > kel` so the fit cannot settle into the flip-flop solution; the offset is load-bearing and cannot be flattened to a single `ka` when `kel` is itself stratified (by time, dose, or covariate), because then `ka` takes several values none of which is printed.
- **Source aliases:**
  - `THETA(5)` in `TVKA = KE + THETA(5)` -- Chen 2017 (PMC5376397) Electronic Supplementary Material S2 `$PK`.
- **Example models:** `Chen_2017_TB_MTP_rifampicin_mouse.R` (founding example; `lka_excess = fixed(log(0.994))` 1/h, carried from the upstream Chen 2016 mouse rifampicin popPK, over a `kel` stratified by the auto-induction time step and the lowest-dose volume).
- **Notes:** Ratified by the maintainers on 2026-09-21 alongside the Chen 2017 rifampicin mouse extraction (PMC5376397). A fifth registered absorption shape, distinct from the others: `lka` is a free constant; `lkamax` / `lra` / `lgam1` are the Weibull *saturating* form; `lka_early` / `lka_late` + `tkacut` are a *sequential switch*; `lka_slope` is a *linear time ramp*. The `lka_<qualifier>` family is deliberately not self-extending, which is why this offset was ratified explicitly rather than chosen silently. Named for the quantity (the excess of ka over kel) and kept in the `ka` namespace where its 1/time units belong, following the register's name-by-functional-form principle; `lka_over_kel` was the rejected alternative ("over" reads as a ratio, but the quantity is a difference).

### lfrel (**canonical log-transformed release-process fraction**)
- **Type:** log-transformed-pk
- **Role:** Log-scale encoding of the same quantity as `logitfrel` -- the fraction of a dose entering the **first** process of a multi-phase release input function, the second receiving `1 - frel`. Use this form **only** when the source paper estimated the fraction on the natural (linear) scale with an exponential random effect, so that a logit encoding would misstate the published IIV distribution. `logitfrel` remains the default for new extractions.
- **Source aliases:**
  - `Fr` -- Snelder 2019 Table S1.1, reported on the natural scale (footnote: "Dose fraction fast absorption: 0.441 / Dose fraction slow absorption compartment: 0.559", 95% CI 0.407-0.475).
- **Example models:** `Snelder_2019_leuprorelin_1m.R` (founding example; `Fr` = 0.441 with `omega^2` = 0.0229 and covariances to the `RBIO` and `Ka3_SLP` etas, all on the log scale).
- **Notes:** Registered 2026-09-02 alongside the Snelder 2019 leuprorelin extraction. The maintainers' ruling under `logitfrel` (2026-08-24) directed the logit scale *for Perlstein 2026*, on the grounds that a log-scale encoding of a bounded quantity can leak above 1 under moderate eta. That risk is quantifiable rather than categorical and must be checked per paper: here `0.441 * exp(eta)` with `sd(eta) = 0.151` puts `P(frel > 1)` at about 3e-8. Where the risk is material, re-encode on the logit scale and convert the variance by the delta method, documenting the conversion. Do NOT reach for `lfrel` merely because a paper prints a fraction -- Snelder 2019's own 6-month and 4-month models print `Fr` on the LOGIT scale in the same paper (Table 2 footnote a; Table S1.2 footnote), and the tell is whether the footnote back-transforms the tabulated value or restates it.

### logitfrel2 (**canonical logit-transformed second release-process fraction**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale share of the **non-first** portion of the dose that enters the second of three parallel release processes, so the three dose fractions are `frel`, `(1 - frel) * frel2` and `(1 - frel) * (1 - frel2)`. Bare form inside `model()` is `frel2 <- expit(logitfrel2 + etalogitfrel2)`. This is the "three or more processes take `logitfrel2` etc." extension anticipated by the `logitfrel` entry; it is a *nested* (stick-breaking) share, not a share of the whole dose.
- **Source aliases:**
  - `Fr2` -- Snelder 2019 Table S1.2 (`Fr2` = -1.62; the footnote gives `(1 - expit(Fr1)) * expit(Fr2)` = 0.11 and `(1 - expit(Fr1)) * (1 - expit(Fr2))` = 0.58).
- **Example models:** `Snelder_2019_leuprorelin_4m.R` (founding example; three parallel depots carrying 0.310 / 0.114 / 0.576 of the leuprorelin-SR 4-month dose).
- **Notes:** Registered 2026-09-02 alongside the Snelder 2019 leuprorelin extraction. A fourth process would take `logitfrel3` on the same nesting convention, but at that point a softmax / stick-breaking encoding should be considered, per the `logitfrel` entry. Because the share is nested, `etalogitfrel2` can be very large without implying an implausible dose split -- Snelder 2019 estimates `omega^2` = 4.24 on it.

### ka (**canonical bare absorption rate constant**)
- **Type:** bare-pk
- **Role:** First-order absorption rate constant from depot into central (1 / time).
- **Source aliases:** none.
- **Example models:** universal in oral popPK extractions.

### karatio (**canonical bare ratio of the absorption to the elimination rate constant**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkaratio`. Unitless multiplier of the elimination rate constant used inside `model` as `karatio <- exp(lkaratio)` and `ka <- karatio * kel`.
- **Source aliases:**
  - `THETA(1)` labelled `;KA` -- Silvola 2025 Data S1 / S2.
- **Example models:** `Silvola_2025_gabapentin_mpr.R` (founding example), `Silvola_2025_gabapentin_milkcmt.R`.
- **Notes:** See `lkaratio` above for why this is not an alias of `ka`.

### cl (**canonical bare total clearance**)
- **Type:** bare-pk
- **Role:** Apparent total clearance from central (volume / time).
- **Source aliases:** none.
- **Example models:** universal in popPK extractions.

### vc (**canonical bare central volume**)
- **Type:** bare-pk
- **Role:** Apparent volume of central compartment (volume).
- **Source aliases:** none.
- **Example models:** universal in popPK extractions.
- **Notes:** Replaces the deprecated bare-volume names `v`, `v1` (see `deprecatedVolumeNames`).

### vp (**canonical bare first peripheral volume**)
- **Type:** bare-pk
- **Role:** Apparent first-peripheral volume (volume).
- **Source aliases:** none.
- **Example models:** universal in 2-compartment+ popPK extractions.

### vp2 (**canonical bare second peripheral volume**)
- **Type:** bare-pk
- **Role:** Apparent second-peripheral volume (volume).
- **Source aliases:** none.
- **Example models:** universal in 3-compartment popPK extractions.

### vp3 (**canonical bare third peripheral volume**)
- **Type:** bare-pk
- **Role:** Apparent third-peripheral volume in 4-compartment popPK models (volume).
- **Source aliases:** none.
- **Example models:** `Schmitt_2018_vinflunine.R`, `Li_2017_brentuximab.R`, `Weatherley_2009_maraviroc_iv.R`.

### q (**canonical bare first inter-compartmental clearance**)
- **Type:** bare-pk
- **Role:** Inter-compartmental clearance between central and `peripheral1` (volume / time).
- **Source aliases:** none.
- **Example models:** universal in 2-compartment+ popPK extractions.

### q2 (**canonical bare second inter-compartmental clearance**)
- **Type:** bare-pk
- **Role:** Inter-compartmental clearance that feeds `peripheral2` (volume / time); from `central` in the usual parallel layout, or from `peripheral1` in a series ("concatenated") chain.
- **Source aliases:** `Q3` -- used in `Tuffal_2023_avalglucosidase_alfa.R` (see `lq2` notes on the paper's compartment-indexed numbering).
- **Example models:** universal in 3-compartment popPK extractions.
- **Notes:** See `lq2` for the series-chain rule. Pairs with `qpc` when the chain returns drug directly to `central`.

### qpc (**canonical bare back-redistribution clearance**)
- **Type:** bare-pk
- **Role:** One-way back-redistribution clearance from the terminal peripheral compartment of a series ("concatenated") peripheral chain into `central` (volume / time).
- **Source aliases:** `Qpc` -- used in `Tuffal_2023_avalglucosidase_alfa.R`.
- **Example models:** `Tuffal_2023_avalglucosidase_alfa.R` (founding example).
- **Notes:** Bare counterpart of `lqpc`; see that entry for the full role, the unidirectionality requirement, and the distinctions from `q`, `q2`, `q3`, and `qp`.

### q3 (**canonical bare third inter-compartmental clearance**)
- **Type:** bare-pk
- **Role:** Inter-compartmental clearance between central and `peripheral3` (volume / time) in 4-compartment popPK models.
- **Source aliases:** none.
- **Example models:** `Schmitt_2018_vinflunine.R`, `Li_2017_brentuximab.R`, `Weatherley_2009_maraviroc_iv.R`.

### q_p1_p2 (**canonical bare one-way peripheral1-to-peripheral2 inter-compartmental clearance**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lq_p1_p2`: one-way inter-compartmental clearance from `peripheral1` into `peripheral2` (volume / time).
- **Source aliases:**
  - `Q3` -- used in `Tiraboschi_2023_avalglucosidaseAlfa.R`.
- **Example models:** `Tiraboschi_2023_avalglucosidaseAlfa.R` (founding example).
- **Notes:** See `lq_p1_p2` for why this is not `q2`.

### q_p2_c (**canonical bare one-way peripheral2-to-central back-redistribution clearance**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lq_p2_c`: one-way back-redistribution clearance from `peripheral2` to `central` (volume / time).
- **Source aliases:**
  - `Qpc` / `QPC` -- used in `Tiraboschi_2023_avalglucosidaseAlfa.R`.
- **Example models:** `Tiraboschi_2023_avalglucosidaseAlfa.R` (founding example).
- **Notes:** See `lq_p2_c`.

### q_bone_rbc, lq_bone_rbc (**canonical bare one-way bone-to-red-cell erythropoietic utilisation flow**)
- **Type:** bare-pk
- **Role:** One-way inter-compartmental clearance (volume / time) carrying a haematinic substrate out of the `bone` compartment and into the red-cell pool as it is incorporated into haemoglobin during erythropoiesis. It appears twice in a whole-body PBPK mass balance: as an extra loss term on `bone` (alongside the perfusion-limited efflux `q_bone / kp_bone`) and as the sole input to the red-cell pool. Because it is a flow rather than a rate constant, it multiplies a bone *concentration*, not a bone amount.
- **Source aliases:**
  - `QE` -- used in `Fan_2025_iron_mouse_ironadequate_pbpk.R` and siblings ("production rate of red blood cells in the bone compartment by utilizing iron").
- **Example models:** `Fan_2025_iron_mouse_irondeficient_pbpk.R`, `Fan_2025_iron_mouse_ironadequate_pbpk.R`, `Fan_2025_iron_mouse_ironloaded_pbpk.R`, `Fan_2025_iron_ferriccarboxymaltose_rat_pbpk.R`, `Fan_2025_iron_ferriccarboxymaltose_human_pbpk.R` (founding examples).
- **Notes:** Member of the `q_<from>_<to>` one-way inter-compartmental clearance family established by `q_p1_p2` and `q_p2_c`; the `<from>` / `<to>` tokens are canonical compartment names rather than the `p1` / `p2` / `c` positional abbreviations, because a whole-body PBPK model has no positional peripheral numbering. NOT a `kel`-style rate constant and NOT a `kin` / `kpro` production rate: those have units of 1/time or amount/time, whereas this is a clearance. The paired red-cell drain is `mtt_rbc` (mean red-cell lifespan), so the steady-state red-cell burden is `q_bone_rbc * C_bone * mtt_rbc`.

### kel (**canonical bare elimination rate constant (K-PD)**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lkel`: the first-order elimination rate constant, both in K-PD / single-rate-constant elimination models with no explicit `vc` and in rate-constant-parameterised disposition models that estimate an explicit `vc` beside it (see `lkel` for why such a model must not be reparameterised to `cl` / `vc`).
- **Source aliases:**
  - `ke` -- legacy.
  - `kde` -- paper-named (Mazzocco 2015 / Shoji 2017 / Xia 2024 KDE) form; replaced 2026-05-30 by the K-PD canonical-name retrofit.
  - `kp` -- paper-named (van Hasselt 2015 KP) form; replaced 2026-05-30 by the K-PD canonical-name retrofit.
  - `ps_elim`, `pc_elim` -- paper-named (Wilson 2015 p_S / p_C) bare drug-specific K-PD elim rates; replaced 2026-05-30 by `kel_sunitinib` / `kel_irinotecan`.
- **Example models:** `Mazzocco_2015_temozolomide.R`, `Shoji_2017_fosdagrocorat_oc.R`, `Shoji_2017_fosdagrocorat_p1np.R`, `vanHasselt_2015_eribulin.R`, `Wilson_2015_sunitinib_irinotecan_mouse.R` (bare drug-suffixed `kel_<drug>`), `Xia_2024_warfarin.R`, `Baklouti_2026_amoxicillin.R` (rate-constant disposition with an explicit `vc`).

### kel_exp_kdes (**canonical bare decay-rate constant of a time-varying elimination rate constant**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lkel_exp_kdes`: the rate constant at which a time-varying elimination rate constant relaxes toward its asymptote (1 / time).
- **Source aliases:**
  - `kappa_k` -- used in `Schreib_2024_busulfan.R`.
- **Example models:** `Schreib_2024_busulfan.R` (`kel_exp_kdes = exp(lkel_exp_kdes) = 0.0516 1/h`).
- **Notes:** Bare counterpart of `lkel_exp_kdes`; see that entry for the functional form. The sibling `kel_exp_famp` is registered under "Paper-named mechanistic parameters" instead of here, because it is signed and must never be log-transformed.

### emax_exp_kdes (**canonical bare decay-rate constant of a time-varying maximal drug effect**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lemax_exp_kdes`: the rate constant at which a time-varying maximal drug effect relaxes toward its asymptote (1 / time).
- **Source aliases:**
  - `kTCPX` -- Wojciechowski 2022 (Br J Clin Pharmacol), printed as a half-life.
- **Example models:** `Wojciechowski_2022_abrocitinib_platelets.R` (`emax_exp_kdes = exp(lemax_exp_kdes) = log(2) / 3624 1/h`).
- **Notes:** Bare counterpart of `lemax_exp_kdes`; see that entry for the functional form. The sibling `emax_exp_famp` is registered under the paper-named parameters because it is signed and must never be log-transformed.

### k12 (**canonical bare central-to-first-peripheral rate constant**)
- **Type:** bare-pk
- **Role:** First-order distribution rate constant from central to `peripheral1` (1 / time). Used in rate-constant-parameterised 2- and 3-compartment models.
- **Source aliases:** none.
- **Example models:** rate-constant-parameterised popPK extractions.

### k21 (**canonical bare first-peripheral-to-central rate constant**)
- **Type:** bare-pk
- **Role:** First-order distribution rate constant from `peripheral1` to central (1 / time).
- **Source aliases:** none.
- **Example models:** rate-constant-parameterised popPK extractions.

### k13 (**canonical bare central-to-second-peripheral rate constant**)
- **Type:** bare-pk
- **Role:** First-order distribution rate constant from central to `peripheral2` (1 / time).
- **Source aliases:** none.
- **Example models:** rate-constant-parameterised 3-compartment popPK extractions.

### k31 (**canonical bare second-peripheral-to-central rate constant**)
- **Type:** bare-pk
- **Role:** First-order distribution rate constant from `peripheral2` to central (1 / time).
- **Source aliases:** none.
- **Example models:** rate-constant-parameterised 3-compartment popPK extractions.

### k_p1_p2, k_p2_p1 (**canonical bare peripheral1 <-> peripheral2 rate constants of a catenary model**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lk_p1_p2` / `lk_p2_p1`: first-order transfer from `peripheral1` to `peripheral2` and back in a catenary distribution chain (1 / time).
- **Source aliases:**
  - `K34` / `K43` -- Kvitne 2023 Supplementary Table S3.
- **Example models:** `Kvitne_2023_midazolam.R`.

### lk_central_circuit, lk_circuit_return, lk_return_central, lk_circuit_effluent (**canonical log-transformed extracorporeal circuit transfer and filter-elimination rate constants**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constants (1 / time) that carry drug around an extracorporeal circuit modelled as structure: `lk_central_circuit` from `central` into the device (`circuit_plasma`), `lk_circuit_return` from the device into the return limb (`circuit_return`), `lk_return_central` from the return limb back to `central`, and `lk_circuit_effluent` out of the device to waste. The bare counterparts inside `model()` are `k_central_circuit`, `k_circuit_return`, `k_return_central` and `k_circuit_effluent`. The four together give a steady-state extracorporeal clearance of `k_central_circuit * vc * k_circuit_effluent / (k_circuit_return + k_circuit_effluent)`.
- **Source aliases:**
  - `K12`, `K23`, `K31`, `K20` -- Reed 2025 Methods, 'Model development', equations 1-3, and Table 2.
- **Example models:** `Reed_2025_meropenem_vaborbactam.R` (founding example; the three transfers are gated by `RRT_CRRT_ACTIVE`, and `k_circuit_effluent` is multiplied by the effluent flow standardised to 2000 mL/h).
- **Notes:** Ratified by the maintainers 2026-09-11 (PMC12217465). Members of the `k_<from>_<to>` directional-transfer family (`k_central_elf` / `k_elf_central`, `k_lnode_central`), whose note directs the family be used whenever a transfer connects `central` to a named non-numbered compartment; the source paper's `K12` / `K31` are deliberately NOT reused, because `k12` / `k31` are bound to `peripheral1` / `peripheral2` and would make the circuit read as ordinary distribution. `circuit` and `return` abbreviate `circuit_plasma` and `circuit_return`; `effluent` names the waste destination even when, as in the founding example, no `circuit_effluent` state is carried.

### k_central_elf, k_elf_central (**canonical bare central-to-ELF and ELF-to-central rate constants**)
- **Type:** bare-pk
- **Role:** First-order transfer rate constants between `central` and the canonical `elf` compartment (1 / time). Deliberately a directional PAIR rather than a single inter-compartmental clearance, because plasma-to-ELF distribution is typically asymmetric -- `k_central_elf < k_elf_central` is what generates the sub-unity ELF penetration ratio that lung PK/PD analyses turn on, and a symmetric `q` / `velf` parameterisation cannot express it. The log-transformed `lk_central_elf` / `lk_elf_central` forms are used in `ini`.
- **Source aliases:**
  - `K12` / `K21` -- Abouelhassan 2024 Results. The paper's prose calls ELF "the third compartment" while its printed subscripts number ELF second; the printed subscripts are the ones that reproduce the paper's own Table 4 PTA, so the ELF pair is the printed `K12` / `K21`. See the source-trace note in `Abouelhassan_2024_sulbactam_human.R`.
- **Example models:** `Abouelhassan_2024_sulbactam_human.R`, `Ganesan_2022_epetraborole.R` (`k_central_elf` only: Table 2 `K14 = 0.266 1/h`, with loss from ELF to a sink through `keff_elf` rather than a return `k_elf_central`).
- **Notes:** Member of the established `k_<from>_<to>` directional-transfer family already used for `k_central_milk` / `k_milk_central` (`Wattanakul_2024_primaquine.R`, `Wattanakul_2024_primaquine_motherinfant.R`) and `k_csf_plasma` / `k_csf_brain` / `k_brain_csf` (`Biliouris_2018_nusinersen.R`). Use this family, not `k13` / `k31`, whenever a transfer connects `central` to a named non-numbered compartment: `k13` / `k31` are reserved for `central` <-> `peripheral2` and reusing them for a physiologic matrix hides which compartment the constant actually feeds. Pairs with `lvelf`.

### k_central_csf, k_csf_central (**canonical bare central-to-CSF and CSF-to-central rate constants**)
- **Type:** bare-pk
- **Role:** First-order transfer rate constants between `central` and the canonical `csf` compartment (1 / time). Deliberately a directional PAIR rather than a single inter-compartmental clearance, for the same reason as `k_central_elf` / `k_elf_central`: plasma-to-CSF distribution is asymmetric, and the ratio `k_central_csf / k_csf_central` scaled by `vc / vcsf` is exactly the steady-state CSF:plasma penetration ratio that a CNS-infection PK analysis turns on. A symmetric `q` / `vcsf` parameterisation cannot express it -- in `Stott_2023_flucytosine.R` the two implied flows differ by 38% (`k_central_csf * vc` = 272 L/h against `k_csf_central * vcsf` = 376 L/h). The log-transformed `lk_central_csf` / `lk_csf_central` forms are used in `ini`.
- **Source aliases:**
  - `K23` / `K32` -- Stott 2023 Equations 2-3 and Table 1. The paper numbers its states 1 = gut, 2 = circulation, 3 = CNS, 4 = peripheral, so its `K23` / `K32` are the central-to-CSF pair and its `K24` / `K42` are the ordinary central-to-`peripheral1` pair (`k12` / `k21`).
- **Example models:** `Stott_2023_flucytosine.R`; `Chiang_2024_ondansetron_male_rat.R` and `Chiang_2024_ondansetron_female_rat.R` (Chiang 2024 `k15` / `k51`).
- **Notes:** Member of the established `k_<from>_<to>` directional-transfer family already used for `k_central_elf` / `k_elf_central` (`Abouelhassan_2024_sulbactam_human.R`), `k_central_milk` / `k_milk_central` (`Wattanakul_2024_primaquine.R`) and `k_csf_plasma` / `k_csf_brain` / `k_brain_csf` (`Biliouris_2018_nusinersen.R`). Use this family, not `k13` / `k31`, whenever a transfer connects `central` to a named non-numbered compartment: `k13` / `k31` are reserved for `central` <-> `peripheral2`, and a source paper's own subscripts index its own state numbering, so the digits carry no transferable meaning. Pairs with `lvcsf`. Distinct from `k_csf_plasma`, which names a one-way CSF-to-plasma efflux in a model that has no reciprocal plasma-to-CSF leg.

### k_central_milk, k_milk_central (**canonical bare central-to-milk and milk-to-central rate constants**)
- **Type:** bare-pk
- **Role:** First-order transfer rate constants between `central` and the canonical `milk` compartment (1 / time), for a lactation model in which breast milk exchanges reversibly with plasma. The log-transformed `lk_central_milk` / `lk_milk_central` forms are used in `ini` when the pair is estimated directly. When milk has no elimination of its own, it behaves as a sampled second peripheral compartment, and `(k_central_milk / k_milk_central) * (vc / vmilk)` is exactly the model's milk:plasma AUC(0-inf) ratio.
- **Source aliases:**
  - `Kcb` / `Kbc` -- Bustinduy 2020 Methods equations (2) and (4) and Table 2 (c = central, b = breast milk).
  - `K28` / `K82` -- Wattanakul 2024, where the pair is derived in `model()` from `q_milk`, `vc` and `pcmilk` rather than estimated.
- **Example models:** `Bustinduy_2020_praziquantel.R` (estimated pair, no milk elimination), `Wattanakul_2024_primaquine.R` and `Wattanakul_2024_primaquine_motherinfant.R` (derived pair).
- **Notes:** Member of the `k_<from>_<to>` directional-transfer family (`k_central_elf` / `k_elf_central`, `k_central_csf` / `k_csf_central`). Distinct from `keff_milk`, which removes drug from milk to a sink with no return to plasma, and from `kmilkinf`, the dyad milk-to-infant transfer. Pairs with `lvmilk`.

### k_central_brain (**canonical bare central-to-brain rate constant**)
- **Type:** bare-pk
- **Role:** First-order transfer rate constant (1 / time) from `central` (blood / plasma) into the bare `brain` compartment of a compartmental (non-PBPK) brain-distribution model, depleting `central`. The log-transformed `lk_central_brain` form is used in `ini`. Use it alone when the model has no return leg -- every loss from brain (efflux to blood, lymphatic drainage, metabolism) is lumped into `keff_brain` -- and pair it with a `k_brain_central` return when the source fits one.
- **Source aliases:**
  - `k23` -- Kaikousidis 2023 Figures 2 and 4 and Tables 2-4 (states 1 = depot, 2 = blood, 3 = brain).
  - `k13` -- Chiang 2024 Eqs. 1 and 3 and Table III (states A1 = central, A3 = brain).
- **Example models:** `Kaikousidis_2023_donepezil_oral_meandata_mouse.R` and its `_oral_rawdata_`, `_intranasal_meandata_`, `_intranasal_rawdata_` and `_combined_` siblings (k23 = 0.008-0.014 1/min); `Chiang_2024_ondansetron_male_rat.R` and `Chiang_2024_ondansetron_female_rat.R` (paired with `k_brain_central`).
- **Notes:** Member of the `k_<from>_<to>` directional-transfer family (`k_central_elf`, `k_central_csf`, `k_central_milk`), whose note directs the family be used whenever a transfer connects `central` to a named non-numbered compartment; the source subscript `23` indexes that paper's own state numbering. With no return leg the structure is the parent-metabolite one, so only the ratio `k_central_brain / v_brain` is identifiable from brain concentrations unless the blood volume is fixed (Kaikousidis 2023 fixes it). Pairs with `lv_brain` and `keff_brain`. Distinct from the PBPK brain parameters (`kp_brain`, perfusion-limited exchange), which describe a tissue at partition equilibrium with its blood flow rather than an estimated transfer rate.

### k_brain_central (**canonical bare brain-to-central passive return rate constant**)
- **Type:** bare-pk
- **Role:** First-order passive transfer rate constant (1 / time) from the bare `brain` compartment back to `central`; the return leg paired with `k_central_brain` when the source fits a reversible exchange. The log-transformed `lk_brain_central` form is used in `ini`. A transporter-mediated efflux fitted as a separate term is NOT folded in here; it carries its own `_pgp`-suffixed constant (`k_cns_central_pgp`).
- **Source aliases:**
  - `k31` -- Chiang 2024 Eqs. 1 and 3 and Table III.
- **Example models:** `Chiang_2024_ondansetron_male_rat.R`, `Chiang_2024_ondansetron_female_rat.R`.
- **Notes:** Member of the `k_<from>_<to>` directional-transfer family (`k_central_brain`, `k_central_csf` / `k_csf_central`). Distinct from `keff_brain`, which removes drug from brain without naming the destination, and from `k_brain_csf` (`Biliouris_2018_nusinersen.R`), the brain-to-CSF leg.

### k_central_spinal_cord, k_spinal_cord_central (**canonical bare central-to-spinal-cord and spinal-cord-to-central rate constants**)
- **Type:** bare-pk
- **Role:** First-order passive transfer rate constants (1 / time) between `central` and the bare whole-tissue `spinal_cord` compartment. The log-transformed `lk_central_spinal_cord` / `lk_spinal_cord_central` forms are used in `ini`.
- **Source aliases:**
  - `k14` / `k41` -- Chiang 2024 Eqs. 1 and 4 and Table III (states A1 = central, A4 = spinal cord).
- **Example models:** `Chiang_2024_ondansetron_male_rat.R`, `Chiang_2024_ondansetron_female_rat.R`.
- **Notes:** Ratified by the maintainers 2026-11-10 (PMC11263240) together with the `spinal_cord` compartment. Members of the `k_<from>_<to>` directional-transfer family; the spinal-cord counterparts of `k_central_brain` / `k_brain_central`. Pairs with `lv_spinal_cord`.

### k_cns_csf, k_csf_cns (**canonical bare CNS-tissue-to-CSF and CSF-to-CNS-tissue rate constants shared by brain and spinal cord**)
- **Type:** bare-pk
- **Role:** ONE first-order rate constant (1 / time) applied to both brain-to-CSF and spinal-cord-to-CSF transfer (`k_cns_csf`), and ONE applied to both CSF-to-brain and CSF-to-spinal-cord transfer (`k_csf_cns`), for a model whose source estimates the two tissue legs jointly. `cns` is a parameter token meaning brain and spinal-cord tissue together; it is not a compartment. Because each leg is first order on its own donor, `d/dt(csf)` gains `k_cns_csf * (brain + spinal_cord)` and loses `2 * k_csf_cns * csf`. The log-transformed `lk_cns_csf` / `lk_csf_cns` forms are used in `ini`.
- **Source aliases:**
  - `k35=45` / `k53=54` -- Chiang 2024 Table III (Eqs. 3-5 write them as `k35`, `k45` and `k53`, `k54`).
- **Example models:** `Chiang_2024_ondansetron_male_rat.R`, `Chiang_2024_ondansetron_female_rat.R`.
- **Notes:** Ratified by the maintainers 2026-11-10 (PMC11263240), in preference to brain-named constants with spinal-cord aliases, so the name records that the source estimated a single shared value. The `cns` token follows `lvcns` (`Luu_2017_nusinersen.R`). A model that estimates separate brain and spinal-cord legs uses `k_brain_csf` / `k_csf_brain` and `k_spinal_cord_csf` / `k_csf_spinal_cord` instead.

### k_cns_central_pgp (**canonical bare P-glycoprotein-mediated CNS-tissue-to-central efflux rate constant**)
- **Type:** bare-pk
- **Role:** First-order P-glycoprotein (Pgp) mediated efflux rate constant (1 / time) from CNS tissue back to `central`, applied to both `brain` and `spinal_cord` when the source estimates one value for the two, additive to the passive return legs `k_brain_central` / `k_spinal_cord_central`. The log-transformed `lk_cns_central_pgp` form is used in `ini`. Gated off by a knockout indicator (`* (1 - STRAIN_ABCB1A_KO)`) and shifted by a Pgp-inhibitor covariate (`e_conmed_tariquidar_k_cns_central_pgp`).
- **Source aliases:**
  - `kPgp` (wild type) and `kPgp,TRQ` (tariquidar-treated) -- Chiang 2024 Eqs. 1, 3, 4 and Table III.
- **Example models:** `Chiang_2024_ondansetron_male_rat.R`, `Chiang_2024_ondansetron_female_rat.R`.
- **Notes:** Ratified by the maintainers 2026-11-10 (PMC11263240). Member of the `k_<from>_<to>` family with the `cns` shared-tissue token (see `k_cns_csf`), carrying a `_pgp` suffix for the transporter-mediated component, after the P-gp clearance components of `Westerhout_2013_quinidine.R` (`lcl_dbr_pl_pgp`). A brain-only Pgp efflux would be `k_brain_central_pgp`.

### fdepot (**canonical bare depot fraction**)
- **Type:** bare-pk
- **Role:** Fraction of dose absorbed via the depot (parallel-absorption models).
- **Source aliases:** none.
- **Example models:** parallel-absorption oral PK models.

### vmax (**canonical bare Michaelis-Menten Vmax**)
- **Type:** bare-pk
- **Role:** Maximum metabolic rate for saturable elimination (amount / time).
- **Source aliases:** none.
- **Example models:** TMDD and saturable-elimination popPK extractions.
- **Notes:** Replaces the deprecated `vm` name.

### k0_elimination (**canonical bare zero-order elimination rate**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lk0_elimination`: a constant-rate (zero-order) elimination from the central compartment (amount / time), used as `d/dt(central) <- ... - k0_elimination`.
- **Source aliases:** `K0`, `k0` (Grisic 2020).
- **Example models:** see `lk0_elimination`.

### bmax (**canonical bare maximum binding capacity**)
- **Type:** bare-pk
- **Role:** Maximum binding capacity of a saturable binding site or tissue, in the units of the saturating state (amount or concentration). See `lbmax` for the log-transformed primary form.
- **Source aliases:**
  - `BMAX` / `Bmax` -- upper-case source-paper forms.
- **Example models:** `Siebinga_2023_lu177psma617.R`, `GonzalezSales_2024_imetelstat.R`, `Nielsen_2011_cefuroxime.R`, `Svensson_2016_rifampicin.R`, `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R`.

### thalf_off (**canonical bare dissociation half-time**)
- **Type:** bare-pk
- **Role:** Bare counterpart of [[lthalf_off]]. Dissociation half-time (`T2off`) of a reversible binding process, in time units (`koff = log(2) / thalf_off`).
- **Source aliases:**
  - `T2off` -- O'Hanlon 2024 Equations 1-2, Tables 3 and 6, Data S1.
- **Example models:** `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R`.
- **Notes:** Ratified by the maintainers 2026-12-19.

### thalf_abs (**canonical bare first-order absorption half-time**)
- **Type:** bare-pk
- **Role:** Bare counterpart of [[lthalf_abs]]. Half-time (`Tabs`) of a first-order absorption or depot-to-central input process, in time units (`ka = log(2) / thalf_abs`).
- **Source aliases:**
  - `Tabs` -- O'Hanlon 2024 Table 6 and Data S1 (`TABS_11`).
- **Example models:** `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R`.
- **Notes:** Ratified by the maintainers 2026-12-19.

### tmax_abs (**canonical bare saturable absorption Vmax**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltmax_abs`. Maximum rate of saturable Michaelis-Menten absorption from depot / absorption compartment into central (amount / time).
- **Source aliases:** none.
- **Example models:** `Jansson_2008_eflornithine_rat.R`.

### kt_abs (**canonical bare saturable absorption half-saturation amount**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkt_abs`. Amount of drug in the depot / absorption compartment at which the saturable absorption rate is half-max (amount).
- **Source aliases:** none.
- **Example models:** `Jansson_2008_eflornithine_rat.R`.

### cl_ss (**canonical bare steady-state clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_ss`. Steady-state component of a time-varying clearance decomposition.
- **Source aliases:** none.
- **Example models:** time-varying-clearance popPK extractions.

### cl_time (**canonical bare time-varying clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_time`. Time-decay component of a time-varying clearance decomposition.
- **Source aliases:** none.
- **Example models:** time-varying-clearance popPK extractions.


### cl_time_max (**canonical signed maximum magnitude of a sigmoidal-in-time clearance change**)
- **Type:** paper-named-param
- **Role:** Signed magnitude of the clearance change approached as `t >> cl_t50`. In the
  usual sigmoidal-in-time form
  `td_cl <- exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))`
  it is the change in log-clearance, so a negative value (the common case for monoclonal
  antibodies) is a clearance that falls with time on treatment; the linear-fraction form
  `cl * (1 + cl_time_max_i * f(t))` uses the same name. The per-individual value after IIV
  is written `cl_time_max_i`.
- **Scale:** carried bare in `ini()`, signed, and never log-transformed, when the source
  estimated the magnitude itself (`EMAX = THETA(n)`, an additive or exponential eta on it, or
  a source that does not say) -- maintainers' ruling 2026-12-01. Exponential IIV on the bare
  value is `cl_time_max_i <- cl_time_max * exp(etacl_time_max)`. A source that estimated the
  LOG of the positive magnitude uses [[lcl_time_emax]] instead.
- **Source aliases:**
  - `cl_hill_max` / `lcl_hill_max` -- prior name (pre-2026-08-31 rename; see Notes).
  - `lcl_time_max` -- retired 2026-12-01: it read as the log of a quantity that is usually
    negative. Models that carried it moved to `cl_time_max` (source estimated the signed
    value) or `lcl_time_emax` (source estimated its log); `checkModelConventions()` reports
    the old spelling as an error (its `renamedParameters` map), and an enumerating test of the
    model files fails if one carries it.
- **Example models:** `Bajaj_2017_nivolumab.R` (`EMAX = THETA + ETA`, -0.295, additive eta), `Chen_2024_adebrelimab.R` (Code S1 `TVIMAX = THETA(5)`, -0.349, additive eta), `Jiang_2025_fanastomig.R` (Phoenix `Imax = tvImax * exp(nImax)`, -0.954, exponential eta written `cl_time_max * exp(etacl_time_max)`), `Masters_2022_avelumab.R` (linear-fraction form `cl_base * (1 + cl_time_max_i * f(t))`), `Du_2025_repotrectinib.R` (positive, 1.59, in a concentration-driven autoinduction), `Bonate_2004_apomine.R` (additive form `cl0 + cl_time_max * f(t)`, where the magnitude is an absolute clearance increment, 0.320 L/h; maintainers' ruling 2026-12-02 keeps this name, in clearance units, for the additive form rather than minting a separate one).
- **Notes:** The 2026-08-31 rename from `cl_hill_*` makes the name carry the
  STRUCTURE (time-varying clearance, `cl_time_*`) rather than only the shape of the curve.
  `hill` now appears solely on the shape coefficient `cl_time_hill`, where it is meaningful.
  Ties the family to the registered `cl_time` / `lcl_time` stem. The trio was used in ~20
  shipped models for a long time without a register entry; documented here as part of that
  rename. Distinct from maturation Hill coefficients such as `e_page_cl_hill`
  (`Tikiso_2021_abacavir.R`), which are covariate effects on CL maturation, not time.

### cl_t50 (**canonical half-time of a sigmoidal-in-time clearance change**)
- **Type:** bare-pk
- **Role:** Time at which half of `cl_time_max` has been reached, in the same sigmoidal
form. Log form `lcl_t50`. Units are the model's time unit.
- **Source aliases:**
  - `cl_hill_t50` / `lcl_hill_t50` -- prior name (pre-2026-08-31 rename).
- **Example models:** `Kuchimanchi_2024_dostarlimab.R`, `Masters_2022_avelumab.R`, `Yusuff_2026_voriconazole.R` (midpoint of a logistic-in-time transition between the absolute arms `lcl` and `lcl_late`, slope fixed at 0.1 1/h, rather than a Hill half-time; read the model body for the form).
- **Notes:** Named without a `time` infix because `t50` already denotes a time; see
[[cl_time_max]] for the rename rationale.

### cl_time_hill (**canonical Hill coefficient of a sigmoidal-in-time clearance change**)
- **Type:** paper-named-param
- **Role:** Sigmoid steepness exponent of the same time-varying clearance form. Log form
`lcl_time_hill`.
- **Scale:** `ini()` carries the coefficient on the scale the source estimated it on
  (maintainers' ruling 2026-12-01, the same rule as [[hill]]): bare `cl_time_hill` by
  default -- `HILL = THETA(n)`, a MU-referenced `MU_n = LOG(THETA(n))`, a fixed value, or a
  source that does not say -- and `lcl_time_hill` (with `cl_time_hill <- exp(lcl_time_hill)`
  in `model()`) only where the source estimated the logarithm (`HILL = EXP(THETA(n))`, a
  table row reporting `exp(theta)` or a log value). Exponential IIV on the bare coefficient
  is `cl_time_hill_i <- cl_time_hill * exp(etacl_time_hill)`. Both spellings are accepted
  by `checkModelConventions()`.
- **Source aliases:**
  - `cl_hill_gamma` / `lcl_hill_gamma` -- prior name (pre-2026-08-31 rename).
- **Example models:** bare -- `Chen_2024_adebrelimab.R` (Code S1 `HILL = THETA(7)`), `Rathi_2021_belantamab.R` (control stream `THETA(7)`), `Fau_2020_isatuximab.R` (with exponential IIV, `cl_time_hill_i`); log -- `Lee_2023_patritumab.R` (poster Table 4 reports the coefficient as `exp(theta9)` = 3.75).
- **Notes:** This is the one member where `hill` is the correct role token -- it names the
shape coefficient itself. See [[cl_time_max]] for the rename rationale.

### wt_dosenum_max, alb_dosenum_max, erythrocyte_sedimentation_rate_dosenum_max, neutrophil_cd64_ratio_dosenum_max (**canonical maximal log-scale change of a covariate over successive doses**)
- **Type:** paper-named-param
- **Role:** Signed magnitude of the log-scale change in a covariate that the model PREDICTS from its pre-treatment value as a function of the dose number, in the hyperbolic form `cov_pred <- COV * exp(<cov>_dosenum_max * (CYCLE - 1) / (dosenum50 - 1 + CYCLE - 1))`. `exp(<cov>_dosenum_max) - 1` is the asymptotic fractional change. The stem is the lower-case canonical covariate name (`WT` -> `wt`, `ERYTHROCYTE_SEDIMENTATION_RATE` -> `erythrocyte_sedimentation_rate`, `NEUTROPHIL_CD64_RATIO` -> `neutrophil_cd64_ratio`).
- **Source aliases:**
  - `Emax` -- Samuels 2025 Methods equation and Table S1 (one per biomarker); used in `Samuels_2025_infliximab.R`.
- **Example models:** `Samuels_2025_infliximab.R` (weight +0.046, albumin +0.110, ESR -0.978, nCD64 -0.362; the predicted biomarkers then enter infliximab clearance through the Xiong 2021 power covariate model).
- **Notes:** Linear and signed, not log-transformed: negative values mean the covariate falls (an inflammatory marker resolving with treatment). Driven by the dose COUNT, not by time or by dose amount, which is what the `dosenum` token records; it is distinct from the time-driven [[cl_time_max]] family and from the dose-amount constants `fdepot_dose50` / `fdepot_dosemax`. Estimated on covariate data rather than on concentrations, so a refit to PK data should hold these values.

### dosenum50 (**canonical dose number at half of a dose-count-driven covariate change**)
- **Type:** paper-named-param
- **Role:** The dose number (1-based, on the scale of the `CYCLE` covariate column) at which half of each `<cov>_dosenum_max` change has been reached, in the same hyperbolic form; `dosenum50 - 1` is the half-change point on the zero-based count of previous doses. Unitless count.
- **Source aliases:**
  - `D50` -- Samuels 2025 Methods ('D50 was fixed to 1.1'); the Data S1 code carries `D50 - 1 = 0.1` as a literal. Used in `Samuels_2025_infliximab.R`.
- **Example models:** `Samuels_2025_infliximab.R` (held at 1.1, shared by all four biomarker trajectories).
- **Notes:** Must exceed 1. A value just above 1 puts nearly the whole change between the first and second doses.

### vc_time_max (**canonical signed maximum magnitude of a sigmoidal-in-time change in central volume**)
- **Type:** paper-named-param
- **Role:** Volume counterpart of [[cl_time_max]]: the change in log central volume
  approached as `t >> vc_t50`, in the form
  `vc <- vc0 * exp(vc_time_max * t / (vc_t50 + t))`. Carried bare and signed in `ini()`
  on the same rule as [[cl_time_max]] (maintainers' ruling 2026-12-01).
- **Source aliases:**
  - `Imax_V` -- Nguyen 2021 Table 2 ("maximum fold increase in volume of distribution",
    although it is applied inside `exp()`).
- **Example models:** `Nguyen_2021_riluzole.R` (riluzole V/F in acute spinal cord injury;
  fixed at 4, beside `cl_time_max` fixed at 4 for CL/F).
- **Notes:** Use the matching stem for another volume (`vp_time_max`). Distinct from
  `cl_time_hyp` / `v_time_hyp`, the hyperbolic decline.

### vc_t50 (**canonical half-time of a sigmoidal-in-time change in central volume**)
- **Type:** bare-pk
- **Role:** Time at which half of `vc_time_max` has been reached, in the form above. Log
form `lvc_t50`. Units are the model's time unit.
- **Source aliases:**
  - `t50_V` -- Nguyen 2021 Table 2.
- **Example models:** `Nguyen_2021_riluzole.R` (`lvc_t50` = log(7.89 h)).
- **Notes:** Volume counterpart of [[cl_t50]].

### cl_time_slope (**canonical fractional slope of a linear-in-time clearance change**)
- **Type:** paper-named-param
- **Role:** Fractional change in clearance per unit time in the linear-in-time form
`cl <- cl_base * (1 + cl_time_slope * t)` (1/time). A positive value is a clearance that
rises from its value at `t = 0`; a negative value one that falls. Carried on the linear
scale in `ini()`, with no `l` form, because a slope may take either sign (the same reason
`kel_exp_famp` is linear).
- **Source aliases:**
  - `Increase CL per hour` -- Cloesmeijer 2020 Table 3, printed as 0.213 and stated in the Discussion as 0.213 percent per hour.
  - `e_t_cl_snk` -- Flint 2017, the same linear form on the S-norketamine metabolite clearance under a covariate-effect-style name that predates this entry (not yet renamed).
- **Example models:** `Cloesmeijer_2020_clonidine.R` (clonidine CL of 17.0 L/h at the start of the infusion rising by 0.00213 per hour, to 20.5 L/h at 96 h).
- **Notes:** The fourth functional form of the time-varying clearance family, alongside the
sigmoidal `cl_time_max` / `cl_t50` / `cl_time_hill`, the exponential `cl_exp_*` and the
step `ltclchange` / `lcl_late`. `t` is the time the source measured the change from --
usually the start of treatment, so the first dose must sit at `t = 0` -- and the model's
time unit fixes the slope's unit. A source that reports the slope as a percentage per unit
time is divided by 100. The form is unbounded, so it is valid only over the time span the
source studied; unlike `cl_time_max` it has no plateau. Distinct from the additive
`lcl_ss` / `lcl_time` decomposition, whose `cl_time` is a clearance arm with clearance
units rather than a dimensionless-per-time rate.

### cl_time_fday (**canonical fractional clearance increase compounded per dosing day**)
- **Type:** paper-named-param
- **Role:** Fraction by which clearance grows once per 24-h dosing day, compounded, in the
form `cl <- cl_day1 * (1 + cl_time_fday)^floor(t / 24)`, where `cl_day1` is the clearance
on the first dosing day and `t = 0` is the first dose. Dimensionless (fraction per dosing
day); a source that reports a percentage per day is divided by 100. Carried on the linear
scale in `ini()`, with no `l` form, because it is a signed rate (the same reason as
`cl_time_slope`).
- **Source aliases:**
  - `Ind_Factor` / `Ind_factor` -- Chang 2023, 'factor for percent cumulative increase in CL/F per dosing day', printed as 1.1 percent (rifapentine) and 0.9 percent (rifabutin) in Table 5.
- **Example models:** `Chang_2023_rifapentine_mouse.R`, `Chang_2023_rifabutin_mouse.R` (rifamycin autoinduction in mice dosed twice daily for 8 weeks: CL/F about 1.7-fold higher on day 52 than on day 1).
- **Notes:** The geometric, per-day-stepped member of the time-varying clearance family,
alongside the sigmoidal `cl_time_max` / `cl_t50` / `cl_time_hill`, the exponential
`cl_exp_*`, the linear `cl_time_slope` and the step `ltclchange` / `lcl_late`. It differs
from `cl_time_slope` in compounding (`(1 + f)^n`, not `1 + f * t`) and in stepping once
per day rather than changing continuously. The day index `floor(t / 24)` equals the
number of elapsed dosing days only when dosing is daily from `t = 0`; a schedule with
dosing-free days needs the index rebuilt. Like `cl_time_slope` the form is unbounded, so
it is valid only over the time span the source studied.

### cl_time_hyp, v_time_hyp (**canonical rate of a hyperbolic decline in clearance or volume with time**)
- **Type:** paper-named-param
- **Role:** Rate constant of the hyperbolic time course `cl <- cl0 / (1 + cl_time_hyp * t)` (and
`vc <- vc0 / (1 + v_time_hyp * t)`, `vp <- vp0 / (1 + v_time_hyp * t)` for the volumes), in
1/time. `1 / cl` rises linearly in time, so the parameter falls by half at `t = 1 / cl_time_hyp`.
Carried on the linear scale in `ini()`, with no `l` form, because the source places an
additive random effect on it so that individual rates may take either sign. `v_time_hyp`
names one rate shared by the central and peripheral volumes when the source applies the
same rate to both. Metabolite forms take the registered suffix (`cl_time_hyp_su12662`).
- **Source aliases:**
  - `beta_CL`, `beta_TIME,CL` / `beta_V`, `beta_TIME,Vc` -- Liu 2026 Supplementary S2
    equations and Table S2.
- **Example models:** `Liu_2026_sunitinib.R` (sunitinib CL/F 0.00365 and SU12662 CL/F
  0.00801 per week; V/F 0.00168 and 0.0125 per week; time in weeks since the first dose; one
  additive random effect per parameter class shared by parent and metabolite, the metabolite
  receiving it divided by an estimated scale).
- **Notes:** A further shape of the time-varying clearance family, beside the sigmoidal
`cl_time_max` / `cl_t50` / `cl_time_hill`, the exponential `cl_exp_*`, the linear
`cl_time_slope`, the compounded `cl_time_fday` and the step `ltclchange`. Do not use
`cl_time_slope` for it: for small `cl_time_hyp * t` the two forms agree to first order, and
papers sometimes describe the hyperbolic form as a "linear decrease" (Liu 2026 does), but
they separate as `t` grows and the hyperbolic form never crosses zero for a positive rate.
The form is valid only over the time span the source studied.

### cl_pna0 (**canonical value of a maturing parameter at postnatal age zero**)
- **Type:** bare-pk
- **Role:** Intercept of an Anderson-Holford postnatal-age maturation curve: the value the maturing parameter takes at PNA 0, in that parameter's own units. Log form `lcl_pna0`. Used in the additive maturation form `cl <- cl_pna0 + cl_matspan * PNA^hill / (pna50^hill + PNA^hill)`. It is the INTERCEPT, not the plateau; the plateau is `cl_pna0 + cl_matspan`.
- **Source aliases:**
  - `theta1` -- Kata 2025 Eq. 5 and Table 2 ("theta1 is the intercept of this curve, which corresponds to the GCV clearance at PNA 0").
- **Example models:** `Kata_2025_ganciclovir_maturation.R` (founding example; `theta1` = 8.80 mL/min/1.73m^2, 95% CI 8.26-9.34).
- **Notes:** Ratified by the maintainers 2026-09-11 with the Kata 2025 ganciclovir extraction. Substitute the maturing parameter's own stem when the model matures something other than clearance -- the structural sibling `Wu_2024_gfr_maturation.R` matures a glomerular filtration rate and so uses `lgfrbirth` for this role. Distinct from [[cl_time_max]], whose amplitude is a LOG-scale magnitude consumed inside `exp()` and whose driver is time on study rather than the subject's postnatal age.

### cl_matspan (**canonical absolute span of a postnatal-age maturation**)
- **Type:** bare-pk
- **Role:** Absolute amount of the maturing parameter gained between postnatal age 0 and full maturation, in that parameter's own units, in the additive Anderson-Holford form `cl <- cl_pna0 + cl_matspan * PNA^hill / (pna50^hill + PNA^hill)`. Log form `lcl_matspan`. It is the SPAN, not the plateau: the asymptote is `cl_pna0 + cl_matspan`.
- **Source aliases:**
  - `theta2` -- Kata 2025 Eq. 5 and Table 2, where the Table 2 footnote calls it "the scaling factor".
- **Example models:** `Kata_2025_ganciclovir_maturation.R` (founding example; `theta2` = 222 mL/min/1.73m^2, 95% CI 169-274, giving an asymptote of 230.8).
- **Notes:** Ratified by the maintainers 2026-09-11 with the Kata 2025 ganciclovir extraction. Named `matspan` rather than `max` precisely because it is not the maximum the parameter reaches -- naming it `cl_time_max` or `cl_max` would invite a reader to use it as a total clearance, the failure the `cl_exp_component` naming rule warns against. Substitute the maturing parameter's own stem for other parameters; `Wu_2024_gfr_maturation.R` uses `lgfrmax` for the analogous (there allometrically-scaled) plateau.

### pna50 (**canonical postnatal age at half of a maturation span**)
- **Type:** bare-pk
- **Role:** Postnatal age at which an Anderson-Holford maturation has covered half of its span, i.e. at which the maturing parameter equals `cl_pna0 + cl_matspan / 2`. Units are days. Log form `lpna50`.
- **Source aliases:**
  - `theta4` -- Kata 2025 Eq. 5 and Table 2 ("theta4 describes the maturation half-time"; Results: "the age at 50% maturity of GCV CL, was 95.8 (days)").
  - `TVPNA50`, `PNA50` -- Wu 2024 Eq. 4 and Table II.
- **Example models:** `Kata_2025_ganciclovir_maturation.R` (founding example; `theta4` = 95.8 days, 95% CI 79.5-112), `Wu_2024_gfr_maturation.R` (`TVPNA50` = 34 days, power-scaled by gestational age).
- **Notes:** Ratified by the maintainers 2026-09-11 with the Kata 2025 ganciclovir extraction, formalising the previously-informal usage already shipped in `Wu_2024_gfr_maturation.R`. Distinct from [[cl_t50]]: that half-time belongs to a clearance drifting with time on study or on treatment, whereas `pna50` is anchored to the subject's postnatal age, which is a property of the subject. A model may legitimately carry both. The `pna` anchor in the name is what keeps this out of the bare-`t50` namespace the `cl_time_` family forbids.

### lksyn_gfrbirth, ksyn_gfrbirth (**canonical log-transformed creatinine synthesis rate relative to GFR at birth**)
- **Type:** log-transformed-pk
- **Role:** Ratio of the zero-order creatinine synthesis rate to the glomerular filtration rate at birth, in concentration units (mg/dL). It is the steady-state serum creatinine a neonate would have with no tubular back-flow and birth-level GFR, and is the identifiable combination when ksyn and GFR are not separately estimable from serum creatinine alone: `Cc <- (1 + q_uf) * ksyn_gfrbirth / gfr_gfrbirth`.
- **Source aliases:** `ksyn/GFR0` -- Krzyzanski 2021 Table 1 and Krzyzanski 2023 Table II.
- **Example models:** `Krzyzanski_2023_creatinine.R` (cell means by renal status x survival, `lksyn_gfrbirth_nrf_surv` = log(0.631 mg/dL), ...).
- **Notes:** Ratified 2026-12-10. Built from the registered tokens `ksyn` and `gfrbirth` (the GFR-at-birth stem of `Wu_2024_gfr_maturation.R`; see [[cl_pna0]]). Distinct from [[ksyn]] itself, which is an absolute rate.

### lgfrmax_gfrbirth, gfrmax_gfrbirth (**canonical log-transformed steady-state GFR relative to GFR at birth**)
- **Type:** log-transformed-pk
- **Role:** Plateau of a postnatal glomerular-filtration-rate rise expressed relative to the GFR at birth (unitless, >= 1 for a rising GFR): `gfr_gfrbirth <- 1 + (gfrmax_gfrbirth - 1) * PNA^hill / (pna50^hill + PNA^hill)`.
- **Source aliases:** `GFRss/GFR0` -- Krzyzanski 2021 Table 1 and Krzyzanski 2023 Table II.
- **Example models:** `Krzyzanski_2023_creatinine.R` (1.74).
- **Notes:** Ratified 2026-12-10. Uses the `gfrmax` plateau stem of `Wu_2024_gfr_maturation.R`; the relative form exists because only the ratio is identifiable from serum creatinine.

### lqmax_uf, qmax_uf (**canonical log-transformed peak tubular back-flow relative to urine flow**)
- **Type:** log-transformed-pk
- **Role:** Peak of a transient back-flow of creatinine (or drug) from the renal tubules to plasma, relative to the urine flow (unitless), in a Gaussian back-flow `q_uf <- qmax_uf * exp(-k_backflow^2 / 2 * (PNA - pnap)^2)` that raises serum creatinine by the factor `1 + q_uf`.
- **Source aliases:** `Qmax/UF` -- Krzyzanski 2021 Table 1 and Krzyzanski 2023 Table II.
- **Example models:** `Krzyzanski_2023_creatinine.R` (0.575 at GA 34.2 weeks, fixed).
- **Notes:** Ratified 2026-12-10. `uf` is the registered urine-flow token ([[luf]]).

### lpnap, pnap (**canonical log-transformed postnatal age at the tubular back-flow peak**)
- **Type:** log-transformed-pk
- **Role:** Postnatal age (days) at which the Gaussian tubular back-flow `q_uf` peaks; partner of [[lqmax_uf]] and [[lk_backflow]].
- **Source aliases:** `PNAp` -- Krzyzanski 2021 Table 1 and Krzyzanski 2023 Table II.
- **Example models:** `Krzyzanski_2023_creatinine.R` (2.42 days at GA 34.2 weeks, fixed).
- **Notes:** Ratified 2026-12-10. Distinct from [[pna50]], the half-time of the GFR rise.

### lk_backflow, k_backflow (**canonical log-transformed time-scale factor of a Gaussian tubular back-flow**)
- **Type:** log-transformed-pk
- **Role:** Inverse standard deviation (1/day) of the Gaussian tubular back-flow `q_uf <- qmax_uf * exp(-k_backflow^2 / 2 * (PNA - pnap)^2)`; it sets the width of the back-flow peak.
- **Source aliases:** `K` -- Krzyzanski 2021 Table 1 and Krzyzanski 2023 Table II.
- **Example models:** `Krzyzanski_2023_creatinine.R` (0.709 1/day, fixed).
- **Notes:** Ratified 2026-12-10. Not a first-order rate constant despite its units.

### age50_kel (**canonical chronological age at half of a fractional age effect on a parameter**)
- **Type:** bare-pk
- **Role:** Chronological age, in years, at which half of the maximal fractional change in a parameter has occurred, in the hyperbolic (Imax / Emax with hill = 1) form `kel <- exp(lkel) * (1 - e_age_kel * AGE / (age50_kel + AGE))` for a decline or `... * (1 + e_age_kel * AGE / (age50_kel + AGE))` for a rise. Log form `lage50_kel`. The magnitude is the fraction `e_age_kel` of the AGE = 0 value, carried by the ordinary covariate-effect grammar, so a paper that fixes that fraction (Fra = 1) keeps the `fixed()` provenance on its own line. The family is `age50_<param>[_<metab>]`: substitute the parameter's own stem for other parameters, and append a registered metabolite suffix for a metabolite's parameter (`age50_kel_hmsva`).
- **Source aliases:**
  - `thetaAGE2`, `thetaAGE4` -- Ogungbenro 2019 Table 1 ("age (50%) on CLHSVAe (year)" = 5.34, "age (50%) on CLDHSe (year)" = 6.3), Eqs 3-4.
- **Example models:** `Ogungbenro_2019_simvastatin.R` (founding example; `age50_kel_hmsva` = 5.34 years with `e_age_kel_hmsva` fixed at 1, `age50_kel_dhsv` = 6.3 years with `e_age_kel_dhsv` = 0.90; both describe a DECLINE in metabolite elimination over 8.8-20.2 years).
- **Notes:** Ratified by the maintainers 2026-10-02 with the Ogungbenro 2019 simvastatin extraction. Distinct from [[pna50]] on three counts: `pna50` is in DAYS of postnatal age, belongs to an INCREASING maturation, and is the half-point of an ABSOLUTE span (`cl_matspan`) added to an intercept; `age50_<param>` is in YEARS of chronological age, may describe a rise or a decline, and is the half-point of a FRACTIONAL change of the AGE = 0 value. The founding paper's finding is that the effect is not maturation, so filing it under the maturation canonicals would misdescribe it. Also distinct from [[cl_t50]] (a half-time on time on study) and from the gestational-age [[crcl_ega50]]. Several shipped models carry the bare spelling for an increasing `AGE / (AGE + age50_cl)` maturation -- `age50_cl` (`Cleary_2023_risdiplam.R`, `SchaedeliStark_2024_balovaptan.R`) and `age50_vc` (`Cleary_2023_risdiplam.R`, `Zhou_2021_belimumab.R`) -- which is the same role with `e_age_<param>` = 1 implicit; they are candidates to migrate onto the log form. The same `<cov>50_<param>` grammar applies to any continuous covariate driving a hyperbolic fractional change in a parameter: see [[vload50_cl]] for plasma HIV-1 RNA.

### vload50_cl (**canonical viral load at half of a fractional viral-load effect on clearance**)
- **Type:** bare-pk
- **Role:** Plasma viral load (in the units of the driving `<VIRUS>_VLOAD` column, linear scale) at which half of the maximal fractional increase in clearance has occurred, in the hyperbolic Emax form `cl <- exp(lcl) * (1 + e_vload_cl * HIV_VLOAD^hill / (vload50_cl^hill + HIV_VLOAD^hill))`. Log form `lvload50_cl`. The maximal fractional increase `e_vload_cl` (log form `le_vload_cl`, IIV `etale_vload_cl`) uses the ordinary covariate-effect grammar. The family is `vload50_<param>`, the viral-load member of the `<cov>50_<param>` grammar founded by [[age50_kel]]; substitute the parameter's own stem for other parameters.
- **Source aliases:**
  - `EC50` -- Smith 2026 Table 1 ("EC50" = 4.22 log10(copy/mL); Results "EC50 of ... 16,595 copies/mL"), with `CLmax` = 5.46 as the paired maximal increase and `gamma` = 1 FIXED.
- **Example models:** `Smith_2026_VRC07523LS.R` (founding example; `vload50_cl` = 10^4.22 = 16,596 copies/mL, `e_vload_cl` = 5.46 with IIV, driven by the time-varying `HIV_VLOAD` column).
- **Notes:** Ratified by the maintainers 2026-11-20 with the Smith 2026 VRC07-523LS extraction. Named for the covariate rather than as a PD `ec50`, because the quantity is a covariate concentration modulating a PK parameter, not a drug concentration producing an effect; `lec50_vload_cl` was considered and rejected. The column it scales is carried on the LINEAR scale even when the paper reports the half-point in log10 units, so convert the reported log10 value with `log(10^x)` in `ini()`.

### thalf_age_cl (**canonical half-life, in years of age, of an exponential age-maturation of a parameter**)
- **Type:** paper-named-param
- **Role:** Age, in years, over which the remaining fractional deficit of a parameter halves in the exponential maturation form `cl <- exp(lcl) * (1 - e_age_cl * exp(-log(2) * AGE / thalf_age_cl))`, where `e_age_cl` is the fractional reduction at birth (AGE = 0). The family is `thalf_age_<param>`: substitute the parameter's own stem for other parameters.
- **Source aliases:**
  - `t1/2,matur` -- Jamois 2025 Table S1 (2.44 years); `THETA(22)` in Table S6.
- **Example models:** `Jamois_2025_tocilizumab_ra.R` (founding example; `thalf_age_cl` = 2.44 years with `e_age_cl` = 0.262).
- **Notes:** Ratified 2026-12-02. Quantity-first like its hyperbolic sibling [[age50_kel]] (`age50_<param>`, the age at HALF of the effect), with the same `age` axis in years; this one is the half-life of an exponential approach, so the two are not interchangeable. Distinct from the postnatal-age decay RATE `l<param>_pna_kdes` (1/day of postnatal age) and from the time-on-study half-time [[cl_t50]].

### crcl_ega0 (**canonical baseline creatinine clearance at gestational age zero**)
- **Type:** bare-pk
- **Role:** Intercept of a gestational-age maturation curve for maternal creatinine clearance: the nonpregnant CrCL the trajectory takes at EGA 0, in mL/min. Log form `lcrcl_ega0`. Used in the additive hyperbolic form `CrCL <- crcl_ega0 + crcl_matspan * EGA / (crcl_ega50 + EGA)`. It is the INTERCEPT, not the plateau. It is also the denominator a semiphysiological PK model divides by to form the normalised change in renal function `CrCL(EGA)/CrCL(0)`, which is 1 at EGA 0 by construction.
- **Source aliases:**
  - `CrCL0` -- van Hasselt 2014 Methods eq 4 and Table 3 ("CrCL0 represented baseline (nonpregnant CrCL)").
- **Example models:** `vanHasselt_2014_crcl_pregnancy.R` (founding example; `CrCL0` = 97.83 mL/min, fixed from the upstream meta-analysis), `vanHasselt_2014_cefazolin_semiphysiological.R` (same trajectory embedded as the clearance-driving covariate layer).
- **Notes:** Ratified by the maintainers 2026-09-21 with the van Hasselt 2014 cefazolin-in-pregnancy extraction. This is the same additive Anderson-Holford shape as [[cl_pna0]] with `hill` = 1, but on a MATERNAL GESTATIONAL AGE axis rather than a postnatal-age axis, so it is a sibling family and not an instance of that one: reusing [[pna50]] here would contradict that entry's own rationale, which is that the age anchor in the name is what keeps the half-point out of the bare-`t50` namespace. The maintainers' ruling kept every token of the curve inside the `crcl_` namespace rather than minting a bare `ega50`, so the axis anchor is carried as an infix. Driven by the ratified covariate column `EGA`.

### crcl_matspan (**canonical span of a gestational creatinine-clearance rise**)
- **Type:** bare-pk
- **Role:** Absolute amount of creatinine clearance gained between the nonpregnant baseline and the asymptote of the gestational rise, in mL/min, in the additive form `CrCL <- crcl_ega0 + crcl_matspan * EGA / (crcl_ega50 + EGA)`. Log form `lcrcl_matspan`. It is the SPAN, not the plateau, and not the value reached at term: the asymptote is `crcl_ega0 + crcl_matspan`, and at a term EGA of 40 weeks the curve has only covered `40/(crcl_ega50 + 40)` of the span.
- **Source aliases:**
  - `CrCLMAX` -- van Hasselt 2014 Methods eq 4 and Table 3 ("CrCLMAX represented maximum typical increase in CrCL").
- **Example models:** `vanHasselt_2014_crcl_pregnancy.R` (founding example; `CrCLMAX` = 83.83 mL/min, fixed), `vanHasselt_2014_cefazolin_semiphysiological.R`.
- **Notes:** Ratified by the maintainers 2026-09-21 with the van Hasselt 2014 extraction. Named `matspan` for exactly the reason [[cl_matspan]] is: the paper's own symbol `CrCLMAX` invites a reader to use it as the maximum creatinine clearance, which it is not. Table 3 leaves the unit cell blank for this row; mL/min is forced by the dimensional coherence of eq 4, where it is added to a mL/min baseline.

### crcl_ega50 (**canonical gestational age at half of a creatinine-clearance span**)
- **Type:** bare-pk
- **Role:** Maternal gestational age, in weeks, at which the gestational creatinine-clearance rise has covered half of its span, i.e. at which `CrCL` equals `crcl_ega0 + crcl_matspan / 2`. Log form `lcrcl_ega50`.
- **Source aliases:**
  - `CrCL50` -- van Hasselt 2014 Methods eq 4 and Table 3 ("CrCL50 represented the time of half-maximum change in CrCL").
- **Example models:** `vanHasselt_2014_crcl_pregnancy.R` (founding example; `CrCL50` = 13.3 weeks, fixed), `vanHasselt_2014_cefazolin_semiphysiological.R`.
- **Notes:** Ratified by the maintainers 2026-09-21 with the van Hasselt 2014 extraction. Distinct from [[pna50]], which is anchored to POSTNATAL age; the two axes are not interchangeable and a name anchored to one must not be reused for the other. Also distinct from [[cl_t50]], a half-time on time-on-study. The paper's symbol `CrCL50` reads as a CrCL value when it is in fact a TIME in weeks, which is why the canonical carries the `ega` anchor instead. Units are weeks, matching the `EGA` covariate column.

### cl_renal (**canonical bare renal clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_renal`. Renal component of an additive renal + non-renal clearance decomposition.
- **Source aliases:** none.
- **Example models:** `Jonckheere_2019_cefepime.R`.

### cl_tmdd (**canonical bare target-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_tmdd`. Target-mediated component of an additive clearance decomposition.
- **Source aliases:** `clnl` (Brossard 2025).
- **Example models:** `Brossard_2025_emapalumab.R`.

### cl_nonren (**canonical bare non-renal clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_nonren`. Non-renal component of an additive renal + non-renal clearance decomposition.
- **Source aliases:** none.
- **Example models:** `Jonckheere_2019_cefepime.R`.

### kel_renal (**canonical bare renal elimination rate constant arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkel_renal`. Renal component of an additive renal + non-renal elimination rate constant (1 / time). Also the conventional name for a renal rate constant DERIVED inside `model()` as `cl_renal / vc` (e.g. to drive a `urine` compartment), in which case no `lkel_renal` is estimated.
- **Source aliases:** none.
- **Example models:** `Liu_2020_cefepime.R` (estimated arm); `Bulitta_2011_cefpirome.R`, `Borghardt_2016_olodaterol.R` (derived from `cl_renal`).

### kel_nonren (**canonical bare non-renal elimination rate constant arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkel_nonren`. Non-renal component of an additive renal + non-renal elimination rate constant (1 / time); like `kel_renal`, also used for the value derived as `cl_nonren / vc`.
- **Source aliases:** none.
- **Example models:** `Liu_2020_cefepime.R` (estimated arm); `Bulitta_2011_cefpirome.R`, `Borghardt_2016_olodaterol.R` (derived from `cl_nonren`).

### crcl_hinge (**canonical breakpoint of a piecewise-linear renal-function covariate relationship**)
- **Type:** bare-pk
- **Role:** The segmented-regression KNOT of a piecewise-linear ("reverse hockey stick") renal-function covariate relationship: the value of the covariate `CRCL` at which the rising linear arm meets the flat arm, in the units of the `CRCL` column it acts on (mL/min for a raw creatinine clearance, mL/min/1.73 m^2 for a BSA-normalised eGFR). Clamping the covariate axis at the knot expresses the whole relationship as one expression, `cl <- cl_nonren + e_crcl_cl_renal * min(CRCL, crcl_hinge)`, in which the two arms meet CONTINUOUSLY at `CRCL = crcl_hinge`. `crcl_hinge` is the bare name used inside `model()`; the `ini()` entry is the log form `lcrcl_hinge`, back-transformed as `crcl_hinge <- exp(lcrcl_hinge)`, following the `pna50` / `lpna50` pattern.
- **Source aliases:**
  - `CrCl0`, `eGFR0` -- Li 2017 Equation 7 and Table 5.
- **Example models:** `Li_2017_pomalidomide_crcl.R` (founding example; `CrCl0` = 37.7 mL/min, bootstrap CI 35.027-50.343), `Li_2017_pomalidomide_egfr.R` (`eGFR0` = 26.0 mL/min/1.73 m^2, bootstrap CI 25.01-30.899).
- **Notes:** `hinge` is the segmented-regression / spline term for the knot at which two linear arms meet, and CONTINUITY at that knot is exactly what distinguishes this shape from the register's other breakpoints. It is not spelled `crcl50` -- there is no half-maximal point anywhere in this form, and the `*50` names in this register (`pna50`, `cl_t50`, `ec50`, `dr50`) all denote one. **The plateau is not a separate parameter**: by continuity it is `cl_nonren + e_crcl_cl_renal * crcl_hinge`, and a source that tabulates an intercept, a slope and a breakpoint but no plateau (as Li 2017 Table 5 does) is reporting this continuous hinge. Generalises as `<cov>_hinge` for the same shape on another covariate axis; `Zingmark_2003_clomethiazole.R` already ships this exact role unregistered as `wt50` ("Body weight cap for the piecewise WT-CL relationship"), a candidate to migrate to `wt_hinge`. Distinct from [[tclchange]] and [[tkacut]], which are breakpoints on the TIME axis separating two mutually exclusive arms of a piecewise-CONSTANT relationship, where the two arms need not meet; `crcl_hinge` sits on a covariate axis and joins two arms that do. **Deliberately NOT spelled `crcl_cap`**, which is already in use in the modeldb for a different concept -- an externally-imposed ceiling applied to the covariate before an otherwise-ordinary effect, with no second arm and nothing fitted at the breakpoint (`Tong_2026_vancomycin_thomson.R` and `Tong_2026_vancomycin_goti.R` both carry `crcl_cap <- fixed(150)` style dataset clamps, and `Chen_2023_vancomycin.R` / `Sahota_2015_miridesap.R` use `crcl_capped` locals for the same). A `_hinge` is an ESTIMATED structural parameter that joins two arms; a `_cap` is a preprocessing clamp. Keeping the two spellings apart preserves that distinction.

### cl_hemodialysis (**canonical bare dialysis-active clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_hemodialysis`. Extracorporeal renal-replacement-therapy clearance arm; added to the body baseline `cl` only when the time-varying `HEMODIALYSIS` covariate is 1.
- **Source aliases:** `CL_HD`, `CLHD`, `CL_HF`, `CL_HDF`.
- **Example models:** `Veinstein_2013_gentamicin.R`.

### clmax_hemoadsorption, amax_hemoadsorption (**canonical bare extracorporeal-hemoadsorption arm**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lclmax_hemoadsorption` and `lamax_hemoadsorption`, derived inside `model()`. `clmax_hemoadsorption` is the cartridge clearance at zero load (L/h) and `amax_hemoadsorption` the cartridge adsorption capacity (mg). The time-varying arm itself is named `cl_hemoadsorption` (without `max`) and is what gets added to `cl`: `cl_hemoadsorption <- HEMOADSORB_ACTIVE * clmax_hemoadsorption * (1 - adsorbed / amax_hemoadsorption)`.
- **Source aliases:** `CLmax`, `Amax` (Leber 2023 Eq. 2).
- **Example models:** `Leber_2023_tacrolimus_sheep.R`, `Leber_2023_ciclosporin_sheep.R`, `Leber_2023_mycophenolateMofetil_sheep.R`, `Leber_2023_everolimus_sheep.R`, `Leber_2023_methylprednisolone_sheep.R`.

### cl_tsnet (**canonical bare net-tubular-secretion clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_tsnet`. Net renal tubular-secretion component (secretion minus reabsorption) of a renal clearance decomposition `CL_renal_total = GFR + CL_tsnet`.
- **Source aliases:** `nCTS`, `CL_SEC`.
- **Example models:** `Chen_2025_iohexol_creatinine.R` (as the analyte-suffixed `cl_tsnet_creatinine` derived in `model`).

### cl_met (**canonical bare metabolic-formation clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_met`. Metabolite-formation component (parent-to-metabolite mass flux) of an additive metabolic + non-metabolic clearance decomposition.
- **Source aliases:** none.
- **Example models:** `Lehr_2010_tesofensine.R`.

### cl_nonmet (**canonical bare non-metabolic-formation clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_nonmet`. Non-formation (non-metabolite-producing) elimination component of an additive metabolic + non-metabolic clearance decomposition.
- **Source aliases:** none.
- **Example models:** `Lehr_2010_tesofensine.R`.

### cl_2b6 (**canonical bare CYP2B6-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_2b6`. CYP2B6-mediated metabolic clearance arm; dynamically multiplied by `enzyme_2b6(t)` for the autoinduction contribution.
- **Source aliases:** none.
- **Example models:** `Heathman_2024_efavirenz.R`.

### cl_2a6 (**canonical bare CYP2A6-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_2a6`. CYP2A6-mediated metabolic clearance arm; dynamically multiplied by `enzyme_2a6(t)` for the autoinduction contribution.
- **Source aliases:** none.
- **Example models:** `Heathman_2024_efavirenz.R`.

### cl_2c9 (**canonical bare CYP2C9-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_2c9`. CYP2C9-mediated metabolic clearance arm; multiplied by a CYP2C9 diplotype relative activity and by a coadministered CYP2C9 perpetrator's relative activity.
- **Source aliases:** none.
- **Example models:** `Huth_2019_siponimod.R`.

### cl_3a4 (**canonical bare CYP3A4-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_3a4`. CYP3A4-mediated metabolic clearance arm; multiplied by a coadministered CYP3A4 perpetrator's relative activity, which in an oral model simultaneously rescales gut-wall and hepatic first-pass extraction through the well-stirred relation.
- **Source aliases:** none.
- **Example models:** `Huth_2019_siponimod.R`.

### cl_other (**canonical bare residual clearance arm**)
- **Type:** bare-pk
- **Role:** The part of total clearance not attributed to any named arm in a route-decomposed clearance model, formed inside `model()` as the total minus the named arms. Untouched by the covariates and perpetrators that scale the named arms, so it is what bounds the attainable interaction magnitude: a complete inhibitor of one route can at most raise exposure by the reciprocal of the remaining share.
- **Source aliases:** none.
- **Example models:** `Huth_2019_siponimod.R` (`cl_other <- cl_ref - cl_2c9 - cl_3a4` = 0.0655 L/h, the CYP2B6 + CYP2C8 + CYP2C19 residue of Huth 2019 Table 5 section 4), `Smythe_2013_gatifloxacin.R`, `Franken_2015_morphine.R` (both used the name bare before it had a register entry).
- **Notes:** Registered 2026-09-24 as a backfill of a name already shipping bare in two models. Matches the singular `_other` member registered for `fm_other` and `lkp_other`; a plural `cl_others` is not a permitted alias. Keep it a derived `model()` quantity formed by subtraction rather than an `ini()` parameter, so the arms provably sum to the total.

### cl_ref (**canonical bare reference-condition total clearance**)
- **Type:** bare-pk
- **Role:** Total clearance in the model's reference condition (reference genotype, no perpetrator, reference covariate values), used inside `model()` as the denominator that turns an absolute clearance into a relative one. Its principal use is a well-stirred hepatic-extraction term: writing `eh_current = eh * cl / cl_ref` lets the reference extraction ratio be the only `ini()` entry and cancels the unpublished hepatic blood flow out of the arithmetic entirely.
- **Source aliases:** none.
- **Example models:** `Huth_2019_siponimod.R` (`cl_ref <- exp(lcl)` = 3.12 L/h, the CYP2C9*1/*1 no-perpetrator clearance), `Falkenhagen_2023_warfarin_qsp.R` (`cl_ref` = the CYP2C9*1/*1 reference clearance used as the denominator of a genotype ratio; used the name before it had a register entry).
- **Notes:** Registered 2026-09-24 with the Huth 2019 siponimod extraction. Distinct from `cl_ss` (a steady-state arm of a time-varying clearance) and from `clr` (renal clearance): `cl_ref` is the same quantity as `cl` evaluated at the reference condition, carried separately only so relative terms can be written without repeating the expression.

### cl_ugt (**canonical bare UGT-mediated clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_ugt`. UGT (typically UGT2B7) -mediated metabolic clearance arm; constant in time (not autoinduced in the founding example).
- **Source aliases:** none.
- **Example models:** `Heathman_2024_efavirenz.R`.

### d1 (**canonical bare zero-order absorption duration**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ld1`. Duration of the zero-order input rate into the depot (or central) compartment for sequential zero+first-order or pure zero-order absorption models.
- **Source aliases:**
  - `D1` -- NONMEM / paper notation.
  - `duration` -- alternate paper notation.
- **Example models:** `Aouri_2017_rilpivirine.R`, `Goggin_2004_emfilermin.R`, `Heathman_2024_efavirenz.R`.

### d2 (**canonical bare second-process zero-order absorption duration**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ld2`. Duration of the zero-order input rate of the second process of a multi-phase zero-order release input function; applied via `dur(depot2) <- d2` or `dur(central) <- d2`.
- **Source aliases:**
  - `D2` -- NONMEM / paper notation.
  - `dT2` -- Gasthuys 2023 paper notation.
- **Example models:** `Gasthuys_2023_paracetamol_human.R`, `Jeon_2013_interferonAlfa2a.R`, `Kim_2017_fimasartan.R`, `Wang_2024_risperidone_consta.R`, `Laffont_2024_nalmefene.R`.

### amt_fo (**canonical bare first-order absorbed-amount cap**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lamt_fo`: the maximum amount of a dose absorbed by the first-order arm of a parallel zero-/first-order absorption model, giving `ffo = min(1, amt_fo / dose)`.
- **Source aliases:**
  - `AK1` -- Wojciechowski 2022 notation.
- **Example models:** `Wojciechowski_2022_abrocitinib.R`.

### tlag (**canonical bare absorption lag time**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltlag`. Absorption lag time before drug enters the depot (time).
- **Source aliases:**
  - `alag` -- legacy.
- **Example models:** delayed-absorption oral PK models.

### dtlag2 (**canonical bare increment of the second absorption arm's lag time over the first**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ldtlag2`. Increment of the second absorption arm's lag time over the first arm's lag (time); `tlag2 <- tlag + dtlag2`, or `tlag2 <- mtt + dtlag2` when the first arm is a transit chain.
- **Source aliases:**
  - `diffTlag2` -- Monolix notation (Wang 2022; Kaikousidis 2024).
- **Example models:** `Wang_2022b_mycophenolic_acid.R`, `Kaikousidis_2024_ropinirole.R`.

### tacro (**canonical bare acrophase**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltacro`. Peak-time parameter for circadian-IDR templates.
- **Source aliases:**
  - `tz` -- legacy.
- **Example models:** circadian indirect-response templates.

### clabs (**canonical bare absorption clearance from a luminal segment**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lclabs`. Absorption clearance (volume / time) out of a luminal segment; the per-segment rate is `clabs / v_lumen`.
- **Source aliases:**
  - `Ka` -- Prado-Velasco 2020 Table 3 (mL/h).
- **Example models:** `PradoVelasco_2020_tacrolimus.R`.

### circ_night_ratio (**canonical bare night-to-day ratio of a trapezoidal circadian multiplier**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcirc_night_ratio`. Nocturnal plateau of a 24-h trapezoidal circadian multiplier as a fraction of its diurnal plateau.
- **Source aliases:**
  - `rchr` -- Prado-Velasco 2020.
- **Example models:** `PradoVelasco_2020_tacrolimus.R`.

### tcirc_shift (**canonical bare time shift of a circadian waveform**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltcirc_shift`. Time shift of a circadian waveform relative to the model time origin.
- **Source aliases:**
  - `tchr` -- Prado-Velasco 2020.
- **Example models:** `PradoVelasco_2020_tacrolimus.R`.

### clin (**canonical bare plasma-to-tissue influx clearance**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lclin`. Influx clearance from plasma central to a tissue ECF compartment.
- **Source aliases:** none.
- **Example models:** `Campagne_2019_cyclophosphamide_mouse.R`.

### clef (**canonical bare tissue-to-plasma efflux clearance**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lclef`. Efflux clearance from a tissue ECF compartment back to plasma central.
- **Source aliases:** none.
- **Example models:** `Campagne_2019_cyclophosphamide_mouse.R`.

### kamax (**canonical bare Weibull-absorption asymptotic maximum rate constant**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkamax`. Maximum / asymptotic first-order absorption rate constant in a Piotrovskij-style time-dependent (Weibull) absorption model (1 / time). Also the maximum of the Hill-type time-dependent ka described under [[ka_t50]].
- **Source aliases:**
  - `KAMAX` -- NONMEM convention.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example), `Alhadab_2020_venetoclax_ritonavir.R` (Hill-type form).

### ka_t50 (**canonical time after the dose at which a sigmoidal-in-time absorption rate reaches half of its maximum**)
- **Type:** bare-pk
- **Role:** Half-time of a Hill-type time-dependent absorption rate constant, `ka(t) = kamax * tad^ka_time_hill / (ka_t50^ka_time_hill + tad^ka_time_hill)`, where `tad` is the time since the most recent dose into the absorbing depot (the time origin resets at every dose; it is not time since the first dose). Log form `lka_t50`; IIV partner `etalka_t50`. Units are the model's time unit.
- **Source aliases:**
  - `T50`, `KA50` -- Alhadab 2020 Table 2 and its NONMEM control stream.
- **Example models:** `Alhadab_2020_venetoclax_ritonavir.R` (founding example; `T50 = 0.13 day` with 26.1% CV BSV).
- **Notes:** Shares `kamax` with the Weibull time-dependent ka, which is the same asymptotic rate constant; only the shape of the rise differs (Hill in `tad` here, `1 - exp(-(ra * tad)^gam1)` in the Weibull form). Named without a `time` infix because `t50` already denotes a time, matching [[cl_t50]] and [[ec50_t50]].

### ka_time_hill (**canonical Hill coefficient of a sigmoidal-in-time absorption rate**)
- **Type:** paper-named-param
- **Role:** Sigmoid steepness exponent of the Hill-type time-dependent absorption rate described under [[ka_t50]]. Log form `lka_time_hill`.
- **Scale:** As for [[cl_time_hill]] (maintainers' ruling 2026-12-01): bare `ka_time_hill` in `ini()` when the source estimated the coefficient itself, fixed it, or does not say; `lka_time_hill` (with `ka_time_hill <- exp(lka_time_hill)` in `model()`) only where the source estimated its logarithm.
- **Source aliases:**
  - `gamma` -- Alhadab 2020 Table 2 ('shape factor').
- **Example models:** `Alhadab_2020_venetoclax_ritonavir.R` (founding example; bare `ka_time_hill <- fixed(5)`, control stream `VTAD**5`).
- **Notes:** Follows [[cl_time_hill]] and [[ec50_time_hill]]. Distinct from `gam1`, the Weibull-absorption shape, which raises the product `ra * tad` inside an exponential rather than `tad` inside a Hill ratio.

### ra (**canonical bare Weibull-absorption rate-scaling parameter**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lra`. Rate-scaling parameter inside a Piotrovskij-style Weibull time-dependent ka (1 / time).
- **Source aliases:**
  - `RA` -- NONMEM convention.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example).

### gam1 (**canonical bare Weibull-absorption shape parameter**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lgam1`. Unitless Weibull shape (sigmoidicity) parameter inside a Piotrovskij-style time-dependent ka, or of the first process of a Weibull release input function.
- **Source aliases:**
  - `GAM1` / `GAMMA1` -- NONMEM convention.
  - `SS` -- release-function "sigmoidicity factor"; cannot be carried across literally because `ss` is a reserved rxode2 symbol.
- **Example models:** `Desai_2016_isavuconazole.R` (founding example), `Perlstein_2026_olanzapine_lai.R` (release-input form).

### ra2 (**canonical bare second-process Weibull release rate-scaling parameter**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lra2`. Rate-scaling parameter of the second Weibull process in a multi-phase release input function (1 / time). Used inside `model` after being exponentiated from `lra2`, and after any covariate effect on the release TIME has been applied on the reciprocal.
- **Source aliases:**
  - `TD1` / `TD1_0` -- the reciprocal release time; `RA2` -- NONMEM convention.
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example).

### gam2 (**canonical bare second-process Weibull release shape parameter**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lgam2`. Unitless Weibull shape (sigmoidicity) parameter of the second process of a Weibull release input function.
- **Source aliases:**
  - `SS1` -- release-function "sigmoidicity factor for the second process"; `GAM2` / `GAMMA2` -- NONMEM convention.
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example).

### ivivc_tscale, ivivc_tshape (**canonical bare IVIVC time-scaling factor and time-shaping exponent**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `livivc_tscale` (`b2`) and `livivc_tshape` (`b3`) in the IVIVC time scaling `tt = ivivc_tshift + ivivc_tscale * t^ivivc_tshape`. Used inside `model` after exponentiation.
- **Source aliases:**
  - `B2`, `B3` -- Gomeni 2019 NONMEM control stream.
- **Example models:** `Gomeni_2019_methylphenidate_ivivc.R` (founding example).

### tpeak_invgauss1, dtpeak_invgauss2, cv_invgauss1, cv_invgauss2 (**canonical bare inverse-Gaussian input-density parameters**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `ltpeak_invgauss1`, `ldtpeak_invgauss2`, `lcv_invgauss1` and `lcv_invgauss2`: the first density's peak time (time), the delay of the second density's peak after the first (time), and the two densities' unitless coefficients of variation. Used inside `model` after exponentiation and any covariate effect.
- **Source aliases:**
  - `T1max`, `dT2max`, `CV1`, `CV2` -- Leven 2020.
- **Example models:** `Leven_2020_roscovitine.R` (founding example).

### frel (**canonical bare release-process fraction**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `logitfrel`. Fraction of the dose entering the first process of a multi-phase release input function (unitless, in (0, 1)); the second process receives `1 - frel`. Used inside `model` after the inverse-logit back-transform, and normally applied as the bioavailability split across two parallel depot compartments (`f(depot) <- frel`, `f(depot2) <- 1 - frel`).
- **Source aliases:**
  - `FF` -- "fraction of the available dose released in the first process".
- **Example models:** `Perlstein_2026_olanzapine_lai.R` (founding example).

### beta_cl (**canonical bare exponential-nonlinear-CL slope**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lbeta_cl`. Concentration-slope coefficient in an exponential-nonlinear-clearance function of the form `CL(C) = CL_0 * exp(beta_cl * C)`, units of 1 / concentration. Used inside `model` after being exponentiated from `lbeta_cl`.
- **Source aliases:**
  - `β` -- Greek letter used in Larsen 2018 Table 3 and Eq. 1.
- **Example models:** `Larsen_2018_factorviii_rat.R`, `Larsen_2018_factorviii_monkey.R` (founding examples).

### fhair (**canonical bare fraction of plasma elimination deposited in hair**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lfhair`, used inside `model` after exponentiation and covariate scaling (`fhair <- exp(lfhair) * <covariate factors>`) and applied as `d/dt(hair) <- fhair * kel * central`.
- **Source aliases:**
  - `Frac` -- Ngara 2020.
- **Example models:** `Ngara_2020_atazanavir.R`, `Ngara_2020_ritonavir.R` (founding examples).
- **Notes:** See `lfhair` above for the distinction from the `f<matrix>` concentration-ratio family.

### vhair (**canonical bare apparent volume of the hair compartment**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lvhair`; `Chair <- hair / vhair`.
- **Source aliases:**
  - `Vh` -- Ngara 2020.
- **Example models:** `Ngara_2020_atazanavir.R`, `Ngara_2020_ritonavir.R` (founding examples).
- **Notes:** See `lvhair` above.

### cmpr (**canonical bare milk-to-plasma concentration ratio**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcmpr`. Unitless ratio of breast-milk to maternal-plasma drug concentration, used inside `model` after being exponentiated from `lcmpr` (`cmpr <- exp(lcmpr + etalcmpr) * <covariate terms>`) and then applied to derive the milk observable, `Cmilk <- cmpr * Cc`.
- **Source aliases:**
  - `MPRcon` -- Li 2023 ornidazole notation.
- **Example models:** `Li_2023_ornidazole.R` (founding example).
- **Notes:** See `lcmpr` above for the distinction from the `kp_<tissue>` partition-coefficient family and for why an AUC-based ratio is not encoded as a model parameter.

### kp_adipose, kp_bone, kp_brain, kp_caseum_inner, kp_caseum_outer, kp_cerebellum, kp_choroid_plexus, kp_cortex, kp_csf, kp_fat, kp_gut, kp_heart, kp_hippocampus, kp_intestine, kp_kidney, kp_lesion, kp_lesion_inner, kp_lesion_outer, kp_liver, kp_lnode, kp_lung, kp_milk, kp_muscle, kp_other, kp_rapidly_perfused, kp_red_marrow, kp_reproductive_organ, kp_rest, kp_skin, kp_slowly_perfused, kp_spleen, kp_striatum, kp_testes, kp_trachea, kp_yellow_marrow (**canonical bare tissue-to-plasma partition coefficients**)
- **Type:** bare-pk
- **Role:** Bare counterparts of the `lkp_<tissue>` family. Unitless equilibrium ratio of concentration in one named anatomical tissue to concentration in plasma (or blood), used inside `model` either as the exponentiated form of an `ini` entry (`kp_liver <- exp(lkp_liver)`) or as a value computed in place from the source paper's physicochemical prediction equations.
- **Source aliases:**
  - `Kp` -- near-universal PBPK notation, subscripted by tissue.
- **Example models:** `Levitt_2005_propofol_pbpk.R`, `Mi_2023_cefquinome_pbpk.R`, `Gaohua_2012_pregnancy_pbpk_midazolam.R`, `Litjens_2023_linezolid_cns_pbpk.R`, `Yang_2023_diclazuril_chicken_pbpk.R`, `Kang_2023_artesunate_hamster_pbpk.R`, `TarnokiZach_2023_tb501_invitro.R` (`kp_monolayer`, cell-membrane to culture-medium).
- **Notes:** Many PBPK models compute additional bare `kp_*` names that are qualifiers rather than tissues (`kp_free`, `kp_bound`, `kp_preg`) or per-tissue loop indices (`kp_i`); those are local `model()` intermediates and are intentionally not registered as canonicals.

### rate_lung, rate_lesion, rate_lesion_outer, rate_lesion_inner, rate_caseum, rate_caseum_outer, rate_caseum_inner (**canonical bare plasma-to-site penetration rate constants**)
- **Type:** bare-pk
- **Role:** Bare counterparts of the `lrate_<cmt>` family. First-order penetration rate constant (1 / time) inside `model()` for lung, cellular lesion, and caseum site-of-action compartments.
- **Source aliases:** none.
- **Example models:** `Karakitsios_2024_rifampicin_rabbit_pbpk.R`, `Karakitsios_2024_moxifloxacin_rabbit_pbpk.R`, `Karakitsios_2024_pyrazinamide_mouse_pbpk.R`, `Strydom_2024_tbi223_combination.R`, `Strydom_2024_linezolid_combination.R`.

### kst, kfec, kbile (**canonical bare gastrointestinal transit and enterohepatic rate constants**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lkst`, `lkfec` and `lkbile`. `kst` empties a `stomach` depot into the intestinal lumen; `kfec` removes unabsorbed drug from the intestinal lumen as faeces, in competition with `ka`; `kbile` moves parent drug out of `liver` into `gut_lumen` or a terminal bile sink. All are 1 / time.
- **Source aliases:**
  - `Kst`, `kt_sto`, `kg` -- gastric emptying.
  - `ke`, `Kgut`, `kint`, `kF` -- faecal excretion.
  - `KbileC`, `kbi`, `Kbile` -- biliary excretion.
- **Example models:** `Ai_2024_ractopamine_goat_pbpk.R`, `Zhang_2024_f53b_mouse_pbpk.R`, `Yang_2025_matrine_pig_pbpk.R`.
- **Notes:** Some PBPK models compute these in place as `model()` literals rather than exponentiating an `ini()` entry; register them in `ini()` whenever the source paper reports them as optimised quantities.

---

### kassim, kassim_late, kassim_depur (**canonical bare assimilation rate constants**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lkassim`, `lkassim_late` and `lkassim_depur`: first-order assimilation rate constants (1 / time) applied to an external exposure concentration.
- **Source aliases:**
  - `kA`, `kA1`, `kA2`, `kA3` -- Skip 2014.
- **Example models:** `Skip_2014_cadmium.R`, `Skip_2014_nickel.R`, `Raths_2023_thiacloprid.R`, `Raths_2023_thiacloprid_dead.R`.
- **Notes:** See `lkassim`.

### kel_late, kel_depur (**canonical bare stage-specific elimination rate constants**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lkel_late` and `lkel_depur`.
- **Source aliases:**
  - `kE2`, `kE3` -- Skip 2014.
- **Example models:** `Skip_2014_cadmium.R`, `Skip_2014_nickel.R`.
- **Notes:** See `lkel_late` and `lkel_depur`.

### tclchange (**canonical bare clearance-step breakpoint time**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltclchange`. Time from treatment initiation at which a piecewise-constant clearance steps between its early and late arms.
- **Source aliases:**
  - `TCLchange` -- Park 2025.
  - `tNab` -- Yoneyama 2017.
- **Example models:** `Park_2025_efineptakin_alfa.R`.
- **Notes:** The early arm is carried by the plain `cl`; there is no `cl_early`. See `ltclchange` for the full form.

### cl_late (**canonical bare post-breakpoint clearance arm**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_late`. Clearance in force after the `tclchange` breakpoint.
- **Source aliases:**
  - `CL>TCLchange` -- Park 2025.
- **Example models:** `Park_2025_efineptakin_alfa.R`.
- **Notes:** Paired with `tclchange`; the pre-breakpoint arm is the plain `cl`.

### tclchange2 (**canonical bare second clearance-step breakpoint time**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `ltclchange2`. Time from treatment initiation of the second breakpoint of a piecewise-constant clearance.
- **Source aliases:**
  - `SSWK6` -- Salinger 2019.
- **Example models:** `Salinger_2019_pretomanid.R`.
- **Notes:** See `ltclchange2` for the full form and for the rule that a population-restricted breakpoint is gated by a covariate product rather than a stratum suffix.

### vbmax, vba50, kgutex (**canonical bare empirical-binding and gut-extraction parameters**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lvbmax`, `lvba50` and `lkgutex`. `vbmax` is the maximum fractional reduction of the central volume from saturable binding, `vba50` the central amount giving half that reduction, and `kgutex` the first-pass gut-wall extraction rate constant out of the oral absorption compartment.
- **Source aliases:** none.
- **Example models:** `SchaedeliStark_2024_balovaptan.R`.
- **Notes:** See the log-transformed entries for the full role descriptions and for the distinctions from `lbmax`, `lkfec` and `lka`.

### ratio_pbmc_central (**canonical bare PBMC:central (whole-blood) concentration ratio**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lratio_pbmc_central`. Unitless ratio of the PBMC to the central-compartment drug concentration, computed in `model` and applied as `Cpbmc <- ratio_pbmc_central * Cc`.
- **Source aliases:**
  - `R_C:PBMC` -- Agergaard 2025 tacrolimus.
- **Example models:** `Agergaard_2025_tacrolimus.R` (founding example).
- **Notes:** See `lratio_pbmc_central` above for the `lratio_<numerator>_<denominator>` family shape and the distinction from `f<matrix>`, `cmpr` and `kp_<tissue>`.

### cl_residual (**canonical bare residual body clearance during extracorporeal therapy**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lcl_residual`.
- **Source aliases:** none.
- **Example models:** `Reed_2025_meropenem_vaborbactam.R`.

### fdepot_exp_kdes (**canonical bare decay-rate constant of a time-varying relative bioavailability**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lfdepot_exp_kdes`: the rate constant at which a time-varying relative bioavailability relaxes toward its steady-state asymptote (1 / time).
- **Source aliases:**
  - `lambda` -- Tate 2018 Eq. 5.
- **Example models:** `Tate_2018_abemaciclib.R` (`fdepot_exp_kdes = exp(lfdepot_exp_kdes) = 0.00197 1/h`).
- **Notes:** Bare counterpart of `lfdepot_exp_kdes`; see that entry for the functional form.

### fdepot_exp_inf (**canonical bare steady-state asymptote of a time-varying relative bioavailability**)
- **Type:** bare-pk
- **Role:** The value a time-varying relative bioavailability approaches after long treatment, in `fdepot(t) = fdepot_exp_inf + fdepot_exp_component * exp(-fdepot_exp_kdes * t)` (unitless). Log-scale form `lfdepot_exp_inf` when the source estimates it as a typical value; IIV is `etalfdepot_exp_inf`.
- **Source aliases:**
  - `F_rel,ss` -- Tate 2018 Eq. 4-5 and Table 3 ('steady-state relative bioavailability').
- **Example models:** `Tate_2018_abemaciclib.R` (founding example; derived in `model()` as `ed50 / (ed50 + podo(depot)) * exp(etalfdepot_exp_inf)` -- Tate 2018 estimates no typical value of its own, only the dose-saturation constant `D50` (`led50`) and an IIV of 123 on it, so `ini()` carries only `etalfdepot_exp_inf`).
- **Notes:** The bioavailability counterpart of `cl_exp_inf`; maintainers' ruling 2026-09-21. The value at the first dose is the ordinary `fdepot` / `lfdepot`, and the difference between the two is `fdepot_exp_component`.

### vmax_exp_kdes (**canonical bare decay-rate constant of a time-varying Michaelis-Menten Vmax**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lvmax_exp_kdes`: the first-order rate constant at which a Michaelis-Menten Vmax decays toward zero, `vmax(t) = vmax * exp(-vmax_exp_kdes * t)` (1 / time).
- **Source aliases:**
  - `lambda1` -- used in `Ferl_2018_mosunetuzumab_cyno.R`.
- **Example models:** `Ferl_2018_mosunetuzumab_cyno.R` (`vmax_exp_kdes = exp(lvmax_exp_kdes) = 0.144 1/day`).
- **Notes:** Bare counterpart of `lvmax_exp_kdes`; see that entry for the functional form.

### vmax_exp_finf (**canonical bare asymptote-to-baseline ratio of a time-varying Michaelis-Menten Vmax**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lvmax_exp_finf`: the fraction of the baseline Vmax remaining as t -> infinity, `vmax(t) = vmax * (vmax_exp_finf + (1 - vmax_exp_finf) * exp(-vmax_exp_kdes * t))` (unitless).
- **Source aliases:**
  - `Rv` -- Bravo Padros 2026.
- **Example models:** `BravoPadros_2026_odronextamab.R` (`vmax_exp_finf = exp(lvmax_exp_finf) = 0.262` for the DLBCL reference).
- **Notes:** Bare counterpart of `lvmax_exp_finf`; see that entry for the functional form.

### vc_pna_kdes (**canonical bare postnatal-age decay-rate constant of a birth excess in volume**)
- **Type:** bare-pk
- **Role:** Bare (natural-scale) form of `lvc_pna_kdes`: the first-order rate constant per unit of postnatal age at which the birth excess in central volume decays, `vc(PNA) = vc * (1 + vc_pna_famp * exp(-vc_pna_kdes * PNA))`.
- **Source aliases:**
  - `ln(2) / TVOL` -- O'Hanlon 2024 Eq. 14.
- **Example models:** `OHanlon_2024_milrinone.R` (`vc_pna_kdes = exp(lvc_pna_kdes) = 0.715 1/day`).
- **Notes:** Bare counterpart of `lvc_pna_kdes`; see that entry for the functional form.

### k_peripheral1_peripheral2, k_peripheral2_peripheral1 (**canonical bare catenary transfer rate constants between peripheral1 and peripheral2**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lk_peripheral1_peripheral2` / `lk_peripheral2_peripheral1`: first-order catenary transfer rate constants (1 / time) from `peripheral1` to `peripheral2` and from `peripheral2` to `peripheral1`.
- **Source aliases:**
  - `k23`, `k32` -- Hahn 2024 Figure 1 and Supplementary Material.
- **Example models:** `Hahn_2024_crystalloid_1000_2000mL.R` (founding example), `Hahn_2024_crystalloid_2000_2700mL.R`, `Hahn_2024_crystalloid_fast.R`, `Hahn_2024_crystalloid_anaesthesia.R`, `Hahn_2024_crystalloid_haemorrhage.R`, `Hahn_2024_crystalloid_inflammation.R`.
- **Notes:** Ratified 2026-12-19 (PMC11387178). See `lk_peripheral1_peripheral2, lk_peripheral2_peripheral1`.

## Paper-named mechanistic parameters

Parameters that don't fit the standard `ka` / `cl` / `vc` shape but recur across published models. Each entry is treated as a canonical bare name; the log-transformed form (`l<name>`) is acceptable wherever the parameter is strictly positive and the source paper reports an exponential typical-value form. Add to this list rather than introducing a new ad-hoc pattern.

### ka_fast, ka_slow (**canonical bare rate constants of a parallel two-route depot release**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lka_fast` / `lka_slow`. First-order rate constants (1 / time) of the fast and slow route of a simultaneous two-route release input function.
- **Source aliases:**
  - `Ka1`, `Ka2` -- Snelder 2019 positional numbering.
- **Example models:** `Snelder_2019_leuprorelin.R`, `Snelder_2019_leuprorelin_4m.R`.
- **Notes:** See the `lka_fast, lka_slow` entry for the parallel-vs-sequential boundary against `ka_early` / `ka_late`.

### ka_slope (**canonical bare slope of a linearly time-ramping depot-release rate constant**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lka_slope`. Slope (1 / time^2) of a depot-release rate constant that grows linearly with time after the first dose; the rate constant itself is `ka_slope * max(0, tafd())`.
- **Source aliases:**
  - `Ka3_SLP`, `SLP` -- Snelder 2019.
- **Example models:** `Snelder_2019_leuprorelin.R`, `Snelder_2019_leuprorelin_1m.R`, `Snelder_2019_leuprorelin_4m.R`.
- **Notes:** See the `lka_slope` entry for the distinction from the Weibull and sequential-switch absorption families.

### frel2 (**canonical bare second release-process fraction**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `logitfrel2`. Nested share of the non-first portion of the dose entering the second of three parallel release processes.
- **Source aliases:**
  - `Fr2` -- Snelder 2019 Table S1.2.
- **Example models:** `Snelder_2019_leuprorelin_4m.R`.
- **Notes:** See the `logitfrel2` entry; the share is nested, not a fraction of the whole dose.

### wdist (**canonical bare amplitude of a transient distribution-phase elimination flux**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lwdist`; the natural-scale amplitude used inside `model()` as `wdist <- exp(lwdist)`.
- **Source aliases:** `w`, `q` -- Braem 2026.
- **Example models:** `Bram_2026_biexponential.R`.

### kdist (**canonical bare decay rate of a transient distribution-phase elimination flux**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `lkdist`; the natural-scale decay rate used inside `model()` as `kdist <- exp(lkdist)`.
- **Source aliases:** `p` -- Braem 2026.
- **Example models:** `Bram_2026_biexponential.R`.

### flnode, v_lnode, k_lnode_central (**canonical bare lymph-node absorption-limb parameters**)
- **Type:** bare-pk
- **Role:** Bare counterparts of `lflnode`, `lv_lnode` and `lk_lnode_central`. `flnode` is the unitless fraction of an absorbed subcutaneous dose routed through the `lnode` compartment rather than straight into `central`; `v_lnode` is the lymph-node volume that converts the node amount to the `Clnode` observable; `k_lnode_central` is the first-order rate constant returning drug from the node to plasma (1 / time). Together they are the lymphatic limb of a subcutaneous-absorption model.
- **Source aliases:**
  - `Frc` -- lymphatic absorption fraction (Wu 2012).
  - `VLN` -- lymph-node volume (Wu 2012).
  - `ka2` -- node-to-plasma return rate constant (Wu 2012).
- **Example models:** `Wu_2012_bevacizumab_mouse.R`. Bare-form `v_lnode` precedent as a hardcoded physiological constant: `Ramachandran_2023_rifampicin_pbpk.R` and its isoniazid / ethambutol / pyrazinamide siblings.
- **Notes:** Registered 2026-09-02 together with the log-transformed family; see `lflnode`, `lv_lnode` and `lk_lnode_central` above for the ratification rationale, for the collision against the existing `f_lymph` (lymph FLOW fraction), and for why `ka2` is not carried as `lka2`. Pair with the `lnode` compartment, the `Clnode` observable, and the `propSd_Clnode` residual.

### ltsmax, ltsmax_parasites (**canonical log-transformed carrying capacity of a saturable growth state**)
- **Type:** paper-named-param
- **Role:** Log-transformed ceiling (carrying capacity, asymptote) that a self-limiting growth term approaches, in the units of the growing state: the `tsmax` of a logistic, generalized logistic or generalized Gompertz (Richards) growth, `kgrow / gamma * x * (1 - (x / tsmax)^gamma)`. Inside `model()` the bare name is `tsmax`. Per-output forms are suffixed with the state they bound (`ltsmax_parasites`); bare `ltsmax` is the single-state form used by the TGI template.
- **Source aliases:**
  - `TSmax`, `K`, `alpha` (Gompertz asymptote), `Pmax` -- common source-paper notations for the ceiling.
  - `alpha` -- Andrews 2021 Figure 3 and Supplement ('asymptote for maximum parasite growth').
- **Example models:** `tgi_sat_genLogistic.R` (template; tumour size), `Andrews_2021_artefenomel.R` and `Andrews_2021_artefenomel_fullstudy.R` (`ltsmax_parasites`, fixed 1e6 parasites/mL).
- **Notes:** Ratified by the maintainers 2026-12-07 with the Andrews 2021 artefenomel extraction. The `ts` stem comes from the tumour-size template but the name is not limited to tumours; non-tumour states take the state suffix. Prefer it over paper-symbol names such as `lpmax`, which already names unrelated placebo maxima. Distinct from `lrmax_<output>`, which is the plateau level reached under maximal *drug* effect, not the ceiling of untreated growth.

### lgamma, lgamma_parasites (**canonical log-transformed shape exponent of a generalized logistic / Gompertz growth**)
- **Type:** paper-named-param
- **Role:** Log-transformed shape (deceleration) exponent of a generalized logistic or generalized Gompertz (Richards) growth term, the power on `x / tsmax` in `kgrow / gamma * x * (1 - (x / tsmax)^gamma)`; `gamma = 1` is the logistic and `gamma -> 0` the Gompertz limit. Inside `model()` the bare name is `gamma`. Per-output forms are suffixed with the growing state (`lgamma_parasites`); paired with `ltsmax` / `ltsmax_<output>`.
- **Source aliases:**
  - `gamma`, `phi`, `nu`, `theta` -- common notations for the Richards shape exponent.
  - `phi` -- Andrews 2021 Figure 3 ('deceleration value, fixed to 0.1').
- **Example models:** `tgi_sat_genLogistic.R` (template), `Andrews_2021_artefenomel.R` and `Andrews_2021_artefenomel_fullstudy.R` (`lgamma_parasites`, fixed 0.1).
- **Notes:** Ratified by the maintainers 2026-12-07 with the Andrews 2021 artefenomel extraction. `lgamma` is NOT a synonym for `lhill`: when a paper also calls its Hill coefficient gamma (as Andrews 2021 does), that coefficient is `hill` / `lhill` and the growth exponent keeps `lgamma_<output>`. Other roles that carry the bare `lgamma` name in shipped models (Friberg feedback exponent, TGI power-law exponents, amplification factors) are listed in the skill's parameter-names summary and are not changed by this entry.

### lrbase (**canonical log-transformed baseline level of a PD / turnover state**)
- **Type:** paper-named-param
- **Role:** Log-transformed baseline (pre-treatment steady-state) value of a PD, turnover or endogenous state, expressed in the units of the state itself -- not a concentration and not an increment. Inside `model()` the bare name is `rbase`, and the compartment initial condition is set as `<state>(0) <- rbase`. Per-output forms are suffixed: `lrbase_tumor`, `lrbase_anc`, `lrbase_sst2` (`Sadiq_2024_tozorakimab.R`, the endogenous decoy receptor sST2, renamed from the deprecated `lbl_sst2` 2026-12-01). The baseline of the molecule the drug binds (a TMDD target or ligand) is NOT `lrbase` but `lrbase_target`.
- **Source aliases:**
  - `R0`, `Base`, `BASE`, `BL`, `S0`, `TS0`, `R_baseline` -- common source-paper notations; all translate to `lrbase` without a separate ruling.
- **Example models:** 187 shipped models, e.g. `Zhang_2022_ormutivimab.R`, `Hansson_2013_sunitinib_dbp.R`, `Ibrahim_2023_ibrutinib_sbp.R`.
- **Notes:** Documented 2026-09-01 as part of the Dings 2026 extraction. This entry records a long-standing convention that had never been written into the register: `lrbase` was already in consistent use across 187 model files (log baseline testosterone, baseline COWA score, baseline endogenous FVIII,...) and was cross-referenced from `le0`'s Notes as though registered. The deprecated legacy forms `lr0`, `lbl`, `lbase`, `lBase`, `ls0`, `lts0` should be migrated to `lrbase`. `lbl`, `lbl_<output>` and `lbl<output>` were migrated on 2026-12-09 in 26 models (`lbl_vegf` -> `lrbase_vegf` in `Hansson_2013a_sunitinib.R`, `lblsdma` -> `lrbase_sdma` in `Guo_2022_PF_06939999.R`, `lbl` -> `lrbase` in `Lindauer_2025_risperidone_panss.R`); the bare `bl_<output>` names inside `model()` were left as they were. `Gevertz_2025_teclistamab_qsp.R` still carries `lbl_cd3_bm` / `lbl_mbcma_bm`, baselines of the two molecules teclistamab binds, pending a ruling on their `lrbase_target` spelling. Distinct from `lemax` (an effect *increment*) and from `lrmax_<output>` (the plateau *level* reached under maximal drug effect); `lrbase` and `lrmax_<output>` are the two ends of the same scale, and `emax = rmax - rbase` relates them.

### lrbase_ttp (**canonical log-transformed time to positivity at the start of treatment**)
- **Type:** paper-named-param
- **Role:** Log-transformed typical value of the mycobacterial time to positivity (`ttp` output, in the model's TTP units) at the start of treatment, the per-output `lrbase` of a longitudinal TTP model. Inside `model()` the bare name is `rbase_ttp`.
- **Source aliases:**
  - `BASE` / `Baseline` -- Solans 2023 Supplementary 'Model Equations' and Table 2 ('TTP at asymptotic baseline (pre-study)').
- **Example models:** `Solans_2023_TB_ttp.R` (`lrbase_ttp_risk_low` = log(25.81), `lrbase_ttp_risk_moderate` = log(15.53), `lrbase_ttp_risk_high` = log(11.11) days, one per TB-outcome risk group, with the shared eta `etalrbase_ttp`).
- **Notes:** Ratified 2026-12-10 under the `lrbase` alias rule (`BASE` translates to `lrbase`), suffixed with the registered `ttp` output. Registered by name so that a stratum suffix parses (`lrbase_ttp_risk_low` = `lrbase_ttp` + `risk_low`). A model whose TTP intercept is the parameter of an exponential approach (`la_exp` in `You_2026_moxifloxacin_ttp28d.R`) keeps its own name.

### lttp_slope (**canonical log-transformed linear rate of rise of time to positivity**)
- **Type:** paper-named-param
- **Role:** Log-transformed slope of a linear-in-time time-to-positivity trajectory `ttp = rbase_ttp + ttp_slope * t`: the increase in TTP per unit of treatment time (day of TTP per day when both are in days). Inside `model()` the bare name is `ttp_slope`.
- **Source aliases:**
  - `ALPHA` / `Slope` -- Solans 2023 Supplementary 'Model Equations' and Table 2 (printed in days^-1).
- **Example models:** `Solans_2023_TB_ttp.R` (`lttp_slope_risk_low` = log(1.75), `lttp_slope_risk_moderate` = log(1.13), `lttp_slope_risk_high` = log(1.00), with the shared eta `etalttp_slope`).
- **Notes:** Ratified 2026-12-10. A linear slope, not a first-order rate constant: an exponential approach to a TTP plateau uses a rate constant (`lalpha_exp` in `You_2026_moxifloxacin_ttp28d.R`). Distinct from `lslope` (steepness of a logistic exposure-response sigmoid) and from `slope_placebo` / `slope_drug` (disease-progression slopes).

### lrbase_target (**canonical log-transformed baseline concentration of a TMDD target or ligand**)
- **Type:** paper-named-param
- **Role:** Log-transformed drug-free baseline concentration (or amount) of the molecule the drug BINDS -- its target, receptor, or a ligand it neutralises (R0 of a TMDD, binding or receptor-occupancy model). It is the same quantity whether the model tracks the target as free or as total target, since the two are equal before the first dose. Inside `model()` the bare name is `rbase_target`; it typically sets `target(0)` / `total_target(0)` and the synthesis rate (`ksyn <- kdeg * rbase_target`). Covariate effects and etas follow the name: `e_<cov>_rbase_target`, `etalrbase_target`. A location-suffixed form names the compartment: `lrbase_target_peripheral1` (`Ternant_2021_infliximab.R`). When the drug binds two molecules, each baseline names its molecule before the compartment, `lrbase_target_<molecule>_<compartment>`, with the molecule token of the model's `target_<molecule>_<compartment>` state: `lrbase_target_cd3_bonemarrow` and `lrbase_target_bcma_bonemarrow` for the bispecific teclistamab (`Gevertz_2025_teclistamab_qsp.R`).
- **Source aliases:**
  - `R0`, `RTOT0`, `BASE`, `Rb`, `Rmax`, `BL` -- common source-paper notations for a target baseline.
  - `lrbase` -- the spelling used for target baselines before this entry existed; retired for this role 2026-12-01 (operator decision on the mAb manuscript fix list).
- **Example models:** `Ahlberg_2019_MAB04_mouse.R`, `Ahlberg_2019_spesolimab.R`, `Almquist_2022_anifrolumab.R`, `Bonifacio_2020_batiraxcept.R`, `Choi_2025_denosumab.R`, `Djebli_2017_alirocumab.R`, `Dua_2015_tmdd_fcrn_recycling.R`, `Gibbs_2017_evolocumab.R`, `Hasegawa_2018_denosumab_bmd_direct.R`, `Hasegawa_2018_denosumab_bmd_turnover.R`, `Hasegawa_2018_denosumab_qsp.R`, `Hibma_2026_elranatamab.R`, `James_2025_fepixnebart.R`, `Jamois_2025_tocilizumab_crs.R`, `Jamois_2025_tocilizumab_ra.R`, `Jian_2025_peginterferon_alfa_2b.R`, `Jian_2026_peginterferon_alfa_2b_plt_chb.R`, `Jian_2026_peginterferon_alfa_2b_plt_et.R`, `Jian_2026_peginterferon_alfa_2b_wbc_chb.R`, `Jian_2026_peginterferon_alfa_2b_wbc_et.R`, `Li_2023_RC88_human.R`, `Li_2023_RC88_monkey.R`, `Li_2025_epcoritamab.R`, `Li_2026_epcoritamab.R`, `Liang_2024_osimertinib_qsp.R`, `Liang_2024b_osimertinib_qsp.R`, `Nayak_2026_marstacimab.R`, `Ollier_2015_ropivacaine.R`, `PerezRuixo_2025_posdinemab.R`, `Pitsiu_2023_atacicept.R`, `Saravanakumar_2026_plozalizumab_human.R`, `Saravanakumar_2026_tak_500_human.R`, `Sinnollareddy_2026_epcoritamab.R`, `Straube_2025_caplacizumab_1cmt.R`, `Straube_2025_caplacizumab_2cmt.R`, `Straube_2025_linagliptin_1cmt.R`, `Straube_2025_linagliptin_2cmt.R`, `Straube_2025_omalizumab_1cmt.R`, `Straube_2025_omalizumab_2cmt.R`, `Tang_2026_vixarelimab.R`, `Ternant_2021_infliximab.R`, `VargasChristensen_2019_rfviii_rat.R`, `Wojciechowski_2022_domagrozumab.R`, `Yu_2022_ofatumumab.R`, `Zhu_2021_ropeginterferon.R`.
- **Notes:** Registered 2026-12-01. Distinct from `lrbase`, which keeps the baseline of a PD, turnover or endogenous state (a downstream biomarker, a cell count, a clinical score, a tumour size, an enzyme ACTIVITY, a protein whose synthesis an antisense drug lowers without binding it, or an endogenous copy of the drug itself); issue #477 found 89 of 102 TMDD-adjacent `lrbase` uses were PD baselines, so the split is by role, not by drug class. The test is whether the drug binds the molecule whose baseline it is: free IFNAR1 under anifrolumab, total PCSK9 under alirocumab, the binding-site pool of ropivacaine, VWF binding rFVIII, and free CCR2 or GAS6 suppressed in a direct-effect receptor-occupancy model all qualify; IgG under the FcRn blocker rozanolixizumab, B cells under rituximab and TTR under inotersen do not. `Goeyvaerts_2026_mosnodenvir_vdm.R` / `_vdm_c1.R` use `lrbase_target` for the uninfected target-CELL baseline of a viral-dynamics model, because the compartment register reuses `target` for that state; that is a different sense, recorded here until it gets its own name.

### lemax, limax (**canonical log-transformed maximal drug-effect increment**)
- **Type:** paper-named-param
- **Role:** Log-transformed maximum achievable drug effect in a sigmoid Emax / Imax PD model, expressed as the *increment* (or fractional increment) added to -- or removed from -- the baseline, never as an absolute attained level. Inside `model()` the bare names are `emax` / `imax`. Per-output forms are suffixed (`lemax_tumor`).
- **Source aliases:**
  - `lEmax`, `lEMAX`, `lImax` -- equivalent paper notation.
- **Example models:** 181 shipped models, e.g. `deVriesSchultink_2018_trastuzumab_LVEF.R`, `Kleijn_2011_sugammadex_rocuronium.R`, `Boucher_2018_naproxen_mbma.R`.
- **Notes:** Documented 2026-09-01 alongside `lrbase`, for the same reason -- an established convention (181 models) that had no register entry. Pairs with `lec50` (half-maximal concentration) and `lhill` (Hill exponent). An effect on another model parameter takes that parameter's bare name as suffix, `lemax_<parameter>` (`lemax_vldl_prod` in `Rieger_2022_liver_lipid_qsp.R`; `lemax_bmax` in `Ibrahim_2026_paclitaxel_rodent.R`, the maximum fractional increase in the binding capacity, `bmax * (1 + emax_bmax * AUC^h / (AUC50^h + AUC^h))`). **Do not use `lemax` when the source paper estimates the attained plateau level rather than the increment** -- that is `lrmax_<output>`; the two differ by the baseline and silently substituting one for the other misstates every prediction whose baseline is not zero.

### emax, imax (**canonical bare maximal drug-effect increment**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `lemax` / `limax`; the maximum achievable drug effect on the linear scale. Normally this name appears only inside `model()` as the back-transform of `lemax`, but it is also the correct `ini()` parameter name in the two cases where the log transform is inapplicable: (a) the estimate is **negative**, as it is whenever a paper defines the effect as a signed change in an endpoint that improves by falling; and (b) the paper gives the parameter an **additive** random effect, `Emaxj = Emax + etaj`, which places no positivity constraint on the individual value. Both conditions hold together in the founding example. Log-transform whenever neither applies -- `lemax` remains the default.
- **Source aliases:**
  - `Emax`, `EMAX`, `Imax` -- equivalent paper notation.
- **Example models:** `Cantillon_2018_brilaroxazine.R` (`emax = -31.6` PANSS units with an additive IIV of variance 464, per Cantillon 2018 Eq. 15 and Table 3; the paper notes the additive random effect is what lets an individual's Emax turn positive, i.e. worsen on treatment), `Ivaturi_2017_RBP_7000.R` and `Dings_2026_cafedrine_theodrenaline_ephedrine.R` (bare `emax` derived inside `model()`).
- **Notes:** The transform rule in "Transform prefixes" is conditioned on positivity -- "log-transform any parameter that must be positive" -- so a signed Emax is not an exception to the convention but an application of it. Registered here because the bare form was previously documented only as an in-`model()` name, alongside the parallel registered bare counterparts `ec50` and `e0`. The IIV partner follows the standard rule on the *transformed* name, hence `etaemax` for a bare `emax` and `etalemax` for `lemax`. Do not use `emax` for an attained plateau LEVEL -- that is `lrmax_<output>`.

### lprop_cont, prop_cont (**canonical log-transformed proportionality of a measured baseline to a pre-study contaminating amount**)
- **Type:** paper-named-param
- **Role:** Log-transformed unitless multiplier that turns an individual's constant assay baseline into the contaminating amount present at time zero in a contamination sub-population: `central_contam(0) <- MIX_<class> * rbase_<x> * prop_cont`. Inside `model()` the bare name is `prop_cont`.
- **Source aliases:**
  - `Propcont`, `PROP`, `SCALE` -- Thorsted 2019 Table 2, Eq 1 and S1 Text `$THETA(6)`.
- **Example models:** `Thorsted_2019_endotoxin.R` (`prop_cont = 132`).
- **Notes:** Ratified 2026-09-22 with the Thorsted 2019 endotoxin extraction (PMC6383944). Pairs with the `central_contam` compartment. Distinct from `lrbase`, which is the constant assay baseline itself, and from a bioavailability or dose fraction: the factor scales a baseline the model already estimates, so it has no meaning without that baseline.

### lrmax_map, lrmax_sbp, lrmax_hr (**canonical log-transformed maximum attainable plateau level of a PD output**)
- **Type:** paper-named-param
- **Role:** Log-transformed maximum attainable *level* of a PD endpoint under maximal drug effect, in the endpoint's own clinical units (mmHg, beats/min,...) -- the plateau-level counterpart of `lrbase`. Used when the source paper estimates the ceiling of the response rather than the increment, so the Emax term must be recovered as a difference: `emax_map <- rmax_map - MEAN_ARTERIAL_PRESSURE_BL`. Inside `model()` the bare names are `rmax_map`, `rmax_sbp`, `rmax_hr`; the per-output suffix follows the registered multi-analyte precedent.
- **Source aliases:**
  - `MAXMAP`, `MAXSBP`, `MAXHR` -- Dings 2026 Table A1 parameter labels.
- **Example models:** `Dings_2026_cafedrine_theodrenaline_ephedrine.R` (`rmax_hr` = 77.8 beats/min, `rmax_map` = 119 mmHg, `rmax_sbp` = 169 mmHg; each enters `endpoint = BL + (rmax - BL) * conc/(conc + ec50) + ...`).
- **Notes:** The plateau-level sibling of `lrbase`; `lemax` is explicitly **not** a substitute because it denotes an increment, so a model that reported `lemax = log(77.8)` for a 77.8 beats/min ceiling above an 84 beats/min baseline would predict a rise where the paper predicts a fall. A signed consequence worth noting: because the ceiling can sit *below* the baseline, the recovered `emax` may be negative (in the founding model `rmax_hr - HR_BL` = 77.8 - 84 = -6.2 beats/min for cafedrine/theodrenaline, and +5.5 for ephedrine after its +15% effect) -- which is exactly the paper's finding that one drug is heart-rate-neutral. Register additional `lrmax_<output>` members as new endpoints appear rather than reusing an existing one.

### lrmax_alternative_pathway_activity (**canonical log-transformed floor level of complement alternative pathway activity under maximal inhibition**)
- **Type:** paper-named-param
- **Role:** Log of the complement alternative pathway activity (%) reached at saturating inhibitor concentration, in the output's own units. A member of the `lrmax_<output>` family: the source estimates the attained level, not the decrement, so the inhibitory term is written `ap = base - (base - rmax) * C / (ic50 + C)`. Inside `model()` the bare name is `rmax_alternative_pathway_activity`.
- **Source aliases:**
  - `Imax`, `IMAX` -- Chen 2026 Table 4 and PK-PD control stream (`IPRED = BASE - (BASE - IMAX) * DRUGE`); Table 4 defines Imax as the "minimum alternative pathway activity due to inhibition by danicopan".
- **Example models:** `Chen_2026_danicopan.R` (`rmax_alternative_pathway_activity` = 3.05% against a typical baseline of 29.1%).
- **Notes:** Do not encode the source's `Imax` as `limax`: that name is an increment, and reading 3.05 as the amount of activity removed would leave a typical patient at about 26% rather than about 3% at full inhibition.

### lrmax_platelet_aggregation (**canonical log-transformed floor level of platelet aggregation under maximal inhibition**)
- **Type:** paper-named-param
- **Role:** Log of the maximal platelet aggregation (%) reached at saturating antiplatelet drug concentration, in the output's own units. A member of the `lrmax_<output>` family: the source estimates the attained level, not the decrement, so the inhibitory term is written `platelet_aggregation = base - (base - rmax) * U^hill / (1 + U^hill)`. Inside `model()` the bare name is `rmax_platelet_aggregation`.
- **Source aliases:**
  - `Imax` -- Noh 2018 Table 1 and equation image e002 (`E = Base - (Base - Imax) * U^gamma / (U50^gamma + U^gamma)`).
- **Example models:** `Noh_2018_indobufen.R` (`rmax_platelet_aggregation` = 6.38% against a typical drug-free baseline near 90%, exponential IIV of 98.4% CV).
- **Notes:** Do not encode the source's `Imax` as `limax`: that name is an increment, and reading 6.38 as the aggregation removed would leave a typical sample near 84% rather than near 6% at full inhibition.

### rmax_lsr28 (**canonical bare maximum attainable level of the log 28-day seizure rate intercept**)
- **Type:** paper-named-param
- **Role:** Bare (untransformed) member of the `lrmax_<output>` plateau-level family for the natural log-transformed 28-day seizure rate `lsr28`: the level the intercept term reaches under maximal drug effect, in log(seizures per 28 days). The drug increment is recovered as a difference, `lsr28 = int - (int - rmax_lsr28) * CAV / (ec50 + CAV) + ...`. Bare because the value is signed (negative in the founding model), following the positivity condition of the "Transform prefixes" rule.
- **Source aliases:**
  - `Emax` -- Chan 2021 Table 3 and Appendix Equations II, defined there as "the estimated maximum treatment effect (Intercept + maximum drug effect)", i.e. a level, not an increment.
- **Example models:** `Chan_2021_pregabalin_lsr28.R` (`rmax_lsr28` = -0.924, common to children and adults, with population-specific intercepts 0.110 (adults) and -0.409 (children)).
- **Notes:** Do not use `emax` here. Because the level is shared while the intercepts differ, the implied increment `int - rmax_lsr28` is 1.034 for adults and 0.515 for children; encoding the paper's value as an increment would give both populations the same drug effect, which is not the fitted model.

### lrmin_alt, lrmin_ast, lrmin_egfr (**canonical log-transformed asymptotic plateau level of a declining PD output**)
- **Type:** paper-named-param
- **Role:** Log-transformed level that a DECLINING PD endpoint approaches as time goes to infinity, in the endpoint's own clinical units -- the floor counterpart of the `lrmax_<output>` ceiling. It is an asymptotic PLATEAU, not the pre-treatment value: in a decline-to-asymptote model `y(t) = rmin + amplitude * g(t)` with `g(0) = 1` and `g(Inf) = 0`, the pre-treatment value is `rmin + amplitude`. Inside `model()` the bare names are `rmin_alt`, `rmin_ast` (or a bare `rmin` when the file has one output); the per-output suffix follows the `lrmax_<output>` precedent.
- **Source aliases:**
  - `eGFRstable` -- Kosinski 2023 Table 2 (the value the long-term eGFR trajectory decays to).
  - `Baseline` -- Tran 2026 Table 2 label for the term outside the Weibull exponential. Despite the label it is the asymptote: the pre-treatment arm means are Baseline + A = 73.0 U/L (ALT) and 45.7 U/L (AST), and the plateaus are 33.9 and 29.6 U/L.
- **Example models:** `Tran_2026_pioglitazone_alt_mbma.R` (`rmin_alt` = 33.9 U/L), `Tran_2026_pioglitazone_ast_mbma.R` (`rmin_ast` = 29.6 U/L), each with the Weibull amplitude `lwamp_<output>`; `Kosinski_2023_kidneyTransplant_egfr.R` (`rmin_egfr` = 8.85 mL/min/1.73 m^2, the paper's `eGFRstable`, with the exponential amplitude `lamp_decline_egfr`).
- **Notes:** Do not use `lrbase` for this quantity even when the source calls it "Baseline": `lrbase` is the pre-treatment level, and the two differ by the whole amplitude of the decline (39.1 U/L for the founding ALT model). Register additional `lrmin_<output>` members as new endpoints appear rather than reusing an existing one.

### lwamp_alt, lwamp_ast (**canonical log-transformed amplitude of a Weibull decline to a plateau**)
- **Type:** paper-named-param
- **Role:** Log-transformed amplitude of a Weibull decline-to-asymptote time course `y(t) = rmin + wamp * exp(-wlambda * t^wgamma)`: the distance between the pre-treatment value (`t = 0`) and the plateau `rmin`, in the endpoint's units. Inside `model()` the bare name is `wamp`.
- **Source aliases:**
  - `A` -- Tran 2026 Table 2 ("scale factor" in Methods 2.2.2).
- **Example models:** `Tran_2026_pioglitazone_alt_mbma.R` (`wamp` = 39.1 U/L), `Tran_2026_pioglitazone_ast_mbma.R` (`wamp` = 16.1 U/L).
- **Notes:** Part of the Weibull time-course family with `lwlambda_<stratum>` and `lwgamma`. Distinct from `lemax` (a drug-effect increment driven by exposure); here the decline happens on placebo too and the drug changes only its rate. Distinct from the Weibull-ABSORPTION stems `lra` / `lgam1`, which parameterise an input rate as `exp(-(ra * t)^gam1)`.

### lwlambda_placebo, lwlambda_drug (**canonical log-transformed Weibull rate coefficients by treatment stratum**)
- **Type:** paper-named-param
- **Role:** Log-transformed rate coefficient of the Weibull decline `exp(-wlambda * t^wgamma)`, in time^-wgamma. `wlambda_placebo` applies to placebo arms and `wlambda_drug` to drug-treated arms when the drug acts by switching the rate of decline. Inside `model()` the bare name is `wlambda`, selected per record.
- **Source aliases:**
  - `lambda1 (Placebo group)`, `lambda2 (Drug group)` -- Tran 2026 Table 2 (called the "shape factor" in Methods 2.2.2 and the Discussion).
- **Example models:** `Tran_2026_pioglitazone_alt_mbma.R` (0.0689 placebo, 0.534 pioglitazone), `Tran_2026_pioglitazone_ast_mbma.R` (0.0352 placebo, 0.694 pioglitazone).
- **Notes:** The `_placebo` / `_drug` stratum suffix matches the registered `slope_placebo` / `slope_drug` pair. A model with a single Weibull rate and no treatment split uses the plain `lwlambda`. Because `wlambda` multiplies `t^wgamma`, its units depend on `wgamma` and its value is not comparable across models with different exponents.

### lamp_decline_egfr (**canonical log-transformed amplitude of an exponential decline from a recovery peak to a plateau**)
- **Type:** paper-named-param
- **Role:** Log-transformed amplitude of a mono-exponential decline from a peak to the plateau `rmin_<output>`, in the endpoint's units. In the Chapman-Richards growth with stabilizing decay form `y(t) = (rmin + amp) * (1 - exp(-k_recovery * t)) + amp * (exp(-k_decline * t) - 1)`, `rmin + amp` is the peak the recovery phase would reach without decline and `amp` is how far the endpoint falls from it as `t` goes to infinity. Inside `model()` the bare name is `amp_decline_<output>`.
- **Source aliases:**
  - `eGFRdelta` (printed as eGFR with a Delta subscript) -- Kosinski 2023 Table 1 Eq. 5 and Table 2.
- **Example models:** `Kosinski_2023_kidneyTransplant_egfr.R` (`amp_decline_egfr` = 46.1 mL/min/1.73 m^2).
- **Notes:** The exponential sibling of the Weibull amplitude `lwamp_<output>`; do not reuse `lwamp_` because there is no Weibull exponent. Parameterising the peak as `rmin + amp` with both positive keeps the peak above the plateau, which is why the source estimates the amplitude rather than the peak. For another endpoint, swap the output suffix.

### lwgamma (**canonical log-transformed Weibull time exponent of a decline-to-plateau time course**)
- **Type:** paper-named-param
- **Role:** Log-transformed exponent on time in a Weibull decline `exp(-wlambda * t^wgamma)` (unitless). `wgamma < 1` gives a fast early fall that slows with time; `wgamma = 1` reduces the model to a mono-exponential decline. Inside `model()` the bare name is `wgamma`.
- **Source aliases:**
  - `gamma` -- Tran 2026 Table 2.
- **Example models:** `Tran_2026_pioglitazone_alt_mbma.R` (0.703), `Tran_2026_pioglitazone_ast_mbma.R` (0.591).
- **Notes:** Kept distinct from `lgamma` (Friberg feedback and TGI growth exponents), `lhill` (sigmoid Emax exponent) and `lgam1` (Weibull-absorption shape, which raises the product `ra * t` rather than `t` alone). The `w` prefix ties it to `lwamp_<output>` and `lwlambda_<stratum>`.

### lwtscale_recovery, lwtscale_viral_load (**canonical log-transformed Weibull time scale of a PD time course**)
- **Type:** paper-named-param
- **Role:** Log-transformed time scale `wtscale` of a Weibull time course `exp(-(t / wtscale)^wgamma)`: the time at which the response has reached 63.2% (1 - 1/e) of its full change, in the model's time units. Inside `model()` the bare names are `wtscale_<output>`. The output suffix names the endpoint, as for `lwamp_<output>`.
- **Source aliases:**
  - `td` -- Gomeni 2020 Equations 1-2 and Table 1 ("time required to achieve 63% of the response").
- **Example models:** `Gomeni_2020_indomethacin_recovery.R` (`wtscale_recovery` = 2.30 day for the rising recovery percentage `100 * (1 - exp(-(t/wtscale)^wgamma))`; `wtscale_viral_load` = 1.01 day for the falling viral load percentage `100 * exp(-(t/wtscale)^wgamma)`).
- **Notes:** The time-scale sibling of the rate coefficient `lwlambda_<stratum>` in the Weibull time-course family: `wlambda = wtscale^-wgamma`. Use `lwtscale_` when the source estimates the time scale, because its units are plain time and a covariate or translational rule that scales time (Gomeni 2020 divides `td` by a ratio of times above the effective concentration) acts on it directly. Distinct from the Weibull-ABSORPTION stem `lra` (= 1 / time scale), which is reserved for input functions.

### lwgamma_recovery, lwgamma_viral_load (**canonical log-transformed Weibull time exponent, per PD output**)
- **Type:** paper-named-param
- **Role:** Output-suffixed members of `lwgamma` for a model with more than one Weibull time course; each output carries its own exponent. Inside `model()` the bare names are `wgamma_<output>`.
- **Source aliases:**
  - `g` -- Gomeni 2020 Equations 1-2 and Table 1 ("shape factor").
- **Example models:** `Gomeni_2020_indomethacin_recovery.R` (`wgamma_recovery` = 1.64, `wgamma_viral_load` = 1.36).
- **Notes:** A model with a single Weibull time course uses the plain `lwgamma`. Pairs with `lwtscale_<output>` or `lwlambda_<stratum>` for the same output.

### tceff_ref (**canonical fixed reference time above the effective concentration**)
- **Type:** paper-named-param
- **Role:** Fixed time per day (h/day) that the reference regimen keeps the drug concentration at or above an effective concentration, used to normalise a per-regimen covariate of the same quantity in a proportionality rule. The reference regimen is the one the PD parameters were fitted to, so setting the covariate equal to `tceff_ref` returns the fitted parameters unchanged.
- **Source aliases:**
  - "The estimated time during which the exposure was above 0.358 mg/L was 2.5 h/day" -- Gomeni 2020 Results, "Translational model" (dog, 1 mg/kg/day indomethacin).
- **Example models:** `Gomeni_2020_indomethacin_recovery.R` (`tceff_ref = fixed(2.5)`, paired with the covariate `TIME_ABOVE_EFFECTIVE_CONC_INDOMETHACIN`; `wtscale_recovery = exp(lwtscale_recovery) * tceff_ref / TIME_ABOVE_EFFECTIVE_CONC_INDOMETHACIN`).
- **Notes:** A fixed reference value, not an estimate; always wrap it in `fixed()`. Expressed in h/day to match the covariate. Not a percent-of-interval quantity like `FTMIC_<DRUG>`.

### logitstep1, logitstep2, logitstep3 (**canonical threshold increments of a proportional-odds ordered-categorical model**)
- **Type:** paper-named-param
- **Role:** In a proportional-odds (cumulative-logit) model of an ordinal score with grades `0..K`, `logit P(Y <= m) = logite0 + logitstep1 + ... + logitstep<m> + f(covariates, drug) + eta` for `m = 0..K-1`. `logite0` is the cumulative logit of the lowest grade, and `logitstep<m>` is the increment that steps the cumulative logit from threshold `m - 1` to threshold `m`. A score with `K + 1` grades needs `logite0` plus `logitstep1..logitstep<K-1>`. The increments are positive (cumulative probabilities rise with `m`) but are kept on the bare scale, so the stored values are the thetas the source prints; the same names are used in `ini()` and `model()`.
- **Source aliases:**
  - `beta_1`, `beta_2`, `beta_3` -- Tran 2026 Table 1, with `beta_0` mapped to `logite0`.
- **Example models:** `Tran_2026_pioglitazone_steatosis_mbma.R` and `Tran_2026_pioglitazone_inflammation_mbma.R` (0-3 scores: `logitstep1`, `logitstep2`), `Tran_2026_pioglitazone_ballooning_mbma.R` (0-2: `logitstep1`), `Tran_2026_pioglitazone_fibrosis_mbma.R` (0-4: `logitstep1` to `logitstep3`), `Fidler_2018_olopatadine.R` (0-4 CAC ocular itching score in 0.5-unit steps, nine grades with grade `k = 2 x score`: `logitstep1` to `logitstep7`, sign-flipped from the paper's logit P(Y >= s) thresholds), `Park_2021_acute_ischemic_stroke_mrs.R` (modified Rankin Scale 0-4 and pooled 5-6, six grades: `logitstep1` to `logitstep4`, sign-flipped from the paper's logit P(mRS >= m) betas, with the cumulative logits moved by `logitshift`).
- **Notes:** This is the library-wide convention for proportional-odds models; the numeral indexes the threshold, which is its meaning, so it does not conflict with the rule against bare ordinal suffixes. Extend the family (`logitstep4`, ...) for longer scales. Store the increments the source prints, not running sums: a paper that reports the cumulative thresholds themselves (`theta_m = logit P(Y <= m)`) should have its values differenced into increments, and the source trace should say so. The between-subject eta of such a model usually enters the linear predictor once and is shared by every threshold, so it is `etalogite0`; a drug or covariate term enters the same linear predictor, conventionally as `e_<predictor>_<endpoint>`. The model's per-grade probabilities `p0 = P(Y <= 0)`, `p<m> = P(Y <= m) - P(Y <= m-1)` feed the rxode2 ordinal endpoint `<score> ~ c(p0, p1, ..., p<K-1>)`, whose simulated category `k` is grade `k - 1`; use this unnamed form, because the named form `c(p0 = 0, ...)` adds the category values to `ini()` as pseudo-parameters.

### logitshift (**canonical parallel translation of the cumulative logits under a disease-progression multiplier**)
- **Type:** paper-named-param
- **Role:** In a proportional-odds model whose cumulative logits are scaled by a disease-progression multiplier `DP` (1 at the reference time, falling toward `1 - Emax`), `logitshift` is the logit value every cumulative logit is pulled toward as `DP` falls: `logit P(Y <= m) = logitshift - (logitshift - L_m) * DP`, with `L_m = logite0 + logitstep1 + ... + logitstep<m>` the reference-time cumulative logits. Without it, multiplying the logits by `DP` would only shrink them toward 0 (probability 0.5); the shift sets where they converge. Unitless, logit scale.
- **Source aliases:**
  - `SHIFT` -- Park 2021 Equation 2 and Table 3, written on the upper tail as `logit P(mRS >= m) = (SHIFT + sum beta_k) * DP - SHIFT`; the two forms are algebraically identical with `L_m = -(beta_1 + ... + beta_(m+1))`.
- **Example models:** `Park_2021_acute_ischemic_stroke_mrs.R` (founding example; `logitshift = 6.27` for the modified Rankin Scale after acute ischemic stroke, so recovery pulls every `logit P(mRS <= m)` toward 6.27 and raises the probability of the better grades).
- **Notes:** Shares the threshold parameters `logite0` / `logitstep<m>` of the library's proportional-odds convention; only the shift is new. Positive in the founding model because recovery moves probability toward the LOWER (better) grades; a model of a worsening disease on the same convention would carry a negative shift. Not a placebo or drug intercept (`logit_placebo`): it enters only through `1 - DP` and has no effect at the reference time.

### probite0_ipssqol, probitstep1_ipssqol, probitstep2_ipssqol, probitstep3_ipssqol, probitstep4_ipssqol, probitstep5_ipssqol, probite0_bii, probitstep1_bii, probitstep2_bii, probitstep3_bii, probitstep4_bii, probitstep5_bii, probitstep6_bii, probitstep7_bii, probitstep8_bii, probitstep9_bii, probitstep10_bii, probitstep11_bii, probitstep12_bii (**canonical ordered-probit cut-offs of a score placed on another score's latent scale**)
- **Type:** paper-named-param
- **Role:** The ordered-probit counterpart of `logite0` / `logitstep<m>`, suffixed by the score whose cut-offs they are. In a joint bounded-integer (BI) model several scales share one latent value `f` on a reference scale's probit scale, and a secondary score with grades `0..K` has `P(Y <= m) = pnorm((cut_(m+1) - f) / g)`, where `cut_1 = probite0_<score>` and `cut_(m+1) = cut_m + probitstep<m>_<score>`. A score with `K + 1` grades needs `probite0_<score>` plus `probitstep1_<score>..probitstep<K-1>_<score>`. Kept on the latent (z-score) scale the source estimates them on; the per-grade probabilities feed the unnamed rxode2 ordinal endpoint `<score> ~ c(p0, p1, ..., p<K-1>)`.
- **Source aliases:**
  - `THETA(6)` .. `THETA(11)` (QoL) and `THETA(12)` .. `THETA(24)` (BII) -- Lyauk 2021 Supplement 3.2, `CO1 = THETA(6)`, `CO2 = CO1 + THETA(7)`, ...
- **Example models:** `Lyauk_2021_degarelix_joint_bi.R` (IPSS QoL 0-6 and BII 0-13 cut-offs on the IPSS latent scale).
- **Notes:** The suffix names the score, so one model can carry the cut-offs of several scales. Extend the family with `probite0_<score>` / `probitstep<m>_<score>` for further scales. The scale g of the BI probabilities is a separate parameter (`addSd_<score>probit` when it is also the residual SD of a latent observation, `gsd_<score>` when it is not).

### gsd_bii (**canonical BI scaling SD of a score that enters only through ordinal probabilities**)
- **Type:** paper-named-param
- **Role:** The scaling standard deviation g() of a bounded-integer (BI) score in a joint model where the score is simulated as an ordinal endpoint from `pnorm((cut - f) / g)` rather than as a latent observation with additive error, so there is no residual-error endpoint to attach `addSd_<score>probit` to. Linear scale as printed; log-normal IIV enters as `gsd_<score> * exp(etagsd_<score>)`.
- **Source aliases:**
  - `Standard deviation BII (g())` -- Lyauk 2021 Supplemental Table 2.1.
- **Example models:** `Lyauk_2021_degarelix_joint_bi.R`.
- **Notes:** In a single-scale BI model the same quantity is the residual SD of the latent observation and is named `addSd_<score>probit` (e.g. `Lyauk_2021_degarelix_bii_bi.R`). Extend as `gsd_<score>` for other scores.

### logitfdiff_placebo<k>, logitfdiff_drug<k> (**canonical logit-transformed differential-odds factors of a cumulative-logit model**)
- **Type:** paper-named-param
- **Role:** In a differential-odds extension of a proportional-odds model, the placebo (vehicle) and drug effects are not applied with the same weight at every threshold: the effect at threshold `k` is multiplied by `fdiff_<arm><k> = prod_{m <= k} expit(logitfdiff_<arm><m>)`, so a large positive value (e.g. a fixed `10`) leaves the effect unchanged at that threshold and a large negative value (`-10`) switches it off at that and every higher threshold. The index `k` matches `logitstep<k>` (the threshold between grade `k - 1` and grade `k`); the lowest threshold carries no factor. Kept on the logit scale in both `ini()` and `model()`; the factors themselves are computed in `model()`.
- **Source aliases:**
  - `v_s` ('vehicle differential log-odds') and `delta_s` ('drug differential log-odds') -- Fidler 2018 Table 5, score `s = 1..4` by 0.5, mapped to `k = 2 s - 1`.
- **Example models:** `Fidler_2018_olopatadine.R` (founding example; 7 vehicle and 7 drug factors, 9 of the 14 fixed at +/-10).
- **Notes:** The `_placebo` / `_drug` stratum suffix matches `slope_placebo` / `slope_drug` and `logit_placebo`. The source describes the parameters as 'logit-transformed differential odds adjustment parameters' whose value of 10 'implied no additional change to the odds' and -10 'implied the odds for this and larger scores approach zero'; that is what the inverse-logit cumulative product encodes, and a literal product of the printed values would not. A model with a single effect and no arm split uses `logitfdiff<k>`.

### lktr, lktr_slow, lktr_fast (**canonical log-transformed first-order transit / effect-delay rate constant**)
- **Type:** paper-named-param
- **Role:** Log-transformed first-order rate constant of a transit or effect-delay cascade (1/time). Inside `model()` the bare names are `ktr`, `ktr_slow`, `ktr_fast`. For a chain of `n` stages the mean transit time is `n / ktr`. `lktr` is the single-chain form; `lktr_slow` / `lktr_fast` are the qualified forms used when a model carries two parallel cascades of different speed, and they pair one-to-one with the `effect_slow<n>` / `effect_fast<n>` compartment families.
- **Source aliases:**
  - `lKTR`, `lktr1`, `lktr2` -- equivalent paper notation; `Ktr1` / `Ktr2` in Dings 2026 Table A1 map to `lktr_slow` / `lktr_fast` respectively (the paper numbers them by equation order, not by speed, so translate by the reported transit time rather than by the digit).
  - `ktransit`, `K13` / `K34` -- Bertin 2026 Table 2 / Sect. 3.2 notation and the corresponding control-stream micro-constants, for a metabolite-formation delay chain rather than an absorption chain.
- **Example models:** `Dings_2026_cafedrine_theodrenaline_ephedrine.R` (`ktr_slow` = 0.107/min over three stages, mean transit time 28.0 min; `ktr_fast` = 1.76/min over four stages, mean transit time 2.27 min), `Bertin_2026_levosimendan.R` (`ktr` = 0.0127 1/h over a single `transit1` stage, delaying the appearance of the levosimendan metabolite OR-1855; the source sets the entry and exit rate constants equal, so one parameter governs both legs), `Lee_2020_leuprolide_lucrin_rat.R` and its OL1-OL5 siblings (`ktr_fast` = ktr-d of the diffusive-release section and `ktr_slow` = ktr-e of the erosive-release section of a PLGA microsphere depot, each chain emptying into the release compartment `depot`; Lee 2020 Table 2, e.g. 0.080 and 0.008 1/h for Lucrin depot), `Chen_2023_posaconazole.R` (`ktr` = 2.21 1/h for the 4-stage oral suspension absorption transit chain).
- **Notes:** `lktr` documented and the `_slow` / `_fast` qualified pair registered 2026-09-01 alongside the Dings 2026 extraction. Prefer the qualified names over numeric suffixes whenever the two chains differ in *role* (onset vs persistence), because a paper's numbering of its chains carries no guarantee of speed ordering -- in the founding paper `Ktr1` is the slower constant. The mean-transit-time relation is `n / ktr`, **not** `(n + 1) / ktr`; the latter applies only to rxode2's `transit()` closed form, where the dosing depot counts as a stage. Pairs with `lmtt` when a source parameterises by mean transit time instead.

### lktr_depot2, ktr_depot2 (**canonical transit rate constant of a second parallel depot**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) governing the absorption transit chain originating from a second parallel depot compartment `depot2` (distinct from `depot`, which uses `lktr` / `ktr`), when a multi-formulation model assigns separate absorption transit chains to two independent dosing compartments. Log-transformed in `ini()` as `lktr_depot2`, bare inside `model()` as `ktr_depot2`. Exact parallel to `lka_depot2` / `ka_depot2`.
- **Source aliases:**
  - `ktr,tab`, `KTR-tab` -- Chen 2023 Table 2 and mmc1.docx NONMEM control stream (`THETA(2)`).
- **Example models:** `Chen_2023_posaconazole.R` (founding example; `ktr_depot2` = 2.52 1/h across the 8-stage delayed-release tablet transit chain `depot2 -> transit4..10 -> central`, parallel to `ktr` = 2.21 1/h across the 4-stage oral suspension transit chain `depot -> transit1..3 -> central`).
- **Notes:** Ratified 2026-12-19 alongside `Chen_2023_posaconazole.R`. Distinct from `lktr_slow` / `lktr_fast`, which name speed-ordered parallel release fractions of a single formulation rather than two distinct dosing compartments (`depot` and `depot2`).

### lkdel (**canonical log-transformed rate constant of a procedure- or intervention-onset effect**)
- **Type:** paper-named-param
- **Role:** Log-transformed first-order rate constant (1/time) governing how quickly the physiological effect of a non-drug clinical intervention (spinal anaesthesia, a surgical manoeuvre, a device) develops toward its full magnitude. Inside `model()` the bare name is `kdel`. Distinct from `ke0`, which is a plasma-to-effect-site *equilibration* rate for a drug.
- **Source aliases:**
  - `Kdel` -- Dings 2026 Table A1 ("Rate of BP effect of anesthesia").
- **Example models:** `Dings_2026_cafedrine_theodrenaline_ephedrine.R` (`kdel` = 0.171/min; drives the decaying `effect_anaesthesia` state whose complement `exp(-kdel * T_ANAESTHESIA) - effect_anaesthesia` carries the progressive spinal-anaesthesia fall in blood pressure that continues after the antihypotensive bolus).
- **Notes:** The paired magnitude parameter is the additive `eff_anaes_bp` (mmHg). Reuse only for the same intervention-onset role; a drug's effect-compartment equilibration stays `lke0`.

### kel_exp_famp (**canonical fractional amplitude of a time-varying elimination rate constant**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractional amplitude of an exponential change in the elimination rate constant over a course of therapy: `kel(t) = kel * (1 + kel_exp_famp * (1 - exp(-kel_exp_kdes * t)))`, so `kel(0) = kel`, `kel(inf) = kel * (1 + kel_exp_famp)`, and a negative value means `kel` (and hence `CL`) falls over time.
- **Source aliases:**
  - `dk` -- used in `Schreib_2024_busulfan.R` (paper `theta_dk1`).
- **Example models:** `Schreib_2024_busulfan.R` (`kel_exp_famp = -0.167`, a 16.7% average fall in busulfan `k` and `CL` at steady state; carries its own additive IIV `etakel_exp_famp` and an additive covariate effect `e_hlhxlp_kel_exp_famp = -0.145` that takes the amplitude to -0.312).
- **Notes:** `_famp` is the fractional-amplitude role token, introduced because the registered `cl_exp_` time-varying-clearance family parameterises by an absolute decaying component (`cl_exp_inf` + `cl_exp_component`) rather than by a fraction of the baseline. It is additive in its covariate and random-effect terms for the same reason. Prefer this fractional parameterisation over reparameterising into `cl_exp_inf` / `cl_exp_component` whenever the source estimates `V` and `kel` separately with *different* covariate sets, because the absolute-component form is a product of the two and entangles their covariates -- in the founding model the infusion-duration covariate has opposite signs on `ln(V)` and `ln(k)`, so the product would cancel it. The sibling decay rate is `kel_exp_kdes` / `lkel_exp_kdes` in the bare and log-transformed PK sections. The parallel clearance form is [[cl_exp_famp]].

### fdepot_exp_component (**canonical bare decaying component of a time-varying relative bioavailability**)
- **Type:** paper-named-param
- **Role:** Initial offset of a time-varying relative bioavailability from its steady-state asymptote, `fdepot(0) - fdepot_exp_inf`, which decays as `exp(-fdepot_exp_kdes * t)` (unitless). Signed: positive when bioavailability falls over treatment, negative when it rises.
- **Source aliases:**
  - `F_rel,i - F_rel,ss` -- Tate 2018 Eq. 5, `F_rel = F_rel,ss - (F_rel,ss - F_rel,i) * exp(-lambda * t)`.
- **Example models:** `Tate_2018_abemaciclib.R` (founding example; derived in `model()` from the individual `fdepot` at the first dose and `fdepot_exp_inf`).
- **Notes:** The bioavailability counterpart of `cl_exp_component`; maintainers' ruling 2026-09-21. Typed `paper-named-param` rather than `bare-pk` because it is signed and must never be log-transformed. Never use it as a bioavailability in its own right -- it is the decaying part only, the failure the `cl_exp_component` naming warns against.

### cl_exp_famp (**canonical fractional amplitude of a time-varying clearance**)
- **Type:** paper-named-param
- **Role:** Dimensionless *signed* fractional amplitude of an exponential change in a clearance over a course of therapy: `cl(t) = cl * (1 + cl_exp_famp * (1 - exp(-cl_exp_kdes * t)))`, so `cl(0) = cl`, `cl(inf) = cl * (1 + cl_exp_famp)`, and a negative value means clearance falls over time. The decay rate is the registered `cl_exp_kdes` (log scale `lcl_exp_kdes`).
- **Source aliases:**
  - `TDPK` -- Yang 2021 Table 3 ("time-dependent PK, maximum fraction reduction of CLm/Fm"), printed as a positive fraction of reduction in `CLm/Fm = CLm0/Fm * [1 - TDPK * (1 - exp(-KTDPK * T))]`; `cl_exp_famp = -TDPK`.
  - `TAFOCLDELTA` -- Wojciechowski 2022 Online Resource 2 (`COVTAFOCL = 1+TAFOCLDELTA*(1-EXP(-1*(LOG(2)/TAFOCLHL)*TAFO))`); Table 2 'Maximum change in CL with respect to time (TAFO)' = -0.186, already signed, with the rate given as a half-life `TAFOCLHL` = 21.6 h, so `lcl_exp_kdes = log(log(2) / 21.6)`.
- **Example models:** `Yang_2021_unecritinib.R` (founding example; `cl_exp_famp = -0.41`, a 41% fall in the apparent clearance of the active metabolite crizotinib from its first-dose value, with `KTDPK = 0.0363 1/h` as `lcl_exp_kdes`), `Wojciechowski_2022_abrocitinib.R` (`cl_exp_famp = -0.186`, an 18.6% fall in abrocitinib clearance over a treatment period, with a 21.6 h half-life).
- **Notes:** The clearance counterpart of [[kel_exp_famp]]; same sign convention (negative = decline) and same reason for existing: the `cl_exp_` family otherwise parameterises by an absolute decaying component (`cl_exp_inf` + `cl_exp_component`), and a source that estimates a fraction of the baseline should keep that parameterisation so its estimate and RSE map one-to-one onto an `ini()` value. Linear (never log-transformed) because it is signed. In the founding model it acts on the metabolite clearance `cl_crizotinib`; the bare name is kept because the model carries only one such amplitude.

### cl_exp_fdef (**canonical fractional deficit of a time-varying clearance below its asymptote**)
- **Type:** paper-named-param
- **Role:** Dimensionless fraction by which a clearance falls short of its asymptotic value at the start of therapy, the deficit decaying exponentially over time on treatment: `cl(t) = cl * (1 - cl_exp_fdef * exp(-cl_exp_kdes * t))`, so `cl(0) = cl * (1 - cl_exp_fdef)` and `cl(inf) = cl`. Here the bare `cl` (and every covariate on it) is the ASYMPTOTIC clearance, unlike [[cl_exp_famp]], where `cl` is the value at t = 0. The decay rate is the registered `cl_exp_kdes` (log scale `lcl_exp_kdes`).
- **Source aliases:**
  - `FCL` -- O'Hanlon 2024 Eq. 9 and 13 and Table 2 ('FCL', 'fraction of population clearance at the start of dose initiation'; control stream `POP_CONCL`), with the half-time `TCL` giving `lcl_exp_kdes = log(log(2) / TCL)`.
- **Example models:** `OHanlon_2024_milrinone.R` (founding example; `cl_exp_fdef = 0.363`, milrinone clearance starting at 63.7% of its asymptote after cardiopulmonary bypass and recovering with an 11.9 h half-time).
- **Notes:** Ratified by the maintainers 2026-11-06 in preference to reparameterising onto `cl_exp_famp` (`cl_exp_famp = fdef / (1 - fdef)` with `cl` rescaled to the t = 0 value), which would describe the same curve but leave neither `ini()` value equal to a printed estimate. Linear and not log-transformed: positive for a clearance that rises toward its asymptote, and a negative value would describe one that falls. Use `cl_exp_famp` when the source's typical clearance is the value at the first dose, and this name when it is the asymptote.

### cl_time_fdef (**canonical fractional deficit of a time-varying clearance below its asymptote, recovering hyperbolically**)
- **Type:** paper-named-param
- **Role:** Dimensionless fraction by which a clearance falls short of its asymptotic value at the start of therapy, the deficit recovering hyperbolically with time on treatment: `cl(t) = cl * (1 - cl_time_fdef * cl_t50 / (t + cl_t50))`, so `cl(0) = cl * (1 - cl_time_fdef)`, `cl(cl_t50) = cl * (1 - cl_time_fdef / 2)` and `cl(inf) = cl`. The bare `cl` (and every covariate on it) is the ASYMPTOTIC clearance. The half-time is the registered [[cl_t50]] (log scale `lcl_t50`).
- **Source aliases:**
  - `alpha` -- Duwal 2019 Section 3.1.2 and Table 1, the ratio of mean day-1 to mean steady-state clearance (`alpha = 5.76/9.86 = 0.58`), so `cl_time_fdef = 1 - alpha`; Eq. (4) writes the curve as `CL(t) = CL_t0 + (CL_SS - CL_t0) * (t - t0) / ((t - t0) + T50)`, the empirical autoinduction model of Zhu et al. 2009.
- **Example models:** `Duwal_2019_efavirenz.R` (founding example; `cl_time_fdef = 1 - 5.76/9.86 = 0.416`, efavirenz CL/F starting at 58% of its post-autoinduction value and recovering with `cl_t50 = 245 h`).
- **Notes:** Ratified by the maintainers 2026-11-25 as the hyperbolic member of the time-varying clearance family, mirroring [[cl_exp_fdef]] (same deficit semantics, exponential instead of hyperbolic recovery) and reusing [[cl_t50]]. Linear and not log-transformed: positive for a clearance that rises toward its asymptote (autoinduction). `t` is the time since the first dose, so a model should take it from `tafd()` rather than from absolute time. Distinct from the sigmoidal `cl_time_max` form, whose amplitude is a log-scale change of the t = 0 value rather than a fraction of the asymptote.

### vc_pna_famp (**canonical fractional excess of central volume at birth, decaying over postnatal age**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractional excess of the central volume over its mature value at birth (PNA = 0), decaying with postnatal age: `vc(PNA) = vc * (1 + vc_pna_famp * exp(-vc_pna_kdes * PNA))`, so `vc(0) = vc * (1 + vc_pna_famp)` and the excess vanishes within a few half-times. The decay rate is [[lvc_pna_kdes]].
- **Source aliases:**
  - `FV` -- O'Hanlon 2024 Eq. 5 and 14 and Table 2 ('FV', 'fractional difference in V at time = 0'; control stream `POP_CONV_PNA`).
- **Example models:** `OHanlon_2024_milrinone.R` (founding example; `vc_pna_famp = 1.06`, a size-standardised milrinone volume 2.06 times its mature value at birth).
- **Notes:** Ratified by the maintainers 2026-11-06. Mirrors the `_famp` fractional-amplitude role token of the `_exp_famp` family, with the `_pna_` anchor marking postnatal age as the clock. Linear because it is signed (a negative value would describe a volume deficit at birth). For another parameter swap the stem (`<param>_pna_famp`).

### emax_exp_famp (**canonical fractional amplitude of a time-varying maximal drug effect**)
- **Type:** paper-named-param
- **Role:** Dimensionless *signed* fractional amplitude of an exponential change in a maximal drug effect with time after the first dose: `emax(t) = emax * (1 + emax_exp_famp * (1 - exp(-emax_exp_kdes * t)))`, so `emax(0) = emax`, `emax(inf) = emax * (1 + emax_exp_famp)`. A negative value is tachyphylaxis; `-1` means the effect is eventually lost entirely. The decay rate is `emax_exp_kdes` (log scale `lemax_exp_kdes`).
- **Source aliases:**
  - `DELTATCPX` -- Wojciechowski 2022 (Br J Clin Pharmacol) Equation 7, `TCPX = DELTATCPX * (1 - exp(-ln2 / kTCPX * t))` with `Emax(t) = Emax * (1 - TCPX)`; printed as a positive extent of diminished response, so `emax_exp_famp = -DELTATCPX`. Estimated at 0.991 and fixed to 1 in the final model (Results 3.2).
- **Example models:** `Wojciechowski_2022_abrocitinib_platelets.R` (founding example; `emax_exp_famp = fixed(-1)` on the Emax of abrocitinib inhibition of platelet proliferation).
- **Notes:** The Emax counterpart of [[kel_exp_famp]] and [[cl_exp_famp]]; same sign convention (negative = decline) and linear (never log-transformed) because it is signed. In the founding paper the term is set to 0 for placebo and while drug is withdrawn; the model file applies it on time after the first dose, which only matters while residual drug is present.

### cl_circ_famp_day (**canonical daytime circadian fractional amplitude on clearance**)
- **Type:** paper-named-param
- **Role:** Dimensionless *signed* fractional amplitude of the daytime half of a piecewise-sine circadian rhythm multiplying a clearance term: `cl(t) = cl * (1 + cl_circ_famp_day * sin(tod / interval_day * pi))` over the daytime window, so the rhythm peaks at `cl * (1 + cl_circ_famp_day)` at the midpoint of the daytime window and returns to `cl` at both ends of it. The window lengths (`interval_day`, `interval_night`) are structural constants set by the source paper's day / night split, not estimated parameters.
- **Source aliases:**
  - `Circadian rhythm during daytime (%)` -- Chen 2025 Table 3 row label (3.70, reported as a percentage and as a magnitude only; the sign is fixed by the model code and by the Results statement that GFR and nCTS fluctuate between 104% and 91.6% of the mean).
  - `CIR_DAY` / `THETA(13)` -- Chen 2025 NONMEM control-stream token.
- **Example models:** `Chen_2025_iohexol_creatinine.R` (founding example; `cl_circ_famp_day = 0.0370398`, a +3.70% daytime peak on both the glomerular-filtration clearance and the net-tubular-secretion arm, which share a single amplitude pair).
- **Notes:** Named parameter-first / role-token-last to match the one existing precedent for the `_famp` role token, `kel_exp_famp`. The `circ_` token marks *periodic* structure and is deliberately kept distinct from the monotone time-varying-clearance families `cl_time_*` and `cl_exp_*`. The same rhythm applied to a volume, a production rate, or a biomarker baseline would generalise as `v_circ_famp_day`, `ksyn_circ_famp_day`, etc. Distinct from `lamp` / `ltacro` (Gonzalez-Sales 2015 testosterone circadian IDR), which parameterise an ABSOLUTE amplitude in the state's own units together with an estimated acrophase; here the phase is fixed by the day / night split and the amplitude is a fraction of the typical value. Pairs with [[cl_circ_famp_night]].

### cl_circ_famp_night (**canonical nighttime circadian fractional amplitude on clearance**)
- **Type:** paper-named-param
- **Role:** Dimensionless signed fractional amplitude of the nighttime half of a piecewise-sine circadian rhythm on clearance, the night-window partner of [[cl_circ_famp_day]]: `cl(t) = cl * (1 - cl_circ_famp_night * sin((tod - interval_day) / interval_night * pi))` over the nighttime window, so the rhythm troughs at `cl * (1 - cl_circ_famp_night)` at the midpoint of the night window. The two amplitudes are separate parameters because published diurnal renal-function rhythms are asymmetric -- the nocturnal fall is larger than the daytime rise.
- **Source aliases:**
  - `Circadian rhythm during nighttime (%)` -- Chen 2025 Table 3 row label (8.42, magnitude only).
  - `CIR_NIGHT` / `THETA(14)` -- Chen 2025 NONMEM control-stream token.
- **Example models:** `Chen_2025_iohexol_creatinine.R` (founding example; `cl_circ_famp_night = 0.0842088`, a -8.42% nocturnal trough).
- **Notes:** The minus sign lives in the model equation, not in the stored value, matching the source: Chen 2025 Table 3 prints both amplitudes as positive percentages and the deposited control stream carries the polarity (`CIR = -SIN((TIME-14)/10*PI)*THETA(14)+1` for the night branch versus `CIR = SIN(...)*THETA(13)+1` for the day branch). Storing the magnitude keeps the extracted value identical to the printed table; a reader who wants the signed form reads it off the `model` block. The function is continuous at both window boundaries because `sin(0) = sin(pi) = 0`, so no solver discontinuity is introduced. See [[cl_circ_famp_day]] for the family rationale.

### kin_circ_famp1, kin_circ_famp2 (**canonical fractional amplitudes of a multi-harmonic cosine rhythm on a synthesis rate**)
- **Type:** paper-named-param
- **Role:** Dimensionless signed fractional amplitudes of the harmonics of a cosine diurnal rhythm on the zero-order production rate `kin` of an indirect-response model: `d/dt(state) <- kin * (1 + kin_circ_famp1 * cos((t - tacro1) * 2 * pi / P1) + kin_circ_famp2 * cos((t - tacro2) * 2 * pi / P2)) * (...) - kout * state`. Harmonic `<n>` pairs with acrophase `tacro<n>`. The periods `P<n>` are structural constants chosen by the source paper, not estimated, and are stated in the model comments.
- **Source aliases:**
  - `AMP`, `AMP2` / `Amplitude1`, `Amplitude2` -- Carreno 2025 Supplementary Equation 1 and Table 2 (0.268 for the 8-h harmonic, 0.0227 for the 12-h harmonic).
- **Example models:** `Carreno_2025_linerixibat.R` (founding example; 8-h and 12-h harmonics on serum C4 synthesis).
- **Notes:** Extends the `<param>_circ_famp_<qualifier>` family of [[cl_circ_famp_day]] to a production rate and to a numbered multi-harmonic rhythm: the `_<n>` suffix numbers harmonics in the order the source lists them, not by period. Linear (never log-transformed) because the amplitudes are fractions estimated on the natural scale and may be signed. Distinct from `lamp` / `ltacro`, which carry an ABSOLUTE amplitude in the state's units on a single 24-h cosine. A single-harmonic rhythm on `kin` drops the number (`kin_circ_famp`, `tacro`).

### k_release_circ_famp1, k_release_circ_famp2 (**canonical fractional amplitudes of a multi-harmonic cosine rhythm on a pool release rate**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractional amplitudes of the harmonics of a cosine circadian rhythm on the first-order release rate `k_release` of a precursor-pool model: `release <- k_release * (1 + k_release_circ_famp1 * cos(2 * pi * (t - tacro1) / P1) + k_release_circ_famp2 * cos(2 * pi * (t - tacro2) / P2)) * pool`. Harmonic `<n>` pairs with acrophase `tacro<n>`; the periods are structural constants stated in the model comments.
- **Source aliases:**
  - `AMP1`, `AMP2` / 'Amplitude cos 24 h', 'Amplitude cos 12 h' -- van Esdonk 2020 Online Resource 6 PRL code and Table 2 (0.168 and 0.095, each with log-normal IIV).
- **Example models:** `vanEsdonk_2020_bim23b065_prl.R` (founding example; 24-h and 12-h harmonics on the PRL release rate, t = hours after 06:00).
- **Notes:** The `k_release` member of the `<param>_circ_famp<n>` family of [[kin_circ_famp1]]; the same numbering rule applies (harmonics numbered in the order the source lists them). Carried on the linear scale as printed; a log-normal IIV enters as `k_release_circ_famp1 * exp(etak_release_circ_famp1)`.

### tacro1, tacro2 (**canonical bare acrophases of a multi-harmonic cosine rhythm**)
- **Type:** paper-named-param
- **Role:** Acrophase (time units; the time at which harmonic `<n>` peaks, measured on the model's own time axis) of harmonic `<n>` of a multi-harmonic cosine rhythm, paired with the amplitude `<param>_circ_famp<n>`. Numbered members of the `tacro` family for a rhythm with more than one harmonic.
- **Source aliases:**
  - `Tpeak`, `Tpeak2` / `Acrophase1`, `Acrophase2` -- Carreno 2025 Supplementary Equation 1 and Table 2 (5.77 h and 21.7 h).
- **Example models:** `Carreno_2025_linerixibat.R` (founding example).
- **Notes:** Carried on the linear scale because the source estimates them untransformed; use `ltacro<n>` if a future paper estimates them on the log scale. An acrophase longer than its harmonic's period, such as Carreno 2025's 21.7 h on a 12-h harmonic, is equivalent to the acrophase modulo the period; keep the printed value so it matches the source table. The time origin is the model's time axis (for Carreno 2025, time after the first dose), not clock time, unless the model says otherwise.

### e_rbase_kin_circ_famp1 (**canonical linear effect of the individual baseline on a circadian fractional amplitude**)
- **Type:** paper-named-param
- **Role:** Linear slope (reciprocal of the baseline units) of the first-harmonic fractional amplitude `kin_circ_famp1` on the subject's individual baseline `rbase`, centred on the typical baseline: `famp1 <- kin_circ_famp1 + e_rbase_kin_circ_famp1 * (rbase - exp(lrbase))`. The typical subject therefore has the tabulated amplitude.
- **Source aliases:**
  - `Effect of baseline C4 on amplitude` -- Carreno 2025 Table 2 (-0.0130 mL/ng, RSE 61.7%).
- **Example models:** `Carreno_2025_linerixibat.R` (founding example).
- **Notes:** Follows the `e_<driver>_<param>` covariate-effect grammar, but the driver is a model parameter (the eta-bearing individual baseline), not a dataset covariate column, so it is registered here rather than in `covariate-columns.md`. Carreno 2025 does not print the equation; the maintainers ratified the centred additive form, which leaves the reported trough C4 and GSRS endpoints within 3% and 0.5 percentage points of the uncentred and proportional alternatives. A negative value means subjects with a higher baseline have a smaller rhythm.

### rbase_circ_famp (**canonical fractional amplitude of a 24-hour cosine rhythm on a baseline level**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractional amplitude of a single-harmonic 24-hour cosinor rhythm that multiplies a baseline (mesor) level: `state = rbase * (1 + rbase_circ_famp * cos(2 * pi / 24 * (TCLOCK - tacro)))`. Pairs with the acrophase `ltacro` / `tacro` and the mesor `lrbase`.
- **Source aliases:**
  - `theta A,P` / 'amplitude' -- Bienert 2010 Eq. 7 and Table 4 (0.048 for heart rate, 0.00326 for body temperature), quoted in the Results as a percentage of the mesor.
- **Example models:** `Bienert_2010_heartRate.R` (founding example; `rbase_circ_famp = 0.048`), `Bienert_2010_bodyTemperature.R` (`rbase_circ_famp = 0.00326`).
- **Notes:** The single-harmonic member, on a baseline level, of the `<param>_circ_famp` family of [[cl_circ_famp_day]] and [[kin_circ_famp1]] (with `kin_circ_famp2`); the `cl_circ_famp_day` entry names the biomarker-baseline generalisation. Linear because the amplitude is a signed fraction estimated on the natural scale. Distinct from `lamp`, which carries an ABSOLUTE amplitude in the state's own units.

### cl_circ_famp (**canonical fractional amplitude of a 24-hour cosine rhythm on clearance**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractional amplitude of a single-harmonic 24-hour rhythm that multiplies a clearance: `cl(t) = cl * (1 + cl_circ_famp * cos(2 * pi / 24 * (tod - tacro)))`, with `tod` the wall-clock hour of day and the acrophase `ltacro` / `tacro` the hour of maximal clearance. Clearance swings between `cl * (1 - cl_circ_famp)` and `cl * (1 + cl_circ_famp)`.
- **Source aliases:**
  - `AMP` -- Turk 2023 Equation 1, `f(t) = AMP * sin(2 * pi / 24 * (t + TDEL)) + 1`, and ESM Table 7 (0.21). The sine-with-shift form is the same function with `tacro = 6 - TDEL` (mod 24).
- **Example models:** `Turk_2023_metformin.R` (founding example; `cl_circ_famp = 0.21`, acrophase 17.7 h, on the renal clearance of metformin).
- **Notes:** The single-harmonic, symmetric member, on clearance, of the `<param>_circ_famp` family of [[cl_circ_famp_day]], [[kin_circ_famp1]] and [[rbase_circ_famp]]. Use the `_day` / `_night` pair instead when the source fits separate daytime and nighttime half-sine amplitudes with a fixed day / night split. Linear because the amplitude is a signed fraction estimated on the natural scale. The `tod` symbol in `model()` must not start with `cl`, which the time-varying-clearance check reads as a clearance.

### kd (**canonical mechanistic dissociation / dissociation-like rate**)
- **Type:** paper-named-param
- **Role:** Dissociation rate constant or paper-mechanistic "kd" parameter (paper-specific meaning). Also covers the **equilibrium** dissociation constant of a drug for its receptor, which has concentration units rather than 1/time; the log-transformed `lkd` form carries the `ini()` typical value where the source reports an exponential IIV. The two senses share the symbol in the literature, so the `label()` must state the units.
- **Source aliases:**
  - `Kd` -- Snelder 2019 Equation 1 and Table 3, the leuprorelin GnRH-receptor equilibrium dissociation constant in pg/mL.
- **Example models:** TMDD models; `Snelder_2019_leuprorelin.R` (`Kd` = 4.36 pg/mL, RSE 36.5%, entering the competitive-occupancy term `frac = (agn + Cc/kd) / (1 + agn + Cc/kd)`).
- **Notes:** Paper-mechanistic; verify the source paper's specific definition and units before reuse. Distinct from `lkd_direct` / `lkd_delay`, which are exposure-scaled linear drug-effect slopes and not dissociation constants at all.

### kd0 (**canonical baseline mechanistic dissociation rate**)
- **Type:** paper-named-param
- **Role:** Baseline / initial value of a time-varying dissociation parameter.
- **Source aliases:** none.
- **Example models:** time-varying TMDD / receptor-occupancy models.

### k1 (**canonical association rate constant in reversible binding**)
- **Type:** paper-named-param
- **Role:** Second-order association (forward / on) rate constant for reversible drug-target or drug-drug complex formation, with units of (1 / (concentration * time)). The paired dissociation rate constant is `k2` and the equilibrium dissociation constant is `kd = k2 / k1`. Used by mechanistic 2-drug interaction models that need separate on / off rates rather than a single steady-state `kd`. When `kd` is fixed from an external (in-vitro) source and `k2` is estimated, `k1 = k2 / kd` is derived inside `model` rather than estimated directly.
- **Source aliases:**
  - `k_on`, `kon` -- general kinetics notation.
- **Example models:** `Kleijn_2011_sugammadex_rocuronium.R` (sugammadex-rocuronium dynamic interaction: `kd` fixed at 0.0559 uM from in-vitro, `log(k2)` estimated, `k1 = k2 / kd = 0.61 1/(min*uM)` derived), `Raths_2023_thiacloprid.R` (log-transformed `lk1`; kon = 199.6 kg/umol/day for irreversible thiacloprid binding to amphipod membrane proteins, Table S11), `Raths_2023_thiacloprid_dead.R` (`lk1 = fixed(log(200))`).
- **Notes:** Distinct from `kss` (the quasi-steady-state binding parameter used in QSS-TMDD approximations) and from `kd` (the equilibrium dissociation constant). Use the `k1` / `k2` / `kd` triple when the source paper reports the full dynamic-interaction kinetics; use `kss` alone for QSS-TMDD shortcuts.

### k2 (**canonical dissociation rate constant in reversible binding**)
- **Type:** paper-named-param
- **Role:** First-order dissociation (reverse / off) rate constant for reversible drug-target or drug-drug complex formation (1 / time). Paired with `k1` (association) and `kd = k2 / k1` (equilibrium dissociation). Inside `model` the bare name `k2` is the rate constant; the log-transformed `lk2` form is used in `ini` whenever the source paper reports `log_e(k2)` directly.
- **Source aliases:**
  - `k_off`, `koff` -- general kinetics notation.
- **Example models:** `Kleijn_2011_sugammadex_rocuronium.R` (sugammadex-rocuronium dynamic interaction: `lk2 = -3.38`, giving `k2 = 0.034 1/min`, RSE 16.5%; paired with the fixed `kd` and the derived `k1`), `Raths_2023_thiacloprid.R`, `Raths_2023_thiacloprid_dead.R` (koff `fixed(0)`, irreversible receptor binding).
- **Notes:** Pairs with `k1` (association). The paper-numerical convention `k_d = k_2 / k_1` should be encoded explicitly in `model` so the dimensionally-correct relationship is visible at the call site.

### kirrev (**canonical second-order irreversible drug-dependent loss rate constant**)
- **Type:** paper-named-param
- **Role:** Second-order rate constant of an irreversible, drug-driven loss of a target pool or cell population, entering as `kirrev * Cc * <state>`, with units of 1 / (concentration * time) so that `kirrev * Cc` is a first-order rate. The log-transformed `lkirrev` form carries the `ini()` typical value. Covers irreversible covalent target binding and drug-mediated cell depletion; the `label()` must state the units, which follow the concentration units of the model.
- **Source aliases:**
  - `kirrev` -- Papasouliotis 2022 Table 3, irreversible BTK binding (mL/ng/h).
  - `kdeg` -- Serkland 2026 Eq. 12 and Table 2, ocrelizumab-dependent CD19+ B-lymphocyte elimination (L/(day*mg)); the paper's symbol is not the first-order `kdeg`.
  - `kdeg` -- Le Tilly 2021 Table 2, trastuzumab-HER2 binding and degradation (1/nmol/day), removing drug and latent target together; `LeTilly_2021_trastuzumab.R`, renamed from `lkdeg` 2026-12-01.
  - `KINT`, `KINT_REF` -- Ide 2020 Table 2 and Ide 2022 Table S2, second-order target-mediated elimination of elotuzumab (mL/ug/day); `Ide_2020_elotuzumab.R`, `Ide_2022_elotuzumab.R`, renamed from `lkint` 2026-12-01 (the first-order `kint` is complex internalisation).
- **Example models:** `Papasouliotis_2022_evobrutinib.R` (`d/dt(target) <- kin - kout * target - kirrev * Cc * target`, kirrev 0.0135 mL/ng/h with IIV); `Serkland_2026_ocrelizumab.R` (`d/dt(bcell) <- kin - kirrev * Cc * bcell - kout * bcell`, kirrev 1.70 L/(day*mg)).
- **Notes:** Distinct from `kdeg` (a first-order degradation rate, 1/time), from `k1` (the association rate of a *reversible* binding paired with `k2`), and from `kint` (internalisation of a drug-target complex). Use `kirrev` when the paper writes the drug-dependent loss as a mass-action product with the concentration and no saturation; a saturable drug effect is an Emax term instead.

### ks (**canonical drug-mediated effect-compartment elimination rate**)
- **Type:** paper-named-param
- **Role:** Second-order rate constant for one drug's modulation of another drug's elimination from an effect compartment, with units of (1 / (concentration * time)). Used in two-drug PK-PD interaction models where the modulating drug's plasma concentration multiplies a target drug's effect-compartment amount to drive an additional elimination route (mechanistic abstraction for site-of-action drug-drug interaction such as the sugammadex-mediated rocuronium reversal). Inside `model` the bare name is `ks`; the log-transformed `lks` form is used in `ini` when the source paper reports `log_e(ks)`.
- **Source aliases:** none.
- **Example models:** `Kleijn_2011_sugammadex_rocuronium.R` (`lks = -3.43`, giving `ks = 0.033 1/(min*uM)`, RSE 0.222%; modulates rocuronium effect-compartment elimination by sugammadex plasma concentration: `d/dt(effect_roc) =... - ks * csug * effect_roc`).
- **Notes:** Mechanistically distinct from `kel` / `kdeg` (single-drug elimination rates) and from `kint` (target-mediated internalisation). The second drug's plasma concentration provides the multiplier; the parameter encodes the rate at which the modulating drug consumes the target drug at its site of action. The same constant also covers a modulating drug that raises the target drug's SYSTEMIC elimination, `d/dt(central) <- -(kel + ks * Cc_<modulator>) * central`: `Sun_2025_hydroxysafflorYellowA_calycosin_rat.R` uses `ks` (calycosin concentration on hydroxysafflor yellow A elimination, Sun 2025 `k~1` = 47.4 mL/ug/h) and `ks_<drug>` for the reverse direction (`ks_calycosin`, `k~2` = 0.573 mL/ug/h), so the suffix names the drug whose elimination is enhanced. Carry `ks` on the linear scale when the source allows the interaction to change sign (Sun 2025's supplementary stability analysis treats `k~1`, `k~2` as signed).

### ke0 (**canonical effect-compartment equilibration rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for equilibration between the central plasma concentration and the effect-compartment concentration (1 / time), used by standard hysteresis effect-compartment PK-PD models: `d Ce / dt = ke0 * (Cc - Ce)`. The corresponding equilibration half-life is `log(2) / ke0`. Inside `model` the bare name is `ke0`; the log-transformed `lke0` form is used in `ini` when the source paper reports `log_e(ke0)` or uses an exponential typical-value form.
- **Source aliases:**
  - `keo`, `Keo` -- equivalent paper notation; both spellings (`keo` and `ke0`) appear in the literature.
  - `Kcb` -- Ojara 2024 notation for the plasma-to-breast-milk equilibration rate constant.
  - `kdep` -- Goulooze 2021 notation for the rate constant of a 'dependence compartment' (`dC_dep/dt = kdep * (C_plasma - C_dep)`), the concentration a patient has become dependent on; `Goulooze_2021_iatrogenicWithdrawal.R` writes it `lke0_<drug>` with `effect_<drug>` states.
- **Example models:** `Kleijn_2011_sugammadex_rocuronium.R` (`lke0 = log(0.134) = -2.01`, giving `ke0 = 0.134 1/min` for the rocuronium effect-compartment equilibration; allometric scaling `(BW/70)^-0.25`), `Savic_2010_warfarin.R` (founding registry example -- 1-compartment PK with effect-compartment-driven proportional-odds PD), `Schindler_2016_sunitinib.R` (effect-compartment equilibration with daily AUC at ln(2)/50 1/h), `Ojara_2024_lamivudine.R` (`lke0 = log(0.245)` for plasma-to-breast-milk equilibration; the effect compartment is the physiologic `milk` matrix rather than a latent effect site), `Sun_2025_paclitaxel.R` (`lke0 = log(0.00022)`; see the degenerate-form note below).
- **Notes:** Distinct from `lke_kpd` (which is K-PD elimination rate and was deprecated in favour of the canonical `lkel`). `lke0` is specifically the effect-compartment equilibration parameter for hysteresis PK-PD modelling. **Degenerate pure-integrator form.** A minority of papers print the effect-compartment equation without its loss term, i.e. `d Ce / dt = <driving concentration> * ke0` rather than `ke0 * (Cc - Ce)`, which makes the effect compartment accumulate monotonically and never equilibrate. The name is retained because those papers themselves report the parameter as `ke0` and it plays the same role -- the constant linking plasma to the effect site -- but the parameter is then an input *gain* rather than a first-order rate constant, and its units follow the paper's own equation instead of being 1 / time. `Sun_2025_paclitaxel.R` is the registered instance: `d ce / dt = cact * ke0` with `cact` in ng/mL and `ke0` printed in mL/ng (Sun 2025 Equation 3, Table 2), a combination that is not dimensionally self-consistent as published; the value is applied verbatim and the resulting effect-compartment magnitude is verified against the paper's own reported value in that model's vignette. When encountering this form, keep `ke0`, record the printed units in the `label`, and document the divergence in the model file and the vignette Errata rather than inventing a new canonical.

### lcprel, cprel (**canonical effect-site weight in a plasma-plus-effect-site effective concentration**)
- **Type:** paper-named-param
- **Role:** Unitless weight applied to the effect-compartment concentration when an Emax / Imax function is driven by the weighted SUM `ceff <- Cc + cprel * effect` of the plasma and effect-site concentrations, rather than by the effect-site concentration alone. Lets a model describe a biphasic response: an immediate component driven by plasma concentration plus a delayed component driven by the effect site. Inside `model()` the bare name is `cprel`; the log-transformed `lcprel` carries the `ini()` typical value (the weight is strictly positive), and its IIV partner is `etalcprel`.
- **Source aliases:**
  - `CPREL`, `CP REL` -- Taneja 2019 notation (Sect. 3.2 `CEFF = Cplasma + CPREL * Cpe`; Table 3 'CP REL').
- **Example models:** `Taneja_2019_glpg1690.R` (founding example; `lcprel = -1.20`, i.e. `cprel = 0.301`, Table 3; the paired equilibration rate constant is `lke0 = -2.32`).
- **Notes:** Pairs with [[ke0]], which sets how fast the effect site equilibrates; `cprel` sets how much the equilibrated effect site contributes. It is NOT a convex mixing fraction: the plasma term carries an implicit weight of 1, so `cprel` is not bounded by 1 and does not trade off against the plasma contribution. A source that writes `ceff = (1 - w) * Cc + w * Ce` is a different parameterisation and should not be encoded with `cprel` without the conversion. Distinct from the covariate `CEFFECT` (an externally supplied effect-site concentration) and from the tissue-to-plasma partition coefficients `lkp_<tissue>`.

### ke12, ke21 (**canonical two-compartment biophase inter-compartmental rate constants**)
- **Type:** paper-named-param
- **Role:** First-order rate constants (1 / time) of a **two-compartment biophase (effect-site) distribution model**, in which the observed effect is driven by the concentration in a *central* effect compartment (`effect1`) that exchanges not only with the central PK compartment -- at [[ke0]], in both directions -- but also with a *peripheral* effect compartment (`effect2`). `ke12` carries drug from `effect1` to `effect2` and `ke21` carries it back:

  ```
  d effect1 / dt = ke0 * (Cc - effect1) - ke12 * effect1 + ke21 * effect2
  d effect2 / dt = ke12 * effect1 - ke21 * effect2
  ```

  Both states hold a *concentration*, not an amount, exactly as in the one-compartment form `d Ce / dt = ke0 * (Cc - Ce)`. The structure is the Bjornsson / Upton two-compartment biophase used to describe redistribution of an anesthetic within the central nervous system: it decouples the time to peak effect-site concentration from `ke0` alone, so a model can reproduce a fast onset together with a slow offset that a single `ke0` cannot. Inside `model()` the bare names are `ke12` / `ke21`; the log-transformed `lke12` / `lke21` forms carry the `ini()` typical values, since both are strictly positive.
- **Source aliases:**
  - `ke12`, `ke21`, `Ke12`, `Ke21` -- equivalent paper notation; this is the spelling the two-compartment-biophase literature itself uses.
- **Example models:** `BlussevanOudAlblas_2019_propofol_bis.R` (founding example -- `lke12 = log(0.121)`, `lke21 = log(0.172)` alongside `lke0 = log(0.102)` for propofol-induced changes in the Bispectral Index in adolescents; the two-compartment biophase was superior to the one-compartment form at p < 0.001 and reproduces the paper's reported 2.63 min time to peak effect-site concentration, against 3.30 min for the one-compartment biophase with the same `ke0`).
- **Notes:** Deliberately NOT named `k12` / `k21`. Those canonicals are bound to central-to-`peripheral1` exchange of the *pharmacokinetic* disposition model, and a two-compartment biophase model normally carries a two-compartment PK model as well -- so reusing them would put four distinct rate constants into two names. The `e` marker is the same one that distinguishes [[ke0]] from [[kel]], and the digit pair is read against the biophase chain (`effect1` = 1, `effect2` = 2), not against the PK compartment numbering. A one-compartment biophase needs neither name and uses the bare `effect` compartment with `ke0` only; reach for this pair only when the source paper actually estimates a peripheral effect compartment. Note that `ke0` retains its usual double duty in this structure -- it is both the rate constant *into* `effect1` from plasma and the rate constant for drug loss *out of* `effect1` -- so the biophase is still massless and still equilibrates to `Cc` at steady state.

### k1e (**canonical effect-compartment input rate constant, when input and loss rates differ**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) carrying the driving concentration INTO an effect compartment whose loss rate is a separate parameter, `d effect / dt = k1e * Cc - ke0 * effect`. With `k1e = ke0` this reduces to the standard [[ke0]] form; with `k1e != ke0` the effect-site quantity equilibrates to `(k1e / ke0) * Cc` rather than to `Cc`, so an `IC50` / `EC50` acting on it is expressed on that scaled quantity. `ke0` keeps its role as the loss rate, which alone sets the equilibration time constant (`log(2) / ke0`). Inside `model()` the bare name is `k1e`; the log-transformed `lk1e` carries the `ini()` typical value and its IIV partner is `etalk1e`. A covariate that changes drug delivery to the effect site without changing its potency (a transporter genotype, a barrier inhibitor) acts on `k1e`.
- **Source aliases:**
  - `ke1` (input) with `ke2` (loss, maps to `ke0`) -- Zhou 2026 Table 1 and Supplementary Data 1 (`ddt_Ce = ke1 * Cc - ke2 * Ce`).
  - `K1E`, `k1e` -- the NONMEM effect-link notation (rate from compartment 1 into the effect compartment).
- **Example models:** `Zhou_2026_gabapentin.R` (founding example -- `lk1e = log(0.53)` 1/h in SLC22A2 c.808GG, shifted by `exp(-2.44)` in GT carriers via `e_snp_oct2_k1e`, with `lke0 = fixed(log(1))`); `Groenendaal_2007_morphine_rat_eeg.R` (the same symbol on the transfer step of an extended catenary biophase, `d effect1 / dt = k1e * Cc - k1e * effect1`, `d effect2 / dt = k1e * effect1 - ke0 * effect2`).
- **Notes:** Not named `ke1` / `ke2` because those read as elimination rate constants and are already used for unrelated rates in shipped models (`Valade_2015_emtricitabine.R` seminal-plasma elimination, `DoldanMartelli_2013_EGF_IFN_chimera.R` internalization). Distinct from [[ke12]] (with `ke21`), which exchange drug between two effect compartments, and from the pseudo-partition form `ke0 * (ppc * Cc - effect)` ([[ppc]]); the latter is the same steady-state scaling reparameterised, and a source that estimates the input rate itself (with IIV or a covariate on it) keeps `k1e` rather than being converted.

### ppc (**canonical effect-compartment pseudo-partition coefficient**)
- **Type:** paper-named-param
- **Role:** Steady-state ratio of the effect-compartment concentration to the central (plasma) concentration in a Sheiner-style effect-compartment model, `d Ce / dt = ke0 * (ppc * Cc - Ce)` (unitless fraction). Unlike a plain effect compartment, where the steady-state ratio is 1 by construction, `ppc` scales the driving concentration so the effect compartment equilibrates to a fraction (or multiple) of plasma -- the standard way to describe tissue penetration when only a delayed, partitioned site-of-action concentration is measured. Inside `model` the bare name is `ppc`; the log-transformed `lppc` form is used in `ini`, since the coefficient is strictly positive.
- **Source aliases:**
  - `PPC` -- Abdelgawad 2024 paper and control-stream notation (`PPC plasma-CSF`).
  - `Kp,uu`-style "penetration ratio" / "partition coefficient" prose in CSF- and tissue-penetration papers, when the quantity is the steady-state ratio of an effect compartment rather than a physiologic tissue-to-plasma partition.
  - `Rcb` -- Ojara 2024 notation for the lamivudine milk-to-plasma concentration ratio, the gain of a breast-milk partitioned effect compartment (`dA3/dt = Kcb * (Rcb * A2/VC - A3)`).
- **Example models:** `Abdelgawad_2024_linezolid.R` (founding example -- `lppc = log(0.365)`, the maximal CSF-to-plasma pseudo-partition coefficient for linezolid in tuberculous meningitis, modulated by CSF total protein through the covariate-effect parameter `e_csftpro_ppc`), `Ojara_2024_lamivudine.R` (`lppc = log(1.77)`, the milk-to-plasma concentration ratio of a breast-milk partitioned effect compartment; the first `ppc` above 1, exercising the "or multiple" case), `Kane_2021_fosfomycin.R` and `Kane_2021_fosfomycin_adult.R` (`logitppc`, the registered `logit` transform prefix on this root, for a fosfomycin CSF:plasma ratio of 0.321 in neonates and 0.195 in adults; here the CSF compartment carries mass exchanged with `central` through a clearance `qcsf`, the plasma-to-CSF leg scaled by `ppc` (`k_central_csf = qcsf * ppc / vc`, `k_csf_central = qcsf / vcsf`), which gives the same steady state `Ccsf / Cc = ppc`; the neonatal CSF-protein effect multiplies the logit, `e_csftpro_logitppc`).
- **Notes:** Distinct from `ke0`, which sets how fast the effect compartment equilibrates, whereas `ppc` sets the level it equilibrates to; a model with a partitioned effect compartment needs both. Distinct from the PBPK `kpu<n>` family (clustered unbound tissue-to-plasma partition coefficients derived from tissue composition), which are physiologic constants of a whole-body model rather than an estimated effect-compartment parameter. Covariate effects on `ppc` follow the standard `e_<cov>_ppc` shape. **Lactation models: `ppc` is the right canonical when a milk-to-plasma ratio is the gain of a partitioned effect compartment**, and is distinct from the two other lactation ratio canonicals -- use `cmpr`/`lcmpr` when the milk observable is derived purely algebraically (`Cmilk <- cmpr * Cc`, no milk state), and `pcmilk` when the paper supplies a mechanistic partition coefficient entering a central-to-milk micro-rate constant (`k = (q_milk / vc) * pcmilk`). All three generate a milk:plasma concentration ratio at pseudo-equilibrium; the discriminator is which structure the paper actually parameterised.

### lec50 (**canonical log-transformed effect-compartment EC50**)
- **Type:** paper-named-param
- **Role:** Log-transformed concentration producing half-maximal effect in sigmoid Emax / Imax PD models (concentration units). Inside `model` the bare name is `ec50`.
- **Source aliases:**
  - `lEC50`, `lec_50` -- equivalent paper notation.
- **Example models:** `deVriesSchultink_2018_trastuzumab_LVEF.R`, `Kleijn_2011_sugammadex_rocuronium.R`, `Zhang_2022_ormutivimab.R`.
- **Notes:** Pairs with `lhill` (Hill exponent). The bare name `ec50` is for use in `model` derivations.

### ec50 (**canonical bare effect-compartment EC50**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `lec50`; the half-maximal effect concentration on the linear scale.
- **Source aliases:** none.
- **Example models:** widespread sigmoid-Emax PD extractions.

### ec50_hill (**canonical EC50 raised to the Hill coefficient**)
- **Type:** paper-named-param
- **Role:** The half-maximal constant of a sigmoid Emax / Imax term written as `ec50_hill + C^hill` rather than `ec50^hill + C^hill`, i.e. EC50 already raised to the Hill coefficient, in (concentration units)^hill. Kept on that scale when the source estimated it there, so the packaged value is the published estimate; the concentration at half-maximal effect is `ec50_hill^(1 / hill)`.
- **Source aliases:**
  - `DEC50` -- Chan 2021 Data S1 PK-PD control stream (`DEC50 + PKCONC**DGAM`) and Table S12, where it is labelled ng/mL.
- **Example models:** `Chan_2021_gdc0334.R` (founding example; `ec50_hill = 1480` (ng/mL)^1.48 with `hill = 1.48`, an EC50 of 138.7 ng/mL).
- **Notes:** Distinct from `ec50` / `lec50`, which are in concentration units. Changing `hill` with `ec50_hill` held fixed moves the half-maximal concentration; the two are not interchangeable unless the value is converted. Bare (natural-scale) because the founding source estimated it on the natural scale.

### lauc50, auc50 (**canonical log-transformed exposure (AUC) producing half-maximal effect**)
- **Type:** paper-named-param
- **Role:** Log-transformed AUC at which an Emax / Imax term reaches half its maximum, for the family of PD models whose driver is an **exposure** metric rather than an instantaneous concentration: `effect = emax * AUC / (AUC + auc50)`. Inside `model()` the bare name is `auc50`. Units are those of the driving AUC (`ug*h/mL`, `nmol*h/L`, `ng*h/mL`, ...) and MUST match the AUC covariate or state feeding the sigmoid, so the ratio is dimensionless.
- **Source aliases:**
  - `AUC50`, `AUC_50`, `IAUC50`, `AUC50,sBP` -- equivalent paper notation; the `I` prefix marks an inhibitory rather than stimulatory term and does not change the canonical name.
- **Example models:** `Johnston_2019_empagliflozin.R` (`lauc50 = log(498)` nmol*h/L), `Pohl_2022_linzagolix_e2.R` (`lauc50 = log(1.68e5)` ng*h/mL with a Hill exponent), `Rognas_2025_bitopertin.R`, `Stringer_2014_sipoglitazar.R`, the `Ibrahim_2023_ibrutinib_*` and `Ibrahim_2025_ibrutinib_*` families, `Cantillon_2018_brilaroxazine.R` (`lauc50 = log(89.6)` ug*h/mL on CUMULATIVE AUC).
- **Notes:** Registered 2026-09-19 during the Cantillon 2018 extraction; like `lrbase` and `lemax` before it, this records a convention already in consistent use across a dozen shipped models that had never been written into the register. **Distinct from `lec50`**, which is explicitly a half-maximal CONCENTRATION: substituting `lec50` for an AUC midpoint would falsify the parameter's units and mislead any reader who assumes the driver is a concentration. Note that the driving AUC is not always the same quantity -- most members use a steady-state or dosing-interval AUC supplied as an `AUC_<DRUG>` covariate column, whereas `Cantillon_2018_brilaroxazine.R` integrates an `auc_central` state to give CUMULATIVE AUC from the first dose, which keeps rising with treatment duration. Record which convention applies in the model's own label and in `covariateData` / `compartmentData`. Pairs with `lhill` when the source fits a sigmoidal exponent. The Ibrahim ibrutinib models (`Ibrahim_2023_ibrutinib_leukocyte_spd.R`, `Ibrahim_2025_ibrutinib_cll.R`, `Ibrahim_2025_ibrutinib_venetoclax.R`) carry the pBTK inhibition midpoint as `lauc50_pbtk`, renamed from `liauc50_pbtk` on 2026-12-09.

### lauc50_regrowth, auc50_regrowth, lauc50_regrowth_static, lauc50_regrowth_dynamic (**canonical log-transformed cumulative AUC of a regrowth inhibition term**)
- **Type:** paper-named-param
- **Role:** Log of the exposure (AUC) at which an inhibition term that reverses a drug effect through bacterial regrowth halves the effect: `effect = AUC^hill / (auc50^hill + AUC^hill) * 1 / (1 + AUC / auc50_regrowth)`. Inside `model()` the bare name is `auc50_regrowth = exp(lauc50_regrowth)`. Units are those of the driving AUC and must match it, as for `lauc50`. A qualified member of the `lauc50` family (half-maximal inhibitory AUC of the regrowth process), in the same way as `lauc50_ep`. When the source estimates it once per exposure pattern within one fit, the levels are `_static` (constant concentration) and `_dynamic` (time-varying concentration profile), selected by `EXPOSURE_DYNAMIC`, and the switched value in `model()` keeps the bare `auc50_regrowth`.
- **Source aliases:**
  - `cumAUCreg`, `cumAUCreg,static`, `cumAUCreg,dynamic` -- Seeger 2021 Results 2.4 ('the cumAUC at which regrowth occurred'), Table 2 and Supplementary Table S1.
- **Example models:** `Seeger_2021_levofloxacin_ecoli_st58.R`, `Seeger_2021_levofloxacin_ecoli_st88.R`, `Seeger_2021_levofloxacin_ecoli_st167.R` (founding examples; `lauc50_regrowth_static` / `lauc50_regrowth_dynamic`, 248-3132 mg*h/L on cumulative levofloxacin AUC), and the nine per-exposure-pattern `Seeger_2021_levofloxacin_ecoli_<st>_<static1mic|static2mic|dynamic>.R` refits (`lauc50_regrowth`, 29.7-3956 mg*h/L).
- **Notes:** The static / dynamic levels apply to this name only; they are not general stratum levels. A large value makes the inhibition term negligible and reduces the model to a sigmoidal Emax. Distinct from `lauc50`, the midpoint of the rising (killing) term of the same model.

### tc50 (**canonical exposure at a 50% modelled probability in a centred logistic exposure-response model**)
- **Type:** paper-named-param
- **Role:** Exposure at which a logistic exposure-toxicity or exposure-response model gives a probability of 0.5, in the centred form `prob_<endpoint> <- expit(logit_slope * (<EXPOSURE> - tc50))`. Linear scale, in the units of the exposure covariate (`mg*h/L` for an AUC, `mg/L` for a Cmax), so the printed value is carried in `ini()` unchanged. Pairs with `logit_slope`.
- **Source aliases:**
  - `TC50` -- Pais 2026 Results and Figure 5 legend ("toxic concentration 50").
- **Example models:** `Pais_2026_cefepime_seizure_aucplasma_rat.R` (30,658.6 mg*h/L), `Pais_2026_cefepime_seizure_auccortex_rat.R` (760.8 mg*h/L), `Pais_2026_cefepime_seizure_cmaxcortex_rat.R` (45.0 mg/L), `Pais_2026_cefepime_seizure_auchippocampus_rat.R` (838.2 mg*h/L), `Pais_2026_cefepime_seizure_cmaxhippocampus_rat.R` (48.2 mg/L).
- **Notes:** Use the centred form when the source reports the 50%-probability exposure as its result. When it reports an intercept and a slope (`logit = b0 + b1 * exposure`), keep the intercept form of the `Fukae_2024_valemetostat_*.R` family (`logit_ref` plus `e_<cov>_logit`) instead of converting. Distinct from the time-to-half-effect `tc50` / `ltc50` of a time-varying Emax (`Bulitta_2009_cefuroxime_axetil.R`, `Almquist_2022_anifrolumab.R`), which is a time in hours: the units in the `label()` tell the two apart. Distinct from `lauc50` / `auc50`, the midpoint of an Emax term rather than of a logistic probability.

### logit_slope (**canonical exposure slope of a centred logistic exposure-response model**)
- **Type:** paper-named-param
- **Role:** Change in log-odds per unit of exposure in `prob_<endpoint> <- expit(logit_slope * (<EXPOSURE> - tc50))`, in reciprocal exposure units (per `mg*h/L`, per `mg/L`). Untransformed and signed: a negative value is a protective exposure.
- **Source aliases:**
  - none printed in Pais 2026, where the slopes were digitised from the Figure 5 predicted-probability markers.
- **Example models:** the five `Pais_2026_cefepime_seizure_*_rat.R` models (slopes 1.96e-4 to 0.123); also used as a `model()`-level name in `Nakashima_2015_valproic_acid.R` and its two age-band siblings.
- **Notes:** Pairs with `tc50`. Kept untransformed because it can take either sign; do not give it an `l` prefix.

### cloglog_ref (**canonical intercept of a complementary log-log exposure-response model**)
- **Type:** paper-named-param
- **Role:** Intercept on the complementary log-log scale of a static exposure-response probability model, `prob_<endpoint> <- 1 - exp(-exp(cloglog_ref + e_<cov>_cloglog * <cov> + ...))`. Untransformed and signed. The link-suffixed sibling of the `logit_ref` / `e_<cov>_logit` intercept form of the `Fukae_2024_valemetostat_*.R` family: covariate and exposure coefficients are `e_<cov>_cloglog`, and the coefficient of a squared term takes the `_quad` shape token (`e_logauc_cloglog_quad`), with the linear coefficient unsuffixed.
- **Source aliases:**
  - `b0` -- Chiesa 2020 Methods equation and Table 2 (with `b1` -> `e_logauc_cloglog`, `b2` -> `e_logauc_cloglog_quad`).
- **Example models:** `Chiesa_2020_treosulfan_success.R` (founding example; quadratic in log cumulative treosulfan AUC, `cloglog_ref = -138.16`).
- **Notes:** Use only when the source fits a complementary log-log link; a logit fit keeps `logit_ref`. The two links give different curves for the same coefficients and must not be converted into each other.

### lslope, slope (**canonical log-transformed steepness of a logistic exposure-response sigmoid**)
- **Type:** paper-named-param
- **Role:** Log of the steepness `k` (per unit of the driving exposure) of a four-parameter LOGISTIC sigmoid in an exposure metric `x`, `response = e0 + emax / (1 + exp(-exp(lslope) * (x - auc50)))`. Inside `model()` the bare name is `slope = exp(lslope)`. Units are the reciprocal of the exposure's units. Paired with `e0` (the low-exposure asymptote), a signed `emax` (the increment to the high-exposure asymptote) and `lauc50` / `lec50` (the midpoint), each suffixed by the output when one model carries several curves: `lslope_<output>`, `e0_<output>`, `emax_<output>`, `lauc50_<output>`.
- **Source aliases:**
  - `log_slope` -- Watson 2019 supplement Stan code (`exp(log_slope)*(dose-ed50)`); `k` in Watson 2019 Methods Eq. 1, "explored in log space to improve convergence".
- **Example models:** `Watson_2019_fexinidazole.R` (founding example; eleven `lslope_<output>` values between about -6.1 and -3.0, i.e. steepness 0.002-0.05 per ln(nmol/L)*day of cumulative fexinidazole sulfone AUlogC); `Guan_2020_oxitriptan.R` (`lslope = log(0.072)`, the slope S0 of a single LINEAR direct effect of the 5-HTP concentration on serum cortisol, `cortisol <- bsl + slope * Cc`, both in ng/mL, with log-normal IIV `etalslope`).
- **Linear-slope reading:** the bare name also covers the single linear drug-effect slope of a model with no placebo-slope partner, as the `slope_placebo, slope_drug` entry prescribes (`E = e0 + slope * C`). The model equation tells the two readings apart: `slope` multiplies the exposure directly in the linear form and sits inside `exp()` in the logistic one. The maintainers ratified the linear reading on 2026-12-07 with the Guan 2020 extraction.
- **Notes:** The logistic form is linear in `x` inside the exponential, which is NOT the Hill sigmoid `x^hill / (x^hill + x50^hill)` -- use `hill` / `lhill` for that. The two give different curves for the same midpoint and must not be converted by renaming. The bare `lslope` family was earlier declined (see the `lsstim_<driver>_<target>` entry) as a name for an indirect-response coefficient because the register also uses `slope` for linear concentration-response lines (`lslope0` / `lslope_inf` in `Liesenfeld_2006_dabigatran_ECT.R`) and drug-specific linear kill / effect slopes (`lslope_<drug>`, e.g. `lslope_carboplatin`, `lslope_amphotericinb`); the maintainers ratified it here (2026-11-25) because it is the source's own parameter. The suffix disambiguates: a drug suffix marks a linear drug-effect slope, an OUTPUT suffix (`lslope_nadir_neutrophil_count`) marks this logistic steepness. Note that `e0` is the asymptote as `x -> -Inf`, not the value at zero exposure, though the two coincide whenever `exp(lslope) * auc50` is large (above about 5).

### tvec50 (**canonical time-zero value of a time-varying EC50**)
- **Type:** paper-named-param
- **Role:** Value of a drifting potency `ec50t` at time zero, i.e. the intercept of the
  sigmoidal-in-time EC50 form
  `ec50t <- tvec50 + ec50_time_max * t^ec50_time_hill / (ec50_t50^ec50_time_hill + t^ec50_time_hill)`.
  Concentration units. Log form `ltvec50`. Use plain [[ec50]] when potency is constant;
  reach for this family only when the source paper estimates a drift of EC50 with
  treatment duration (pharmacodynamic tolerance / attenuation of response).
- **Source aliases:**
  - `tvEC50` -- used in `Zhang_2016_burosumab.R` (Zhang 2016 Table 3, "tvEC50, EC50,t at time 0").
- **Example models:** `Zhang_2016_burosumab.R`.
- **Notes:** The derived time-varying quantity itself is written `ec50t` inside `model()`,
  following the earlier `Jeon_2013_interferonAlfa2a.R` precedent. The `ec50_time_*` / `ec50_t50`
  trio mirrors the registered [[cl_time_max]] / [[cl_t50]] / [[cl_time_hill]] family, on EC50
  instead of clearance: the family name states the STRUCTURE (a sigmoidal-in-time change) and
  `hill` appears only on the shape coefficient. Note the two families differ in how the sigmoid
  enters -- the clearance family is multiplicative on log-clearance (`exp(...)`), whereas
  Zhang 2016 equation 10 is additive on EC50 -- so read the model body, not just the names.

### ec50_time_max (**canonical maximum magnitude of a sigmoidal-in-time EC50 change**)
- **Type:** paper-named-param
- **Role:** Change in EC50 approached as `t >> ec50_t50` in the sigmoidal-in-time EC50 form,
  in the same concentration units as [[tvec50]]. Log form `lec50_time_max`.
- **Source aliases:**
  - `a` -- used in `Zhang_2016_burosumab.R` (Zhang 2016 Table 3 row `a`, tabulated in ng/mL/week
    and glossed "maximum rate of increase of EC50,t"; in the paper's equation 10 it multiplies a
    dimensionless saturating function of time, so it is an increment rather than a rate. The
    vignette gate reproduces all three published EC50,t values under the increment reading).
- **Example models:** `Zhang_2016_burosumab.R`.
- **Notes:** Sibling of [[cl_time_max]]; see [[tvec50]] for the family rationale.

### ec50_t50 (**canonical half-time of a sigmoidal-in-time EC50 change**)
- **Type:** paper-named-param
- **Role:** Time at which half of [[ec50_time_max]] has been reached, in the same sigmoidal
  form. Log form `lec50_t50`. Units are whatever time unit the source equation uses, which
  need not be the model's time unit -- convert inside `model()` and say so.
- **Source aliases:** none.
- **Example models:** `Zhang_2016_burosumab.R` (fixed at 32 weeks, a constant printed only
  inside Zhang 2016 equation 10 and absent from Table 3; the model converts the solver's days
  to weeks before evaluating the sigmoid).
- **Notes:** Named without a `time` infix because `t50` already denotes a time, matching
  [[cl_t50]].

### kin_t50 (**canonical half-time of a sigmoidal-in-time rise of a turnover production rate**)
- **Type:** bare-pk
- **Role:** Time at which a zero-order production rate `kin` that switches on over time has
  reached half of its full value. Log form `lkin_t50`. Units are the model's time unit. In
  the founding model the rise is logistic with a fixed steepness,
  `kprod <- kin / (1 + exp(-2 * (t - kin_t50)))`, so `kin_t50` is the midpoint of a smoothed
  production delay rather than a Hill-type `t^h / (t50^h + t^h)` half-time; read the model body
  for the form.
- **Source aliases:**
  - `Tlag` -- Rohleff 2025 Equation 15 and Table S3 (the smoothed onset of weight gain).
- **Example models:** `Rohleff_2025_neonatalWeight.R` (founding example; 1.56 days).
- **Notes:** Member of the sigmoidal-in-time `<param>_t50` family ([[cl_t50]], [[ec50_t50]]).
  Distinct from `tlag` / `ltlag`, which is an absorption lag on a dosing event; this one
  delays an endogenous production rate and is not tied to any dose.

### kout_t50 (**canonical half-time of a declining turnover loss rate**)
- **Type:** bare-pk
- **Role:** Time at which a first-order loss rate `kout` that declines over time has fallen to
  half of its initial value. Log form `lkout_t50`. Units are the model's time unit. In the
  founding model the decline is hyperbolic to zero,
  `kelim <- kout * (1 - t / (kout_t50 + t))`, i.e. a `t / (t50 + t)` change with an implicit
  maximum of a full decline and no Hill exponent.
- **Source aliases:**
  - `T50` -- Rohleff 2025 Equation 15 and Table S3 (the waning of postnatal weight loss).
- **Example models:** `Rohleff_2025_neonatalWeight.R` (founding example; 1.18 days).
- **Notes:** Member of the sigmoidal-in-time `<param>_t50` family ([[cl_t50]], [[ec50_t50]]).
  A model that estimates a partial decline would add a `kout_time_max` beside it.

### ec50_time_hill (**canonical Hill coefficient of a sigmoidal-in-time EC50 change**)
- **Type:** paper-named-param
- **Role:** Sigmoid steepness exponent of the same time-varying EC50 form. Log form
  `lec50_time_hill`.
- **Source aliases:**
  - `g` / `gamma` -- used in `Zhang_2016_burosumab.R` (Zhang 2016 Table 3, glossed "Hill
    coefficient"; it is the exponent on TIME in equation 10, not on concentration).
- **Example models:** `Zhang_2016_burosumab.R`.
- **Notes:** Distinct from [[hill]], which is the sigmoidicity exponent on CONCENTRATION in a
  sigmoid Emax / Imax term. A model may carry both. Sibling of [[cl_time_hill]].

### q_time_max (**canonical maximum relative increase of a sigmoidal-in-time intercompartmental or transit clearance change**)
- **Type:** paper-named-param
- **Role:** Maximum relative change in an intercompartmental / transit clearance [[lq]] approached as `t >> q_t50`, in the form `q_i(t) = q * (1 + q_time_max * t^q_time_hill / (q_t50^q_time_hill + t^q_time_hill))`. Unitless and carried bare (the source estimated it directly). Read the model body: like [[ec50_time_max]] and unlike the clearance family, the founding model applies it as a linear fraction, not on the log scale.
- **Source aliases:**
  - `Emax` -- Dam 2024 Supplementary 2, Eq. 1 and Table S1 ('Maximum relative time-dependent increase in Qtr').
- **Example models:** `Dam_2024_pegasparaginase.R` (founding example; 58.1, active only in the `MIX_INCREASING_CLEARANCE = 1` class).
- **Notes:** Member of the sigmoidal-in-time `<param>_time_max` / `<param>_t50` / `<param>_time_hill` family ([[cl_time_max]], [[ec50_time_max]]), on the transit clearance of a de-PEGylation chain instead of the elimination clearance. Ratified with [[q_t50]] and [[q_time_hill]] by the maintainers 2026-12-10 (sidecar oasweep_PMC10997509 q2, option A) over reusing the `cl_time_*` names: the term multiplies Qtr, not the elimination clearance.

### q_t50 (**canonical half-time of a sigmoidal-in-time intercompartmental or transit clearance change**)
- **Type:** bare-pk
- **Role:** Time at which half of [[q_time_max]] has been reached. Log form `lq_t50`, with IIV `etalq_t50`. Units are the model's time unit.
- **Source aliases:**
  - `T50` -- Dam 2024 Supplementary 2, Eq. 1 and Table S1 (time since the first peg-asparaginase dose).
- **Example models:** `Dam_2024_pegasparaginase.R` (founding example; 49.6 days, IIV 72.5% CV).
- **Notes:** Named without a `time` infix because `t50` already denotes a time, matching [[cl_t50]] and [[ec50_t50]]. Ratified 2026-12-10 with [[q_time_max]].

### q_time_hill (**canonical Hill coefficient of a sigmoidal-in-time intercompartmental or transit clearance change**)
- **Type:** paper-named-param
- **Role:** Sigmoid steepness exponent on TIME in the [[q_time_max]] form. Carried bare when the source estimated it directly; exponential IIV is written `q_time_hill_i <- q_time_hill * exp(etaq_time_hill)`, as for [[cl_time_hill]].
- **Source aliases:**
  - `HILL` -- Dam 2024 Supplementary 2, Eq. 1 and Table S1 ('Sigmoidicity factor for time-dependent increase in Qtr').
- **Example models:** `Dam_2024_pegasparaginase.R` (founding example; 13.1, IIV 119.9% CV).
- **Notes:** Distinct from [[hill]] (exponent on concentration). Sibling of [[cl_time_hill]] and [[ec50_time_hill]]. Ratified 2026-12-10 with [[q_time_max]].

### lki50 (**canonical log-transformed half-maximal upstream-biomarker level driving a downstream effect rate**)
- **Type:** paper-named-param
- **Role:** Log-transformed half-maximal point of a sigmoid whose DRIVER is an upstream biomarker response rather than a drug concentration, entering a downstream effect-RATE expression: `rate = rmax * I^hill / (ki50^hill + I^hill)`, where `I` is the biomarker response on its own axis (percent inhibition of a phosphoprotein, percent receptor occupancy, fold-change of a transcript). Carries the units of that biomarker axis, NOT concentration units. Inside `model` the bare name is `ki50`.
- **Source aliases:**
  - `KI50` -- Moein 2024 notation ("I where Ks is 50% of Kmax", Tables 3 and 4); constrained to (1, 100) in both NONMEM control streams because the driver is a percentage.
- **Example models:** `Moein_2024_apitolisib_mouse.R` (founding example; `ki50 = 67.2` %pAkt inhibition for the 786-O xenograft tumour-shrinkage sigmoid), `Moein_2024_apitolisib_human.R` (`ki50 = 58.0` %pAkt inhibition for the phase 1 RECIST sum-of-longest-diameters fit). Also `Kosinsky_2022_camostat_invitro.R` / `Kosinsky_2022_camostat_pkpd.R` (`ki50 = 0.047` relative TMPRSS2 activity at half-maximal SARS-CoV-2 viral entry; the driver axis is enzyme activity, not a concentration).
- **Notes:** Distinct from `lec50` / `lic50`, which are DRUG CONCENTRATIONS producing half-maximal effect -- a model can carry both at once, as the Moein files do (`ic50` on the drug-to-pAkt step, `ki50` on the pAkt-to-tumour step of the same cascade). Distinct also from `kc50` as used for a trimer CONCENTRATION at half-maximum kill rate: `ki50` is deliberately axis-agnostic and is the name to reach for when the sigmoid's x-axis is a biomarker readout. Pairs with `kmax` (the maximum of the driven rate) and `hill` (the sigmoidicity factor). A downstream user must read the axis units off `label()` / `compartmentData`, since they are model-specific by construction.

### ki50 (**canonical bare half-maximal upstream-biomarker level driving a downstream effect rate**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `lki50`; the half-maximal biomarker-response level on the linear scale, for use inside `model`.
- **Source aliases:**
  - `KI50` -- Moein 2024 notation.
- **Example models:** `Moein_2024_apitolisib_mouse.R`, `Moein_2024_apitolisib_human.R`. Also `Kosinsky_2022_camostat_invitro.R` / `Kosinsky_2022_camostat_pkpd.R` (bare `ksp`).

### lreg_qm (**canonical log-transformed once-monthly regimen EC50 multiplier**)
- **Type:** paper-named-param
- **Role:** Log-transformed multiplicative modifier applied to EC50 when a static Emax-on-AUC exposure-response model parameterised on an integrated-window AUC predictor (rather than an instantaneous concentration) needs to distinguish between dosing regimens whose AUCs encode different time-course profiles. Paired with the binary covariate `REGI_QM`: applied as `ec50_eff = ec50 * reg_qm^REGI_QM`, i.e., `ec50_eff = ec50` for Q2W (REGI_QM = 0) and `ec50_eff = ec50 * exp(lreg_qm)` for QM (REGI_QM = 1). Captures the "lack of kinetics" gap in static Emax-on-AUC models where two regimens that produce similar window-AUC values can still produce different effects because of differences in target-saturation time courses. Inside `model` the bare name is `reg_qm`.
- **Source aliases:**
  - `REG` -- Kuchimanchi 2018 notation for the linear-scale multiplier (paper estimate 2.30, RSE 10.3%); the linear-scale form maps to `exp(lreg_qm)`.
- **Example models:** `Kuchimanchi_2018_evolocumab_ldlc.R` (founding example; evolocumab exposure-response Emax on LDL-C with `reg_qm = 2.30` distinguishing 420 mg SC QM from 140 mg SC Q2W regimens).
- **Notes:** Paired with the canonical covariate `REGI_QM`. Use only in static Emax-on-AUC exposure-response models that explicitly need a regimen-specific EC50; dynamic ODE-based PD models that resolve the concentration time course naturally do not need this parameter. Distinct from `lec50` (the half-maximal-effect concentration itself, with which `lreg_qm` is multiplicatively composed).

### reg_qm (**canonical bare once-monthly regimen EC50 multiplier**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `lreg_qm`; the linear-scale multiplicative modifier on EC50 for once-monthly dosing regimens in static Emax-on-AUC exposure-response models. Applied as `ec50_eff = ec50 * reg_qm^REGI_QM` so that `reg_qm` acts as the EC50 multiplier when `REGI_QM = 1` and the EC50 is unchanged when `REGI_QM = 0`.
- **Source aliases:**
  - `REG` -- Kuchimanchi 2018 notation.
- **Example models:** `Kuchimanchi_2018_evolocumab_ldlc.R`.

### le0 (**canonical log-transformed PD baseline parameter**)
- **Type:** paper-named-param
- **Role:** Log-transformed baseline (drug-free) value of a PD response, e.g., baseline T4/T1 twitch ratio in neuromuscular blockade PK-PD models (`E0 = exp(le0)`). Distinct from `lrbase`, which is the log-transformed steady-state baseline for indirect-response / turnover models with explicit `kin` / `kout`. Use `le0` when the source paper reports a non-turnover PD baseline (a typical T4/T1 ratio, a typical pre-treatment biomarker level) that enters the sigmoid Emax expression as an additive baseline plus the maximum-effect-bounded modulation. Inside `model` the bare name is `e0`.
- **Source aliases:**
  - `lE0`, `lTOF0` -- equivalent paper notation.
- **Example models:** `Guan_2020_oxitriptan.R` (`le0 = log(88.6)` ng/mL, the serum-cortisol level of a non-turnover algebraic circadian baseline, with IIV and inter-occasion variability `etaiov_le0_<occ>`), `Kleijn_2011_sugammadex_rocuronium.R` (`le0 = log(104)` for typical baseline T4/T1 x 100; Emax of the sigmoid is forced equal to E0 so the per-subject baseline shape of the readout is preserved).
- **Notes:** Distinct from `lrbase` (turnover-state steady-state baseline). When `Emax = E0` is forced in the sigmoid (the standard NMB parameterisation), the readout decreases monotonically from `E0` toward 0 as the effect-compartment concentration rises.

### e0 (**canonical bare PD baseline parameter**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `le0`; the baseline (drug-free) PD response value used inside `model`.
- **Source aliases:**
  - `beta0`, `Intercept` -- the intercept of a binary logistic exposure-response regression `logit(p) = beta0 + beta1 * x`. The intercept IS the baseline (zero-exposure) response on the logit scale, so it takes the registered `logit` transform prefix: `logite0`. When one paper fits several parallel univariate regressions of the same endpoint against different exposure predictors, suffix by endpoint and predictor -- `logite0_<endpoint>_<predictor>` -- in the same way multi-output residual SDs are suffixed by output. The matching slope is a normal `e_<predictor>_<endpoint>` covariate-effect parameter. Used in `Assmus_2025_benznidazole_mouse.R` (`logite0_cure_auc` / `e_auc_cure` and `logite0_cure_tmic` / `e_tmic_cure`, Assmus 2025 Table 4).
  - `beta_0` -- the lowest cumulative threshold of a proportional-odds ordered-categorical model, `logit P(Y <= 0)` without drug, is likewise `logite0`; the higher thresholds are the increments `logitstep1`, `logitstep2`, ... (see that entry). Used in the four `Tran_2026_pioglitazone_*_mbma.R` histology models.
- **Example models:** `Kleijn_2011_sugammadex_rocuronium.R`, `Assmus_2025_benznidazole_mouse.R`, `Tran_2026_pioglitazone_steatosis_mbma.R`.

### lfcirc (**canonical log-transformed fitted frequency of a circadian baseline oscillation**)
- **Type:** paper-named-param
- **Role:** Log of the FITTED frequency, in cycles per day, of a cosine oscillation describing the drug-free baseline of a PD endpoint: `baseline = e0 + amp * cos(2 * pi * fcirc / 24 * tday)` with `tday` the clock time within the day in hours. Inside `model` the bare name is `fcirc`. Use it only when the source paper ESTIMATES the frequency (or, equivalently, the period) rather than fixing the rhythm at 24 h -- the overwhelmingly common case, in which the 24 h period is a structural constant written directly into `model()` as `2 * pi / 24`, needs no parameter at all.
- **Source aliases:**
  - `f` -- Mukherjee 2018 Table 3 notation, "circadian frequency", in 1/day.
  - `om` -- the same quantity as an ANGULAR frequency in 1/h in Mukherjee 2018 supplementary Figure S2; convert with `om = 2 * pi * fcirc / 24`.
- **Example models:** `Mukherjee_2018_amlodipine.R` (founding example; `fcirc = 1.76` cycles/day for the systolic-blood-pressure baseline of Donnelly 1993, i.e. a period of about 13.6 h rather than 24 h).
- **Notes:** Third member of the absolute-amplitude circadian family alongside `lamp` (amplitude in the state's own units) and `ltacro` (acrophase / peak clock time); a given model normally carries `lamp` plus EITHER an acrophase or, as here, a frequency, not all three. Distinct from `cl_circ_famp_day` / `cl_circ_famp_night`, which are dimensionless FRACTIONAL amplitudes on a clearance whose phase is fixed by a day / night window split. Distinct also from any elimination or turnover rate constant: the units are cycles per day, not 1/time in the rate-constant sense, which is why the name carries `f` rather than `k`. Registered during the Mukherjee 2018 amlodipine extraction; the name was put to the maintainers for ratification with that extraction.

### fcirc (**canonical bare fitted frequency of a circadian baseline oscillation**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `lfcirc`; the frequency in cycles per day used inside `model` as `cos(2 * pi * fcirc / 24 * tday)`.
- **Source aliases:**
  - `f` -- Mukherjee 2018 Table 3 notation.
- **Example models:** `Mukherjee_2018_amlodipine.R`.

### e0_glucose_fourier_cos1, e0_glucose_fourier_sin1, e0_glucose_fourier_cos2, e0_glucose_fourier_sin2 (**canonical Fourier-series coefficients of a biorhythmic glucose PD baseline**)
- **Type:** paper-named-param
- **Role:** Signed coefficients of a truncated Fourier series that describes the drug-free time course of a glucose PD baseline: `e0(t) = a0 + cos1 * cos(2*pi*t/P) + sin1 * sin(2*pi*t/P) + cos2 * cos(4*pi*t/P) + sin2 * sin(4*pi*t/P)`, with `P` the period `e0_glucose_fourier_period` and the constant term `a0` carried by the canonical `le0` / `e0`. The `cos<k>` / `sin<k>` token names the basis function the coefficient multiplies and `k` the harmonic, so a higher-order series continues as `e0_glucose_fourier_cos3`, `e0_glucose_fourier_sin3`, ... without a new entry. Units are those of the baseline (mmol/L for glucose). The coefficients are on the bare linear scale, never log-transformed, because they take either sign; their between-subject variability is additive (`etae0_glucose_fourier_cos1`, ...), for the same reason the register records for `iplac`.
- **Source aliases:**
  - `A1`, `B1`, `A2`, `B2` -- Rambiritch 2016 Equation 4 and Table 3 notation, with `A` the cosine and `B` the sine coefficients.
- **Example models:** `Rambiritch_2016_glibenclamide_dose_glucoseprofile.R` (founding example; A1 = 0.95, B1 = 1.45, A2 = -1.95, B2 = 2.63 mmol/L for the breakfast-and-lunch glucose profile over an 8-hour sampling day), `Rambiritch_2016_glibenclamide_cpss_glucoseprofile.R`.
- **Notes:** The method is the Fourier-analysis algorithm for biorhythmic baselines of Krzyzanski, Chakraborty and Jusko (Chronobiol Int 2000;17:77-93). Distinct from the cosinor-shaped circadian families `lamp` / `ltacro` / `lfcirc` (one harmonic, a positive amplitude plus an acrophase or frequency) and `cl_circ_famp_day` / `cl_circ_famp_night` (fractional amplitude with a fixed day / night phase): a two-harmonic series can be rewritten in amplitude / phase form, but an additive random effect on each signed coefficient -- in Rambiritch 2016 one variance shared by all four -- does not map onto a multiplicative amplitude and a phase, so rewriting would change the random-effects model. The stem names both the baseline parameter the series modulates (`e0`) and the analyte (`glucose`); a Fourier baseline on another endpoint takes the same shape with its own analyte token (e.g. `e0_cortisol_fourier_cos1`). Ratified by the maintainers on 2026-09-21 with the Rambiritch 2016 glibenclamide PK/PD extraction.

### e0_glucose_fourier_period (**canonical period of a Fourier-series glucose PD baseline**)
- **Type:** paper-named-param
- **Role:** Period `P`, in hours, of the truncated Fourier series whose coefficients are `e0_glucose_fourier_cos<k>` / `e0_glucose_fourier_sin<k>`; harmonic `k` has angular frequency `2*pi*k/P`. In Krzyzanski-style Fourier baselines the period is set to the observation window rather than estimated, so it is normally encoded `fixed()`.
- **Source aliases:**
  - `Period` -- Rambiritch 2016 Equation 4 ("Period was 8 hours, ie, the time during which glucose concentrations were measured").
- **Example models:** `Rambiritch_2016_glibenclamide_dose_glucoseprofile.R` (founding example; `fixed(8)` h), `Rambiritch_2016_glibenclamide_cpss_glucoseprofile.R`.
- **Notes:** A structural constant, not an estimated parameter, but kept in `ini()` so the series' period is visible and can be changed without editing `model()`. Distinct from `lfcirc` / `fcirc`, a fitted frequency in cycles per day of a single-harmonic cosinor baseline. Ratified by the maintainers on 2026-09-21 alongside the coefficient entry above.

### e0_cortisol, e0_cortisol_fourier_cos1, e0_cortisol_fourier_sin1, e0_cortisol_fourier_cos2, e0_cortisol_fourier_sin2, e0_cortisol_fourier_period (**canonical Fourier-series coefficients of a circadian cortisol baseline**)
- **Type:** paper-named-param
- **Role:** Constant term (`e0_cortisol`), signed harmonic coefficients and period (h) of a two-harmonic Fourier series `f(t) = e0_cortisol + cos1 * cos(2*pi*t/P) + sin1 * sin(2*pi*t/P) + cos2 * cos(4*pi*t/P) + sin2 * sin(4*pi*t/P)` describing the circadian shape of endogenous cortisol, with `t` the clock time. Same construction as `e0_glucose_fourier_cos1` and siblings, with the analyte token `cortisol`. In the founding model the series is turned into a production rate by the Krzyzanski relation `r(t) = kout * f(t) + df/dt`, using the turnover constant `kout`.
- **Source aliases:**
  - `A0`, `A1`, `B1`, `A2`, `B2` -- Jaber 2021 supplementary control stream ('Fourier coefficient' block; `A` cosine, `B` sine); `KELA` is `kout`.
- **Example models:** `Jaber_2021_hydrocortisone.R` (founding example; all fixed: A0 = 1.311, A1 = 0.35, B1 = 0.2445, A2 = 0.004036, B2 = -0.04736, period 24 h, `kout` = 0.2467 1/h, scaled per subject by the production scale `kin`).
- **Notes:** The constant term is carried by `e0_cortisol` (bare, fixed) rather than a log-scale `le0` because the source fixes it as a plain constant. Ratified with the Jaber 2021 hydrocortisone extraction as the analyte member the `e0_glucose_fourier_cos1` entry anticipates.

### kdes (**canonical desensitisation rate**)
- **Type:** paper-named-param
- **Role:** Receptor / target desensitisation rate constant (1 / time).
- **Source aliases:** none.
- **Example models:** receptor-desensitisation PD models.

### kdecay (**canonical decay rate**)
- **Type:** paper-named-param
- **Role:** First-order decay rate constant for a paper-mechanistic state.
- **Source aliases:** none.
- **Example models:** paper-mechanistic decay PD models.

### kdec (**canonical ADC deconjugation rate**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which a single cytotoxic payload molecule detaches from an antibody-drug conjugate in circulation. Deconjugation is one of the two major ADC catabolism routes alongside proteolytic degradation, and it is the route that distinguishes the conjugate's disposition from the antibody's: it destroys conjugated drug without destroying antibody, so it appears as an extra loss term on the conjugate's central compartment and nowhere in the total-antibody equations. Log-transform prefix `lkdec`, IIV partner `etalkdec`. A per-DAR-species chain takes the numbered form `lkdec1` ... `lkdec8`, and a model estimating a separate rate per molecule takes a stratum suffix (`lkdec_pina` / `lkdec_pola`).
- **Source aliases:**
  - `KDEC`, `kdec` -- Lu 2016 supplement S1 `$PK` and Figure 2 legend; Pouzin 2022 Table 4.
- **Example models:** `Lu_2016_pinatuzumab_polatuzumab.R` (one rate per ADC, 0.00855 and 0.00647 /h, under the paper's assumption that the per-molecule deconjugation rate is independent of the conjugate's DAR); `Pouzin_2022_tusamitamab.R` (`lkdec1` ... `lkdec8`, the DAR-resolved chain, with `kdec7` and `kdec8` constrained to `kdec6`).
- **Notes:** Deliberately distinct from `kdecay` (a generic first-order decay of a paper-mechanistic state) and from `krel` (release of drug from a complex or depot reservoir, e.g. the `KREL` that generates free SN-38 in `Sathe_2024_sacituzumab.R`). The boundary is what the rate does to the *antibody*: `krel` liberates payload in a model that tracks the released species as its own analyte, whereas `kdec` names the loss term seen from the conjugate's side in a model whose other analyte is total antibody. A model carrying both a conjugate and a released-payload compartment may need both names. Not a clearance: `kdec` carries 1/time, so the corresponding contribution to the conjugate's effective clearance is `kdec * vc`.
- **Further example:** `Rathi_2021_belantamab.R` (0.059 /day; here the deconjugated ADC feeds an explicit naked-antibody state, `central_dar0`, and total antibody is ADC plus naked antibody).

### kdar (**canonical decline rate of an empirical time-varying drug-to-antibody ratio**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) of the empirical ADC drug-to-antibody ratio `dar <- mdar * exp(-kdar * tad())`, which resets to the drug-product value `mdar` at every dose and declines with the time after the most recent dose. The ratio scales the payload released per unit of ADC eliminated, so the payload input is `kel * central * dar`. Log-transform prefix `lkdar`; IIV partner `etalkdar`.
- **Source aliases:**
  - `beta` -- Gibiansky 2022 Table 2 theta12, in the floored form `dar <- 1 + dar0 * exp(-kdar * tad)`; `Gibiansky_2022_tisotumab.R`, renamed from `lbeta` (the terminal-phase hybrid rate constant) 2026-12-01.
  - `RATE-DAR`, `RATE`, `BETA` -- Rathi 2021 Table S4 ('rate change in drug antibody ratio over time since most recent dose'), Results equation and cys-mcMMAF control stream (`DARF = DAR0*EXP(-BETA*TAD)`).
- **Example models:** `Rathi_2021_belantamab.R` (0.067 /day, a DAR half-life of 10.3 days after each dose).
- **Notes:** Not `kdec`. In the same Rathi 2021 model `kdec` (0.059 /day) is the loss of ADC to naked antibody, a flux out of a circulating pool, whereas `kdar` is the decay constant of a multiplier on the payload input that resets at each dose and does not move mass between states. Use `kdec` when the model tracks per-molecule deconjugation as a transfer between states, and `kdar` when the model collapses the DAR distribution into one empirical, dose-reset ratio.

### mdar (**canonical drug-product mean drug-to-antibody ratio**)
- **Type:** paper-named-param
- **Role:** Mean number of payload molecules per antibody in the administered ADC drug product (unitless). Scales the conjugated-payload amount at dosing, or the payload released per unit of ADC eliminated. In a time-varying DAR model it is the value the ratio resets to at each dose (see [[kdar]]). Carried on the linear scale; usually `fixed()` because it is a measured product attribute rather than an estimate.
- **Source aliases:**
  - `DAR0`, `DAR` -- Rathi 2021 cys-mcMMAF control stream (`DAR0=DAR`, read from a dataset column; no value printed).
  - `mDAR` -- Lu 2016 Figure 2 legend (3.585, hydrophobic interaction chromatography).
- **Example models:** `Rathi_2021_belantamab.R` (`mdar <- fixed(3.93)`, back-solved from the paper's typical-patient cys-mcMMAF Cavg because the product DAR is not printed); `Lu_2016_pinatuzumab_polatuzumab.R` (3.585 as a `model()` constant applied through `f(central)`).
- **Notes:** Floored DAR: `Gibiansky_2022_tisotumab.R` writes `dar <- 1 + dar0 * exp(-kdar * tad)` with `dar0 <- fixed(3)`, the EXCESS of DAR over a floor of 1 (drug-product DAR 4). `dar0` is kept as a paper-named parameter (operator ruling 2026-12-02, sidecar maint-mab-canonical-renames q4 option B); it is not `mdar`, which would be 4. Its `mwratio` (MMAE/ADC molecular-weight ratio x 1000, an output unit factor) is likewise paper-named.

### lkdec_wscale, lkdec_wshape, kdec_wamp (**canonical Weibull dependence of the per-payload ADC deconjugation rate on DAR**)
- **Type:** paper-named-param
- **Role:** The three parameters of a Weibull density that sets the per-payload deconjugation rate constant [[kdec]] of each DAR species as a smooth function of its drug load, instead of estimating `kdec1` ... `kdec8` separately: `kdecn = kdec_wamp * (kdec_wshape / kdec_wscale) * (x / kdec_wscale)^(kdec_wshape - 1) * exp(-(x / kdec_wscale)^kdec_wshape)` with `x = 8 - n`. `kdec_wscale` (lambda, unitless) is the scale on the DAR axis, `kdec_wshape` (kappa, unitless) the shape, both estimated and carried on the log scale; `kdec_wamp` (K, 1 / time) is the amplitude, carried bare because the source fixes it. The derived per-species rates keep the registered numbered `kdec<n>` form.
- **Source aliases:**
  - `lambda`, `kappa`, `K` -- Lu 2015 Eq. 11 and Table I ('Weibull scale parameter', 'Weibull shape parameter'; 'K is fixed to 1 h-1').
- **Example models:** `Lu_2015_dcds5017a_cyno.R` (lambda 1.51, kappa 1.10, K fixed at 1 /h; the per-species rate falls from 8 * kdec8 = 3.52 /h for DAR8 to near zero for DAR1).
- **Notes:** Not the `lwlambda_<stratum>` / `lwgamma_<stratum>` Weibull family, whose lambda multiplies *time* in a time-course decline; here the Weibull argument is the number of payloads already lost (`8 - n`), so lambda is a DAR-axis scale with no time units. The `kdec_` prefix ties the three to the deconjugation rate they generate. Ratified by the maintainers 2026-11-25.

### fdar0 ... fdar8 (**canonical fraction of an ADC dose present as each DAR species**)
- **Type:** paper-named-param
- **Role:** Fraction (unitless, 0-1) of the administered antibody-drug-conjugate amount that is present as the DAR`n` species in the dosing solution, usually measured by hydrophobic interaction chromatography. A DAR-resolved model doses the total antibody amount into every `dar<n>_central` and splits it with `f(dar<n>_central) <- fdar<n>`, so the members of one model sum to 1. Carried bare on the linear scale and normally `fixed()`, because the composition is a measured product attribute; a species absent from the product is `fixed(0)` rather than omitted, so the batch composition can be changed through `ini()`.
- **Source aliases:**
  - `DAR = n, x%` -- Lu 2015 Methods 'Model Development' (HIC composition of the dosing solution, 'data on file').
  - `F_DARn` -- Pouzin 2022 Table 4.
- **Example models:** `Lu_2015_dcds5017a_cyno.R` (`fdar0` ... `fdar8` = 0.05235, 0.0061, 0.3051, 0, 0.4835, 0, 0.12755, 0, 0.02545). `Pouzin_2022_tusamitamab.R` carries the same quantity as bare `fdar1` ... `fdar8` derived in `model()` from fixed log ratios `lfrdar<n>` = log(F_DARn / F_DAR8), the form needed when the fractions carry IIV that must keep them summing to 1.
- **Notes:** Distinct from [[mdar]], the drug product's *mean* payload load (`sum(n * fdar<n>)`), which a model that does not resolve DAR species uses in place of the full distribution. Ratified by the maintainers 2026-11-25.

### krel (**canonical release rate**)
- **Type:** paper-named-param
- **Role:** Release / liberation rate constant (e.g., drug release from a complex or depot reservoir).
- **Source aliases:** none.
- **Example models:** complex-release PD models.

### kss (**canonical steady-state dissociation parameter**)
- **Type:** paper-named-param
- **Role:** Steady-state binding parameter in quasi-steady-state TMDD approximations (concentration).
- **Source aliases:** none.
- **Example models:** QSS-TMDD popPK extractions.

### kint (**canonical internalisation rate**)
- **Type:** paper-named-param
- **Role:** First-order internalisation rate constant for receptor-mediated endocytosis of a drug-target complex (1 / time).
- **Source aliases:** none.
- **Example models:** TMDD models with explicit complex internalisation.

### kphag (**canonical phagocytic uptake rate**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for phagocytic uptake of a target species by host phagocytes (1 / time). Covers both shapes the library has met so far. (a) **Threshold-gated elimination**: phagocytic clearance of antibody-coated target cells (platelets, RBCs, etc.) in TMDD models where uptake is gated by a receptor-occupancy threshold -- `kphag` acts on both the free-target and the drug-target-complex states while receptor occupancy exceeds the paper-fixed `thres` (percent), and is switched off below it. (b) **Ungated transfer**: always-on phagocytosis of bacteria by granulocytes in semi-mechanistic infection PKPD models, where the rate moves bacteria from the extracellular states into a still-counted phagocytosed compartment rather than eliminating them, and a separate digestion rate empties that compartment. Distinct from the constitutive `kdeg` (baseline turnover of a synthesis/degradation pool) and from `kint` (receptor-mediated complex internalisation). The log-transformed `lkphag` form is used in `ini()` when the rate is estimated directly.
- **Source aliases:**
  - `KPH` -- Moc Willeford 2024 NONMEM abbreviation (supplement differential equations).
  - `kphagocytosis` -- Moc Willeford 2024 Table 1 / 2 typeset name.
  - `k_phag` -- Saporta 2026 Figure 2 and equations 1-3 typeset name.
- **Example models:** `MocWilleford_2024_rlyb212.R` (RLYB212 anti-HPA-1a IgG1 with threshold-gated phagocytic elimination of HPA-1a-positive platelets; founding example of shape (a), `lkphag` estimated directly in `ini()`), `Saporta_2026_meropenem.R` (founding example of shape (b): ungated granulocyte phagocytosis of *Klebsiella pneumoniae* into a `bact_phagocytosed` state in a mouse lung infection model).
- **Notes:** Paired with the canonical `thres` receptor-occupancy threshold **in shape (a) only** -- the threshold gate is a Moc Willeford-specific feature of that model, not part of this canonical's definition. Broadened from "threshold-gated phagocytic elimination rate" to cover ungated phagocytic uptake on 2026-09-01 (maintainers' ruling, PMC13041408); the previous Notes directed the ungated case to `kdeg`, which is wrong whenever the uptake is a transfer into a counted compartment rather than a degradation. A paper may parameterize `kphag` indirectly: `Saporta_2026_meropenem.R` carries it as a sum of additive immune-state increments (`irNeu`, `irInt`, `irCom` -- the paper's `IR_neu` / `IR_int` / `IR_com`) selected by the `IMMUNE_STATE` covariate, and derives `kphag` inside `model()`. When a paper reports a separate phagosomal digestion rate that it constrains to equal `kphag`, write it as the derived local `kdig <- kphag` inside `model()` rather than registering a canonical for a parameter that was never independently estimated (same ruling).

### thres (**canonical receptor-occupancy threshold**)
- **Type:** paper-named-param
- **Role:** Threshold value of receptor occupancy (typically expressed as a percent) above which a threshold-gated elimination pathway (e.g., `kphag`) is switched on. Below the threshold, the gated pathway contributes zero to the target elimination rate; above the threshold, it contributes its full rate constant. Used in TMDD models where receptor engagement must exceed a minimum coating fraction before macrophage / RES-mediated phagocytic clearance is triggered.
- **Source aliases:**
  - `THRES` -- Moc Willeford 2024 NONMEM / typeset name.
- **Example models:** `MocWilleford_2024_rlyb212.R` (THRES = 10 percent fixed, describing the minimum receptor coating required to drive phagocytic clearance of HPA-1a-positive platelets; founding example).
- **Notes:** Usually held fixed at a value inferred from the paper's model-development results (Moc Willeford 2024: estimation ranged 3-22 percent when co-estimated with other parameters, so THRES was fixed at 10 percent). Distinct from a generic sigmoidal `hill` or `ec50` because the pathway is a hard switch rather than a smooth curve. When expressed as a percent, `thres` is compared to a percent receptor occupancy `ro = 100 * complex / (target + complex)`; when expressed as a fraction, `thres` is compared to the corresponding unitless ratio. `thres` is deliberately scoped to a receptor-occupancy threshold and is NOT the canonical for a threshold expressed as a drug *concentration* -- see the sibling `cthres` for that. Widening `thres` to "the threshold of whatever quantity gates a hard switch, in that quantity's own units" was considered and rejected when `cthres` was ratified, because it would make one canonical span two different physical dimensions (percent versus ng/mL) and force a reader to open the model to learn which one a given `thres` carries.

### cthres (**canonical gating threshold concentration**)
- **Type:** paper-named-param
- **Role:** Threshold *drug concentration* above which a gated downstream pharmacodynamic input accrues, in the model's concentration units. Below the threshold the gated term contributes exactly zero; at or above it, the gated term is the excess over the threshold. The canonical hard-switch form is `cact = max(Cc - cthres, 0)`, and the gated quantity `cact` then drives the downstream state (an effect compartment, a turnover input, or a hazard). Inside `model` the bare name is `cthres`; the log-transformed `lcthres` form is used in `ini`, since the threshold is strictly positive. Use `cthres` whenever a paper estimates a concentration below which the drug is modelled as having no pharmacodynamic effect at all.
- **Source aliases:**
  - `x`, `x_pop` -- Sun 2025 notation (Equation 1 and Table 2; the paper writes the gate as `f(x)`, so the threshold itself carries the bare symbol `x`).
- **Example models:** `Sun_2025_paclitaxel.R` (`lcthres = log(1735.75)` for the paclitaxel plasma concentration above which chemotherapy-induced peripheral neuropathy accrues; the gated excess drives a pure-integrator effect compartment feeding a CIPN8 turnover pool; founding example). `Eigenmann_2017_erlotinib_gefitinib_mouse.R` (`lcthres = fixed(log(7152))` ug/L, the total plasma erlotinib concentration equivalent to a 1 uM in-vitro killing threshold at fu 0.055; Eigenmann 2017 Equations 17-18. A variant of the gate: above the threshold the term is the FULL concentration, `drugSlope_resistant * Cc`, not the excess over `cthres`, and the threshold is fixed from in-vitro data rather than estimated.)
- **Notes:** The leading `c` marks that the gated quantity is a concentration, distinguishing it from the occupancy-scoped `thres` (a percent or fraction), with which it is otherwise a direct sibling; both are hard switches. Distinct from `mic` on provenance rather than form: `mic` is a *measured* susceptibility property of a pathogen isolate and is normally held `fixed`, whereas `cthres` is an *estimated* patient-level PD parameter reported with a standard error (Sun 2025: SE 1.84, RSE 0.106%). Distinct from `ec50` / `lec50` on functional form: `ec50` parameterises a smooth saturable curve in which effect accrues at every non-zero concentration, whereas `cthres` gates a discontinuous switch that contributes exactly nothing below the threshold. Do not substitute `lec50` for a hard-switch threshold; doing so misrepresents the published structure. A model whose gate is applied to an effect-site rather than a central concentration still uses `cthres` -- the canonical names the threshold, not the compartment it is compared against.

### qp (**canonical target inter-compartmental clearance**)
- **Type:** paper-named-param
- **Role:** Inter-compartmental clearance between the central and peripheral compartments of a target species (platelet, receptor, or other cell population tracked as an ODE state alongside the drug in a TMDD model). Units L / time. Distinct from the canonical drug `lq` / `q` because the two flows are semantically different: `q` moves drug between drug compartments, `qp` moves target between target compartments. Used when the source paper carries a peripheral distribution for the target species with its own inter-compartmental clearance parameter.
- **Source aliases:**
  - `QP` -- Moc Willeford 2024 Table 1 / 2 / supplement notation.
  - `PSL` -- Chakraborty 2012 Table IV, free IL-1beta permeability-surface-area product (L/day); `Chakraborty_2012_canakinumab.R`, renamed from `lpsl` 2026-12-01.
- **Example models:** `MocWilleford_2024_rlyb212.R` (QP = 2.45 L/h: platelet inter-compartmental clearance between the shared central compartment (V1) and the target peripheral compartment (V3); founding example).
- **Notes:** Encoded via `lqp` in `ini` and `qp` in `model`; scales allometrically with body weight at exponent 0.75 in the Moc Willeford 2024 simulation.

### vp_target (**canonical target peripheral volume**)
- **Type:** paper-named-param
- **Role:** Peripheral volume of distribution for a target species tracked as an ODE state alongside the drug in a TMDD model (units L). Distinct from the drug's canonical `lvp` / `vp` because the drug and the target may have physically different peripheral distribution volumes even when they share a central compartment. Paired with `qp` as the corresponding target inter-compartmental clearance.
- **Source aliases:**
  - `V3` -- Moc Willeford 2024 Table 1 / 2 / supplement notation for the target peripheral volume (the paper's V1 is the shared central, V2 is the drug peripheral, V3 is the target peripheral).
- **Example models:** `MocWilleford_2024_rlyb212.R` (V3 = 0.523 L: peripheral platelet distribution volume, paired with target central sharing V1; founding example).
- **Notes:** Encoded via `lvp_target` in `ini` and `vp_target` in `model`. Do not conflate with the drug's `lvp2` (second peripheral volume of a 3-compartment drug model); those are drug compartments, `vp_target` is a target compartment.

### kbm (**canonical biliary-metabolite excretion rate**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for biliary excretion of a drug or metabolite from a plasma / central compartment into a downstream gut / bile compartment (1 / time). Used in enterohepatic-recirculation and interconversion submodels where the source paper carries biliary transport as a separate ODE flux (distinct from the drug's total clearance terms).
- **Source aliases:**
  - `k_bm` -- Hamren 2008 paper notation.
- **Example models:** `Hamren_2008_tesaglitazar.R` (kbm = 11.7 1/h: rate at which the acyl glucuronide metabolite is biliary-secreted from the metabolite plasma compartment into the gut compartment, where it then undergoes interconversion back to parent tesaglitazar; founding example), `An_2025_rosuvastatin_ezetimibe.R` (`kbm_ezetimibe` = 0.013 1/h: total ezetimibe leaving the central compartment for the gallbladder, the outbound leg whose gated return is `kehc_ezetimibe`)., `Saqr_2025_mycophenolic_acid.R` (`kbm` derived, not estimated: `kbm = FrEHC * kel_mpag / (1 - FrEHC)`, the paper's KEHC, so the estimated `logitfrehc` sets the share of MPAG leaving to bile; 75 % of the flux enters `gallbladder_mpag`, 25 % `gut_mpag`).
- **Notes:** Distinct from a generic intercompartmental clearance `lq` because biliary excretion in interconversion models is one-way (drug leaves the plasma compartment for the gut and does not return via the same route -- the return path is via a separate hydrolysis / reabsorption process parameterised by `kicv`).

### kehc (**canonical gallbladder-emptying rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which a `gallbladder` compartment discharges its contents back towards the central or absorption compartment during a post-prandial emptying window, completing an enterohepatic-circulation loop. It is the *return* leg of the pair whose *outbound* leg is `kbm`: `kbm` moves drug central -> gallbladder continuously and independently of food, `kehc` moves it back only while a meal gate is open. Encoded via `lkehc` in `ini()` (strictly positive) and `kehc` in `model()`, and always multiplied by the meal gate rather than applied unconditionally, e.g. `d/dt(gallbladder) <- kbm * central - meal * kehc * gallbladder`.
- **Source aliases:**
  - `k_GE`, `kGE` -- Keunecke 2020 notation ("GE" = gallbladder emptying).
- **Example models:** `Keunecke_2020_regorafenib_phase1.R`, `Keunecke_2020_regorafenib_phase3.R` (`kehc` = 100 1/h, fixed, so that emptying is "complete and (almost) instantaneous" over the 0.5 h window; doi:10.1111/bcp.14334; founding example), `An_2025_rosuvastatin_ezetimibe.R` (`kehc_ezetimibe` = 1.33 1/h, fixed as the reciprocal of the 0.75 h bile-release duration; the gallbladder there discharges into the GI / absorption compartment rather than into central, so the released drug must be re-absorbed at `ka` before it re-appears in plasma)., `Saqr_2025_mycophenolic_acid.R` (`kehc` = 3.71 1/h, fixed from the literature, the paper's KGG / K45; gated by a single post-dose window from `mtime1` read against `tad()`; scaled by `(WT/70)^-0.25` with the paper's other rate constants).
- **Notes:** Named `kehc` rather than `kge` because `kge` is already taken by the unrelated Stein bi-exponential growth-rate constant, and rather than a paper-numbered transfer name (`k84` in `Kim_2018_tacrolimus.R`, `k21` in `Ide_2009_pravastatin.R`) because inter-compartment numbering is not portable across papers -- the same reasoning recorded under `kbm` / `kicv`. A large fixed value paired with a short gate window is the usual parameterisation, which makes the flux a stiff, short-lived discontinuity: an event table used with such a model needs an explicit record at each gate edge or the solver will step over the window. See `tmeal1` / `dge` for the gate itself.

### tmeal1, tmeal2, tmeal3 (**canonical meal clock times gating gallbladder emptying**)
- **Type:** paper-named-param
- **Role:** Clock times, in hours since midnight, of the daily meals that trigger gallbladder emptying in an enterohepatic-circulation model. One member per meal the source paper models (`tmeal1` = breakfast, `tmeal2` = lunch, `tmeal3` = dinner); extend the numbering if a paper models more. Carried on the LINEAR scale, so a held-constant value is written `tmeal1 <- fixed(8)`. Combined with `dge` inside `model()` to build the gate that multiplies `kehc`, reading a *time of day* derived from absolute time: `tod <- t - 24 * floor(t / 24)`, then `meal <- (tod >= tmeal1) * (tod < tmeal1 + dge) +...`.
- **Source aliases:**
  - `Breakfast`, `Lunch`, `Dinner` -- Keunecke 2020 Table 1 / 2 / 3 row labels, reported as clock times (08:00, 12:00, 18:00).
- **Example models:** `Keunecke_2020_regorafenib_phase1.R`, `Keunecke_2020_regorafenib_phase3.R` (`tmeal1` / `tmeal2` / `tmeal3` = 8 / 12 / 18 h, all fixed; doi:10.1111/bcp.14334; founding example), `An_2025_rosuvastatin_ezetimibe.R` (`tmeal1` / `tmeal2` / `tmeal3` = 4 / 10 / 24 h, all fixed, read against `tad()` rather than absolute time).
- **Notes:** The **time origin is whichever one the source paper defines, and the model must say which**. Keunecke 2020 reports clock times, so its gate is built from a time of day and **any event table used with that model must take midnight as its origin**, placing doses at the intended clock time. An 2025 instead standardises its meals as 4, 10 and 24 h *after an administration*, so `An_2025_rosuvastatin_ezetimibe.R` reads the same three names against `tad()`; that form needs no midnight anchoring, and under once-daily dosing it reproduces the paper's literal `{4, 10, 24}` h indicator for a single-dose event table while recurring correctly after every dose in a multiple-dose one (`tad()` never reaches `tmeal3` = 24 h inside a 24 h interval, so the third window opens only after the final dose). Either way the requirement belongs in the model's `description` and the validation vignette. This is the distinguishing feature against `Kim_2018_tacrolimus.R`, whose `lmtime1` / `lmtime2` carry a single NONMEM-`MTIME`-style emptying window measured *post-dose* for a single-dose study; a multiple-dose model with three meals a day cannot be expressed that way, which is why a time-of-day family is registered separately rather than reusing that name. Do not use `mtime`, which would collide with rxode2's `mtime()` model-event-time function -- the same collision recorded under `tkacut`.

### dge (**canonical duration of gallbladder emptying**)
- **Type:** paper-named-param
- **Role:** Duration (time units) of the post-prandial window during which a `gallbladder` compartment empties, i.e. the width of the gate opened at each `tmeal<n>` and closed at `tmeal<n> + dge`. Carried on the LINEAR scale, so a held-constant value is written `dge <- fixed(0.5)`.
- **Source aliases:**
  - `DGE` -- Keunecke 2020 Table 1 / 2 / 3 row label ("duration of gallbladder emptying").
- **Example models:** `Keunecke_2020_regorafenib_phase1.R`, `Keunecke_2020_regorafenib_phase3.R` (`dge` = 0.5 h, fixed, matching the paper's assumption that "the duration of transfer of regorafenib from the gallbladder compartment to the central compartment was approximately 30 min"; doi:10.1111/bcp.14334; founding example), `An_2025_rosuvastatin_ezetimibe.R` (`dge` = 0.75 h, fixed, "which approximates the mean duration of GB emptying in healthy subjects"; the reciprocal of this value is also what fixes `kehc_ezetimibe`, so the two are not independent there)., `Saqr_2025_mycophenolic_acid.R` (`dge` = 0.5 h, fixed; the paper's MTIME(2) is 30 min after MTIME(1)).
- **Notes:** Distinct from a `dur()` / infusion-duration construct: `dge` does not describe a zero-order input of a dose, it parameterises a time gate on an internal recirculation flux. Paired with `tmeal1` / `tmeal2` / `tmeal3` and `kehc`; the three names are only meaningful together. `Kim_2018_tacrolimus.R` carries the same quantity as `lmtime2` on the log scale for a single post-dose window -- see the note under `tmeal1` for why that name was not reused.

### kicv (**canonical interconversion rate constant for reverse-metabolism**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for interconversion of a metabolite back to the species it was formed from (1 / time). That upstream species is usually the parent drug -- the founding acyl-glucuronide case, where gut microbial / brush-border beta-glucuronidases hydrolyse a biliary-excreted conjugate back to the parent aglycone, which is then reabsorbed into systemic circulation, the single rate constant subsuming both the hydrolysis and the reabsorption step because oral PK data cannot separate them. It may equally be an upstream *metabolite*, when a paper models a reversible step between two metabolites neither of which is the parent. In the metabolite-to-metabolite case take the `<canonical>_<metabolite-suffix>` form and let the suffix name the species the rate constant **forms**, so that the forward and reverse constants of a reversible pair read unambiguously as `kmet_<downstream>` and `kicv_<upstream>`.
- **Source aliases:**
  - `k_int` -- Hamren 2008 paper notation (the paper writes `kint` for interconversion; this naming clashes with the canonical `kint` for TMDD complex internalisation, so the canonical here is `kicv` to preserve semantic disambiguation).
  - `kM2-M1`, `K54` -- Bertin 2026 Table 2 / Fig. 2 notation and the corresponding control-stream micro-constant, for the deacetylation of OR-1896 back to OR-1855.
- **Example models:** `Hamren_2008_tesaglitazar.R` (kicv = 0.79 1/h: rate at which acyl glucuronide accumulated in the gut compartment is hydrolysed and reabsorbed as parent tesaglitazar into the parent's central plasma compartment; founding example), `Bertin_2026_levosimendan.R` (`kicv_or1855` = 0.012 1/h fixed: deacetylation of the active levosimendan metabolite OR-1896 back to its inactive precursor OR-1855, the reverse of `kmet_or1896`; metabolite-to-metabolite case), `Tang_2026_zidovudine.R` (reversible intracellular phosphorylation chain: bare `kicv` = AZT-MP -> zidovudine, `kicv_zdvmp` = DP -> MP, `kicv_zdvdp` = TP -> DP, each paired with the forward `kmet_<species>`), `Saqr_2025_mycophenolic_acid.R` (kicv = 0.18 1/h at 70 kg, the paper's K51: gut MPAG deglucuronidated and returned to MPA central).
- **Notes:** The canonical name `kicv` was chosen specifically to disambiguate from the TMDD `kint` canonical -- the two mechanisms (drug-target complex internalisation vs. interconversion via gut hydrolysis) are semantically distinct, and reusing the same name with paper-specific meaning would create a latent reader-confusion failure mode. Paper-numbered alternatives (`k57`, `k72`-style as in deWinter 2009 MPA / MPAG) are discouraged for new extractions because the numbering is non-portable across papers; prefer the role-based `kbm` / `kicv` pair for any future interconversion popPK model. The Role was widened from "back to its parent drug" to "back to the species it was formed from" on 2026-09-11 with the Bertin 2026 extraction, whose reversible OR-1855 / OR-1896 acetylation is the first metabolite-to-metabolite instance; the mechanism is the same reverse-metabolism concept, so it extends this canonical rather than earning a new one.

### lcl_target, lvc_target (**canonical log-transformed clearance and central volume of a soluble target species**)
- **Type:** paper-named-param
- **Role:** Clearance (volume / time) and central volume of distribution (volume) of a free soluble TARGET species tracked as an ODE state alongside the drug in a TMDD model, so that the target's elimination is `cl_target * Cfree_target` and its concentration is `amount / vc_target`. Bare names inside `model()` are `cl_target` / `vc_target`. Siblings of `vp_target` and `qp`, which carry the target's peripheral volume and inter-compartmental clearance.
- **Source aliases:**
  - `CLsBCMA`, `Vc,sBCMA` -- Hibma 2026 Table 2.
- **Example models:** `Hibma_2026_elranatamab.R` (soluble BCMA: `cl_target` 0.273 L/day, `vc_target` 15.4 L).
- **Notes:** Registered 2026-12-01 as members of the `<pk parameter>_target` family that `vp_target` started. Distinct in spelling from `lcl_ligand`, which predates it for the free LIGAND of a ligand-neutralising antibody; see that entry.

### lcl_ligand (**canonical log-transformed clearance of a free soluble ligand**)
- **Type:** paper-named-param
- **Role:** Clearance (volume / time) of the free endogenous ligand that a ligand-neutralising antibody binds (IL-1beta under canakinumab), in a model that tracks the ligand as an ODE state. Bare name inside `model()` in the example models: `cll`.
- **Source aliases:**
  - `CLL` -- Ait-Oudhia 2012 Table 1, Chakraborty 2012 Table IV.
  - `lcll` -- retired by issue #476 (CLL disambiguation) and mapped to `lcl_ligand` in `R/conventions.R`.
- **Example models:** `AitOudhia_2012_canakinumab.R` (13.7 L/day), `Chakraborty_2012_canakinumab.R` (14.2 L/day).
- **Notes:** Registered 2026-12-01; the name itself was ruled by issue #476, which had recorded it only in the rename map. The ligand of a ligand-neutralising antibody is that antibody's target, so this is the same concept as `lcl_target`; the two spellings are kept apart only because #476 ruled `lcl_ligand` first. A unification would map one onto the other in `R/conventions.R`.

### frac (**canonical fraction parameter**)
- **Type:** paper-named-param
- **Role:** Generic fraction (mixing weight, fraction-of-arm, etc.) bounded in (0, 1).
- **Source aliases:** none.
- **Example models:** mixture-distribution popPK extractions.

### fdose (**canonical fraction of the administered dose that is a named species**)
- **Type:** paper-named-param
- **Role:** Fraction (0 to 1) of each administered dose that enters as the species named by the suffix (`fdose_<suffix>`, where `<suffix>` is a registered metabolite-suffix), the remainder entering as the parent. It describes the dosed material, not a disposition process, so it is normally fixed at the level of the drug batch the source paper studied. The model applies it as a bioavailability split, `f(central) <- 1 - fdose_<suffix>` and `f(central_<suffix>) <- fdose_<suffix>`, and the full dose amount is given twice at the same time, once into each compartment; a user models another batch by overriding the fixed value.
- **Source aliases:**
  - `f` -- Li 2016 Methods ('AC0(t=0) = (1 - f) x Dose and ACmod(t=0) = f x Dose ... f is the initial fraction of the modified form included in the IV dose').
- **Example models:** `Li_2016_MAB2_deamidation.R` (`fdose_deamid` = 0.056, founding example); `Li_2016_MAB2_man5.R` (`fdose_man5` = 0.030).
- **Notes:** Distinct from `fdepot` and `frel`, which are bioavailabilities of one species through one route, and from `fm`, which is the fraction of the parent's elimination that forms a metabolite after dosing. `Pouzin_2022_tusamitamab.R` splits an ADC dose across its DAR isoforms with derived, unregistered `fdar<n>` fractions computed from estimated ratios; that per-isoform family predates this entry and is not retrofitted.

### alfm (**canonical mixing-mixture parameter**)
- **Type:** paper-named-param
- **Role:** Paper-mechanistic mixing parameter; paper-specific meaning.
- **Source aliases:** none.
- **Example models:** mixture models.

### logitpinform, pinform (**canonical informative-response weight of a combined uniform-binomial (CUB) likelihood**)
- **Type:** paper-named-param
- **Role:** Logit of `pinform`, the mixture weight of a combined uniform-binomial (CUB) count likelihood: with probability `pinform` a bounded count `k` out of `n` follows `Binomial(n, xi)` (the response is informative about the latent probability `xi`), and with probability `1 - pinform` it is uniform on `0..n` (the response carries no information, "uncertainty"). The pmf is `pinform * dbinom(k, n, xi) + (1 - pinform) / (n + 1)`. Bare form inside `model()` is `pinform <- expit(logitpinform)`.
- **Source aliases:**
  - `pi` -- the usual CUB symbol; Du 2026 Table 2 'uncertainty parameter pi'.
  - `PIPT` / `PIP` -- Du 2026 Data S1 (`THETA(9)`, `PIP = EXP(PIPT)/(1+EXP(PIPT))`).
- **Example models:** `Du_2026_cendakimab.R` (`logitpinform` = 2.568, i.e. `pinform` = 0.929, on the count of dysphagia days in a 14-day diary).
- **Notes:** Distinct from the generic mixing weights `frac` and `alfm`: those partition *subjects* into latent classes, whereas `pinform` mixes two likelihoods for every *record*. Named for what the weight means (the probability the response is informative) rather than for the CUB symbol `pi`, which collides with the mathematical constant.

### ksyn (**canonical biomarker synthesis rate**)
- **Type:** paper-named-param
- **Role:** Zero-order or first-order synthesis rate constant for an endogenous biomarker turnover state, including the synthesis of a TMDD target or ligand.
- **Source aliases:**
  - `RLI` -- Chakraborty 2012 Table IV, endogenous IL-1beta production into the peripheral compartment (ng/day); `Chakraborty_2012_canakinumab.R`, renamed from `lrli` 2026-12-01.
- **Example models:** biomarker-turnover PD models. `vanEsdonk_2020_bim23b065_prl.R` carries it per output as `lksyn_prl` (13.3 ng/mL/h into the lactotroph pool).

### p (**canonical proliferation / growth-rate parameter**)
- **Type:** paper-named-param
- **Role:** Proliferation / growth-rate constant of a tumor-growth-inhibition or cell-population state. Paper-mechanistic meaning depends on the growth law. Inside `model` the bare name is `p`; the log-transformed `lp` form is used in `ini` because the rate is strictly positive.
- **Source aliases:**
  - `k` -- Yates 2023 notation for the growth-law rate constant of all three laws (exponential, Mayneord, von Bertalanffy).
  - `k_ge` -- Glazar 2025 notation for the exponential growth rate of the Claret TGI model. Translate to `p`, not to the register's `kge`, which is the Stein growing-fraction exponent.
  - `kp - kd` -- Nasim 2022 notation for the net growth rate (proliferation minus death) of the proliferating cells of a diffusion-limited tumour.
- **Example models:** `Yates_2023_tgi_exponential.R` (founding example; `p = 0.005` 1/day, the exponential fractional growth rate), `Cardilin_2022_radiation_radiosensitizer_mouse.R` (Cardilin `kg`, the 1/day division rate of the proliferating compartment, which also doubles irradiated cells on their one remaining division), `Yates_2023_tgi_mayneord.R` (`p = 0.005` L^(1/3)/day), `Yates_2023_tgi_bertalanffy.R` (`p = 0.005` L^(1/3)/day), `Glazar_2025_glioma_tgi.R` (`p = 0.0020` 1/day, Claret exponential growth of T2/FLAIR glioma volume), `Nasim_2022_irinotecan_diffusionLimited_sw620_mouse.R` (`p = 0.12` 1/day, net growth rate of proliferating cells, multiplied by the growth fraction) and the eight Nasim 2022 diffusion-limited control fits, `Almquist_2020_azd8601_wound_mouse.R` (`lp_study1` / `_study2` / `_study3` = 0.157 / 0.100 / 0.185 1/day, the basal logistic healing rate `r` of the healed wound area; ratified 2026-12-07 as the generic growth constant).
- **Notes:** `p` is the TGI-family *generic*: use it whenever a paper's growth constant is not one of the mechanistically-specific alternatives. Distinct from `kgrow` (life-cycle-anchored multiplication rate constrained by a known cycle time and per-cycle amplification factor) and from `kge` (the growing-fraction exponent of the Stein two-exponential decomposition); both of those entries cross-reference `p` as the family generic. **Dimensions are set by the growth law, not by the name.** In an exponential law `dV/dt = p * V` the constant acts on volume and carries 1 / time; in the sub-exponential Mayneord and von Bertalanffy laws `dV/dt = p * V^(2/3) -...` it acts on the tumor radius and carries length / time (L^(1/3)/day when V is in L). Record the dimensions in the parameter's `label()` rather than assuming 1 / time. Founding examples added 2026-08-05 with the Yates 2023 extraction; the entry itself predates them. Paired with `kdeath` in the von Bertalanffy law.

### lkkill, kkill (**canonical log-transformed drug-induced kill rate constant**)
- **Type:** paper-named-param
- **Role:** Log of the rate coefficient of the treatment-induced loss term of a proliferating population -- tumour size, M-protein, tumour or B cells, bacteria, virions -- in a tumour-growth-inhibition, M-protein, CAR-T or pathogen-kill model: `d/dt(tumor_size) <- p * tumor_size - kkill * E * tumor_size`. Inside `model()` the bare name is `kkill`. The units follow the kill law and the label must state them: 1 / time when `kkill` multiplies a dimensionless drug effect, a first-order decay or a resistance term (`kkill * exp(-res * t)`, `Tan_2025_pazopanib_tumor_mrcc.R`); 1 / (concentration * time) when it multiplies a concentration or exposure directly (`Clements_2026_belantamab.R`, `Li_2026_PF06804103.R`, `Ojara_2023_paclitaxel_tgi.R`); 1 / (cells * time) for an effector-cell second-order law (`McLaughlin_2026_axicabtagene_brexucabtagene.R`); 1 / (activity * time) for a radiopharmaceutical (`Barbolosi_2017_radioiodine.R`).
- **Source aliases:**
  - `KKILL`, `kkill`, `k_kill`, `KDEATH` -- TGI and M-protein notation.
  - Claret-family decay / shrinkage notation: `KD`, `KS`, `beta02` (Tan 2025, Chudasama 2026, Ojara 2023); not the dissociation constant `kd`.
  - Viral-dynamics notation for the virion death rate: `c` (Wang 2026).
- **Example models:** `Chudasama_2026_enfortumab.R` (`kkill` = 0.0327 1/day, maximum of an Emax drug effect, with `kill_floor`), `Clements_2026_belantamab.R`, `Li_2026_PF06804103.R`, `Tan_2025_pazopanib_tumor_mrcc.R`, `Glazar_2025_glioma_tgi.R`, `Courlet_2023_melanoma_ici_tgi.R`, `Bilous_2019_nsclc_bm_dormancy_patient1.R`, `McLaughlin_2026_axicabtagene_brexucabtagene.R`, `Wang_2026_oseltamivir.R`, `Barbolosi_2017_radioiodine.R`.
- **Notes:** Registered 2026-12-09, recording a name already in use in 37 models. Members take a suffix naming what distinguishes them: the drug (`lkkill_docetaxel`, `lkkill_capecitabine` in `Bruno_2012_capecitabine_docetaxel_tgi.R`; `lkkill_cetuximab`, `lkkill_soc` in `Seurat_2020_cetuximab_drugM_tgi.R`), the lesion site (`lkkill_lung`, `lkkill_liver`, `lkkill_lymph_node` in `Krishnan_2021_docetaxel.R`), the carrier (`lkkill_msc` in `Cheng_2021_paclitaxel_nanoMSC_tgi_mouse.R`), the maximum of a saturable kill function (`lkkill_max` in the `Salem_2023_*`, `Singh_2020_*` / `Singh_2021_*` CAR-T models, `Park_2025_cd19_cart_sle_qsp.R`, `Li_2025_modakafuspAlfa_mprotein.R`, `Scheuher_2023_ADC_human_qsp.R`, `Scheuher_2023_ADC_mouse_qsp.R` and `Thai_2023_isatuximab.R`), its concentration slope (`lkkill_slope`, `Chigutsa_2026_abemaciclib.R`) or an in vitro to in vivo scaling factor (`lkkill_scale`, `Braniff_2025_lorlatinib_qsp.R`). The saturable maximum is `lkkill_max`, never `lkkillmax` (the last four models above were renamed 2026-12-11). A treatment-unrelated death rate is `kdeath` even when the source calls it killing (`lkdeath_lung` in `Franck_2021_amoxicillin_mpla_mouse.R`, renamed from `lkkill_lung` 2026-12-11). Distinct from `kdeath` (constitutive, drug-independent loss), from `kill_floor` (the residual multiple of `kkill` left once resistance has developed) and from Cardilin 2018's `kk`.

### kill_floor (**canonical residual-kill floor of a resistance-damped TGI kill rate**)
- **Type:** paper-named-param
- **Role:** Unitless asymptotic multiple of the kill rate that remains once a time-decaying (resistance) drug effect has worn off, in a Claret-type TGI model of the form `d/dt(tumor_size) = p * tumor_size - kkill * (kill_floor + exp(-res * t)) * E(C) * tumor_size`. At `t = 0` the effect is `kkill * (1 + kill_floor) * E(C)`; as `t -> Inf` it falls to `kkill * kill_floor * E(C)` instead of to zero. Inside `model()` the bare name is `kill_floor` (not `floor`, which is an rxode2 / R function); the log-transformed `lkill_floor` form is used in `ini()` because the value is strictly positive.
- **Source aliases:**
  - `FLOOR` -- Chudasama 2026 Table S9 and control stream ('Residual treatment effect at time infinity').
- **Example models:** `Chudasama_2026_enfortumab.R` (founding example; `kill_floor = 0.149`, with `kkill = 0.0327` 1/day and `res = 0.0278` 1/day, enfortumab vedotin in urothelial cancer).
- **Notes:** Distinct from `res` (the decay rate of the time-dependent part) and from `kkill` (the maximum kill rate it multiplies). Not a fraction of the initial effect: the initial multiplier is `1 + kill_floor`, so the long-run share of the initial effect is `kill_floor / (1 + kill_floor)`. Ratified by the maintainers 2026-11-20.

### vd (**canonical apparent volume of distribution**)
- **Type:** paper-named-param
- **Role:** Apparent volume of distribution in 1-compartment K-PD parameterisations or paper-mechanistic volume terms where the standard `vc` shape doesn't apply.
- **Source aliases:** none.
- **Example models:** K-PD / paper-mechanistic popPK extractions.

### kcat (**canonical catalytic rate constant**)
- **Type:** paper-named-param
- **Role:** Catalytic rate constant for an enzyme-mediated conversion (1 / time).
- **Source aliases:** none.
- **Example models:** enzyme-mediated metabolism PD models.

### kpro (**canonical production rate constant**)
- **Type:** paper-named-param
- **Role:** Zero-order production rate constant for a paper-mechanistic synthesis term.
- **Source aliases:** none.
- **Example models:** synthesis-rate PD models.

### krmr (**canonical removal-rate parameter**)
- **Type:** paper-named-param
- **Role:** First-order removal / clearance rate constant for a paper-mechanistic state.
- **Source aliases:** none.
- **Example models:** paper-mechanistic removal PD models.

### kgrow (**canonical growth-rate parameter**)
- **Type:** paper-named-param
- **Role:** First-order growth / net-multiplication rate constant of a paper-mechanistic proliferating state (1 / time). Founding use: fixed net asexual-parasite growth rate `kgrow = ln(10) / 48 = 0.0479 /h` for a Plasmodium falciparum life-cycle model in which parasites multiply 10-fold per 48-h intraerythrocytic cycle (Hien 2017 Table 3 row `K_grow (1/h) = 0.0479 fix`). Inside `model` the bare name is `kgrow`; the log-transformed `lkgrow` form is used in `ini` when the rate itself is log-parameterised (typical for positivity constraint).
- **Source aliases:**
  - `K_grow`, `Kgrow` -- Hien 2017 notation.
- **Example models:** `Hien_2017_cipargamin.R` (founding example; `kgrow` fixed at ln(10)/48 = 0.0479 /h for the 10-fold per 48-h cycle Plasmodium falciparum multiplication rate), the `Ernest_2023_*_mouse.R` family (Mycobacterium tuberculosis growth in mouse lung, stratified by time after infection as `lkgrow_early` / `lkgrow_late`, with the immune inhibition terms [[kgrow_time_max]] and [[kgrow_bacteria_max]]).
- **Notes:** Mechanistically distinct from `p` (generic proliferation / growth-rate constant, TGI-family) in that `kgrow` is specifically a life-cycle-anchored multiplication rate constrained by an independently-known cycle time and per-cycle amplification factor -- typically fixed rather than estimated. Also distinct from `kin` / `ksyn` (zero-order production rates into a turnover pool) because `kgrow` is a first-order growth rate proportional to the state itself.

### kgrow_time_max, lkgrow_t50, kgrow_time_hill (**canonical sigmoidal-in-time inhibition of a growth rate**)
- **Type:** paper-named-param
- **Role:** The three parameters of a growth rate that is inhibited by a sigmoidal function of time, `kgrow * (1 - kgrow_time_max * t^kgrow_time_hill / (kgrow_t50^kgrow_time_hill + t^kgrow_time_hill))`. `kgrow_time_max` is the maximal fractional inhibition (unitless, between 0 and 1), `kgrow_t50` the time at half of it (the model's time unit, or the unit named in the label when the model converts) and `kgrow_time_hill` the steepness. Founding use: the adaptive-immune control of Mycobacterium tuberculosis growth in mouse lung, which rises with time since aerosol infection (Ernest 2023 supplement Eq. S1, Table S2 'KT (%)', 'T50 (day)', 'gammaT').
- **Source aliases:**
  - `KT`, `T50`, `gammaT` -- Ernest 2023 supplement Eq. S1 and Table S2 (KT printed in percent).
- **Example models:** the `Ernest_2023_*_mouse.R` family (founding examples; for isoniazid `kgrow_time_max` = 0.66319, `kgrow_t50` = 19.33 day, `kgrow_time_hill` = 5.3599, all fixed from the untreated-control fit).
- **Notes:** Ratified by the maintainers 2026-12-10. Joins the sigmoidal-in-time family [[cl_time_max]] / [[cl_t50]] / [[cl_time_hill]] (and `ec50_time_*`, `kin_t50`) on the `kgrow` stem, with the same token roles: `time_max` the magnitude, `t50` the half-time (no `time` infix because `t50` already denotes a time), `time_hill` the steepness. The clock is the one the paper's equation uses -- time since infection in the founding model, not time since the first dose. Bare in `ini()` except `lkgrow_t50`, which is a strictly positive time.

### kgrow_bacteria_max, lkgrow_bacteria50, kgrow_bacteria_hill (**canonical bacterial-number-dependent inhibition of a growth rate**)
- **Type:** paper-named-param
- **Role:** The three parameters of a growth rate inhibited by a sigmoidal function of the bacterial number itself, `kgrow * (1 - kgrow_bacteria_max * bacteria^kgrow_bacteria_hill / (kgrow_bacteria50^kgrow_bacteria_hill + bacteria^kgrow_bacteria_hill))`. `kgrow_bacteria_max` is the maximal fractional inhibition (unitless), `kgrow_bacteria50` the bacterial number at half of it (the units of the `bacteria` state, CFU in the founding model) and `kgrow_bacteria_hill` the steepness. Founding use: the bacterial-load-dependent adaptive-immune control of Mycobacterium tuberculosis growth in mouse lung (Ernest 2023 supplement Eq. S1, Table S2 'KB (%)', 'B50 (log10 CFU)', 'gammaB').
- **Source aliases:**
  - `KB`, `B50`, `gammaB` -- Ernest 2023 supplement Eq. S1 and Table S2 (KB printed in percent, B50 printed in log10 CFU; the Hill term acts on the linear count, so `lkgrow_bacteria50 = log(10^B50)`).
- **Example models:** the `Ernest_2023_*_mouse.R` family (founding examples; for isoniazid `kgrow_bacteria_max` = 0.24174, `kgrow_bacteria50` = 10^7.0512 CFU, `kgrow_bacteria_hill` = 2.1939, all fixed).
- **Notes:** Ratified by the maintainers 2026-12-10. The driver token is the registered state name `bacteria`, so the trio reads as the bacterial-number counterpart of [[kgrow_time_max]]; `bact` was declined as an abbreviation of a registered name. A model whose driving pool has another registered name takes that name as the token. `lkgrow_bacteria50` is log-transformed because it is a strictly positive count; the maximum and the Hill coefficient are carried bare.

### kge (**canonical Stein bi-exponential growth-rate constant**)
- **Type:** paper-named-param
- **Role:** First-order growth-rate constant of the treatment-resistant fraction in the Stein (2011) bi-exponential tumor-dynamics model, `y(t) = y0 * (exp(-kse * t) + exp(kge * t) - 1)` (1 / time). Drives the `growth` sub-state: `d/dt(growth) = kge * growth` with `growth(0) = y0`. Paired with `kse`. Inside `model()` the bare name is `kge`; the log-transformed `lkge` form is used in `ini()` because the rate is strictly positive. Per-treatment-arm variants take an arm suffix (`lkge_pembro`, `lkge_chemo`,...); per-endpoint variants in a joint multi-biomarker model take an endpoint suffix (`kge_ctdna`).
- **Source aliases:**
  - `KG`, `TVKG`, `kg`, `k_g`, `kgT` -- Stein-family paper notation for the growth rate (`kgT` when the paper needs to distinguish a tumor-size growth rate from a second endpoint's).
- **Example models:** `Struemper_2025_tumorsize_OS_nsclc.R` (founding example; 12 per-arm `lkge_<arm>` values, 1/week), `Ribba_2022_sld.R` (`kge = 0.0016` 1/day for the OAK sum-of-longest-diameters fit).
- **Notes:** Register entry backfilled 2026-07-28; the name has been in use since Struemper 2025 and is described inside the `growth` / `shrink` entries of `compartment-names.md`, but had no entry of its own. Distinct from `kgrow` (life-cycle-anchored multiplication rate constrained by a known cycle time) and from `p` (generic TGI proliferation constant): `kge` is specifically the growing-fraction exponent of the two-exponential Stein decomposition, whose defining feature is that growth and shrinkage act on two independent sub-populations that are summed rather than on a single net-rate state. The related time-to-tumor-growth summary statistic is `TTG = (log(kse) - log(kge)) / (kge + kse)`.

### kse (**canonical Stein bi-exponential shrinkage-rate constant**)
- **Type:** paper-named-param
- **Role:** First-order decay-rate constant of the treatment-sensitive fraction in the Stein (2011) bi-exponential tumor-dynamics model (1 / time). Drives the `shrink` sub-state: `d/dt(shrink) = -kse * shrink` with `shrink(0) = y0`. Paired with `kge`. Inside `model` the bare name is `kse`; the log-transformed `lkse` form is used in `ini`. Arm- and endpoint-suffixed variants follow the same pattern as `kge`.
- **Source aliases:**
  - `KS`, `TVKS`, `ks`, `k_s`, `ksT` -- Stein-family paper notation for the shrinkage / decay rate.
- **Example models:** `Struemper_2025_tumorsize_OS_nsclc.R` (founding example; 12 per-arm `lkse_<arm>` values, 1/week), `Ribba_2022_sld.R` (`kse = 0.0014` 1/day for the OAK sum-of-longest-diameters fit).
- **Notes:** Register entry backfilled 2026-07-28 together with `kge`. **Name-collision warning:** the bare symbol `ks` used by much of the Stein literature is already taken in this register by a different canonical -- `ks` is the drug-mediated effect-compartment elimination rate of Kleijn 2011, with units 1 / (concentration * time). Always map a Stein-model paper's `ks` to `kse`, never to `ks`.

### kdeath (**canonical constitutive cell-death / loss rate**)
- **Type:** paper-named-param
- **Role:** Constitutive, drug-independent first-order death / loss rate of a cell or bacterial population (1 / time): a tumour state, an immune-cell pool, or bacteria dying naturally in a pathogen-kill model. Covariate effects on it are ordinary `e_<cov>_kdeath` terms, as the adjuvant `e_conmed_mpla_kdeath_lung` in `Franck_2021_amoxicillin_mpla_mouse.R`. Founding use: the `- kd * V` loss term of the von Bertalanffy growth law `dV/dt = p * V^(2/3) - kdeath * V`, which is what makes an untreated tumor plateau at the finite carrying volume `(p / kdeath)^3`. Inside `model` the bare name is `kdeath`; the log-transformed `lkdeath` form is used in `ini` because the rate is strictly positive.
- **Source aliases:**
  - `kd` -- Yates 2023 notation for the von Bertalanffy natural cell-death rate.
- **Example models:** `Yates_2023_tgi_bertalanffy.R` (founding example; `kdeath = 0.004` 1/day, giving an untreated plateau volume of `(0.005 / 0.004)^3 = 1.95` L), `tgi_sat_VonBertalanffy.R`, `tgi_sat_genVonBertalanffy.R` (both templates, retrofitted from `lkd` 2026-08-06), the `Ernest_2023_*_mouse.R` family (bacterial natural death rate `Kd` = 0.41 1/day in a bacterial-infection model; maintainers' ruling 2026-12-10 extends the entry from tumour cells to a bacterial pool).
- **Notes:** **Deliberately not named `kd`, and deliberately not merged into `kk`.** The bare `kd` is already this register's canonical for the mechanistic *dissociation* rate constant and is in live use with that meaning (`Kleijn_2011_sugammadex_rocuronium.R`, `Hayashi_2007_omalizumab.R`, `Lowe_2009_omalizumab.R`, `Anbari_2023`); overloading it would give one canonical two incompatible roles. The templates `tgi_sat_VonBertalanffy.R` and `tgi_sat_genVonBertalanffy.R` originally used `lkd` for this concept -- they predated the register and were the collision, not the precedent; both were retrofitted to `lkdeath` / `kdeath` on 2026-08-06, so no model in the library now uses `kd` for a cell-death rate. Note that `lkd` is still correct, and widely used, for the *dissociation* constant (~18 models). Distinct also from Cardilin 2018's `kk`, which is a *drug- or radiation-modulated* kill rate rather than the constitutive loss term encoded here, and from `kdeg` (first-order degradation of a turnover pool, a synthesis/degradation-balance concept rather than a growth-law loss term). Paired with `p`.

### knecrosis (**canonical removal rate of a necrotic tumour core**)
- **Type:** paper-named-param
- **Role:** First-order rate (1 / time) at which the necrotic, non-proliferating core of a diffusion-limited tumour is broken down and removed. It enters the net volume growth rate as `K_V = p * GF - knecrosis * (1 - GF)`, where `GF` is the proliferating (growth) fraction, so it acts only on the necrotic volume fraction `1 - GF`. Inside `model()` the bare name is `knecrosis`; the transformed `lknecrosis` (log) or `probitknecrosis` (probit, when the source estimates it on a bounded box) form is used in `ini()`.
- **Source aliases:**
  - `kn` -- Nasim 2022 notation ('Necrotic loss rate', Eq. 2, Table 2 and Supplementary Tables S.1-S.8).
- **Example models:** `Nasim_2022_irinotecan_diffusionLimited_sw620_mouse.R` (founding example; `knecrosis = 0.05` 1/day, Table 2), `Nasim_2022_diffusionLimited_sw620_mouse.R`, `Nasim_2022_diffusionLimited_calu6_mouse.R`, `Nasim_2022_diffusionLimited_pdac_mouse.R`, `Nasim_2022_diffusionLimited_brca_mouse.R`, `Nasim_2022_diffusionLimited_nsclc_mouse.R`, `Nasim_2022_diffusionLimited_gc_mouse.R`, `Nasim_2022_diffusionLimited_crc_mouse.R`, `Nasim_2022_diffusionLimited_cm_mouse.R`.
- **Notes:** Distinct from `kdeath`, which is the constitutive death rate of the whole tumour state (in Nasim 2022 the paper's own `kd`, the death rate of proliferating cells, is folded into the net growth rate `p = kp - kd`). `knecrosis` removes only the necrotic core, whose size is set by nutrient diffusion through the growth fraction rather than by a transit chain of damaged cells.

### rcrit (**canonical critical tumour radius at which a necrotic core forms**)
- **Type:** paper-named-param
- **Role:** Radius (length) of a spherical tumour at which the nutrient concentration at its centre first falls to the necrosis threshold. Below the matching critical volume `vcrit = 4/3 * pi * rcrit^3` every cell proliferates (`GF = 1`); above it the growth fraction follows from the diffusion constraint `vcrit / V = (1 + 2x)^(3/2) * (1 - x)^3` with `x = (1 - GF)^(1/3)`. Inside `model()` the bare name is `rcrit`; the transformed `lrcrit` (log) or `probitrcrit` (probit) form is used in `ini()`.
- **Source aliases:**
  - `R*` -- Nasim 2022 notation ('Critical radius', Table 2 and Supplementary Tables S.1-S.8; estimated in place of the critical volume `V*`).
- **Example models:** `Nasim_2022_irinotecan_diffusionLimited_sw620_mouse.R` (founding example; `rcrit = 0.41` cm, Table 2), `Nasim_2022_diffusionLimited_sw620_mouse.R`, `Nasim_2022_diffusionLimited_calu6_mouse.R`, `Nasim_2022_diffusionLimited_pdac_mouse.R`, `Nasim_2022_diffusionLimited_brca_mouse.R`, `Nasim_2022_diffusionLimited_nsclc_mouse.R`, `Nasim_2022_diffusionLimited_gc_mouse.R`, `Nasim_2022_diffusionLimited_crc_mouse.R`, `Nasim_2022_diffusionLimited_cm_mouse.R`.
- **Notes:** A size threshold of the tumour itself, not a drug or biomarker threshold (compare `thres`, `cthres`, `tre`). A model that estimates the critical volume directly should carry it as `vcrit` and derive `rcrit` if needed, rather than registering a second name.

### kge_ctdna (**canonical Stein ctDNA growth-rate constant**)
- **Type:** paper-named-param
- **Role:** Endpoint-suffixed `kge` for the circulating-tumor-DNA arm of a Stein bi-exponential biomarker model (1 / time). Drives `d/dt(growth_ctdna) = kge_ctdna * growth_ctdna`. The `_ctdna` suffix is required whenever a single model fits both a tumor-size and a ctDNA Stein pair, so the two growth rates are unambiguous. Log-transformed form `lkge_ctdna` in `ini`.
- **Source aliases:**
  - `kg` -- Ribba 2022 notation for the ctDNA growth rate in both Eq. 1 and Eq. 2.
- **Example models:** `Ribba_2022_ctdna.R` (founding example; `kge_ctdna = 0.0038` 1/day, RSE 30.1%), `Ribba_2022_ctdna_sld_joint.R` (same value, fixed).
- **Notes:** See `kge` for the underlying Stein decomposition and `growth_ctdna` in `compartment-names.md` for the paired state.

### kse_ctdna (**canonical Stein ctDNA decay-rate constant**)
- **Type:** paper-named-param
- **Role:** Endpoint-suffixed `kse` for the circulating-tumor-DNA arm of a Stein bi-exponential biomarker model (1 / time). Drives `d/dt(shrink_ctdna) = -kse_ctdna * shrink_ctdna`. May be estimated directly (log-transformed `lkse_ctdna` in `ini`) or derived inside `model` from a tumor-size decay rate via the cross-endpoint link parameter `zeta`.
- **Source aliases:**
  - `ks` -- Ribba 2022 Eq. 1 notation for the freely-estimated ctDNA decay rate. Do NOT map this to the unrelated canonical `ks` (Kleijn 2011 effect-compartment elimination rate).
- **Example models:** `Ribba_2022_ctdna.R` (founding example; freely estimated, `kse_ctdna = 0.0081` 1/day, RSE 27.4%), `Ribba_2022_ctdna_sld_joint.R` (derived as `kse_ctdna <- zeta * kse`, not estimated).
- **Notes:** See `kse` for the underlying Stein decomposition and the `ks` name-collision warning.

### kge_sens (**canonical pre-treatment growth-rate constant of the drug-sensitive fraction**)
- **Type:** paper-named-param
- **Role:** First-order growth-rate constant of the drug-SENSITIVE sub-population before treatment starts, in a Stein-type clonal-selection model whose sensitive fraction grows until a per-subject treatment start time and is then killed at `kse` (1 / time). Drives `d/dt(shrink) = (kge_sens * (1 - dosed) - kse * dosed) * shrink`, where `dosed` switches from 0 to 1 at the first dose. Inside `model` the bare name is `kge_sens`; the log-transformed `lkge_sens` form is used in `ini`, with IIV `etalkge_sens`.
- **Source aliases:**
  - `GS` -- Zou 2020 notation (growth rate of the sensitive PSA fraction, Methods Eq 3).
- **Example models:** `Zou_2020_leuprorelin.R` (founding example; `kge_sens = 1.96e-3` 1/day, omega^2 2.59; Zou 2020 Table 2).
- **Notes:** A qualifier-suffixed member of the `kge` family (compare the arm suffixes `lkge_<arm>` and the endpoint suffix `kge_ctdna`). Plain `kge` stays the growth rate of the drug-RESISTANT fraction (`growth` state) in the same model; the `_sens` suffix is what distinguishes the two growth rates. Only needed when the data window includes pre-treatment observations of the sensitive clone -- the classic Stein model starts at treatment start and has no such term.

### kmut (**canonical sensitive-to-resistant clone transfer (mutation) rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant at which the drug-sensitive sub-population (`shrink` state) converts into the drug-resistant sub-population (`growth` state) in a clonal-selection tumor model with acquired resistance (1 / time): `d/dt(shrink) <- ... - kmut * shrink` and `d/dt(growth) <- kmut * shrink + ...`, so the conversion conserves tumor size. Inside `model` the bare name is `kmut`; the log-transformed `lkmut` form is used in `ini`, with IIV `etalkmut`.
- **Source aliases:**
  - `km`, `KM1` -- Yin 2024 notation ('km represents mutation rate'; Table 3 'Mutation rate constant'). Do NOT map this `km` to the Michaelis-Menten constant `km`.
  - `kSR` -- Eigenmann 2017 notation ('transformation rate (damaged to resistant cells)').
- **Example models:** `Yin_2024_erlotinib_tumor.R` (founding example; `kmut = 0.00911` 1/day, 56.5% CV), `Yin_2024_erlotinib_tumor_ctdna.R` (`kmut = 0.00824` 1/day); Yin 2024 Table 3. `Eigenmann_2017_erlotinib_gefitinib_mouse.R` (`kmut = 7.4e-3` 1/day, with `lkmut_highdose` = log(1.7e-3) for the 100 mg/kg group; Eigenmann 2017 Table 2). There the conversion leaves the LAST damaged-cell transit state of a Simeoni / Koch chain (`damaged_cells3`) rather than a Stein `shrink` state, so resistance arises only from drug-damaged cells: `d/dt(damaged_cells3) <- ... - kmut * damaged_cells3` and `d/dt(resistant_cells) <- ... + kmut * damaged_cells3`.
- **Notes:** Distinct from `rp` / `fsen`, which fix a PRE-EXISTING resistant fraction at baseline (primary resistance): `kmut` generates resistance during treatment from a fully sensitive baseline (acquired resistance), and the two can coexist in one model. In Yin 2024 the transfer is switched on only while on treatment (`kmut * TRT_PHASE`), which is the paper's assumption that resistance is drug-selected; keep that gate when the source has it.

### rp (**canonical negative-log resistant fraction**)
- **Type:** paper-named-param
- **Role:** Positive unitless parameter giving the drug-resistant fraction of a clonal-selection model's baseline as `R = exp(-rp)`, so the resistant fraction is bounded in `(0, 1)` for any positive `rp` and a log-normal IIV on `rp` keeps it there. Inside `model` the bare name is `rp`; the log-transformed `lrp` form is used in `ini`, with IIV `etalrp`. The resistant and sensitive sub-states are seeded as `growth(0) = exp(-rp) * y0` and `shrink(0) = (1 - exp(-rp)) * y0`.
- **Source aliases:**
  - `RP` -- Zou 2020 notation (Methods, 'R = exp(-RP)').
- **Example models:** `Zou_2020_leuprorelin.R` (founding example; `rp = 3.94`, i.e. `R = 1.94%` resistant PSA fraction at the median hemoglobin, omega^2 0.944, power covariate hemoglobin with exponent 2.30; Zou 2020 Table 2).
- **Notes:** Kept as the paper's own symbol. Distinct from `fsen`, which is the sensitive fraction itself (bounded in `[0, 1]` and log-transformed directly): `rp` is the negative logarithm of the complementary (resistant) fraction, so `fsen = 1 - exp(-rp)`. Convert between them only by that identity; the IIV on one is not the IIV on the other.

### zeta (**canonical cross-endpoint decay-rate link**)
- **Type:** paper-named-param
- **Role:** Dimensionless multiplier that ties one endpoint's Stein decay-rate constant to a second, jointly-modeled endpoint's decay-rate constant, so the two biomarkers share a single underlying treatment-response process rather than decaying independently. Founding use: `kse_ctdna = zeta * kse` in Ribba 2022 Eq. 2, coupling the ctDNA decay rate to the tumor-size (sum-of-longest-diameters) decay rate. `zeta > 1` means the ctDNA signal falls faster than tumor size. Inside `model` the bare name is `zeta`; the log-transformed `lzeta` form is used in `ini` because the multiplier is strictly positive, with IIV `etalzeta`.
- **Source aliases:**
  - Greek `zeta` -- Ribba 2022 Eq. 2 typeset symbol.
- **Example models:** `Ribba_2022_ctdna_sld_joint.R` (founding example; `zeta = 1.94`, RSE 37.3%, `omega_zeta = 0.86`, RSE 35.0%).
- **Notes:** Distinct from `frac` (a bounded 0-1 fraction of a pool) and from `alfm` (a mixture-model mixing proportion): `zeta` is an unbounded positive ratio between two rate constants of the same dimension, and is the identifiable free parameter of a joint fit whose remaining structural parameters are held at their single-endpoint values. Use this canonical for any joint-biomarker model that couples two endpoints through a shared rate constant scaled by an estimated factor; if a future model needs more than one such link, suffix by the linked endpoint (`zeta_<endpoint>`).

### kact (**canonical activation-rate parameter**)
- **Type:** paper-named-param
- **Role:** First-order activation rate constant for a paper-mechanistic dormant / refractory state to become active (1 / time). Founding use: rate constant `kact` at which refractory (drug-tolerant) Plasmodium falciparum parasites become active and re-enter the drug-sensitive pool in a two-population parasite clearance model (Hien 2017 Table 3 row `K_act (1/h) = 0.0987`). Inside `model` the bare name is `kact`; the log-transformed `lkact` form is used in `ini` when the rate itself is log-parameterised.
- **Source aliases:**
  - `K_act`, `Kact` -- Hien 2017 notation.
- **Example models:** `Hien_2017_cipargamin.R` (founding example; `kact = 0.0987 /h` for refractory-to-active first-order transition, with IIV 41.5% CV per Hien 2017 Table 3; drives the awakening term `+ kact * parasite_refractory` in the sensitive-pool ODE and the loss term `- kact * parasite_refractory` in the refractory-pool ODE).
- **Notes:** Mechanistically distinct from `kel` / `kdeg` (single-drug or single-pool elimination), from `kmet` (parent-to-metabolite conversion), and from `kint` (target-mediated internalisation) in that `kact` transfers mass from an inactive pool to an active pool of the same species (no drug binding, no metabolism, no target sequestration).

### fsen (**canonical bare drug-sensitive fraction**)
- **Type:** paper-named-param
- **Role:** Fraction of a paper-mechanistic asexual / cycling pool that is fully drug-sensitive at model initialisation, bounded in `[0, 1]`. Complement `(1 - fsen)` is the drug-refractory subpool. Inside `model` the bare name is `fsen`; the log-transformed `lfsen` form is used in `ini`. Founding use: population fraction of asexual Plasmodium falciparum parasites that are drug-sensitive at enrolment in a two-population parasite clearance model (Hien 2017 Table 3 row `F_sen (%) = 99.1`).
- **Source aliases:**
  - `F_sen`, `Fsen` -- Hien 2017 notation.
- **Example models:** `Hien_2017_cipargamin.R` (founding example; `fsen = 0.991` typical; large IIV 81.8% CV per Hien 2017 Table 3; seeds the initial condition of the two ODE pools: `parasite_sensitive(0) = fsen * PARA` and `parasite_refractory(0) = (1 - fsen) * PARA`).
- **Notes:** Encoded on the log scale (`lfsen = log(0.991)`) for consistency with the paper's log-normal `omega^2 = log(1 + CV^2)` reporting formula (Hien 2017 Table 3 footnote a). Individual `fsen_i = exp(lfsen + etalfsen)` can occasionally exceed 1 for extreme etas; this is a documented limitation of the log-normal-on-fraction encoding and is preferable to reinterpreting the paper's reported %CV on a logit scale. Downstream simulations that need strictly-bounded individual fractions can clamp `fsen_i` to `min(fsen_i, 1)` at post-processing. Distinct from `fu` (fraction unbound in plasma; time-invariant physicochemical / binding property), `fr` (Bergstrand-Karlsson mixed-model fraction of MAT in transit delay), and `fm` (fraction metabolised through a specific pathway).

### lfsen (**canonical log-transformed drug-sensitive fraction**)
- **Type:** paper-named-param
- **Role:** Log-transformed counterpart of `fsen` for use in `ini`. Individual fraction `fsen_i = exp(lfsen + etalfsen)`.
- **Source aliases:** none.
- **Example models:** `Hien_2017_cipargamin.R`.
- **Notes:** See `fsen` for the full role description and the caveat on the log-transform-on-a-bounded-fraction encoding choice.

### lkgrow (**canonical log-transformed growth-rate parameter**)
- **Type:** paper-named-param
- **Role:** Log-transformed counterpart of `kgrow` for use in `ini`.
- **Source aliases:** none.
- **Example models:** `Hien_2017_cipargamin.R` (`lkgrow = fixed(log(0.0479))`).

### lkact (**canonical log-transformed activation-rate parameter**)
- **Type:** paper-named-param
- **Role:** Log-transformed counterpart of `kact` for use in `ini`.
- **Source aliases:** none.
- **Example models:** `Hien_2017_cipargamin.R` (`lkact = log(0.0987)`).

### mat (**canonical mean absorption time**)
- **Type:** paper-named-param
- **Role:** Mean absorption time for transit-absorption popPK parameterisations (time).
- **Source aliases:** none.
- **Example models:** `Svensson_2016_bedaquiline.R` (DDMODEL00000219), `Kovalenko_2020_dupilumab.R`.
- **Notes:** Pairs with `mtt`, `fr`, `ktr` in the mean-absorption-time / fraction-of-MAT family.

### mtt (**canonical mean transit time**)
- **Type:** paper-named-param
- **Role:** Mean transit time for a transit-absorption chain (time).
- **Source aliases:** none.
- **Example models:** transit-absorption popPK extractions.
- **Notes:** First-order transit rate constant `ktr = n_transit / mtt`. For a mean *cell* lifespan use the `mtt_<celltype>` forms below rather than bare `mtt`.

### mtt_rbc, lmtt_rbc (**canonical mean red-blood-cell lifespan**)
- **Type:** paper-named-param
- **Role:** Mean lifespan of circulating red blood cells (time). Drains a single-compartment red-cell pool at first-order rate `1 / mtt_rbc`, so the pool's mean residence time equals the lifespan. In iron / haematinic PBPK models this term is the erythrophagocytic recycling limb: senescent red cells are cleared by splenic macrophages and their haemoglobin iron returns to the `spleen` compartment.
- **Source aliases:**
  - `TRBC` -- used in `Fan_2025_iron_mouse_ironadequate_pbpk.R` and siblings ("lifespan of RBC").
  - `MTT` -- used in `Naik_2013_peginesatide.R` for the same quantity ("Mean red-blood-cell lifespan").
- **Example models:** `Fan_2025_iron_mouse_irondeficient_pbpk.R`, `Fan_2025_iron_mouse_ironadequate_pbpk.R`, `Fan_2025_iron_mouse_ironloaded_pbpk.R`, `Fan_2025_iron_ferriccarboxymaltose_rat_pbpk.R`, `Fan_2025_iron_ferriccarboxymaltose_human_pbpk.R`.
- **Notes:** Registers the explicit `mtt_<celltype>` form for red cells, matching the platelet form `mtt_pl` already used in `Boak_2014_*` and making the celltype visible without reading the label. `Naik_2013_peginesatide.R` uses bare `lmtt` for exactly this quantity and is a candidate to migrate. Distinct from `ltr` / `ltp` (`PerezRuixo_2008_epoetinAlfa.R`, `Wang_2010_romiplostim.R`), which are the lifespans of *reticulocytes* and of *precursor* cells in a multi-stage maturation chain rather than of the mature circulating cell. Where a maturation chain is divided into `n` transit compartments the per-compartment rate is `n / mtt_rbc`; in the founding examples the pool is a single compartment, so the rate is `1 / mtt_rbc`.

### fr (**canonical fraction of MAT in transit delay**)
- **Type:** paper-named-param
- **Role:** Fraction of mean absorption time accounted for by the transit-delay chain.
- **Source aliases:** none.
- **Example models:** `Svensson_2016_bedaquiline.R`.

### ktr (**canonical transit-chain rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for transit-absorption chains; equals `n_transit / mtt` for a chain of length `n_transit`.
- **Source aliases:** none.
- **Example models:** transit-absorption popPK extractions.

### ntr (**canonical transit-chain length**)
- **Type:** paper-named-param
- **Role:** Number of absorption transit compartments in a Savic (2007) transit chain (unitless, and typically non-integer because it is estimated as the shape parameter of the equivalent gamma-density input). Closes the `mtt` / `ktr` / `ntr` family: `ktr = (ntr + 1) / mtt`. Inside `model` the bare name is `ntr`; the log-transformed `lntr` form is used in `ini`, since the count is strictly positive.
- **Source aliases:**
  - `NN` -- NONMEM control-stream notation for the transit-chain shape parameter (Abdelgawad 2024 `$THETA 6 NN`, Svensson 2018 rifampicin `THETA(9)`).
  - `N`, `n_transit`, `NTR` -- equivalent paper notation.
- **Example models:** `Abdelgawad_2024_linezolid.R` (founding example -- `lntr = log(5.68)`, an estimated chain length feeding rxode2's analytical `transit`).
- **Notes:** `ntr` is the canonical name for new extractions. Do NOT use `lnn` / `nn` for a transit-chain length: the `lnn` / `nn_fix` form is reserved for the Wang and co-authors sigmoidicity exponent in specific BDE / morphine-like models, so reusing it here would be a role collision. Legacy files predating this entry (`Svensson_2018_rifampicin.R`, `Smythe_2013_gatifloxacin.R`) still carry `lnn` / `nn` and are not retrofitted. Distinct from `ktr`, which is the per-compartment rate, and from `mtt`, which is the mean time through the whole chain.

### kmet (**canonical metabolite-formation rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for in-vivo formation of an active metabolite from the parent central compartment, used when the source paper parameterises metabolite formation independently of the parent's total clearance.
- **Source aliases:** none.
- **Example models:** `Krause_2017_selexipag.R` (parent -> ACT-333679 active metabolite); `Bertin_2026_levosimendan.R` (`kmet_or1896`, the metabolite-suffixed form); `Burns_2015_tenofovir.R` (`kmet_tfvdp` = the paper's `K24`, tenofovir -> intracellular tenofovir diphosphate); `Ivaturi_2017_fludarabine.R` (`kmet_faraatp` = the paper's `Kin`, driven by the plasma f-ara-a CONCENTRATION rather than the central amount and declining as a power of time after the first dose, `e_time_kmet_faraatp`); `Li_2016_MAB2_deamidation.R` (`lkmet_deamid` = the paper's `ktr`, non-enzymatic in-vivo deamidation of a therapeutic IgG).
- **Notes:** In `Li_2016_MAB2_deamidation.R` the conversion is chemical rather than metabolic and acts at the same rate in the peripheral compartment as in central (`peripheral1` to `peripheral1_deamid`), so there the constant drains both pools. Fraction-metabolised is implicit (`kmet * Vc_parent / CL_parent`) rather than estimated as `fm`. Distinct from `k_presystemic_central_sa` and its siblings, which describe PRE-systemic (first-pass) metabolite formation out of the `presystemic` compartment rather than systemic conversion out of `central`. Also has a log-transformed primary form `lkmet` (`Krause_2017_selexipag.R`, `Koh_2025_aspirin.R`).

### k_presystemic_central (**canonical pre-systemic-to-parent-central transfer rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant carrying INTACT parent drug out of the `presystemic` compartment into the parent's `central` compartment, in oral models that resolve first-pass metabolism as an explicit structural step. Paired with `k_presystemic_central_<metab>`, the competing route that carries pre-systemically formed metabolite straight into the metabolite's central compartment; the two rate constants together determine the pre-systemic extraction ratio. Log-transformed primary form `lk_presystemic_central`.
- **Source aliases:**
  - `k23` -- Koh 2025 Table 1 / Appendix 1 micro-constant notation (pre-systemic compartment 2 to ASA central compartment 3).
- **Example models:** `Koh_2025_aspirin.R` (doi:10.2147/DDDT.S533428; k23 = 2.32 1/h, RSE 4.11%); `Santiago_2020_buprenorphine.R` (doi:10.3390/pharmaceutics12121226; the paper's K12 = 2.34 1/h, buccal compartment to buprenorphine central after sublingual dosing).
- **Notes:** Named by source-and-destination role rather than by the paper's `k23` / `k24` digits: the registered micro-constant names `k12` / `k21` / `k13` / `k31` are bound to the standard central/peripheral topology, whose numbering is fixed, whereas this paper's numbering indexes its own non-standard pre-systemic compartment, so the digits carry no transferable meaning and would silently break if a state were inserted.

### k_presystemic_central_bupg, k_presystemic_central_sa (**canonical pre-systemic metabolite-formation rate constants**)
- **Type:** paper-named-param
- **Role:** First-order rate constant carrying pre-systemically formed metabolite out of the `presystemic` compartment directly into the metabolite's `central_<metab>` compartment -- i.e. the drug that is hydrolysed / metabolised in the gut wall before ever reaching the systemic circulation. The `_sa` form is the salicylic-acid member; the general shape is `k_presystemic_central_<metab>` for any registered metabolite suffix. Log-transformed primary form `lk_presystemic_central_sa`.
- **Source aliases:**
  - `k24` -- Koh 2025 Table 1 / Appendix 1 micro-constant notation (pre-systemic compartment 2 to SA central compartment 4).
  - `K14` -- Santiago 2020 Table 4 / Figure 3 notation (buccal compartment 1 to BUP-g compartment 4).
- **Example models:** `Koh_2025_aspirin.R` (doi:10.2147/DDDT.S533428; k24 = 0.57 1/h, fixed from Dings & Lehr per Koh 2025 reference 14 to aid convergence); `Santiago_2020_buprenorphine.R` (`k_presystemic_central_bupg`, doi:10.3390/pharmaceutics12121226; K14 = 1.29 1/h, glucuronidation of sublingual buprenorphine in the buccal compartment before it reaches the circulation).
- **Notes:** Distinct from `kmet`, which is SYSTEMIC parent-to-metabolite conversion out of `central`; a model carrying both is precisely how the pre-systemic and systemic contributions are separated.

### k_5fu_form, k_bupg_form, k_dfcr_form, k_dfur_form, k_endox_form, k_gx_form, k_megx_form, k_ndmtam_form, k_norbup_form, k_norbupg_form, k_oatv_form, k_ohtam_form, k_precursor_5fu_form, k_xyl_form (**canonical formation rate constant, named for its destination**)
- **Type:** paper-named-param
- **Role:** First-order rate constant for formation of a downstream species, named for what it FORMS rather than for the pool it drains. The family shape is `k_<destination>_form`, where `<destination>` is the registered metabolite suffix (or metabolite-suffixed compartment stem) of the species on the receiving side of the flux; the log-transformed primary form is `lk_<destination>_form`. Reached for when a source parameterises a metabolic step as a rate constant on an AMOUNT rather than as a clearance -- typically because the donating pool has no identifiable volume -- and when a cascade carries two or more sequential or parallel formation steps that can only be told apart by their products. Stratum suffixes attach after the family shape (`lk_precursor_5fu_form_ctl` / `lk_precursor_5fu_form_sdt`).
- **Source aliases:**
  - `K23`, `K34` -- Urien 2005 micro-constant notation for the capecitabine cascade steps (`lk_dfur_form`, `lk_5fu_form`).
  - `K12`, `K14`, `K23` -- the lidocaine DDMoRe control stream's transfer notation (`k_megx_form`, `k_xyl_form`, `k_gx_form`).
  - `Ka,Met` -- Kim 2017 Table 2 and equations 1 and 4, the pre-systemic formation rate constant of the 5-FU precursor out of the gut compartment (`lk_precursor_5fu_form`).
  - `KConv` -- Kim 2017 Table 2 and equation 5, the conversion rate constant of the 5-FU precursor to 5-FU (`lk_5fu_form`, the same quantity Urien 2005 calls `K34`).
- **Example models:** `Urien_2005_capecitabine.R` (`k_dfcr_form` derived as `cl_dfcr / vc`, then `k_dfur_form` and `k_5fu_form` along the capecitabine -> 5'-DFCR -> 5'-DFUR -> 5-FU cascade), `NA_NA_lidocaine.R` (`k_megx_form` and `k_xyl_form` as the two parallel routes out of lidocaine central, `k_gx_form` as the onward MEGX -> GX step; the apparent parent elimination is their sum), `Kim_2017_tegafur_rat.R` (`k_precursor_5fu_form`, the pre-systemic first-pass route out of `depot` into `precursor_5fu`, estimated separately per treatment arm, and `k_5fu_form`, the shared conversion of that pool into `central_5fu`); `Santiago_2020_buprenorphine.R` (`k_bupg_form` and `k_norbup_form`, the paper's K24 and K23, as the two parallel routes out of buprenorphine central; Nor-BUP-g is formed from two pools, so its constants carry the donor as a metabolite suffix in the `<canonical>_<metabolite-suffix>` form: `k_norbupg_form_norbup` (K35, Nor-BUP -> Nor-BUP-g) and `k_norbupg_form_bupg` (K45, BUP-g -> Nor-BUP-g)), `Courlet_2020_atorvastatin.R` (`k_oatv_form`, the estimated systemic atorvastatin -> o-hydroxyatorvastatin rate constant `k23`; it is a share of the total parent elimination `cl / vc`, the remainder leaving as `k20 = cl / vc - k_oatv_form`, and is kept as a rate constant because the source estimated it as one), `Dahmane_2013_tamoxifen.R` (`k_ndmtam_form` and `k_ohtam_form`, the thesis's k23 and k24, out of tamoxifen central; endoxifen is formed from two pools, so `k_endox_form_ndmtam` (k35) and `k_endox_form_ohtam` (k45) carry the donor suffix as in Santiago 2020; every analyte shares one apparent volume and leaves at its own total apparent clearance).
- **Notes:** The pattern predates this register (in use since the Urien 2005 and DDMoRe lidocaine extractions); formalised on 2026-09-23 alongside the Kim 2017 tegafur extraction, under the maintainers' ruling of 2026-09-21 (PMC6151713). A new member may be added to the heading without a fresh naming ruling so long as `<destination>` is the registered metabolite suffix or compartment stem of the species formed. Distinct from `lcl_form_<metab>`, which is the same concept expressed as a CLEARANCE and is the preferred spelling whenever the donating compartment has a volume, so the flux can be written `cl_form_<metab> * central / vc`. Distinct from `kmet`, which names the rate constant for the pool it drains out of (`central`) and so cannot separate two parallel formation routes. Distinct from `k_presystemic_central_<metab>`, whose source is the `presystemic` compartment holding already-absorbed drug and whose destination is a metabolite `central_<metab>`; `k_precursor_5fu_form` instead drains the dosing `depot` itself as one branch of a competing-route absorption step and lands in an amount-only `precursor_<metab>` pool. Naming the constant for its destination -- rather than by the source paper's `K12` / `K23` digits -- is what keeps the name stable when a state is inserted into the cascade, the same reasoning recorded under `k_presystemic_central`.

### fm (**canonical fraction metabolised**)
- **Type:** paper-named-param
- **Role:** Fraction of parent clearance routed to an active metabolite, estimated as a structural parameter in parent-metabolite joint popPK models. Unitless, bounded in (0, 1].
- **Source aliases:** none.
- **Example models:** `Danielak_2017_clopidogrel.R` (clopidogrel -> H4 active thiol, doi:10.1007/s00228-017-2334-z), `Hadigol_2026_talazoparib_enzalutamide.R` (enzalutamide -> N-desmethyl enzalutamide, `fm <- fixed(0.634)`; doi:10.1002/jcph.70125).
- **Notes:** Distinct from `kmet` (formation rate constant): `fm` is unitless and bounded; `kmet` has rate units. **In a parent-plus-metabolite model fit to plasma observations of both species, `fm` and the metabolite's central volume are not simultaneously identifiable** -- an increase in the volume can be compensated by a decrease in `fm` at unchanged total parent clearance, so only one of the pair may be estimated. A source paper resolves this in one of two ways, and which way it chose determines whether the metabolite's compartment holds a true or an `fm`-scaled amount: either it FIXES `fm` from external information and estimates the volume freely (Hadigol 2026 fixes `fm` to 0.634 from a published enzalutamide PBPK model, having found this fit better than the alternative of assuming equal central volumes for parent and metabolite, so `central_ndmenz` holds a true amount), or it estimates apparent metabolite parameters `CLm/fm` and `Vm/fm` and never names `fm` at all (`Petain_2008_imatinib.R`, `MenonAndersen_2009_imatinib.R`, `Tuo_2025_clobazam.R`, whose metabolite compartments hold `fm`-scaled amounts but still predict the true concentration, because the same `fm` divides clearance and volume). Record which resolution the source used, because the two are not interchangeable when a downstream user changes `fm`.


### fm_125d3, fm_1ohm, fm_25d3, fm_9oh, fm_aca, fm_acmpag, fm_afhpa, fm_ap32914, fm_ap32960, fm_az5104, fm_cervix, fm_cyp1a2, fm_cyp2b6, fm_cyp2c8, fm_cyp2c9, fm_cyp3a4, fm_cyp3a5, fm_cysmer, fm_deconjugation, fm_desacetylrif, fm_fenbendazole, fm_gluc, fm_gx, fm_h4, fm_ko516_frac, fm_m1, fm_m2, fm_m27, fm_m3, fm_m3034, fm_m3g, fm_m5, fm_m6, fm_m6g, fm_megx, fm_mmae, fm_morphine, fm_morphine_raw, fm_mpag, fm_norbup, fm_norflox, fm_noxpeflox, fm_oatv, fm_odv, fm_other, fm_oxfsfn, fm_proteolysis, fm_rectum, fm_shnk, fm_sn38, fm_snk, fm_su12662, fm_sulf, fm_tam, fm_tfv, fm_ugt, fm_ugt1a1, fm_vagina (**canonical fraction metabolised by a named pathway**)
- **Type:** paper-named-param
- **Role:** Fraction of a parent drug's clearance routed to one named elimination pathway, used when a paper splits the metabolic flux across two or more identified routes instead of estimating the single `fm` above. Unitless, bounded in (0, 1]; the members of one model's split are expected to sum to 1, either explicitly or with the residual route written inline as `1 - fm_a - fm_b`. The family shape is `fm_<pathway>`, where `<pathway>` is a lowercase token naming the route -- an enzyme (`fm_cyp3a4`, `fm_cyp3a5`) or the metabolite that route forms, reusing the metabolite suffix registered in `compartment-names.md` (`fm_h4`, `fm_m3g`, `fm_m6g`).
- **Source aliases:**
  - `fmCYP3A4` -- Pei 2023 Table 1 notation for the CYP3A4 fraction (`fmCYP3A` is the Discussion's name for the CYP3A4 + CYP3A5 sum, from which `fm_other` is the complement).
  - `fmCYP3A5` -- Pei 2023 Table 1 notation for the CYP3A5 fraction.
  - `f m,CYP2B6` / `KFM2B6` -- Ashraf 2018 Table 1 / Figure 1 legend notation and the corresponding `$PK` symbol in its deposited NONMEM control stream, for the CYP2B6 fraction of S-ketamine hepatic metabolism.
  - `fmH4` -- Jung 2024 Table 3 notation for the clopidogrel H4 fraction.
  - `fmcarbo` -- Jung 2024 Table 3 notation for the clopidogrel carboxylic acid fraction; see the `cloca` metabolite suffix in `compartment-names.md`.
  - `fmothers` -- Jung 2024 Table 3 notation for the residual route, and the reason the canonical is fixed as the singular `fm_other` below.
  - `fm CYP3A4`, `fm,CYP3A4`, `fm3A4` -- the usual CYP3A4 table-row spellings.
- **Example models:** `Pei_2023_tacrolimus_pbpk.R` (`fm_cyp3a5` 0.55, `fm_cyp3a4` 0.35, `fm_other` 0.10, summing to 1 over the hepatic routes), `Franken_2015_morphine.R` (`fm_m3g` 0.55 and `fm_m6g` 0.10, with the residual route formed inline as `cl_other <- (1 - fm_m3g - fm_m6g) * cl`), `Pejcic_2024_clopidogrel.R` (`fm_h4` 0.12), `Kumar_2025_upifitamabRilsodotin.R` (`fm_afhpa` fixed at 0.525, the fraction of conjugated AF-HPA clearance that releases the free payload, taken from the recovery-corrected rat excretion fraction; the remainder is biliary and renal loss of intact conjugate), `Mitra_2026_ziftomenib.R` (`fm_ko516_frac`; see the `_frac` note below), `Jaiswal_2025_dordaviprone.R` (`fm_cyp3a4` fixed at 0.8, the remaining 0.2 being CYP2D6), `Johnson_2025_osimertinib.R` (`fm_az5104` fixed at 0.25, the CYP3A4/5-mediated conversion of osimertinib to its active N-desmethyl metabolite AZ5104; the pathway token is the `az5104` metabolite suffix already registered in `compartment-names.md`. Johnson 2025 fixes rather than estimates the fraction because it is confounded with the metabolite's apparent volume and clearance in a joint parent/metabolite model, so simulated concentrations are insensitive to its value provided the same value is used at simulation as at estimation. The sibling model `Brown_2017_osimertinib.R` carries the same 0.25 as a bare `fmet <- 0.25` constant inside `model()` rather than as a named `ini()` parameter, so its fixed-vs-estimated provenance is not machine-readable), `Asaumi_2019_repaglinide_rifampicin_pbpk.R` / `Asaumi_2019_pioglitazone_rifampicin_pbpk.R` / `Asaumi_2019_glibenclamide_rifampicin_pbpk.R` (`fm_cyp2c8` + `fm_cyp3a4`, or `fm_cyp2c9` + `fm_cyp3a4`, summing to 1 over the hepatic metabolic routes that rifampicin induces; `fm_ugt` 0.759 is rifampicin's own UGT fraction, the route its autoinduction scales), `Padavia_2024_paracetamol.R` (`fm_gluc`, `fm_sulf` and `fm_cysmer` derived in `model()` from the paper's three odds-style `clrat_<metab>` ratios as `clrat_<metab> / (1 + clrat_gluc + clrat_sulf + clrat_cysmer)`, with the residual unchanged-renal route formed inline as `f_unchanged <- 1 / partition_denom`, so all four shares sum to exactly one), `Ashraf_2018_s_ketamine_ticlopidine.R` (`fm_cyp2b6` fixed at 0.63, the CYP2B6 share of S-ketamine hepatic intrinsic clearance; this is the *inhibitable* share in a mechanistic-static DDI model rather than a route that forms a named metabolite, so the complement `1 - fm_cyp2b6` appears inline as the CYP2B6-independent floor of the interaction term instead of as an `fm_other`. The value was estimated by log-likelihood profiling against the in-vitro 0.60 of Palacharla 2018, which the source reports as the corroborating prior), `Suri_2019_brentuximab.R` (`fm_mmae` fixed to 1: the fraction of antibody-drug-conjugate elimination converted directly to the monomethyl auristatin E payload; a single-pathway member written without a residual `fm_other` because the source fixes the whole direct flux to MMAE), `Simons_2022_s_ketamine.R` (`fm_snk` fixed at 0.8 and `fm_shnk` fixed at 0.7, the fractions of the S-ketamine and S-norketamine metabolic fluxes that form S-norketamine and S-hydroxynorketamine; the paper fixes both from earlier work so that the metabolite central volumes are identifiable without a metabolite dose, and models the remainder as an unmeasured loss rather than as an `fm_other` route), `Gupta_2022_mobocertinib.R` (`fm_ap32960` fixed at 0.62 and `fm_ap32914` fixed at 0.08, the molar fractions of mobocertinib clearance forming its two active metabolites, with the residual 0.30 eliminated inline as `1 - fm_ap32960 - fm_ap32914`; the pathway tokens are the `ap32960` / `ap32914` metabolite suffixes registered in `compartment-names.md`), `Leung_2023_tenofovir.R`, `Leung_2023_emtricitabine.R` (`fm_vagina`, `fm_cervix`, `fm_rectum`: the fraction of the parent's total clearance out of each mucosal tissue that forms the intracellular TFV-DP / FTC-TP anabolite in the same tissue, the remainder `1 - fm_<tissue>` being lost in mucosal secretions; here `<pathway>` is the tissue in which the conversion happens, because the paper resolves the same anabolite in three tissues. Ratified by the maintainers 2026-11-06). `Henrich_2021_selatogrel.R` (`fm_tam` fixed at 0.22, the fraction of total ticagrelor clearance that forms the active metabolite AR-C124910XX in the literature ticagrelor PK the authors carried into their selatogrel interaction model; `tam` is the registered ticagrelor-active-metabolite suffix).
- **Notes:** A new pathway may be added to the heading without a fresh naming ruling so long as `<pathway>` is lowercase and matches the enzyme or the canonical metabolite suffix it names. Three conventions the family fixes, each of which had already drifted:

  Two members name an antibody-drug-conjugate catabolic route rather than an enzyme or a metabolite: `fm_proteolysis` and `fm_deconjugation`, the fractions of the payload freed by proteolytic degradation of the conjugate and by deconjugation that reach the systemic unconjugated-payload compartment (`Lu_2015_dcds5017a_cyno.R`: Fmp = 0.783 and Fmd = 0.0242 for MMAE, carried on the log scale as `lfm_proteolysis` and `lfm_deconjugation`, the latter with IIV `etalfm_deconjugation`). Unlike a split of parent clearance they do not sum to 1: each is the systemic share of the payload released by its own route, the remainder being payload-containing catabolites that the free-payload assay does not measure. The payload is not named in the token because the model carries one payload; a model with two payloads would append its metabolite suffix (`fm_proteolysis_mmae`).

  One member was added alongside the Sy 2018 etirinotecan pegol extraction: `fm_sn38`, the fraction of converted irinotecan that becomes SN-38 rather than APC (`Sy_2018_etirinotecanPegol.R`, carried on the log scale as `lfm_sn38` with IIV `etalfm_sn38`). The pathway token is the `sn38` metabolite suffix already registered in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. **This member establishes the "two-route split whose complement is written as a flux ratio" shape.** The two routes out of irinotecan are SN-38 (`fm_sn38` = 0.631) and APC (its complement), so the family's usual "sum to 1" expectation holds; what is unusual is how the complement reaches the ODE. Sy 2018 assume the two metabolites share one aggregate central volume (`V5 = V3`, hence `V5* = V3*`), so writing the APC arm as `(1 - fm_sn38) * kel_irinotecan * central_irinotecan` scaled by the SN-38 volume would double-count: instead the APC formation flux is expressed **relative to the SN-38 arm**, as `r_apc <- (1 - fm_sn38) / fm_sn38`. The parameter is still a fraction metabolised of total irinotecan conversion -- the ratio is a consequence of the shared volume, not a different quantity -- so it stays inside this family rather than moving to `clrat_<metab>`. A transcriber who reads the paper's printed Eq. 9 literally will drop the ratio entirely, at which point `F(irinotecan->SN38)` appears nowhere in the model and its Table 4 estimate of 0.631 +/- 0.017 is unidentifiable; that absence is the tell that the ratio belongs there.

  - **The residual route is `fm_other`, singular.** It carries the fraction eliminated by all remaining or unspecified pathways. This matches the singular `_other` member registered for the `lkp_<tissue>` / `kp_<tissue>` families (`lkp_other`, `kp_other`), and the de-facto `cl_other` used in `Smythe_2013_gatifloxacin.R` and `Franken_2015_morphine.R`. A plural `fm_others` was used earlier and is not a permitted alias.
  - **The pathway token is lowercase**, even when the source paper capitalises the metabolite (`fm_h4`, not `fm_H4`). Both spellings of the clopidogrel H4 pathway were used before this rule was set.
  - **Positional splits keep the paper's own names.** A paper that parameterises a **nested** split positionally -- `Jung_2024_clopidogrel.R`, whose `fm1` and `fm2` are carried on the logit scale as `logitfm1` / `logitfm2` -- keeps `fm1` / `fm2` rather than being recoded into `fm_<pathway>` members, because `fm1` is a share of the flux that `fm2` already selected, not a share of total clearance, so a `fm_<pathway>` name would misstate the denominator. Those names do not carry the `fm_` prefix and so are not gated.
  - **A trailing `_frac` marks a nested share**, i.e. a fraction *of `fm`* rather than of total clearance. `Mitra_2026_ziftomenib.R` splits its already-estimated `fm` between two metabolites as `k23 <- (cl / vc) * fm * (1 - fm_ko516_frac)` and `k24 <- (cl / vc) * fm * fm_ko516_frac`, so the fraction of *parent clearance* reaching KO-516 is `fm * fm_ko516_frac`, and a bare `fm_ko516` would name the wrong quantity. Use `_frac` only for this nested case; a plain `fm_<pathway>` is always a share of total clearance.

Two classes of name collide on the `fm_` prefix but are **not** members of this family and must not be read as fractions metabolised. Both are outside the gate's scope by construction, because it inspects only names bound inside `ini` and `model`:
  - `fm` also abbreviates **fat mass**, the canonical covariate `FM` in `covariate-columns.md`. `Robarge_2017_efavirenz.R` carries `fm_range = "6.3-42.7 kg (median 18.8)"` in its `population` metadata beside `ffm_range`, and its vignette's simulation chunk derives a local `fm_kg` as total body weight minus fat-free mass. Both are body composition in kg, not pathway fractions, and neither is a model parameter.
  - Source-paper notation quoted inside `label` strings and comments is prose, not a parameter name. `Svensson_2013_bedaquiline.R` labels its apparent metabolite parameters `"...CL_M2/(F*fm_M2)..."`, reproducing the paper's own capitalisation consistently with the `CL_M2` / `V_M2` / `VP1_M2` symbols in the same strings; leave such quotations as the source wrote them.

  - **A trailing `_raw` marks a pre-rescaling value.** `Ashraf_2024_codeine.R` estimates `fm_morphine_raw` as the paper's printed `f_morphine` and then applies the source's own `f/(1+f)` rescaling to obtain `fm_morphine`, so both denote a fraction metabolised to morphine but only the rescaled one is a share of total clearance. Use `_raw` only where the paper itself reports an unrescaled value alongside the rescaled one.

  Two members were added 2026-09-09 alongside the Vonk 2025 tezacaftor-ivacaftor extraction: `fm_m1` and `fm_m6`, the fractions of apparent ivacaftor clearance forming ivacaftor-M1 (0.22) and ivacaftor-M6 (0.43), both fixed rather than estimated. Both pathway tokens are registered metabolite suffixes in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. Note the boundary the same extraction illustrates: the paper's sibling tezacaftor model routes *all* parent clearance to a single metabolite, so it carries the bare `fm` (fixed at 1) rather than an `fm_m1` -- the `fm_<pathway>` family is for a split across two or more identified routes.

  One member was added 2026-09-12 alongside the Leding 2026 TBAJ-587 extraction: `fm_m3`, the relative fraction of TBAJ-587 metabolised to M3, carried on the log scale as `lfm_m3` beside the already-registered `fm_m2`. The pathway token is a registered metabolite suffix in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. **This extraction establishes the "anchored at 1" case, which is the family's third member-value shape after "summing to 1" and "fixed at 1 for a sole route".** Leding 2026 fixes *both* `fm_m2` and `fm_m3` at 1, so they sum to 2 rather than 1, because neither true fraction is identifiable without intravenous or direct-metabolite data; Table 1 footnote a records that the metabolite clearances and volumes are "additionally relative to unknown fractions metabolized", so each true fraction is absorbed into its metabolite's apparent CL and V and the `fm` is left as a pure normalisation anchor whose only estimated content is its dose and food covariate effects and (for M2) its IIV. The values summing to more than 1 does **not** move these names out of the family: the discriminator set by the `lclrat_<metab>` / `clrat_<metab>` entry below (spelled `f_clform_<metab>` until 2026-09-11) is whether the formation flux is *subtracted* from the parent, and Code S1's `DADT(2)` retains its full `-K20*A(2) = -CL/V2*A(2)` term while `K25 = CL/V2*FM3` and `K28 = CL/V2*FM2` feed the metabolites without a compensating loss. The parent's single elimination arm is therefore notionally split rather than extended, its total elimination is exactly `CL/V2`, and the denominator each `fm` divides remains total parent clearance -- which is what the `fm_` prefix claims. Contrast `Leegwater_2025_sulfamethoxazole.R`, where the formation arm genuinely sits alongside the elimination arm and so takes `clrat_nasmx` instead. When transcribing this shape, do not "repair" the mass balance by adding a loss term to the parent: that would silently rescale every apparent metabolite parameter in the source's table.

  Four members were added alongside the Ezuruike 2018 ethinylestradiol extraction: `fm_cyp1a2`, `fm_cyp2c8`, `fm_cyp2c9` and `fm_ugt1a1`, each an enzyme token and so addable without a naming ruling. `Ezuruike_2018_ethinylestradiol.R` carries the full six-way split the source's Figure 3b prints (CYP3A4 0.268, CYP2C9 0.125, CYP1A2 0.087, CYP2C8 0.013, UGT1A1 0.063, `fm_other` 0.445 for the unassigned "additional HLM" pathways). **The denominator there is hepatic metabolic clearance, not total clearance**, because the renal arm is carried separately as `lcl_renal`; the six shares consequently sum to exactly 1 over the metabolic routes only. That is the same denominator convention `Jaiswal_2025_dordaviprone.R` and `Pei_2023_tacrolimus_pbpk.R` already use, and it is the right one whenever a model resolves elimination into `lcl_renal` + `lcl_nonren` before splitting the non-renal arm by pathway -- rescaling the shares onto total clearance would make them inconsistent with the `m / hfac` well-stirred factor they multiply. State the denominator in each share's `label` (as that model does: "Share of hepatic metabolic clearance mediated by ...") so a reader cannot mistake one convention for the other.

  Two members were added 2026-09-02 alongside the Keunecke 2020 regorafenib extraction: `fm_m2` (the pre-systemically formed fraction of the dose appearing as regorafenib N-oxide) and `fm_m5` (the fraction of parent clearance forming regorafenib N-oxide N-desmethyl). Both pathway tokens are registered metabolite suffixes in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. Keunecke 2020 holds both on the **logit** scale, so `ini()` carries `logitfm_m2` / `logitfm_m5` and `model()` derives the bare `fm_m2` / `fm_m5` -- see the `logitfm` entry below for that metabolite-suffixed form.

Ten members were added 2026-08-23, the first time this gate ran over the whole modeldb: `fm_morphine` / `fm_morphine_raw` (Ashraf 2024 codeine), `fm_aca` (Demin 2025), `fm_megx` / `fm_gx` (He 2025 lidocaine), `fm_25d3` / `fm_125d3` (Tuey 2024 cholecalciferol), `fm_m3034` / `fm_m27` (Willmann 2024 elinzanetant) and `fm_1ohm` (Xie 2025 midazolam). Every pathway token was already a registered metabolite suffix in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. An eleventh name the gate caught, `fm_mass` in `Xie_2025_midazolam.R`, was NOT registered: it is `fm_1ohm` converted to a mass basis rather than a share of clearance, so it was renamed `f_mass_1ohm` and put outside the family.

  One member was added 2026-09-14 alongside the Beliveau 2026 tenofovir-alafenamide-implant extraction: `fm_tfv`, the apparent relative bioavailability of implant-derived tenofovir versus oral dosing, which multiplies the tenofovir-alafenamide-to-tenofovir formation flux in `Beliveau_2026_tenofovir_alafenamide_implant.R` and its Weibull-release sibling. The pathway token is the registered `tfv` metabolite suffix in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. **Its value is 9.24, the largest of any member, and that is the "anchored" shape established by Leding 2026 taken one step further.** Beliveau 2026 fixes every tenofovir disposition parameter to the oral literature model of Ji et al., whose `(V/F)TFV` is an oral-*apparent* volume already carrying the oral bioavailability; the single parameter the authors fitted therefore absorbs the whole implant-versus-oral difference in tenofovir availability (the Discussion measures it as a "ca. 10-fold" rise in plasma TFV exposure relative to the oral route) rather than being a true mass fraction. It passes the family's discriminator unchanged: the formation flux is *not* subtracted from the parent -- `d/dt(central)` retains its full `-kel * central` term while the metabolite receives `fm_tfv * kel * central` -- so the denominator remains total parent clearance and the name is `fm_tfv` rather than a `clrat_<metab>`. Do not "repair" the resulting mass imbalance; it is a property of the oral-apparent parameterisation the source inherited, and removing it would silently rescale every tenofovir and tenofovir-diphosphate prediction by a factor of nine. The one naming caveat worth carrying forward: the source's own name for this quantity is `Frel`, and a reader who greps for a bioavailability will not find it under `fm_`; the model file and its vignette both record the mapping explicitly.

`fm_fenbendazole` and `fm_oxfsfn` come from `Assmus_2026_oxfendazole.R`, and they carry different denominators in the same file, following the `fm_m5` / `fm_m2` pairing of `Keunecke_2020_regorafenib_phase1.R`. `fm_fenbendazole` is a share of systemic oxfendazole clearance (the paper's `f M`, Code S1 `FM`, fixed at 0.5 for identifiability), with the sulfone route written inline as `1 - fm_fenbendazole`. `fm_oxfsfn` is the first-pass fraction of the absorbed dose converted to oxfendazole sulfone before reaching the systemic circulation (the paper's `f FP`, Code S1 `FFP`), held on the logit scale as `logitfm_oxfsfn` with IIV `etalogitfm_oxfsfn`, so its denominator is the absorbed dose, not clearance. Both pathway tokens are registered metabolite suffixes in `compartment-names.md`.

`fm_9oh` comes from `Lindauer_2025_risperidone_oral.R` and has the same first-pass denominator as `fm_oxfsfn`: it is the fraction of the absorbed oral risperidone dose that reaches the circulation as 9-hydroxyrisperidone (the source's `FP`), the rest entering as risperidone, which is then converted systemically through a separate formation clearance `lcl_form_9oh_<phenotype>`. Its typical value depends on CYP2D6 phenotype, so it is held on the logit scale as `logitfm_9oh_em` / `logitfm_9oh_im` / `logitfm_9oh_pm`, multiplexed by `CYP2D6_IM` and `CYP2D6_PM` inside `model`, with one shared logit-scale IIV `etalogitfm_9oh`.

Two members were added 2026-09-23 alongside the Bulitta 2019 pefloxacin extraction: `fm_norflox` and `fm_noxpeflox`, the fractions of pefloxacin **non-renal** clearance forming norfloxacin and pefloxacin N-oxide. Both pathway tokens are registered metabolite suffixes in `compartment-names.md`, which is the condition this heading sets for adding one without a naming ruling. Two features of this pair are worth carrying forward. First, the denominator is the **non-renal arm**, not total clearance: the source splits clearance into renal and non-renal components first (`lcl_renal` / `lcl_nonren`) and only then partitions the non-renal arm, so each `fm` divides `cl_nonren` and the two sum to well under 1 (0.352 in healthy volunteers, 0.445 in patients with CF), the balance leaving as unmeasured non-renal elimination. That is the `1 - fm_a - fm_b` residual shape this heading already allows, written implicitly rather than as an `fm_other`, because the source carries no state for the residual route. Second, the values are **group-specific**: each fraction has a healthy-volunteer and a CF typical value, held on the logit scale as `logitfm_norflox` / `logitfm_norflox_cf` and multiplexed by `DIS_CF` inside `model`, so the bare `fm_norflox` that this gate inspects is the per-subject derived value rather than a single estimate. Following the `logitfm` entry below, the `_ind` intermediate is kept on its own line. Enforced mechanically by `.checkFmFamily` in `R/checkModelConventions.R`, which raises an error-severity `fm_family` issue for any `fm_`-prefixed name bound in a model's `ini` or `model` block that is not registered in this heading, so `buildModelDb` fails rather than shipping a new spelling. Adding a pathway means adding it to the heading above -- that is the enumerating step.

Two members were added alongside the Saqr 2025 mycophenolate extraction: `fm_mpag` (0.87) and `fm_acmpag` (0.13), the fixed molar fractions of mycophenolic acid metabolic clearance forming the 7-O-glucuronide and the acyl-glucuronide (`Saqr_2025_mycophenolic_acid.R`). Both pathway tokens are registered metabolite suffixes in `compartment-names.md`, and the two members sum to 1, so no `fm_other` route is carried.

`fm_norbup` (`Gu_2023_buprenorphine.R`) is the fraction of the whole buprenorphine clearance forming norbuprenorphine. It is a derived value in `model`: the bare `fm` is the estimated-scale `ini` parameter, fixed to 1 because without intravenous data only apparent metabolite parameters are identifiable, and `fm_norbup = fm * e_dose16_fm^(DOSE_BPN_SL_MG == 16)` carries the 1.98-fold increase in the 16 mg group, so `fm_norbup` exceeds 1 there and is an apparent ratio rather than a probability.

One member was added alongside the Wang 2022 venlafaxine extraction: `fm_odv`, the fraction of the absorbed venlafaxine dose converted to O-desmethylvenlafaxine pre-systemically (the paper's `FP`), estimated directly on the linear scale. It follows the `fm_m2` precedent of Keunecke 2020 for a first-pass formation fraction of the dose; the systemic VEN-to-ODV conversion carries no `fm_` because all apparent VEN clearance forms ODV in that model (`Wang_2022_venlafaxine.R`).

One member was added alongside the Maggs 2026 rifampicin extraction: `fm_desacetylrif`, the fraction of the absorbed rifampicin dose converted to 25-desacetyl rifampicin pre-systemically. The source estimates the complement, `FP` = 0.981 ('fraction absorbed without first-pass metabolism'), so the packaged value is `1 - FP` = 0.019; the structure is otherwise the `fm_odv` one of Wang 2022, with all systemic rifampicin clearance forming the metabolite (`Maggs_2026_rifampicin.R`). `Sundell_2021_rifampicin.R` uses the same name in the family's general sense: the fraction of systemic rifampicin clearance that forms 25-desacetylrifampicin (Sundell 2021 Table 3 'F m' = 0.71), the rest leaving by a second, unobserved route; it has no pre-systemic conversion.

`fm_oatv` (`Courlet_2020_atorvastatin.R`) is the fraction of the absorbed atorvastatin dose that reaches the circulation as o-hydroxyatorvastatin presystemically (the source's `FRator-oOH`), held on the logit scale as `logitfm_oatv` with IIV `etalogitfm_oatv` and a boosted-antiretroviral shift. Its denominator is the absorbed dose, as for `fm_9oh` and `fm_oxfsfn`: one depot drains at the total `ka`, `(1 - fm_oatv) * ka` into atorvastatin `central` and `fm_oatv * ka` into `central_oatv`. The systemic conversion in the same model is the rate constant `k_oatv_form`, not an `fm`.

`fm_su12662` (`Liu_2026_sunitinib.R`) is the fraction of the sunitinib dose that reaches the circulation as SU12662, fixed to 0.21 (carried on the log scale as `lfm_su12662` with IIV `etalfm_su12662` and a sex effect). The pathway token is the registered `su12662` metabolite suffix. Its denominator is the dose, like `fm_9oh` and `fm_odv`: the paper gives SU12662 its own first-order input depot dosed with `F * fm_su12662` of the sunitinib dose, rather than a formation clearance from the parent's central compartment.

`fm_luaa34443` (`Frederiksen_2021_vortioxetine.R`) is the fraction of the vortioxetine dose converted to Lu AA34443 pre-systemically (the paper's `Fmet`, 0.190, attributed to gut-wall CYP2D6). The dose lands in `depot`, which empties at a fixed 100 /h: `fm_luaa34443` of it into the metabolite absorption depot `depot_luaa34443` and the rest into `transit1`, from which intact vortioxetine is absorbed. Its denominator is the dose, as for `fm_odv` and `fm_su12662`; the systemic conversion in the same model is the formation-clearance arm `lcl_met`, not an `fm`.

### fm_mmae_ns, fm_mmae_mm, fm_dxd_ns, fm_dxd_t, fm_dxd_mm, lfm_dxd_ns, lfm_dxd_t, lfm_dxd_mm (**canonical pathway-specific payload-formation fractions of ADC elimination**)
- **Type:** paper-named-param
- **Role:** Fraction (or relative scaling factor) of one ADC elimination pathway's flux that forms the released payload, named `fm_<payload>_<pathway>`: `<payload>` is a registered payload suffix (`mmae`, `dxd`) and `<pathway>` the ADC clearance route -- `ns` nonspecific (linear), `t` target-mediated, `mm` Michaelis-Menten. Log-scale forms carry the `l` prefix (`lfm_dxd_ns`, bare `fm_dxd_ns` in `model()`).
- **Source aliases:**
  - `FR1`, `fr1` -> `fm_mmae_ns`; `FR2`, `fr2` -> `fm_mmae_mm` -- Gibiansky 2022 Table 2 theta15 / theta16.
  - `Frac_ns`, `Frac_t`, `Frac_mm` (`lfracns`, `lfract`, `lfracmm`) -> `lfm_dxd_ns`, `lfm_dxd_t`, `lfm_dxd_mm` -- Lee 2023 Table 5 theta18 / 21 / 22.
- **Example models:** `Gibiansky_2022_tisotumab.R` (`fm_mmae_ns` 0.0205, `fm_mmae_mm` 0.0508); `Lee_2023_patritumab.R` (`lfm_dxd_ns` fixed log(1) as the identifiability anchor, `lfm_dxd_t` and `lfm_dxd_mm` log(0.272); covariate effects `e_<cov>_fm_dxd_ns`). Both renamed 2026-12-02.
- **Notes:** Registered 2026-12-02 (operator ruling, sidecar maint-mab-canonical-renames q4, option B). Extends the `fm_<metab>` family with a pathway token. Lee's factors are relative (anchored at 1), not bounded fractions, which is why they stay on the log scale. Not `fr`, which is the fraction of MAT in a transit delay.

### logitfm (**canonical logit-transformed fraction metabolised**)
- **Type:** paper-named-param
- **Role:** Logit-transformed fraction of parent clearance routed to an active metabolite. Used when the source paper's estimation routine holds FM on the logit scale so that FM is bounded in (0, 1) regardless of covariate + eta combinations. Inside `model` the bare form is `fm = 1 / (1 + exp(-logitfm_ind))` where `logitfm_ind` collects the fixed effect, covariate shifts, and IIV on the logit scale.
- **Source aliases:** `FRM2` / `FRM5` -- Keunecke 2020 notation for the two regorafenib metabolite formation fractions, both reported on the logit scale.
- **Example models:** `Mitra_2026_ziftomenib.R` (base `logitfm <- fixed(0.14)` corresponding to `logit^-1(0.14) = 0.535`; additive shift `e_dis_healthy_logitfm = -1.62` on the logit scale for the healthy-volunteer cohort; IIV `etalogitfm ~ 0.280` on the logit scale), `Keunecke_2020_regorafenib_phase1.R` / `Keunecke_2020_regorafenib_phase3.R` (metabolite-suffixed `logitfm_m2 = -0.355` and `logitfm_m5 = -1.09`, whose inverse-logits reproduce the paper's stated 41% and 25%), `Assmus_2026_oxfendazole.R` (metabolite-suffixed `logitfm_oxfsfn = logit(0.0549)`, the first-pass fraction of absorbed oxfendazole converted to oxfendazole sulfone, with `etalogitfm_oxfsfn ~ 0.192`).
- **Metabolite-suffixed form:** when a paper splits the flux across named routes AND holds each on the logit scale, take the metabolite suffix on the `logitfm` root -- `logitfm_<metab>`, with IIV `etalogitfm_<metab>` and the individual logit-scale value collected as `logitfm_<metab>_ind` before the inverse-logit. The bare `fm_<metab>` derived inside `model()` must be registered in the `fm_<pathway>` heading above, because that is the name the `.checkFmFamily()` gate inspects.
- **Notes:** Follows the `logit`-transform-prefix family (`logitffo`, `logitemax`) applied to the existing `fm` canonical root. Keep the `_ind` intermediate on its own line: folding the eta into the inverse-logit expression (`1 / (1 + exp(-(logitfm + etalogitfm)))`) breaks rxode2's mu-referencing detection and raises "some etas defaulted to non-mu referenced". Prefer `logitfm` (paper's logit encoding) over `lfm` (log encoding) when the source paper's NONMEM control stream stores FM on the logit scale, because a log-scale encoding of a bounded quantity can leak above 1 under moderate eta or covariate values.


### logitfrehc (**canonical logit-transformed fraction of a biliary-excreted metabolite recirculated to the parent**)
- **Type:** paper-named-param
- **Role:** Logit-scale fraction of a glucuronide (or other conjugate) metabolite's elimination that runs through the enterohepatic loop and returns as parent, rather than being cleared systemically: `FrEHC = kbm / (kbm + kel_<metab>)`. Held on the logit scale so covariate and eta shifts keep it in (0, 1). Inside `model()` collect the fixed effect, covariate terms and eta on their own line as `logitfrehc_ind`, take `frehc <- expit(logitfrehc_ind)`, and derive the biliary rate as `kbm <- frehc * kel_<metab> / (1 - frehc)`. IIV is `etalogitfrehc`, added on the logit scale.
- **Source aliases:**
  - `FrEHC` -- Saqr 2025 main text Eq.1-4 and Table 3.
- **Example models:** `Saqr_2025_mycophenolic_acid.R` (founding example; `logitfrehc = logit(0.39)` for MPAG recirculating to mycophenolic acid at median stool-community abundances; covariate terms `e_stool_community_bacteroides_uniformis_pct_frehc` = 0.19 and `e_stool_community_bacteroides_vulgatus_pct_frehc` = 0.10 on the log abundance ratios; `etalogitfrehc` = 0.584 from the tabled CV 89.1 %).
- **Notes:** Follows the `logit` transform prefix applied to the paper's own symbol, as `logitfm` and `logitfrel` do. It is the fraction of the *metabolite's* elimination that recirculates, not a fraction of the dose and not `fm` (the fraction of parent clearance forming the metabolite): the parent-equivalent share of exposure returned by the loop is `fm_<metab> * frehc`, which is how Saqr 2025's 34 % EHC share of the MPA AUC arises from `1 / (1 - 0.87 * 0.39)`. `Jiao_2008_mycophenolic_acid.R` carries a related EHC extent as `lehcp` on the log scale, which predates this entry.

### lclrat_<metab>, clrat_<metab> (**canonical ratio of a named elimination route's clearance to the parent's unchanged-elimination clearance**)
- **Type:** paper-named-param
- **THIS IS A RATIO, NOT A CLEARANCE.** Unitless and unbounded above, despite the `cl` root. The root is there because the quantity is built from two clearances; the `rat` token is what carries the units. Do not confuse it with the three `cl`-rooted names that ARE clearances in volume/time: `lcl_<metab>` (the parent-to-metabolite FORMATION clearance, e.g. `lcl_gluc` in `vanRongen_2016_acetaminophen.R`), `lcle_<metab>` (the metabolite's OWN elimination clearance, e.g. `lcle_gluc` in the same model), and `lcl_form_<metab>` (formation clearance under the older spelling). A model may legitimately carry `clrat_gluc` and `cl_gluc` side by side -- the first unitless, the second in L/h -- and `Padavia_2024_paracetamol.R` does exactly that.
- **Role:** The clearance of one named elimination route divided by the clearance of the parent's UNCHANGED (non-metabolic) elimination route, in a model where the routes are PARALLEL first-order losses from the parent compartment. Two encodings occur and both belong here:
  - **Elimination-arm parameterised** (the parent's estimated `cl` IS the unchanged arm): the ratio multiplies it, `kform <- clrat_<metab> * cl / vc` alongside `kel <- cl / vc`, so total parent elimination is `(1 + clrat_<metab>) * cl / vc`.
  - **Total-clearance parameterised** (the parent's estimated `cl` is the TOTAL): the ratios form a partition, `fm_<metab> <- clrat_<metab> / (1 + sum(clrat_*))`, and each route's clearance is `cl * fm_<metab>`. The unchanged route's own ratio against itself is the `1` in that denominator.
  The two are the same quantity re-arranged; `cl` means different things beside them, so read which encoding a model uses before reusing a value.
- Use the log form `lclrat_<metab>` in `ini()` when the ratio is estimated (positivity, and mu-referencing for `etalclrat_<metab>`), with the bare `clrat_<metab>` derived in `model()`. Use the bare form directly in `ini()` when the value is fixed. The `<metab>` token must be a registered metabolite suffix in `compartment-names.md`.
- **Source aliases:**
  - `0.4 x CL` -- the Leegwater 2025 Table 3 row "Conversion parent metabolite", and the `K23 = 0.4*CL/V2` line of that paper's supplementary ADVAN5 control stream.
  - `t1` / `t2` / `t3` -- Padavia 2024 Methods 2.4 notation for the three partition parameters. Bare `t1` is NOT usable as a canonical: it reads as a time and already names a local eigenvalue intermediate in `Knebel_2013_atorvastatin.R`.
- **Example models:** `Leegwater_2025_sulfamethoxazole.R` (founding example; `clrat_nasmx <- fixed(0.4)`, elimination-arm parameterised, doi:10.1002/cpt.3421), `Padavia_2024_paracetamol.R` (`lclrat_gluc` / `lclrat_sulf` / `lclrat_cysmer` = the paper's t1 / t2 / t3, total-clearance parameterised, estimated with IIV on two of the three and a gestational-age effect `e_ga_clrat_gluc` on the first, doi:10.1007/s40262-024-01439-3).
- **Notes:** **Deliberately outside the `fm_<pathway>` family, and the distinction is load-bearing.** A `fm_<pathway>` name is by definition a share of TOTAL clearance and its members are expected to sum to 1; this quantity is a ratio to one arm of the total, so the implied share of total clearance is `f/(1+f)` -- 0.4 becomes 0.286 in the founding example. Naming it `fm_nasmx` would overstate the metabolised fraction by 40%. This is the same distinction the register already drew when `Xie_2025_midazolam.R`'s mass-basis quantity was renamed out of the family to `f_mass_1ohm`, and it is the rename that `.checkFmFamily()`'s own diagnostic recommends ("If the parameter is not a fraction metabolised, rename it so it does not claim the `fm_` prefix"). Reach for `fm` / `fm_<pathway>` whenever the paper's parameter really is a share of total clearance (the parent's single elimination arm is then split, not extended); reach for this name only when the route sits ALONGSIDE a separately-parameterised unchanged-elimination arm. Beware that a paper may describe its own parameter in the looser language -- Leegwater 2025's Methods calls 0.4 "40% of the total sulfamethoxazole clearance" while its control stream implements the parallel-arm form; the control stream, not the prose, decides which name applies.

  A paper whose ratios must stay primary cannot be rewritten onto `fm_<pathway>` or onto the pathway clearances. In Padavia 2024 the etas sit on t1 and t2 individually and propagate non-linearly to all four fractions through the shared denominator, so an eta on a derived `fm_` or on a derived `cl_<metab>` cannot reproduce the published random-effects structure. That is why the ratio needs a canonical of its own rather than being folded into a clearance name.

  Spelled `f_clform_<metab>` from its registration on 2026-09-07 until 2026-09-11, when it was renamed here and in `Leegwater_2025_sulfamethoxazole.R`: `form` reads as *formulation* at least as readily as *formation*, and the `cl`-rooted spelling groups the name with the clearance vocabulary it is built from. `git log` is the record of the rename.

### lfprat_<metab>, fprat_<metab> (**canonical ratio of a first-pass formation route's flux to the flux of parent reaching the systemic circulation unchanged**)
- **Type:** paper-named-param
- **THIS IS A RATIO, NOT A FRACTION.** Unitless and unbounded above. A `fprat_` value of 0.953 does NOT mean 95.3% of the oral dose takes that route; the share it implies is `fprat_<metab> / (1 + sum(fprat_*))`, so 0.953 becomes 0.355 in the founding example. Naming such a quantity `fm_<pathway>` or `ffo_<metab>` would overstate the first-pass share by roughly a factor of the denominator, which is the same misreading the `lclrat_<metab>` entry above exists to prevent.
- **Role:** The pre-systemic sibling of `lclrat_<metab>`. It is the odds of one first-pass route against the route that delivers unchanged parent to the systemic circulation, for a model in which an oral dose is partitioned at absorption between bioavailable parent, one or more pre-systemically formed metabolites, and (optionally) a residual lost route. The partition is formed exactly as in the total-clearance encoding of `lclrat_<metab>`: the bioavailable share is `1 / (1 + sum(fprat_*))` and each route's share is `fprat_<metab> / (1 + sum(fprat_*))`, so all shares sum to exactly one by construction and the "sum of bioavailable and first-pass fractions is at most 1" constraint such papers describe is satisfied automatically rather than by a penalty.
- **Distinguished from `lclrat_<metab>` by the DENOMINATOR, and the distinction is load-bearing.** `lclrat_<metab>` is a ratio against the parent's unchanged-ELIMINATION clearance, for parallel first-order losses out of the parent's central compartment; its members describe systemic metabolism. `lfprat_<metab>` is a ratio against the bioavailable-parent route out of the oral DEPOT, before any systemic disposition, and its members describe extraction during absorption. A single model may legitimately carry both, plus genuine `fm_<pathway>` values for the systemic split -- the founding example carries `fm_m3g` / `fm_m6g` for the systemic fractions of morphine clearance alongside `lfprat_m3g` / `lfprat_m6g` for the first pass, and those are different quantities with different denominators that are NOT expected to agree. Reusing the `clrat_` root for a first-pass partition would put two different denominators under one name, so the roots are kept separate.
- Use the log form `lfprat_<metab>` in `ini()` when the ratio is estimated (positivity, and mu-referencing for `etalfprat_<metab>`), with the bare `fprat_<metab>` derived in `model()`. Use the bare form directly in `ini()` when the value is fixed. The `<metab>` token must be a registered metabolite suffix in `compartment-names.md`, with the one exception below.
- **The residual route is `lfprat_other` / `fprat_other`, singular.** A first-pass partition often carries a member that is neither the bioavailable parent nor any measured metabolite -- dose lost to unabsorbed, gut-wall, or otherwise unaccounted routes. That member takes `_other`, which is a route token rather than a metabolite suffix and is therefore exempt from the registered-suffix requirement above. This matches the singular `_other` already registered for `fm_<pathway>` (`fm_other`) and for the partition-coefficient families (`lkp_other`, `kp_other`). A plural `_others` is not a permitted alias.
- **Source aliases:**
  - `theta1` / `theta2` / `theta3` -- Oosten 2017 Table 3 footnote b notation for the three odds parameters (`theta2` is the M3G route, `theta1` the M6G route, `theta3` the residual). Bare `theta<n>` is not usable as a canonical: it is the opaque positional form the conventions forbid elsewhere, it is unsearchable across the registry, and it does not name the quantity's family.
  - `F 1p, met`, `F1p,M3G`, `F1p,M6G` -- the same paper's names for the DERIVED shares, not for these ratios. Those are the `f1p_<metab>` intermediates computed inside `model()`; do not transcribe a printed `F1p` value onto an `fprat_` name.
- **Example models:** `Oosten_2017_morphine.R` (founding example; `lfprat_m3g` = theta2 = 0.953, `lfprat_m6g` = theta1 = 0.170, `lfprat_other` = theta3 = 0.565, reproducing the paper's published `F_oral` 0.372, `F1p,M3G` 0.355 and `F1p,M6G` 0.0631 with a residual lost share of 0.210; estimated with IIV on two of the three, doi:10.1007/s40262-016-0471-7).
- **Notes:** **A paper whose ratios must stay primary cannot be rewritten onto the derived shares.** This is the same argument the `lclrat_<metab>` entry records for `Padavia_2024_paracetamol.R`: in the founding example the etas sit on theta1 and theta3 individually and propagate non-linearly to ALL FOUR shares through the shared denominator, so an eta placed on a derived `f1p_<metab>` or on a derived bioavailability cannot reproduce the published random-effects structure. That is why the ratio needs a canonical of its own rather than being folded into `lfdepot` or into an `fm_` name.

  Note also that the first-pass shares are NOT expected to equal the systemic fractions metabolised, and a reviewer should not treat a mismatch as a transcription error. The founding example's Discussion says so explicitly: the fraction of an oral dose converted to a metabolite during the first pass depends on whether metabolism also occurs in the intestinal wall, on whether total clearance equals hepatic clearance, and on the blood-to-plasma ratio of the parent -- none of which constrain it to the systemic `fm_`. Oosten 2017 estimates `F1p,M3G` = 0.355 against a systemic `fm_m3g` of 0.57, and reports that gap as a finding.

### lq_milk (**canonical log-transformed central-to-breast-milk inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Apparent inter-compartmental clearance between a central compartment and its paired `milk` compartment in a lactation-transfer model (volume / time). Extends the existing `lq` family with a destination token, on the same principle as the `kin_<compartment>` / `kout_<compartment>` family: the canonical bare `lq` / `lq2` mean exchange with `peripheral1` / `peripheral2` specifically, so reusing them for a breast-milk compartment would silently mislead. The bare form `q_milk` is used inside `model`.
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine.R`, `Wattanakul_2024_primaquine_motherinfant.R` (`Q/F = 0.400 L/h`, shared between primaquine and carboxyprimaquine per Wattanakul 2024 Table 2 footnote c; the source paper assumed and encoded `Q/F_CPQ = Q/F_PQ`).
- **Notes:** Metabolite forms take the standard suffix (`lq_milk_<metab>`) when a paper estimates the parent and metabolite transfer clearances separately.

### lcl_milk (**canonical log-transformed lactation-route clearance from mother to breastfed infant**)
- **Type:** log-transformed-pk
- **Role:** One-way clearance (volume / time) carrying drug or tracer out of the mother's central compartment and into the breastfed infant through breast milk, in a dyad model that lumps milk with the maternal central compartment instead of carrying a separate `milk` state. It is the lactation arm of the mother's total clearance, on the same principle as the route-specific arms `lcl_renal` and `lcl_nonren`: the mother's total elimination contains it, and only this arm delivers to `infant_central`. Inside `model()` the bare `cl_milk` gives the transfer rate constant `kmilkinf <- cl_milk / vc`.
- **Source aliases:**
  - `CLmb` -- Liu 2019 (J Pharmacokinet Pharmacodyn) Eq. 2, 'water clearance from mother to infant'.
- **Example models:** `Liu_2019_deuterium.R` (deuterium oxide dose-to-the-mother model; `CLmb = 0.733 L/day` population mean, log-scale mean -0.33 with 20.1% between-subject variability, correlated 0.99 with the infant clearance `lcl_infant`; for a water tracer it equals the infant's breast-milk WATER intake, so milk intake is `cl_milk / 0.889` kg/day), `Liu_2019b_deuterium.R` (the same structure refitted to 565 pairs from nine countries; log-scale mean -0.36 with between-subject SD 0.31, base-model posterior).
- **Notes:** Not an alias of `lq_milk`, which is a two-way exchange with a separate `milk` compartment, nor of `kmilkinf`, which is a rate constant applied to a milk AMOUNT. Use `lcl_milk` when the source estimates the lactation transfer as a clearance from the maternal body pool.

### lq_elf (**canonical log-transformed central-to-lung-ELF inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance between a central compartment and the lung epithelial-lining-fluid space (volume / time). Second member of the `lq_<destination>` family founded by `lq_milk`, for the same reason: the bare `lq` / `lq2` mean exchange with `peripheral1` / `peripheral2` specifically, so a lung-ELF exchange needs its own destination token. The bare form `q_elf` is used inside `model`. Note that the exchange is generally NOT symmetric in rate -- `q_elf` is a clearance applied to whichever compartment the drug is leaving, so the ELF-to-central micro-constant is `q_elf / v_elf` while the central-to-ELF one is `q_elf / vc`.
- **Source aliases:** `Q1` -- Kurup 2024 Table 1 ("Intercompartmental clearance ELF - central") and supplement eqs. (1)-(4).
- **Example models:** `Kurup_2024_DZIF10c.R` (`Q1 = 3.68e-5 L/h` at WT = 70 kg, allometrically scaled with a fixed exponent of 0.85); `Li_2025_polymyxinB.R` (`Q = 0.03 L/h`, symmetric plasma-ELF exchange, no regional pools).
- **Notes:** Applies whether the ELF space is carried as the bare `elf` compartment alone or as `elf` plus regional `elf_<region>` pools that share one volume; in the founding example one clearance serves all three pools.

### lcl_elf (**canonical log-transformed lung-ELF loss clearance**)
- **Type:** log-transformed-pk
- **Role:** First-order clearance of drug out of the lung epithelial-lining-fluid space by a route that is not distribution into the systemic circulation (volume / time) -- mucociliary escalator transport, local catabolism, or swallowing. It is a clearance FROM the `elf` compartment, so it is deliberately NOT one of the `lcl_<arm>` names (`lcl_renal`, `lcl_nonren`, `lcl_hemodialysis`,...), all of which are additive arms of the CENTRAL clearance. Reading it as an arm of `cl` would misplace the sink by a whole compartment. The bare form `cl_elf` is used inside `model()`, and the loss micro-constant is `cl_elf / v_elf`.
- **Source aliases:** `CL_L`, `CLL` -- Kurup 2024 Table 1 ("Clearance from ELF (IT/INH)") and supplement eqs. (1)-(2).
- **Example models:** `Kurup_2024_DZIF10c.R` (`CL_L = 0.000412 L/h` at WT = 70 kg; the paper attributes it to mucociliary clearance and it is what gives an inhaled dose its ~2.5-day effective lung half-life against the ~20-day systemic half-life); `Li_2025_polymyxinB.R` (`CL3 = 0.186 L/h`, power albumin covariate).
- **Notes:** A model that resolves several distinct non-systemic lung sinks should suffix them further rather than overload this name.

### lcl_elf_total (**canonical log-transformed TOTAL clearance out of the lung-ELF space**)
- **Type:** log-transformed-pk
- **Role:** First-order clearance of drug out of the lung epithelial-lining-fluid space by ALL routes together (volume / time) -- transfer into the systemic circulation plus every non-systemic loss (mucociliary transport, local catabolism, swallowing). The total ELF loss micro-constant is `cl_elf_total / v_elf`. When the source also reports the systemic share as a first-order transfer constant `k_elf_central`, that share is part of the total, not added to it: `d/dt(elf) <- -cl_elf_total / v_elf * elf` and `d/dt(central) <- k_elf_central * elf - ...`, and the non-systemic remainder is derived in `model()` as `cl_elf <- cl_elf_total - k_elf_central * v_elf`. The bare form `cl_elf_total` is used inside `model()`.
- **Source aliases:** `ELF clearance` -- Deshpande 2025 Table 5 ('ELF clearance in L/h 0.68 x 10-2'), printed alongside 'Ka (from lung to systemic) 1.002'.
- **Example models:** `Deshpande_2025_tigecycline.R` (founding example; 0.0068 L/h with V_ELF = 0.0007 L and Ka = 1.002 1/h, so about 10% of an inhaled dose reaches the systemic circulation).
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC12647067). Distinct from `lcl_elf`, which is ONLY the non-systemic loss and is added to a separate systemic transfer; reading a total ELF clearance as `lcl_elf` double-counts the systemic leg. Use this name when the source's ELF clearance must cover the systemic transfer for its own derived outputs to hold: in the founding example the Table 5 mean lung AUC0-24 values (1,520 / 4,559 / 6,079 mg*h/L at 10 / 30 / 40 mg) equal `Dose / cl_elf_total` inflated by the log-normal mean factor within 0.3%, while the additive reading (`cl_elf / v_elf + k_elf_central`) falls about 10% short.

### lv_elf (**canonical log-transformed lung-ELF volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of the lung epithelial-lining-fluid space (volume). Needed because the bare volume canonicals `lvc` / `lvp` / `lvp2` / `lvp3` are reserved for the central and numbered peripheral compartments of a classical-PK model, and an ELF volume is a named physiological space rather than a peripheral compartment. The bare form `v_elf` inside `model` predates this entry -- it is already used as a hardcoded physiological constant in `Parmar_2023_spectinamide_1599_mouse_pbpk.R` -- so this registers the `l`-prefixed `ini` form for models that estimate it.
- **Source aliases:** `V_L`, `VL` -- Kurup 2024 Table 1 ("ELF compartment volume") and supplement eqs. (1)-(3), (6).
- **Example models:** `Kurup_2024_DZIF10c.R` (`V_L = 0.0364 L` at WT = 70 kg, estimated; allometrically scaled with a fixed exponent of 1). Bare-form precedent: `Parmar_2023_spectinamide_1599_mouse_pbpk.R` (`v_elf = 1.00e-5 L`, a fixed mouse physiological constant); `Li_2025_polymyxinB.R` (`V3 = 0.896 L`, power age covariate).
- **Notes:** When a model carries regional `elf_<region>` pools alongside the bare `elf`, a single `v_elf` normally serves all of them and the whole-lung ELF concentration is the summed amount over that one volume; a model that gives each region its own volume should register `lv_elf_<region>` names.

### lv_peritoneum (**canonical log-transformed peritoneal-cavity volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of distribution of the peritoneal-cavity fluid compartment (`peritoneum`) in models that resolve peritoneal fluid as a kinetically distinct space (volume). Parallel to `lv_elf`; bare form `v_peritoneum` is used inside `model()`.
- **Source aliases:** `V2`, `V2pop` -- Carrie 2024 Figure 2, Equation 2, and Table 3 ("peritoneal volume of distribution", 5 L).
- **Example models:** `Carrie_2024_tazobactam.R`.
- **Notes:** Distinct from `lvp` / `lvp2`, which name generic peripheral compartments.

### lq_peritoneum (**canonical log-transformed central-to-peritoneum inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Bidirectional inter-compartmental distribution clearance between `central` and `peritoneum` (volume / time). Member of the `lq_<destination>` family (`lq_milk`, `lq_elf`, `lq_vitreous`); bare form `q_peritoneum` is used inside `model()`, yielding transfer micro-constants `q_peritoneum / vc` (central to peritoneum) and `q_peritoneum / v_peritoneum` (peritoneum to central).
- **Source aliases:** `Q`, `Qpop` -- Carrie 2024 Figure 2, Equation 2, and Table 3 ("intercompartmental clearance", 20 L/h for tazobactam).
- **Example models:** `Carrie_2024_tazobactam.R`.
- **Notes:** Distinct from `lq` / `lq2`, which name exchange with generic peripheral compartments.

### lcl_peritoneum (**canonical log-transformed peritoneal-cavity loss clearance**)
- **Type:** log-transformed-pk
- **Role:** First-order non-systemic elimination clearance directly out of the `peritoneum` compartment (volume / time), such as vacuum-assisted wound closure (VAC) drainage loss in open-abdomen patients. Parallel to `lcl_elf`; bare form `cl_peritoneum` is used inside `model()`, with loss micro-constant `cl_peritoneum / v_peritoneum` and IIV `etalcl_peritoneum`.
- **Source aliases:** `Cl2`, `Cl2pop` -- Carrie 2024 Figure 2 (`Cl2 = V2 * k20`), Equation 2, and Table 3 ("peritoneal compartment clearance", 3.003 L/h for tazobactam).
- **Example models:** `Carrie_2024_tazobactam.R`.
- **Notes:** Clearance FROM `peritoneum` rather than an additive arm of central clearance `cl`.

### lq_vitreous (**canonical log-transformed ocular clearance between the vitreous and the central compartment**)
- **Type:** log-transformed-pk
- **Role:** Bidirectional distribution clearance (volume / time) between the vitreous humor of an eye and the central compartment: `d/dt(vitreous) = q_vitreous / vc * central - q_vitreous / v_vitreous * vitreous`, with the mirror term in `central`. A member of the `lq_<destination>` family (`lq_milk`, `lq_elf`), where the destination token is the compartment name. In a two-eye model the same `q_vitreous` serves both `vitreous` and `vitreous_fellow`. The bare form `q_vitreous` is used inside `model`.
- **Source aliases:**
  - `QE` -- Bihorel 2026 Table 1 ('QE: Ocular clearance for AFL-2') and Figure 1 ODEs.
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; `QE = 0.608 mL/day` for the 2 mg drug product, 39.4% slower for the 8 mg drug product, power age effect).
- **Notes:** Not an alias of `lq` / `lq2`, which mean exchange with `peripheral1` / `peripheral2`; Bihorel 2026 carries all three clearances in one model. After an intravitreal dose the systemic profile is limited by this clearance, so it sets the apparent terminal half-life in plasma.

### lv_vitreous (**canonical log-transformed vitreous volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of the vitreous humor of one eye (volume). Usually a fixed physiological constant rather than an estimate. In a two-eye model one `v_vitreous` serves both `vitreous` and `vitreous_fellow`. The bare form `v_vitreous` is used inside `model`.
- **Source aliases:**
  - `V1`, `V5` -- Bihorel 2026 Table 1 ('V1 and V5: Volume of study and fellow eye').
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; 4 mL, fixed), `Diack_2024_faricimab.R` (4.5 mL = 0.0045 L, fixed literature value).
- **Notes:** Follows `lv_elf` / `lv_lung`: the bare volume canonicals `lvc` / `lvp` / `lvp2` belong to classical central and peripheral compartments, so a named physiological space takes the `lv_<compartment>` form.

### lv_aqueous_humour (**canonical log-transformed aqueous-humour volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of distribution of the anterior-chamber aqueous humour (`aqueous_humour` compartment, volume). The bare form `v_aqueous_humour` is used inside `model()`.
- **Source aliases:**
  - `V4` -- Djebli 2017 Table 1 ('V4 (uL)', rabbit anterior-segment ocular PK).
  - `VAq` -- Toffoletto 2023 Table II (rabbit ocular PK, bare fixed form `v_aqueous_humour`).
  - `VA` -- Diack 2024 Figure 1 and Table 3 ('VA (mL)' = 0.253 mL = 0.000253 L).
- **Example models:** `Djebli_2017_FV60165_rabbit.R` (218 uL), `Diack_2024_faricimab.R` (0.253 mL = 0.000253 L, estimated).
- **Notes:** Sibling of `lv_vitreous` in the `lv_<compartment>` ocular-anatomy family; British spelling matches the canonical compartment name `aqueous_humour`.

### lk_vitreous_aqueous_humour (**canonical log-transformed vitreous-to-aqueous-humour transfer rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order elimination / transfer rate constant (1/time) moving drug from the `vitreous` compartment into the `aqueous_humour` compartment in a catenary ocular PK model (`d/dt(vitreous) = -k_vitreous_aqueous_humour * vitreous`). The bare form `k_vitreous_aqueous_humour` is used inside `model()`.
- **Source aliases:**
  - `kVH`, `KVH` -- Diack 2024 Equations 1-2, Figure 1, and Table 3 ('elimination rate constant for VH', 0.0929 1/day).
- **Example models:** `Diack_2024_faricimab.R` (founding example; 0.0929 1/day, corresponding to a typical vitreous half-life of 7.46 days, with age power and ADA multiplicative effects).
- **Notes:** Member of the directional `lk_<from>_<to>` family (`lk_lnode_central`, `lk_lung_central`, `k_central_elf`, `k_central_csf`). Kept as a first-order rate constant rather than converted to a clearance (`lq_vitreous`) when the source paper estimates the catenary transfer rate directly.

### lk_aqueous_humour_central (**canonical log-transformed aqueous-humour-to-central transfer rate constant**)
- **Type:** log-transformed-pk
- **Role:** First-order elimination / transfer rate constant (1/time) moving drug from the `aqueous_humour` compartment into the systemic `central` compartment in a catenary ocular PK model (`d/dt(aqueous_humour) = k_vitreous_aqueous_humour * vitreous - k_aqueous_humour_central * aqueous_humour`). The bare form `k_aqueous_humour_central` is used inside `model()`.
- **Source aliases:**
  - `kAH`, `KAH` -- Diack 2024 Equations 2-3, Figure 1, and Table 3 ('elimination rate constant for AH', 15.6 1/day).
- **Example models:** `Diack_2024_faricimab.R` (founding example; 15.6 1/day, correlated IIV with vitreous transfer rate and systemic clearance).
- **Notes:** Member of the directional `lk_<from>_<to>` family, paired with `lk_vitreous_aqueous_humour` in catenary ocular-to-systemic PK models.

### lf_vitreous (**canonical log-transformed bioavailability of an intravitreal dose**)
- **Type:** log-transformed-pk
- **Role:** Fraction of an intravitreal dose that becomes available for exchange from the vitreous (fraction), applied as `f(vitreous) <- f_vitreous` (and `f(vitreous_fellow) <- f_vitreous` when the fellow eye is dosed). It is the vitreous analogue of `lfdepot` (`lf` + compartment token). The bare form `f_vitreous` is used inside `model`.
- **Source aliases:**
  - `FIVT`, `F_IVT` -- Bihorel 2026 Table 1 ('FIVT: Bioavailability after IVT administration').
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; 0.701).
- **Notes:** Distinct from `lfdepot` in the same model, which there holds the SC bioavailability. A logit-scale estimate would be `logitf_vitreous`, following `logitfdepot`. Where the loss is applied matters: Bihorel 2026 applies it on entry into the eye in the fit, while that paper's ocular-concentration simulations put the whole dose in the vitreous and apply the loss on exit. The two give nearly the same plasma profile (they differ only through the small plasma-to-eye return flux), but the vitreous concentrations differ by about the factor `f_vitreous`.

### lf_elf (**canonical log-transformed bioavailability of a dose delivered into the ELF**)
- **Type:** log-transformed-pk
- **Role:** Fraction of an inhaled or nebulized dose that reaches the canonical `elf` compartment when the model doses straight into it with no separate absorption depot (fraction), applied as `f(elf) <- f_elf`. The ELF analogue of `lf_vitreous` and `lfdepot` (`lf` + compartment token). The bare form `f_elf` is used inside `model()`.
- **Source aliases:**
  - `F` -- Li 2025 Table 2 ('F, bioavailability of nebulization'); Discussion: 'the fraction of drug reaching the lungs'.
- **Example models:** `Li_2025_polymyxinB.R` (founding example; 0.557).
- **Notes:** Not the ELF:plasma concentration ratio, which is the `f<matrix>` canonical `lfelf` / `felf` (no underscore; `Ji_2025_eravacycline.R`). `Themans_2019_meropenem.R` (ddmore) uses the spelling `lf_elf` for an ELF/V2 partition factor; that use predates this entry and is the `f<matrix>` concept, not a bioavailability. A model whose inhaled dose lands in a regional pool applies the fraction to that pool (`f(elf_lrt)`; `Kurup_2024_DZIF10c.R` carries it on the logit scale as `finh`).

### lq_elf_lung (**canonical log-transformed ELF-to-lung inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance between the lung epithelial-lining-fluid space and a second, deeper lung distribution compartment (volume / time). Third member of the `lq_<destination>` family founded by `lq_milk` and continued by `lq_elf`, and shaped like the `lq_p1_p2` two-token form because neither end of the exchange is the central compartment: the bare `lq` / `lq2` mean exchange between `central` and `peripheral1` / `peripheral2` specifically, so an exchange whose SOURCE is `elf` needs both endpoints in the name. Unlike `lq_p1_p2` the flow is bidirectional. The bare form `q_elf_lung` is used inside `model()`; the ELF-to-lung micro-constant is `q_elf_lung / v_elf` and the lung-to-ELF one is `q_elf_lung / v_lung`.
- **Source aliases:** `Q2` -- Saporta 2026 Table 1 ("Apparent intercompartmental clearance (ELF-lung)") and Figure 2.
- **Example models:** `Saporta_2026_meropenem.R` (`Q2 = 2.48 L/(h.kg)`, RSE 13%, in a mouse lung infection model whose ELF limb is a two-compartment system driven by, but not depleting, the plasma compartment); `Li_2025_polymyxinB.R` (`CL4 = 3.44 L/h`, between the ELF central and ELF peripheral compartments).
- **Notes:** Auto-approved 2026-09-01 as a well-formed member of the documented `lq_<destination>` family alongside the Saporta 2026 meropenem extraction (maintainers' ruling, PMC13041408, that compartment-derived names need no separate ruling). Pairs with `lv_lung`. Distinct from `lq_elf`, which is the CENTRAL-to-ELF clearance; a model resolving both, as Saporta 2026 does, uses the two names together.

### lq_c_elf, lq_elf_c (**canonical log-transformed one-way central-to-ELF and ELF-to-central clearances**)
- **Type:** log-transformed-pk
- **Role:** An asymmetric pair of clearances between the central compartment and the lung epithelial-lining-fluid space (volume / time): `lq_c_elf` carries drug from `central` into `elf` and `lq_elf_c` carries it back. Each is applied to the compartment the drug leaves, so the micro-constants are `k_central_elf <- q_c_elf / vc` and `k_elf_central <- q_elf_c / v_elf`. The ELF mass balance is `d/dt(elf) = q_c_elf * Cc - q_elf_c * Celf`, so over a steady-state dosing interval the ELF:plasma AUC ratio is exactly `q_c_elf / q_elf_c`, whatever `v_elf` is -- the source paper calls this the parametric penetration ratio. The bare forms `q_c_elf` / `q_elf_c` are used inside `model()`.
- **Source aliases:** `Qce` / `Qec` -- Xiao 2016 Table 1 and Results equations ('clearance from the central compartment to ELF, and clearance from ELF to the central compartment').
- **Example models:** `Xiao_2016_ceftolozane_healthy.R`, `Xiao_2016_tazobactam_healthy.R` (founding examples; Qce = 0.85 / 0.792 L/h, Qec = 1.66 / 1.72 L/h, `v_elf` fixed at 1 L), `Xiao_2016_ceftolozane_pneumonia.R`, `Xiao_2016_tazobactam_pneumonia.R`.
- **Notes:** Distinct from `lq_elf`, which is ONE symmetric clearance shared by both directions; use the pair only when the source estimates the two directions separately. Distinct from the rate-constant pair `k_central_elf` / `k_elf_central`, which a model uses when the source parameterises the exchange by rate constants rather than clearances. Uses the `_<from>_<to>` token pattern of `lq_p1_p2` / `lq_p2_c` (`c` for `central`), so each name is one-way; the two together make the exchange bidirectional. Auto-approved as compartment-derived members of that pattern.

### lv_lung (**canonical log-transformed lung-compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the canonical `lung` compartment (volume). Needed for the same reason as `lv_elf`: the bare volume canonicals `lvc` / `lvp` / `lvp2` / `lvp3` are reserved for the central and numbered peripheral compartments of a classical-PK model, and a lung distribution space is a named physiological compartment rather than a peripheral one. The bare form `v_lung` is used inside `model()` to convert the lung amount to a concentration, `Clung <- lung / v_lung`.
- **Source aliases:** `VL2`, `V L2` -- Saporta 2026 Table 1 ("Apparent volume of distribution of second lung compartment").
- **Example models:** `Saporta_2026_meropenem.R` (`VL2 = 9.27 L/kg`, RSE 26%; an apparent volume, because the lung limb is driven by plasma without mass transfer so the whole limb absorbs the unknown partitioning); `Li_2025_polymyxinB.R` (`V4 = 4.35 L`, the ELF peripheral compartment); `Sou_2019_SEN001_rat.R`, `Sou_2019_SEN019_rat.R`, `Sou_2019_SEN032_rat.R` (`VL = 0.002 L`, fixed to the 2 g rat lung; the intratracheal dosing compartment).
- **Notes:** Auto-approved 2026-09-01 as a well-formed member of the documented `lv_<compartment>` family founded by `lv_elf`, alongside the Saporta 2026 meropenem extraction (maintainers' ruling, PMC13041408, that compartment-derived names need no separate ruling). Pairs with `lq_elf_lung`. Distinct from the `kp_lung` / `lkp_lung` tissue-to-plasma partition coefficients, which are whole-body-PBPK partitioning constants rather than a fitted compartment volume.

### lq_lung (**canonical log-transformed central-to-lung inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Inter-compartmental clearance between `central` and a classical (non-PBPK) `lung` distribution compartment (volume / time), applied symmetrically: `q_lung / vc` out of central and `q_lung / v_lung` back. A member of the `lq_<destination>` family (`lq_milk`, `lq_elf`, `lq_kidney`), taken under the standing authorisation in the `lq_kidney` entry that perfused organs take the same `lq_<organ>` shape. The bare form `q_lung` is used inside `model()`. Pairs with `lv_lung`.
- **Source aliases:** `Q2` -- Dias 2022 Table 1 and Equations 1 and 3 ("intercompartmental clearance between the central and the lung compartment").
  - `CLLP` -- Sou 2019 Table 5 and Equations 1-2 ("clearance from lung to plasma"; despite the name, the same clearance returns drug from plasma to the lung, `CLLP / VC * AC`).
- **Example models:** `Dias_2022_tobramycin_rat.R` (`Q2 = 0.370 L/h` in rats; the lung compartment carries the unbound tobramycin sampled by lung microdialysis); `Sou_2019_SEN001_rat.R`, `Sou_2019_SEN019_rat.R`, `Sou_2019_SEN032_rat.R` (`CLLP` = 0.0175, 0.0724 and 0.150 L/h; here `lung` is the intratracheal dosing compartment and `q_lung` is the absorption route into plasma).
- **Notes:** Registered 2026-10-02 with the Dias 2022 tobramycin extraction (PMC9228144). The same bare token `q_lung` appears in the whole-body PBPK models (`Fu_2019_paclitaxel_human_pbpk.R` and others) as the physiological lung blood flow; the two readings are the same quantity -- flow between the systemic circulation and the lung -- and differ only in whether it is fitted or fixed to physiology. Distinct from `lq_elf_lung`, which exchanges the ELF and a deeper lung compartment and does not touch `central`.

### lq_lung_lung_deep (**canonical log-transformed lung-to-deep-lung inter-compartmental clearance**)
- **Type:** log-transformed-pk
- **Role:** Bidirectional inter-compartmental clearance (volume / time) between the canonical `lung` compartment and a catenary `lung_deep` pool that exchanges ONLY with `lung`, never with `central`: `q_lung_lung_deep / v_lung` out of `lung` and `q_lung_lung_deep / v_lung_deep` back. Shaped like `lq_elf_lung` (two endpoint tokens, because neither end is `central`) and like the `lk_<organ>_<organ>_deep` rate-constant family; `lung_deep` is the registered `deep` compartment suffix on `lung`. The bare form `q_lung_lung_deep` is used inside `model()`. Pairs with `lv_lung_deep`.
- **Source aliases:** `QL` -- Sou 2019 Table 5, Equations 1 and 4, Figure 2 ("intercompartmental clearance between VL and VLP").
- **Example models:** `Sou_2019_SEN001_rat.R` (founding example; `QL = 0.00596 L/h`), `Sou_2019_SEN032_rat.R` (`QL = 0.0107 L/h`).
- **Notes:** A well-formed compartment-derived name under the 2026-09-01 maintainers' ruling (PMC13041408) that names built from registered compartments need no separate ruling. Distinct from `lq_lung` (`central` <-> `lung`) and `lq_elf_lung` (`elf` <-> `lung`).

### lv_lung_deep (**canonical log-transformed deep-lung volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the `lung_deep` compartment (volume), the catenary deep pool of `lung`. Member of the `lv_<compartment>` family founded by `lv_elf`. The bare form `v_lung_deep` is used inside `model()`.
- **Source aliases:** `VLP` -- Sou 2019 Table 5 and Figure 2 ("volume of the deep lung compartment").
- **Example models:** `Sou_2019_SEN001_rat.R` (founding example; `VLP = 0.0582 L`), `Sou_2019_SEN032_rat.R` (`VLP = 0.00360 L`).
- **Notes:** A well-formed compartment-derived name under the 2026-09-01 maintainers' ruling (PMC13041408). Pairs with `lq_lung_lung_deep`.

### logitfbal (**canonical logit-transformed fraction of the lung amount recovered in bronchoalveolar lavage**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale fraction (unitless, bounded in (0, 1)) of the drug amount in the `lung` compartment that a bronchoalveolar lavage recovers at sampling. The bare form `fbal = expit(logitfbal)` is used inside `model()`: the BAL concentration is `fbal * lung / v_bal`, and when the lung homogenate is collected after the lavage, the homogenate holds the remaining `(1 - fbal) * lung`. An observation-side recovery fraction: it does not move drug between compartments.
- **Source aliases:** `FBAL` -- Sou 2019 Table 5 and Equation 5 ("fraction of drug collected in BAL").
- **Example models:** `Sou_2019_SEN001_rat.R` (founding example; `FBAL = 0.980`, encoded as `log(0.980 / (1 - 0.980))`).
- **Notes:** Logit rather than log scale for the reason recorded under `logitfrel`: a log-scale bounded fraction can exceed 1 under IIV or a refit, which here would make the post-lavage lung concentration negative. Distinct from the ELF-to-lung ratio parameters (`r_elf_lung`), which scale a concentration rather than split an amount.

### lv_bal (**canonical log-transformed volume of bronchoalveolar-lavage fluid**)
- **Type:** log-transformed-pk
- **Role:** Volume (volume) of the lavage fluid in which a bronchoalveolar lavage recovers drug, converting a recovered amount into the measured BAL concentration, `Cbal <- fbal * lung / v_bal`. A sampling-procedure volume rather than a physiological space, so it is normally wrapped in `fixed()`. The bare form `v_bal` is used inside `model()`.
- **Source aliases:** `VBAL` -- Sou 2019 Equation 5 ("volume of fluid used to collect the BAL samples").
- **Example models:** `Sou_2019_SEN001_rat.R` (founding example; the paper does not print the value, so it is fixed at 0.008 L back-solved from the BAL-to-lung concentration ratio in Figure 3).
- **Notes:** Distinct from `lv_elf` / `v_elf`, the in-vivo epithelial-lining-fluid volume that a urea-dilution correction estimates; `v_bal` is the instilled-and-recovered lavage volume and is typically several hundred times larger.

### lv_rbc (**canonical log-transformed apparent red-cell compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of an `rbc_<analyte>` red-cell compartment that is carried as an AMOUNT, used to convert it to the red-cell contribution to the whole-blood concentration: `Cblood <- rbc_<analyte> / v_rbc + central / vc`. The `_rbc` token follows the rule of the sibling `vmax_rbc` / `km_rbc` / `keff_rbc` entries: it marks the destination pool, and no analyte suffix is carried because each model file holds a single drug arm.
- **Source aliases:**
  - `Vb` -- Liu 2020 Table 4 ("Blood compartment volume of distribution"; Figure 2 legend "red blood cell volume of distribution"), `Vb/F`.
- **Example models:** `Liu_2020_hydroxychloroquine_monkey.R` (`Vb/F` = 2.68 L; founding example).
- **Notes:** A well-formed member of the documented `lv_<compartment>` family (`lv_elf`, `lv_lung`). Not needed when the red-cell state is already in concentration units, as in `Gebhard_2023_methotrexate.R` and `Yu_2026_tenofovir.R`. It is an apparent, fitted volume, not a physiological red-cell volume: in the founding example 2.68 L is several times a 4 kg macaque's whole blood volume, because the fit absorbs the unknown red-cell partitioning. Distinct from `satovrbc`, which is an exchange area per unit red-cell volume.

### lq_kidney (**canonical log-transformed central-to-kidney inter-compartmental flow**)
- **Type:** log-transformed-pk
- **Role:** Blood (or plasma) flow perfusing a `kidney` compartment, applied as a bidirectional inter-compartmental clearance between `central` and `kidney` (volume / time). Third member of the `lq_<destination>` family founded by `lq_milk` and continued by `lq_elf`, for the same reason those exist: the bare `lq` / `lq2` mean exchange with `peripheral1` / `peripheral2` specifically, so a perfused organ compartment needs its own destination token. The bare form `q_kidney` is used inside `model()`. In a flow-limited organ the same `q_kidney` appears with opposite sign on both sides (`q_kidney * Cc` leaving central, `q_kidney * Ck` returning), so the organ is effectively well-stirred with a partition coefficient of 1 unless the model states otherwise.
- **Source aliases:** `QR` -- Felmlee 2010 Table I ("Renal blood flow") and eqs. (1), (5).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`QR = 12.5 mL/min`, fixed to the rat physiological value; Table I footnote a).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455). Distinct from every `lcl_<arm>` name (`lcl_renal`, `lcl_nonren`, ...), which are additive arms of the CENTRAL clearance rather than a flow into a separate organ compartment; reading a perfusion flow as a clearance arm would delete the organ compartment entirely. Other perfused organs should take the same `lq_<organ>` shape.

### lv_kidney (**canonical log-transformed kidney compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of a `kidney` compartment in a hybrid-physiological (semi-PBPK) model (volume). Second member of the `lv_<space>` family founded by `lv_elf`, for the reason given there: the bare volume canonicals `lvc` / `lvp` / `lvp2` / `lvp3` are reserved for the central and numbered peripheral compartments of a classical-PK model, and a named organ is not a numbered peripheral compartment. The bare form `v_kidney` is used inside `model()`, and the organ concentration is `kidney / v_kidney`.
- **Source aliases:** `Vkidney` -- Felmlee 2010 Table I ("Kidney volume") and eqs. (5), (6).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`Vkidney = 4.0 mL`, fixed to the rat physiological value; Table I footnote a).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455). Paired with `lq_kidney` in the founding example but independent of it -- a model may carry a kidney volume without an explicit perfusion flow, or vice versa.

### ltiainv_kidney, tiainv_kidney (**canonical log-transformed inverse of the kidney time-integrated activity**)
- **Type:** log-transformed-pk
- **Role:** Inverse of the time-integrated activity (TIA, the area under the time-activity curve) of a radiopharmaceutical in a `kidney` compartment (1 / time when the activity is normalized; 1 / (activity * time) otherwise). It is the scale parameter of a Bateman time-activity curve `A(t) = kel * ka / (tiainv_kidney * (ka - kel)) * (exp(-kel * t) - exp(-ka * t))`, whose integral over 0..Inf is `1 / tiainv_kidney`. Encoded as a unit impulse into `depot` with `f(depot) <- kel / tiainv_kidney`, observing the `kidney` state. The bare form `tiainv_kidney` is used inside `model()`.
- **Source aliases:** `c` -- Devasia 2021 Eq. 3 (`TIA_i = 1 / c_i`) and Supplemental Table 2 (`c_fixed`, `sigma_c`).
- **Example models:** `Devasia_2021_lu177dotatate.R` (c = 0.01062 1/h on kidney activity normalized to the ~4 h scan, with log-normal IIV `etaltiainv_kidney`).
- **Notes:** Ratified by the maintainers 2026-12-10. Kept in the paper's parameterization rather than reparameterized to the TIA itself, so the printed estimate and its random-effect SD map one-to-one onto `ini()`. For another organ or tumour, swap the compartment suffix (`ltiainv_<cmt>`).

### lv_brain, v_brain (**canonical log-transformed apparent brain compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of distribution of the bare `brain` compartment in a compartmental brain-distribution model (volume); the brain concentration is `brain / v_brain`. A member of the `lv_<space>` family (`lv_elf`, `lv_kidney`, `lv_lung`), for the reason given under `lv_kidney`: `lvp` / `lvp2` are reserved for numbered peripheral compartments and a sampled, named organ is not one. The bare form `v_brain` is used inside `model()`.
- **Source aliases:**
  - `Vbrain`, `V2` (intranasal tables), `Vbrain_PO` / `Vbrain_IN` -- Kaikousidis 2023 Tables 2-4.
- **Example models:** `Kaikousidis_2023_donepezil_oral_meandata_mouse.R` (`Vbrain = 0.018 L`) and its siblings; `Kaikousidis_2023_donepezil_combined_mouse.R` carries route-stratified `lv_brain_oral` / `lv_brain_intranasal`; `Chiang_2024_ondansetron_male_rat.R` and `Chiang_2024_ondansetron_female_rat.R` (`Vbrain = 1.8 mL`, fixed to the anatomical rat brain volume).
- **Notes:** An apparent volume, scaled by the unknown fraction of the dose reaching the brain, so in the founding paper it differs between routes (0.015 L oral vs 0.005 L intranasal in the joint fit) rather than approximating the anatomical brain volume. Distinct from `lvcsf` (a CSF / CNS fluid compartment) and from the `brain_<region>` extracellular-fluid volumes of brain-PBPK models.

### lv_liver, lv_spleen, lv_pancreas, v_liver, v_spleen, v_pancreas (**canonical log-transformed apparent organ volumes of compartmental organ-distribution models**)
- **Type:** log-transformed-pk
- **Role:** Estimated (apparent) volumes of the bare `liver`, `spleen` and `pancreas` compartments in a compartmental organ-distribution model, so that an organ concentration is the organ amount over its volume (`spleen / v_spleen`). Members of the `lv_<space>` family (`lv_elf`, `lv_kidney`, `lv_brain`) for the reason given under `lv_kidney`: `lvp` / `lvp2` are reserved for numbered peripheral compartments, and a named organ is not one. When the organ carries a catenary `<organ>_deep` sub-compartment observed as one organ, the single `v_<organ>` divides the summed amount (`(liver + liver_deep) / v_liver`). The bare forms are used inside `model()`.
- **Source aliases:**
  - `VL`, `VS`, `VP` -- Comin 2025 Table 2 and Results equation 5 (whole-body PET glibenclamide).
- **Example models:** `Comin_2025_glibenclamide.R` (VL = 1.1 L, VS = 0.34 L, VP = 0.23 L, estimated; founding example of this entry). `lv_liver` also appears, unregistered until this entry, as an estimated volume in `Li_2014_penicillinG_cattle.R` and as a fixed physiological constant in several whole-body PBPK extractions (`Harada_2025_cyanide_pbpk.R`, `Okumura_2025_ergothioneine_pbpk.R`, `Toshimoto_2017_irinotecan_pbpk.R`, ...).
- **Notes:** In a PET-derived model these are apparent volumes fitted to tissue concentrations, not anatomical volumes; Comin 2025 reports relative standard errors of order 1e5% for VS and VP.

### lk_central_<organ>, lk_<organ>_central, lk_<organ>_<organ>_deep, lk_<organ>_deep_<organ> (**canonical log-transformed blood-organ and intra-organ transfer rate constants**)
- **Type:** log-transformed-pk
- **Role:** First-order rate constants (1 / time) of a compartmental organ-distribution model in which `central` (blood) exchanges with named organ compartments (`liver`, `kidney`, `spleen`, `pancreas`, ...), and an organ may exchange with a catenary deep sub-compartment (`liver_deep`, `kidney_deep`). Uptake is `lk_central_<organ>`, return `lk_<organ>_central`; within the organ, `lk_<organ>_<organ>_deep` moves drug to the deep pool and `lk_<organ>_deep_<organ>` back. The bare forms (`k_central_liver`, `k_liver_liver_deep`, ...) are used inside `model()`. Each constant multiplies the amount in its origin compartment.
- **Source aliases:**
  - `kBL1` / `kL1B` / `kL1L2` / `kL2L1`, `kBK1` / `kK1B` / `kK1K2` / `kK2K1`, `kBS` / `kSB`, `kBP` / `kPB` -- Comin 2025 Figure 3, Results equation 5 and Table 2 (B = blood, L1 / L2 = first and second liver sub-compartments, K = kidney, S = spleen, P = pancreas).
  - `k pl-lung` / `k lung-pl`, `k pl-cell` / `k cell-pl`, `k pl-cas` / `k cas-pl` -- Sarathy 2019 Supplemental Table S1 (plasma exchange with uninvolved lung, cellular areas of granulomas, and caseous areas of granulomas; mapped to the `lung`, `lesion` and `caseum` compartments).
- **Example models:** `Comin_2025_glibenclamide.R` (founding example; e.g. kL1B = 21 1/h, raised by exp(0.96) with rifampicin, and kBL1 = 9.0 1/h). `lk_central_liver` also appears in `Cosson_2021_linvencorvir.R` (passive plasma-to-liver uptake). `Sarathy_2019_moxifloxacin_rabbit.R`, `Sarathy_2019_gatifloxacin_rabbit.R` and `Sarathy_2019_levofloxacin_rabbit.R` use `lk_central_lung` / `lk_lung_central`, `lk_central_lesion` / `lk_lesion_central` and `lk_central_caseum` / `lk_caseum_central` in the concentration-driven form described in the notes.
- **Notes:** Well-formed members of the `k_<from>_<to>` directional-transfer family (`k_central_elf` / `k_elf_central`, `k_lung_central`, `k_central_brain`), whose note directs the family be used whenever a transfer connects `central` to a named non-numbered compartment; the `<organ>_deep` tokens are the registered `deep` compartment suffix. Distinct from the PBPK partition-coefficient (`lkp_<organ>`) and flow (`lq_<organ>`) parameterisation: here each direction is a free rate constant, so the organ-to-blood concentration ratio at equilibrium is `(k_central_<organ> * v_c) / (k_<organ>_central * v_<organ>)` rather than a partition coefficient. **Concentration-driven variant:** when the site compartment is a small, non-depleting satellite whose state holds a concentration (Kjellsson-style tuberculosis lesion models, e.g. Sarathy 2019), the uptake constant multiplies the plasma CONCENTRATION and no mass returns to `central`: `d/dt(lesion) = k_central_lesion * Cc - k_lesion_central * lesion`. The steady-state site-to-plasma concentration (and AUC) ratio is then simply `k_central_<site> / k_<site>_central`, with no volumes involved.

### lq_trachea, lq_bronchi, lq_alveolar, q_trachea, q_bronchi, q_alveolar (**canonical log-transformed regional-lung tissue blood flows**)
- **Type:** log-transformed-pk
- **Role:** Blood flows perfusing the `trachea`, `bronchi` and `alveolar` tissue compartments of a regional-lung distribution model (volume / time), applied in a perfusion-limited uptake term `q_<tissue> * fu * (Cc - C<tissue> / kp_<tissue>)`. Members of the `lq_<destination>` family under the standing authorisation in the `lq_kidney` entry. The bare forms `q_trachea`, `q_bronchi`, `q_alveolar` are used inside `model()`.
- **Source aliases:** `QT`, `QB`, `QA` -- Himstedt 2020 Table 1 and Supplementary Material 2 (`tvQT`, `tvQB`, `tvQA`).
- **Example models:** `Himstedt_2020_lung_retention_rat.R` (QT 0.054, QB 0.777, QA 10.6 L/h/kg, estimated jointly across four drugs and shared by every drug subsystem).
- **Notes:** Ratified by the maintainers 2026-12-07 (PMC7284631). In the founding example the tissues are 'virtual': uptake is not removed from `central`, so these flows are apparent exchange flows fitted to tissue concentrations rather than anatomical blood flows. The paired tissue weights are fixed constants in `model()` (`v_trachea`, `v_bronchi`, `v_alveolar`, kg tissue per kg body weight) and follow the `lv_<space>` family if a later model estimates them.

### lq_other, q_other (**canonical log-transformed blood flow to the lumped `other` tissue compartment**)
- **Type:** log-transformed-pk
- **Role:** Blood flow perfusing the canonical lumped `other` compartment (every tissue a minimal PBPK model does not resolve individually), applied as a flow-limited exchange with the serum / blood compartment: `q_other * Cc` out, `q_other * C_other / kp_other` back (volume / time). A member of the `lq_<destination>` family, taken under the standing authorisation in the `lq_kidney` entry that perfused organs take the same `lq_<organ>` shape. The bare form `q_other` is used inside `model()`. Pairs with `lv_other` and `lkp_other`.
- **Source aliases:** `Qr` -- Zazo 2022 Table 1 ("Blood flow rates", rest of tissues) and Eq. 4.
- **Example models:** `Zazo_2022_gentamicin_preterm.R`, `Zazo_2022_gentamicin_term.R` (`Qr = 217 mL/min/kg`, a PhysPK built-in, weight-scaled inside `model()`).
- **Notes:** Registered 2026-10-16 with the Zazo 2022 gentamicin extraction (PMC9554458). The paper calls the pool "rest of tissues"; `other` is the register's lumped-pool token (see `other` in `compartment-names.md`), so `rest` is not used as a destination token.

### lv_other, v_other (**canonical log-transformed volume of the lumped `other` tissue compartment**)
- **Type:** log-transformed-pk
- **Role:** Volume of the canonical lumped `other` compartment (volume). A member of the `lv_<space>` family (`lv_elf`, `lv_kidney`, `lv_lung`, ...): the bare volume canonicals `lvc` / `lvp` / `lvp2` are reserved for the central and numbered peripheral compartments of a classical-PK model. The bare form `v_other` is used inside `model()`, and the tissue concentration is `other / v_other`.
- **Source aliases:** `Vr` -- Zazo 2022 Table 1 ("Organ volumes (ml)", rest of tissues) and Eq. 4.
- **Example models:** `Zazo_2022_gentamicin_preterm.R`, `Zazo_2022_gentamicin_term.R` (`Vr = 0.87`, encoded in mL as printed; the vignette discusses the doubtful unit).
- **Notes:** Registered 2026-10-16 with the Zazo 2022 gentamicin extraction (PMC9554458).

### lv_heart_chamber, v_heart_chamber (**canonical log-transformed heart-chamber blood volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of a well-stirred cardiac blood chamber through which the cardiac output recirculates, delaying the mixing of returning blood with the serum pool (volume). It measures the paper-specific `heart_chamber` state, which holds BLOOD, not myocardium; the `heart` organ compartment and `vp_heart` / `lkp_heart` describe heart tissue and do not apply. The `lv_<space>` token follows the state it measures, as `lv_ulf1` / `lv_ulf2` already do for paper-specific states. The bare form `v_heart_chamber` is used inside `model()`.
- **Source aliases:** `Vh` -- Zazo 2022 Eq. 1 ("heart chamber volume").
- **Example models:** `Zazo_2022_gentamicin_preterm.R`, `Zazo_2022_gentamicin_term.R`. The paper does not print a value (it is a PhysPK built-in); those files carry a maintainer-assumed 5 mL and their vignette quantifies the sensitivity.
- **Notes:** Registered 2026-10-16 with the Zazo 2022 gentamicin extraction (PMC9554458).

### lqc (**canonical log-transformed cardiac output**)
- **Type:** log-transformed-pk
- **Role:** Log-scale form of `qc`, the cardiac output, for models that place between-subject variability on it (`qc <- exp(lqc + etalqc) * ...`). Same quantity and meaning as the `qc` entry; use the bare `qc` in `ini()` only when the value carries no eta and no log transform.
- **Source aliases:** `CO`, `Qh` -- Zazo 2022 Table 2 ("Cardiac output") and Eq. 1, where the cardiac output is the flow through the heart chamber.
- **Example models:** `Zazo_2022_gentamicin_preterm.R`, `Zazo_2022_gentamicin_term.R` (`CO = 172 +/- 50.6 mL/min/kg`, varied log-normally in the authors' Monte Carlo).
- **Notes:** Registered 2026-10-16 with the Zazo 2022 gentamicin extraction (PMC9554458).

### lq_stomach, q_stomach (**canonical log-transformed central-to-stomach perfusion flow**)
- **Type:** log-transformed-pk
- **Role:** Gastric blood flow perfusing a stomach vascular space, applied as a bidirectional flow between the systemic blood compartment and that space (volume / time). Fourth member of the `lq_<destination>` family (`lq_milk`, `lq_elf`, `lq_kidney`), taken under the standing authorisation in the `lq_kidney` entry that "other perfused organs should take the same `lq_<organ>` shape". The bare form `q_stomach` is used inside `model()`.
- **Source aliases:** `Qt` -- Yoshii 2016 Table I ("Blood flow rate") and eq. (3).
- **Example models:** `Yoshii_2016_acotiamide_rat_pbpk.R` (`Qt = 1.1 mL/min`, fixed to the rat physiological value from Hosseini-Yeganeh and McLachlan).
- **Notes:** In Yoshii 2016 the perfused space is NOT well-stirred with the rest of the tissue: `q_stomach` exchanges only with the vascular space, and drug reaches the deeper stomach pools through a separate permeation clearance (`lclin_stomach` / `lclef_stomach`). That is the general shape to expect for a permeability-limited organ, as opposed to the flow-limited organ described in the `lq_kidney` entry.

### lv_stomach_vascular, lv_stomach_precursor, v_stomach_vascular, v_stomach_precursor (**canonical log-transformed stomach sub-space volumes**)
- **Type:** log-transformed-pk
- **Role:** Volumes of the individual spaces of a resolved stomach compartment (volume). Members of the `lv_<space>` family founded by `lv_elf` and continued by `lv_kidney` / `lv_ulf1` / `lv_ulf2`: the bare volume canonicals `lvc` / `lvp` / `lvp2` are reserved for the central and numbered peripheral compartments of a classical-PK model, and a named organ sub-space is not a numbered peripheral compartment. The `lv_<space>` token follows the state it measures, so the family extends to `paper_specific_compartments` states exactly as `lv_ulf1` / `lv_ulf2` already do. Bare forms are used inside `model()`, and each space's concentration is `<state> / v_<space>`.
- **Source aliases:** `Ve` (vascular space), `VT` (precursor pool) -- Yoshii 2016 Table I and eqs. (3), (4).
- **Example models:** `Yoshii_2016_acotiamide_rat_pbpk.R` (`Ve = 0.441 mL` fixed; `VT = 0.133 mL` fitted).
- **Notes:** The deep-pool volume in that model is deliberately NOT an `ini()` parameter: source paper eq. (6) derives it as `VT * kass / kdis`, the volume that makes the association / dissociation pair an equilibrium partition, and Table I correspondingly has no row for it. Derive such a volume in `model()` rather than adding a register entry for it.

### lv_cecum, v_cecum (**canonical log-transformed cecal content mass**)
- **Type:** log-transformed-pk
- **Role:** Apparent distribution space of the `cecum` luminal compartment, converting the cecal drug amount to a concentration in the cecal / fecal contents (`Ccecum <- cecum / v_cecum`). Usually reported as a mass of contents (g) rather than a volume, so the concentration is per gram of wet contents. A member of the `lv_<compartment>` family (`lv_elf`, `lv_lung`, `lv_kidney`, ...); the bare form `v_cecum` is used inside `model()`.
- **Source aliases:** `A` -- Maskawa 2025 Table 2 / Table S1 ("mass of the cecal contents", g) and Methods Eq. 5.
- **Example models:** `Maskawa_2025_vancomycin_mouse.R` (`A` = 0.31 g, mean of six per-mouse fits; founding example), `Maskawa_2025_vancomycin_mouse_firstorder.R` (`A` = 0.40 g).
- **Notes:** A fitted apparent quantity, not a weighed organ: in the founding example it is identifiable only because the drug is not absorbed, so the fecal AUC equals `dose / (v_cecum * kfec)`. Its plausibility check is the measured cecal content mass (about 100-450 mg in C57BL/6 mice, Maskawa 2025 Discussion).

### lv_vagina, lv_cervix, lv_rectum, lv_vagina_tfvdp, lv_cervix_tfvdp, lv_rectum_tfvdp, lv_vagina_ftctp, lv_cervix_ftctp, lv_rectum_ftctp (**canonical log-transformed mucosal-tissue volumes for a parent drug and its intracellular metabolite**)
- **Type:** log-transformed-pk
- **Role:** Volume of the `vagina`, `cervix` or `rectum` mucosal-tissue compartment (volume), converting the tissue amount to a tissue concentration (`Cvagina <- vagina / v_vagina`). Members of the `lv_<compartment>` family (`lv_kidney`, `lv_lung`, `lv_cecum`, ...); the bare forms `v_vagina` etc. are used inside `model()`. The metabolite-suffixed members are the volume of the `<tissue>_<metab>` state that holds the phosphorylated anabolite in the same tissue; a model carries one per state even when the source fixes both to the same physical tissue weight, so that each control-stream volume maps to one name.
- **Source aliases:**
  - `Vv`, `Ve`, `Vr` -- Leung 2023 Figure 1 / Results and control-stream THETA(11), (16), (21) (parent drug in vaginal, cervical, rectal tissue).
  - `Vvtp`, `Vetp`, `Vrtp` -- Leung 2023 Figure 1 / Results and control-stream THETA(12), (17), (22) (TFV-DP or FTC-TP in the same tissues).
- **Example models:** `Leung_2023_tenofovir.R`, `Leung_2023_emtricitabine.R` (founding examples; vagina 0.09 L, cervix 0.01 L, rectum 0.17 L, all fixed from physiological tissue weights at a density of 1 g/mL).
- **Notes:** Ratified by the maintainers 2026-11-06 with the Leung 2023 extraction (PMC10725258), together with the `vagina` / `cervix` / `rectum` compartments and the `lcl_<tissue>` / `lfcl_<tissue>` / `fm_<tissue>` parameters. Use the metabolite token registered in `compartment-names.md` (`tfvdp`, `ftctp`); another anabolite takes its own registered suffix.

### lcl_vagina, lcl_cervix, lcl_rectum, lcl_vagina_tfvdp, lcl_cervix_tfvdp, lcl_rectum_tfvdp, lcl_vagina_ftctp, lcl_cervix_ftctp, lcl_rectum_ftctp (**canonical log-transformed clearances out of a mucosal-tissue compartment**)
- **Type:** log-transformed-pk
- **Role:** First-order clearance (volume / time) out of the `vagina`, `cervix` or `rectum` mucosal-tissue compartment, applied as `cl_<tissue> / v_<tissue> * <tissue>`. For the parent drug (`lcl_<tissue>`) it is the TOTAL loss from the tissue, which the model may split into a fraction `fm_<tissue>` that forms the intracellular metabolite and a remainder `1 - fm_<tissue>` lost in mucosal secretions. For the metabolite (`lcl_<tissue>_<metab>`) it is the catabolic clearance of the phosphorylated anabolite from the same tissue. The bare forms `cl_vagina` etc. are used inside `model()`. Like `lcl_elf`, it is a clearance out of a named physiological space rather than an arm of the central clearance.
- **Source aliases:**
  - `CLttvvtp`, `CLttve`, `CLttvr` -- Leung 2023 Table 1 (total clearance of parent from vaginal, cervical, rectal tissue).
  - `CLvvtp`, `CLvetp`, `CLvrtp` -- Leung 2023 Table 1 (clearance of TFV-DP / FTC-TP from vaginal, cervical, rectal tissue).
- **Example models:** `Leung_2023_tenofovir.R`, `Leung_2023_emtricitabine.R` (founding examples).
- **Notes:** The metabolite members take the tissue AND the metabolite token. This is a deliberate exception to the single-suffix advice in the `tfvdp` entry of `compartment-names.md`: these names are registered explicitly, so they validate as canonical without `.isPkParam()` having to strip two suffixes.

### lgfr, gfr (**canonical glomerular filtration rate**)
- **Type:** log-transformed-pk
- **Role:** Glomerular filtration rate as a physiologic volumetric flow OUT of a kidney compartment and INTO a renal ultrafiltrate / tubular compartment (volume / time). It is deliberately NOT `cl_renal`: `lcl_renal` is an additive arm of the CENTRAL clearance that lumps filtration, secretion and reabsorption into one net number applied to plasma, whereas `gfr` is the filtration step alone, applied to the kidney compartment concentration, with reabsorption represented explicitly as a separate returning flux. The registered `lcl_tsnet` entry already presumes this parameter exists ("the filtration arm is carried by the model's glomerular-filtration parameter"). The bare form `gfr` is used inside `model()`.
- **Source aliases:** `GFR` -- Felmlee 2010 Table I ("Glomerular filtration rate") and eqs. (5), (6).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`GFR = 10 mL/min/kg`, entering as `gfr <- exp(lgfr) * WT`; the only weight-scaled term in that model).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455). Physiology tables report GFR per unit body weight, so a source value is usually per-kg even when every other flow in the same table is an absolute per-animal value -- check the units column before wiring it in, and scale by `WT` inside `model()` rather than baking a body weight into the `ini()` value.

### luf, uf (**canonical urine flow through the renal tubule**)
- **Type:** log-transformed-pk
- **Role:** Volumetric flow of ultrafiltrate along the renal tubule (volume / time), carrying drug by convection from one ultrafiltrate compartment to the next and finally into a cumulative `urine` compartment. The bare form `uf` is used inside `model()`.
- **Source aliases:** `UF` -- Felmlee 2010 Table I ("Urine flow") and eqs. (6), (7), (8).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`UF = 0.1 mL/min`, fixed to the rat physiological value with an estimated 114% CV between-subject variability; Table I footnote a).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455, in preference to widening the registered `lurprod` / `urprod`). Kept distinct from `urprod` deliberately: `urprod` is scoped to an ESTIMATED zero-order rate of urine production that integrates the canonical `urine_vol` volume state, whereas `uf` is a FIXED physiological flow that moves drug mass between tubular compartments and never integrates a volume. The two are the same physical dimension and could be numerically equal in a given paper, but they occupy different structural roles, and the register's standing warning against giving one name two meanings applies.

### lvmax_reab, vmax_reab (**canonical maximum rate of saturable renal tubular reabsorption**)
- **Type:** log-transformed-pk
- **Role:** Michaelis-Menten maximum rate for active (transporter-mediated) reabsorption of drug out of a renal ultrafiltrate compartment and back into the kidney (mass / time). Paired with `lkm_reab`; both are meaningless alone. Follows the documented `vmax_<process>` / `km_<process>` disambiguation pattern (`vmax_pah`, `km_pah`, `vmax_trans`, `km_trans`, and the registered `lvmax_rbc` / `lkm_rbc` pair), and is required whenever the bare `lvmax` / `lkm` are already taken by a metabolic arm in the same model.
- **Source aliases:** `Vmax,R` -- Felmlee 2010 Table I ("Maximum renal reabsorption rate") and eqs. (4), (11)-(13).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`Vmax,R = 2.34 mg/min`, estimated; the reabsorption flux is `vmax_reab * Culf1 / (km_reab + Culf1)`).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455). Note the encoding convention in the founding example: the source paper defines a quantity it calls "Reabsorption" that is `Vmax,R / (Km,R + Culf1)` -- a CLEARANCE -- and then multiplies it by `Culf1` in the differential equations, so the mass flux is the usual Michaelis-Menten form.

### lkm_reab, km_reab (**canonical Michaelis constant for saturable renal tubular reabsorption**)
- **Type:** log-transformed-pk
- **Role:** Michaelis-Menten constant (concentration at half-maximal rate) for active reabsorption of drug out of a renal ultrafiltrate compartment, expressed as a concentration in that compartment. Paired with `lvmax_reab`; both are meaningless alone.
- **Source aliases:** `Km,R` -- Felmlee 2010 Table I ("Renal reabsorption Michaelis-Menten constant") and eqs. (4), (11)-(13).
- **Example models:** `Felmlee_2010_ghb_rat.R` (`Km,R = 0.46 mg/mL`, estimated; the paper notes it agrees with the in-vitro MCT1 uptake `Km` of 0.48 mg/mL).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2895455). A transport `Km` for reabsorption is generally far away from a metabolic `km` for the same drug -- in the founding example the reabsorption `km_reab` of 0.46 mg/mL sits against a metabolic `km` of 0.054 mg/mL in the same model, an eightfold separation -- so never fold them into one name. The reabsorption value is the transporter-affinity one: Felmlee 2010 Discussion places it inside the in-vitro MCT-isoform range of 0.48-1.9 mg/mL and notes that SMCT1, which also carries GHB in the proximal tubule, has a higher affinity still (0.17 and 0.07 mg/mL), close enough that the two transport processes are not separable in vivo.

### k_substrateinh (**canonical substrate-inhibition constant**)
- **Type:** paper-named-param
- **Role:** Substrate-inhibition constant for enzyme kinetics that depart from Michaelis-Menten at high substrate concentration, following `v = vmax * S / (Km + S * (1 + S / Ksi))` (equivalently `vmax * S / (Km + S + S^2 / k_substrateinh)`). As the substrate concentration `S` rises, the `S^2 / k_substrateinh` term pulls the velocity back down, so a finite `k_substrateinh` turns a saturating curve into one with an internal maximum. It is paired with the `vmax_<site>` / `km_<site>` for the same reaction and is meaningless alone; a reaction with no reported `k_substrateinh` is plain Michaelis-Menten. Members take the site + metabolite qualification of their paired `vmax`/`km`: `k_substrateinh_liver_gluc`, `k_substrateinh_gut_gluc`. Units are concentration (the same units as `km`).
- **Source aliases:**
  - `Ksi` -- Karrer 2018 Table 7 and paper Equation 4 ("Ksi is the constant of substrate inhibition").
- **Example models:** `Karrer_2018_bisphenolAF_pbpk.R` (founding example; `k_substrateinh_gut_gluc = 82,200 nM` and `k_substrateinh_liver_gluc = 219,000 nM`), `Karrer_2018_bisphenolS_pbpk.R` and `Karrer_2018_bisphenolF_pbpk.R` (gut glucuronidation only).
- **Notes:** Ratified by the maintainers 2026-09-22. Spelled-out stem `k_substrateinh` rather than the paper's `Ksi` abbreviation, per the maintainers' standing preference to spell canonical tokens out. Distinct from `ki50` / `ic50`, which are *inhibitory potencies* of a separate inhibitor species; `k_substrateinh` is the self-inhibition of the substrate of its own metabolism, a different quantity. Joins the `vmax_<process>` / `km_<process>` saturable-kinetics neighbourhood (`vmax_reab` / `km_reab`, `vmax_pah` / `km_pah`); not gated by `checkModelConventions()`, so this entry is documentation of the mechanistic concept.

### logitfdepot (**canonical logit-transformed depot fraction**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale encoding of the fraction of a dose that reaches the depot compartment -- the same quantity as `lfdepot`, held on the logit scale so that it is bounded in (0, 1) regardless of the covariate and eta combination. Inside `model` the bare form is `f = exp(phi) / (1 + exp(phi))` where `phi` collects the fixed effect, covariate shifts, and IIV on the logit scale; IIV is therefore additive on the logit scale, not multiplicative.
- **Source aliases:** `F1` (estimated as `THETA` with `F1 = EXP(PHI)/(1+EXP(PHI))`) -- Kurup 2024 Table 1 and supplement eqs. (8)-(9), (13).
- **Example models:** `Kurup_2024_DZIF10c.R` (inhaled lung deposition, human `F1h = 29.6%`; the species-specific sibling is `logitfdepot_macaque` at `F1m = 1.00%`).
- **Notes:** Follows the `logit`-transform-prefix family (`logitffo`, `logitemax`, `logitfm`) applied to the existing `fdepot` root. Prefer `logitfdepot` over `lfdepot` when the source paper's control stream estimates the fraction on the logit scale, for the reason given in the `logitfm` entry: a log-scale encoding of a bounded quantity can leak above 1 under moderate eta or covariate values. Species-specific and stratum-specific values take the usual suffix (`logitfdepot_macaque`, per the `lfdepot_macaque` precedent in `Nagy_2017_obiltoxaximab.R`), with the reference species keeping the bare name.

### logitfdepot_depot2 (**canonical logit-transformed bioavailability of a second parallel depot**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale encoding of the bioavailability fraction of a second parallel depot compartment `depot2` (bounded in (0, 1) with additive logit-scale IIV `etalogitfdepot_depot2`), parallel to `logitfdepot` for `depot` and `lka_depot2` / `lktr_depot2` for rates out of `depot2`.
- **Source aliases:**
  - `Ftab`, `F2`, `TVF2` -- Chen 2023 Table 2 (`Ftab = 0.588 (fixed)`, logit IIV variance `0.553`) and mmc1.docx NONMEM control stream (`THETA(8)`).
- **Example models:** `Chen_2023_posaconazole.R` (founding example; `logitfdepot_depot2 = fixed(log(0.588 / (1 - 0.588)))` with `etalogitfdepot_depot2 ~ 0.553` for the posaconazole delayed-release tablet entering `depot2`).
- **Notes:** Ratified 2026-12-19 alongside `Chen_2023_posaconazole.R`. Named for the compartment it scales (`depot2`), matching `lka_depot2` and `lktr_depot2`.

### logitifdepot50 (**canonical logit-transformed fractional depot-bioavailability reduction at a 50-unit anchor dose**)
- **Type:** log-transformed-pk
- **Role:** Logit-scale encoding of the fractional REDUCTION in relative depot bioavailability produced at a specific anchor dose, in a saturable-dissolution model of the form `frel = 1 - ifdepot50 * ((DOSE - DOSE_anchor) / (DOSE_50 - DOSE_anchor))^gamma`. Held on the logit scale because the reduction is bounded in (0, 1). Inside `model` the bare form is `ifdepot50 <- expit(logitifdepot50)`. The trailing `50` is the anchor dose in the model's own dose units, read off `label()`; a paper anchored at a different dose takes the corresponding numeral (`logitifdepot100`, etc.).
- **Source aliases:**
  - `I50` -- Cirincione 2018 Table 3 (`theta9`) and Table S2 Eq. [1n]; the paper's bare symbol for the same quantity.
- **Example models:** `Cirincione_2018_apixaban.R` (founding example; `logitifdepot50 = -0.322`, i.e. a 42.0% reduction in relative bioavailability at 50 mg against the 2.5 mg anchor), `Cirincione_2018_apixaban_asian_subgroups.R` (`-0.327`).
- **Notes:** Ratified by the maintainers 2026-09-22 (PMC6263664). The maintainers deliberately rejected the paper's bare `I50` spelling (`logiti50` / `i50`), which had been the initially proposed form: a bare `i50` gives a reader no indication of WHICH quantity is being halved, and collides conceptually with the registered `ki50` / `ed50` / `ec50` half-maximal family. The canonical name instead states the affected parameter (`fdepot`) and the anchor dose. Deliberately NOT folded into `limax`: this is the reduction at ONE specific dose, not an asymptotic maximum -- the published form exceeds it above 50 mg -- so recording it under `limax` would mislead a downstream reader into reading 0.42 as a ceiling on the bioavailability loss. Distinct from `led50` / `ed50`, which is the dose producing a HALF-MAXIMAL effect; here the dose is fixed by the anchor and the estimated quantity is the effect size at it.

### ifdepot50 (**canonical bare fractional depot-bioavailability reduction at a 50-unit anchor dose**)
- **Type:** bare-pk
- **Role:** Bare counterpart of `logitifdepot50`; the fractional reduction in relative depot bioavailability at the anchor dose on the linear scale (unitless, in (0, 1)), for use inside `model` after the inverse-logit back-transform.
- **Source aliases:**
  - `I50` -- Cirincione 2018 notation.
- **Example models:** `Cirincione_2018_apixaban.R`, `Cirincione_2018_apixaban_asian_subgroups.R`.
- **Notes:** See the `logitifdepot50` entry for the naming ruling and for why this is not a member of the `ec50` / `ed50` / `ki50` half-maximal family.

### pcmilk (**canonical milk:plasma partition coefficient**)
- **Type:** paper-named-param
- **Role:** Milk:plasma partition coefficient -- the fraction of the drug in the central compartment that is freely distributed into breast milk. Unitless, normally in (0, 1]. Enters the central-to-milk micro-rate constant as `k = (q_milk / vc) * pcmilk`, so at pseudo-equilibrium the milk:plasma concentration ratio (and hence the milk:plasma AUC ratio) equals `pcmilk` exactly. That identity is the natural falsifier for a lactation extraction: a published milk:plasma AUC ratio that does not equal the published partition coefficient means the model that produced it had an additional milk sink. Metabolite forms take the standard suffix (`pcmilk_<metab>`).
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine.R`, `Wattanakul_2024_primaquine_motherinfant.R` (`PC_PQ = 0.376`, `PC_CPQ = 0.00889` per Wattanakul 2024 Table 2; Table 3 reports the simulated milk:plasma AUC ratio as 0.376 (0.375-0.377), equal to `pcmilk`).
- **Notes:** Distinct from a "milk-to-plasma ratio" reported as a raw observed concentration ratio: `pcmilk` is a model parameter that generates such a ratio, not the ratio itself.

### pcelf (**canonical ELF:plasma partition coefficient**)
- **Type:** paper-named-param
- **Role:** Partition coefficient between the central compartment and the pulmonary epithelial-lining-fluid space, entering the central-to-ELF micro-rate constant as `k_central_elf = (q_elf / vc) * pcelf` against `k_elf_central = q_elf / v_elf`, so at pseudo-equilibrium the ELF:plasma concentration ratio (and hence the ELF:plasma AUC ratio) equals `pcelf` exactly. Unitless, normally in (0, 1]. Inside `model` the bare name is `pcelf`; the log-transformed `lpcelf` form is used in `ini`, since the coefficient is strictly positive. Second member of the `pc<matrix>` family founded by `pcmilk`, and the ELF destination token is the one already carried by the registered `elf` compartment and by `lq_elf` / `lv_elf` / `lcl_elf` / `lq_elf_lung`.
- **Source aliases:**
  - `PC` -- Paiboonvong 2025 Table 2 and Data S1 control streams (`TVPC = THETA(7)`).
- **Example models:** `Paiboonvong_2025_sitafloxacin.R` (founding example -- `lpcelf = log(0.772)` for sitafloxacin in critically ill patients with pneumonia, with 23.3 %CV inter-individual variability).
- **Notes:** Auto-approved as a well-formed destination-token sibling of `pcmilk`, following the same milk-to-ELF hop by which `lq_elf` was registered as the second member of the `lq_<destination>` family founded by `lq_milk`. **Check where the paper puts the unbound fraction before reading a published value as a total-plasma ratio.** In the founding example the authors code `K24 = QELF*fu*PC/VBD` with an unmodified `K42 = QELF/VELF`, so the estimated `pcelf` is the ELF-to-*unbound*-plasma ratio and the ELF-to-total-plasma ratio the model produces is `fu * pcelf` -- 0.486 rather than the 0.772 the prose quotes. Distinct from `ppc`, which is the gain of a Sheiner-style effect compartment (`d Ce / dt = ke0 * (ppc * Cc - Ce)`) with no mass transfer and no compartment volume; use `ppc` when the ELF limb is a driven effect compartment and `pcelf` when it is a real peripheral compartment with `q_elf` and `v_elf`. Distinct also from the physiologic `kp_lung`, which partitions into lung *tissue* rather than into the airspace lining fluid.

### lrelf, relf (**canonical ELF:total-plasma concentration ratio**)
- **Type:** paper-named-param
- **Role:** Ratio of the pulmonary epithelial-lining-fluid (ELF) concentration to the TOTAL plasma concentration in a *direct-response* (instantaneous-equilibrium) plasma-to-ELF link, `Celf <- Cc * relf`. Unitless, normally in (0, 1]. Inside `model()` the bare name is `relf`; the log-transformed `lrelf` form is used in `ini()` since the ratio is strictly positive. Drug-suffixed forms follow the usual pattern (`lrelf_sbt`). Applies only when the ELF limb is algebraic; when it is a real peripheral compartment carrying `q_elf` and `v_elf`, the partition coefficient `pcelf` is the right name.
- **Source aliases:**
  - `PLASMA-ELF ratio` -- Cammarata 2024 Table S6.
  - `R_ELF/plasma` -- Clewe 2015 Table 1.
  - `EPR`, `EPR (1 mg/l)` -- Dimelow 2018 Sect. 2.2.1.1, for the proportional and the power link function respectively.
- **Example models:** `Clewe_2015_rifampicin.R`, `Zhang_2023_amoxicillin.R` (`relf = fixed(0.30)`), `Zhang_2023_aztreonam.R`, `Larson_2026_sulbactam_durlobactam_pediatric_allometry.R` (`lrelf`, `lrelf_sbt`), `Dimelow_2018_avibactam.R` (paired with `lpow_elf`).
- **Notes:** Documented 2026-09-19 with the Dimelow 2018 extraction, for the same reason `lrbase` and `lemax` were documented -- an established convention already in consistent use across several shipped models that had never been written into the register. **The ratio is to TOTAL plasma unless the source says otherwise, and the resulting ELF concentration is then usually treated as entirely unbound**; reading a published penetration ratio as free-plasma-relative when it is total-plasma-relative was measured at 34 percentage points of error on the Zhang 2023 aztreonam case. When `relf` is paired with `lpow_elf` the link is a power function rather than a proportional one, and `relf` then denotes the penetration ratio *at the reference plasma concentration* (1 mg/L in Dimelow 2018) rather than a constant ratio -- the label must say so.

### lr_elf_lung, r_elf_lung (**canonical ELF:lung concentration ratio**)
- **Type:** paper-named-param
- **Role:** Ratio of the epithelial-lining-fluid concentration to the concentration in a `lung` compartment, in an algebraic (instantaneous-equilibrium) lung-to-ELF link, `Celf <- Clung * r_elf_lung`. Unitless, normally in (0, 1]. Inside `model()` the bare name is `r_elf_lung`; the log-transformed `lr_elf_lung` form is used in `ini()`. The two-token form reads numerator then reference, mirroring `lq_elf_lung`.
- **Source aliases:** `Dfactor`, `D factor` ("distribution factor from lung to ELF") -- Dias 2022 Table 1 and Results after Equation 3.
- **Example models:** `Dias_2022_tobramycin_rat.R` (`Dfactor = 0.36`, IIV 43% CV; both concentrations unbound, measured by lung and tracheal microdialysis).
- **Notes:** Ratified by the maintainers 2026-10-02 with the Dias 2022 tobramycin extraction (PMC9228144). Deliberately not `lrelf`: that canonical is the ELF:TOTAL-PLASMA ratio of a direct plasma-to-ELF link, and reusing it would misstate the reference concentration. Deliberately not `lrelf_lung` either, because `lrelf_<x>` is the drug-suffixed form (`lrelf_sbt`) and `lung` would read as a drug. Check in the source whether the lung concentration is total or unbound -- in the founding example it is the unbound interstitial concentration, so `r_elf_lung` is an unbound-to-unbound ratio.

### lpow_elf, pow_elf (**canonical power exponent of a plasma-to-ELF link function**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent applied to the total plasma concentration in a power-function direct-response plasma-to-ELF link, `Celf <- relf * Cc^pow_elf`, where `relf` is the ELF:plasma penetration ratio at a plasma concentration of 1 unit. `pow_elf = 1` reduces the link to the proportional form; `pow_elf < 1` makes the penetration ratio *fall* as plasma concentration rises, which is the concentration-dependent penetration these analyses are written to characterise. Inside `model()` the bare name is `pow_elf`; `lpow_elf` is used in `ini()` because the exponent is strictly positive and its between-subject variability is reported as a log-normal %CV. The power link is one of the three standard plasma-to-tissue link functions (proportional / power / saturable) enumerated by Dimelow 2018 Sect. 2.2.1.1, so a `pow_<destination>` sibling is expected for other matrices.
- **Source aliases:**
  - `POW` -- Dimelow 2018 Sect. 2.2.1.1 and Table 2.
- **Example models:** `Dimelow_2018_avibactam.R` (founding example -- `lpow_elf = log(0.860)`, 23 %CV; the power link was 22 OFV units better than proportional and 6 better than saturable for avibactam).
- **Notes:** Registered 2026-09-19 with the Dimelow 2018 extraction. Deliberately **not** named `hill_elf` or `h_elf`: `hill` is the shape coefficient of a *sigmoid* Emax relationship and `h_<process>` is the fractal-kinetics heterogeneity exponent, whereas this is a plain power law with no half-saturation term and no saturating plateau. Also distinct from a covariate exponent such as an allometric `e_wt_cl` -- the exponent here applies to the model's own predicted concentration, not to a data column. Pairs one-to-one with `lrelf`; neither is interpretable without the other, because `relf` carries the units `(concentration)^(1 - pow_elf)` and is a bare penetration ratio only at the reference concentration.

### lrprostate, rprostate (**canonical prostate-tissue:total-plasma concentration ratio**)
- **Type:** paper-named-param
- **Role:** Ratio of the prostate-tissue concentration to the TOTAL plasma concentration in a *direct-response* (instantaneous-equilibrium) plasma-to-prostate link, `Cprostate <- rprostate * Cc` for the proportional form, or `Cprostate <- rprostate * Cc^pow_prostate` when paired with `pow_prostate`. In the power form `rprostate` is the penetration ratio *at a plasma concentration of 1 unit* and carries the units `(tissue concentration) / (plasma concentration)^pow_prostate`. Inside `model()` the bare name is `rprostate`; the log-transformed `lrprostate` form is used in `ini()` since the ratio is strictly positive. The prostate-tissue destination-token sibling of `relf`, spelled the same way (`r` + destination, with no underscore, leaving `_` free for a drug suffix such as `lrprostate_<drug>`).
- **Source aliases:**
  - `PR` -- Cojutti 2026 Table 1 ('prostate/blood penetration ratio at a plasma concentration of 1 mg/L') and the ESM Monolix code (`Cp = PR*(Cc^POW)`).
- **Example models:** `Cojutti_2026_fosfomycin.R` (founding example -- `lrprostate = log(0.26)`, omega 0.42 log-scale SD, for oral fosfomycin trometamol in men undergoing HoLEP or TURP; paired with `lpow_prostate`; the prostate concentration is in ug/g of biopsy tissue against plasma in mg/L).
- **Notes:** Use only when the prostate limb is algebraic. A prostate compartment with its own volume and inter-compartmental clearance needs a partition coefficient of the `pc<matrix>` shape instead, and a Sheiner-style delayed effect compartment uses `ppc`. Distinct from the physiologic `kp_<tissue>` family, which are predicted or literature-fixed partition constants of a whole-body PBPK model rather than an estimated link parameter.

### lpow_prostate, pow_prostate (**canonical power exponent of a plasma-to-prostate link function**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent applied to the total plasma concentration in a power-function direct-response plasma-to-prostate link, `Cprostate <- rprostate * Cc^pow_prostate`. `pow_prostate = 1` reduces the link to the proportional form; `pow_prostate > 1` makes the prostate-to-plasma ratio *rise* with plasma concentration. Inside `model()` the bare name is `pow_prostate`; `lpow_prostate` is used in `ini()` because the exponent is strictly positive and its between-subject variability is log-normal. The prostate member of the `pow_<destination>` family founded by `pow_elf`.
- **Source aliases:**
  - `POW` -- Cojutti 2026 Table 1 ('power term') and the ESM Monolix code.
- **Example models:** `Cojutti_2026_fosfomycin.R` (founding example -- `lpow_prostate = log(1.57)`, omega 0.095 log-scale SD; the power link was selected over the proportional and saturable links in ESM Table S1).
- **Notes:** Pairs one-to-one with `lrprostate`; neither is interpretable without the other. Not named `hill_prostate`, for the same reason `pow_elf` is not `hill_elf`: there is no half-saturation term and no plateau.

### lrsaliva, rsaliva (**canonical scale factor of a serum-to-saliva power link**)
- **Type:** paper-named-param
- **Role:** Scale factor of a direct (instantaneous) power-function link from a serum concentration to the salivary concentration, `Csaliva <- rsaliva * C^pow_saliva`. It equals the salivary concentration at a serum concentration of 1 unit, so it carries the units `(saliva concentration) / (serum concentration)^pow_saliva`, and the label must say which. Inside `model()` the bare name is `rsaliva`. `lrsaliva` is used in `ini()` because the factor is strictly positive and its IIV log-normal. The saliva member of the `r<matrix>` destination-ratio family (`relf`, `rprostate`), spelled the same way.
- **Source aliases:**
  - `beta` -- Guan 2020 Equation 7 and Table 2.
- **Example models:** `Guan_2020_oxitriptan.R` (founding example; `lrsaliva = log(1.01)`, salivary cortisol in nmol/L from FREE serum cortisol in ng/mL, paired with `lpow_saliva`).
- **Notes:** The driver need not be the total plasma concentration of a dosed drug. In the founding model it is the endogenous unbound concentration `Cfree_cortisol`, which the source found a better predictor than total cortisol, so the label and the model equation name the driver. Distinct from `fsaliva` / `lfsaliva`, a unitless constant saliva:plasma ratio for a proportional link; with `pow_saliva = 1` and matching units the two coincide. Ratified by the maintainers on 2026-12-07 with the Guan 2020 extraction.

### lpow_saliva, pow_saliva (**canonical exponent of a serum-to-saliva power link**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent of the power-function serum-to-saliva link `Csaliva <- rsaliva * C^pow_saliva`. `pow_saliva = 1` reduces the link to the proportional form; `pow_saliva > 1` makes the saliva-to-serum ratio rise with concentration. Inside `model()` the bare name is `pow_saliva`. `lpow_saliva` is used in `ini()` because the exponent is strictly positive. The saliva member of the `pow_<destination>` family founded by `pow_elf`.
- **Source aliases:**
  - `gamma` -- Guan 2020 Equation 7 and Table 2.
- **Example models:** `Guan_2020_oxitriptan.R` (founding example; `lpow_saliva = log(1.10)`, no IIV).
- **Notes:** Pairs one-to-one with `lrsaliva`; neither can be read without the other, because the units of `rsaliva` depend on the exponent. Ratified by the maintainers on 2026-12-07 with the Guan 2020 extraction.

### lpow_lung, pow_lung (**canonical power exponent of plasma concentration in a plasma-to-lung exchange**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent applied to the plasma concentration in a perfusion-limited plasma-to-lung exchange written as a power law, `d/dt(lung) <- q_lung * (Cc^pow_lung - Clung)` (with any unit-conversion factor the model's amount units need), so that at equilibrium `Clung = Cc^pow_lung`. `pow_lung = 1` recovers ordinary perfusion-limited distribution with a lung:plasma ratio of 1; `pow_lung < 1` makes the lung:plasma ratio fall as plasma concentration rises. Inside `model()` the bare name is `pow_lung`; `lpow_lung` is used in `ini()` because the exponent is strictly positive. The lung member of the `pow_<destination>` family founded by `pow_elf`.
- **Source aliases:**
  - `Xcl`, `X cl` -- Kim 2024 Table 2 and Equation 2 ('anomalous reaction order between central and lung compartment', after Kopelman).
- **Example models:** `Kim_2024_niclosamide_hamster.R` (founding example -- `lpow_lung = log(0.753)`, RSE 1%, no IIV; intramuscular niclosamide in hamsters, with the lung volume and blood flow held at allometric values).
- **Notes:** Unlike `pow_elf` and `pow_prostate`, the power acts inside a lung COMPARTMENT's exchange term rather than in an algebraic link, and has no separate ratio parameter: the equilibrium lung concentration is the power of the plasma concentration itself, so the value is tied to the source's concentration units (ng/mL in the founding example) and a model re-expressed in other units must convert the concentration before the power is taken. Not `h_lung`: `h_<process>` is the Kopelman fractal-kinetics exponent of a time-varying rate coefficient, whereas this exponent acts on concentration. The linear alternative of the same exchange uses the partition coefficient `kp_lung`, `q_lung * (Cc - Clung / kp_lung)` (`Kim_2024_niclosamide_hamster_linear.R`).

### lph_ka_opt, ph_ka_opt (**canonical intragastric pH at which absorption is fastest**)
- **Type:** paper-named-param
- **Role:** Centre of a Gaussian pH-feedback function on the absorption rate constant, `feed <- exp(-(gastric_ph - ph_ka_opt)^2 / ph_ka_width^2)` with `ka_eff <- ka * feed`, so the effective absorption rate equals `ka` when the intragastric pH sits at `ph_ka_opt` and falls off on either side (pH units). Inside `model()` the bare name is `ph_ka_opt`; `lph_ka_opt` is used in `ini()` because the value is strictly positive and its between-arm and between-drug variability are reported as log-normal %CV.
- **Source aliases:**
  - `SCALE` -- Jung 2026 Table 2 No. 8 and the Data S2 control stream (`FEED = EXP(-( (A(3)-SCALE)**2 ) / (SHAPE**2) )`, where `A(3)` is the pH state).
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lph_ka_opt = log(4.080)`, potassium-competitive acid blockers, whose absorption the authors model as fastest near pH 4).
- **Notes:** Paired with `ph_ka_width`. A pH optimum, not an Emax-type threshold: absorption slows both below and above `ph_ka_opt`. Distinct from `gastric_ph`, the pH state the function reads.

### lph_ka_width, ph_ka_width (**canonical width of a Gaussian pH-absorption function**)
- **Type:** paper-named-param
- **Role:** Width (pH units) of the Gaussian pH-feedback function on absorption, `feed <- exp(-(gastric_ph - ph_ka_opt)^2 / ph_ka_width^2)`. A wider function makes absorption less sensitive to departures of the intragastric pH from `ph_ka_opt`. Note the source form divides by `ph_ka_width^2`, not `2 * sd^2`, so `ph_ka_width` is `sqrt(2)` times a Gaussian standard deviation. Inside `model()` the bare name is `ph_ka_width`; `lph_ka_width` is used in `ini()` because the value is strictly positive.
- **Source aliases:**
  - `SHAPE` -- Jung 2026 Table 2 No. 9 and the Data S2 control stream.
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lph_ka_width = log(2.660)`).
- **Notes:** Paired with `ph_ka_opt`.

### lstim_central, stim_central (**canonical scaling factor of a drug stimulus driven by the central amount**)
- **Type:** paper-named-param
- **Role:** Scaling factor applied to the central-compartment drug AMOUNT in a stimulus term, `stim_drug <- stim_central * central^pow_central`, which then feeds a bounded effect (in the founding example `emax * tanh(stim)` added to the production of intragastric pH). Units are `1 / amount^pow_central` (1/mg when `pow_central = 1`). Inside `model()` the bare name is `stim_central`; `lstim_central` is used in `ini()` because the value is strictly positive. The name is formed from the driver compartment (`stim_<driver>`), so a stimulus read from another state takes that state's name (see `stim_food`).
- **Source aliases:**
  - `Sd`, `SDRUG` -- Jung 2026 Table 2 No. 15 ('S d (1/mg)') and the Data S2 control stream (`SCP = SDRUG*(A(2)**SLOPE)`, summed with the food term into `SCON`).
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lstim_central = log(0.693)`, with between-arm and between-drug log-normal variability).
- **Notes:** Not a member of the `sstim_<driver>_<target>` family, which is the LINEAR stimulus form `(1 + s * (driver - base))`; this is a scaling factor inside a power-and-saturation chain. Not an `ec50`: the stimulus has no half-maximal concentration of its own, the saturation coming from the outer `tanh`. Driven by the amount, not the concentration, because the source control stream reads `A(2)` directly.

### lstim_food, stim_food (**canonical scaling factor of a food stimulus driven by a food compartment**)
- **Type:** paper-named-param
- **Role:** Scaling factor applied to the amount in a `food` compartment in a stimulus term, `stim_meal <- stim_food * food^pow_food`, summed with any drug stimulus before the bounded effect. Units are `1 / (meal amount)^pow_food`, so its numeric meaning depends on the amount a meal record doses into `food`. Inside `model()` the bare name is `stim_food`; `lstim_food` is used in `ini()` because the value is strictly positive. The `food` member of the `stim_<driver>` family founded by `stim_central`.
- **Source aliases:**
  - `Sf`, `SFOOD` -- Jung 2026 Table 2 No. 13 and the Data S2 control stream (`SPH = SFOOD*A(4)`).
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lstim_food = log(0.043)`; the meal-record amount is not reported by the source, so the unit of `stim_food` is undefined there).
- **Notes:** A model using this parameter must state, in its `units` metadata or vignette, what amount one meal record doses into `food`.

### lpow_central, pow_central (**canonical power exponent on the central amount in a stimulus term**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent applied to the central-compartment drug amount in a power-form stimulus, `stim_drug <- stim_central * central^pow_central`. `pow_central = 1` makes the stimulus proportional to the amount; `pow_central < 1` flattens it at high amounts. Inside `model()` the bare name is `pow_central`; `lpow_central` is used in `ini()` because the exponent is strictly positive. Extends the `lpow_<x>` exponent family, whose other members (`pow_elf`, `pow_prostate`, `pow_lung`) are exponents of plasma-to-tissue links; here `<x>` names the DRIVER state of a stimulus.
- **Source aliases:**
  - `Sloped`, `SLOPE` -- Jung 2026 Table 2 No. 16 and the Data S2 control stream.
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lpow_central = log(0.572)`).
- **Notes:** Not a Hill coefficient (`gamma`): there is no `ec50` and the exponent acts on the amount alone. The value is tied to the amount unit of the driver (mg in the founding example), because `stim_central` absorbs the unit.

### lpow_food, pow_food (**canonical power exponent on the food amount in a stimulus term**)
- **Type:** paper-named-param
- **Role:** Dimensionless exponent applied to the amount in a `food` compartment in a power-form stimulus, `stim_meal <- stim_food * food^pow_food`. The `food` member of the stimulus-exponent use of the `lpow_<x>` family founded by `pow_central`. Inside `model()` the bare name is `pow_food`; `lpow_food` is used in `ini()`.
- **Source aliases:**
  - `Slopef` -- Jung 2026 Table 2 No. 14 (1, fixed); the Data S2 control stream writes `SPH = SFOOD*A(4)` with no exponent.
- **Example models:** `Jung_2026_pcab_mbma.R` (founding example -- `lpow_food = fixed(log(1))`).
- **Notes:** When the source fixes the exponent at 1, keep it in `ini()` as `fixed(log(1))` so the fixed status is visible.

### lemax_elf, emax_elf (**canonical maximum attainable ELF concentration of a saturable plasma-to-ELF link**)
- **Type:** paper-named-param
- **Role:** Plateau (maximum attainable) concentration in the pulmonary epithelial lining fluid under a saturable, Michaelis-Menten-shaped direct-response plasma-to-ELF link, `Celf <- emax_elf * Cc / (km_elf + Cc)`, in the model's concentration units. Inside `model()` the bare name is `emax_elf`; `lemax_elf` is used in `ini()`. Because the link passes through the origin (`Celf = 0` at `Cc = 0`) the plateau level and the increment above baseline coincide, which is why this is an `lemax_<output>` member and not an `lrmax_<output>` one. The limiting ELF:plasma penetration ratio as plasma concentration approaches zero is `emax_elf / km_elf`.
- **Source aliases:**
  - `E MAX`, `EMAX` -- Dimelow 2018 Table 2 and Sect. 3.2.
- **Example models:** `Dimelow_2018_ceftazidime.R` (founding example -- `lemax_elf = log(45.4)` mg/L, 24 %CV; the saturable link was 35 OFV units better than proportional and 8 better than power for ceftazidime).
- **Notes:** Registered 2026-09-19 with the Dimelow 2018 extraction as a per-output-suffixed member of the documented `lemax_<output>` family. The bare `lemax` is reserved for a PD *effect increment*; the `_elf` suffix is what marks this as a concentration in a named matrix rather than an effect on an endpoint. Pairs one-to-one with `lkm_elf`. Do not reuse for a saturable *elimination* ceiling -- that is `vmax_<process>`, a rate rather than a concentration.

### lkm_elf, km_elf (**canonical plasma concentration giving half the maximum ELF concentration**)
- **Type:** paper-named-param
- **Role:** Half-saturation constant of the saturable direct-response plasma-to-ELF link, `Celf <- emax_elf * Cc / (km_elf + Cc)`: the TOTAL plasma concentration at which the ELF concentration reaches half of `emax_elf`. Carries concentration units. Inside `model()` the bare name is `km_elf`; `lkm_elf` is used in `ini()`.
- **Source aliases:**
  - `K M`, `KM` -- Dimelow 2018 Table 2 and Sect. 3.2.
- **Example models:** `Dimelow_2018_ceftazidime.R` (founding example -- `lkm_elf = log(71.7)` mg/L, 97 %CV, which the paper notes is comparable to the typical plasma Cmax of a standard 2000 mg dose, so the saturation sits inside the clinical concentration range).
- **Notes:** Registered 2026-09-19 with the Dimelow 2018 extraction as a well-formed member of the documented `km_<process>` disambiguation family (`km_reab`, `km_rbc`, `km_pah`, `km_trans`), using the `elf` destination token already carried by the `elf` compartment and by `lq_elf` / `lv_elf` / `lcl_elf` / `lq_elf_lung` / `pcelf`. Distinct from a metabolic or transporter `km`: nothing is eliminated here, so there is no paired `vmax` -- the paired parameter is the concentration `lemax_elf`. Note that a very large reported %CV on this parameter (97% in the founding example) is characteristic: the half-saturation point of a link fitted over a bounded concentration range is weakly identified, and it is the main reason a cohort simulated from a diagonal OMEGA over-disperses the ELF tails relative to the published percentiles.

### cfcap (**canonical capillary:venous conversion factor**)
- **Type:** paper-named-param
- **Role:** Proportional conversion factor between a venous-plasma model prediction and the corresponding capillary (finger-prick) plasma prediction, estimated when a study assays both matrices and fits them simultaneously. Unitless; the capillary observable is `Ccap = Cc * cfcap`. Metabolite forms take the standard suffix (`cfcap_<metab>`).
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine.R`, `Wattanakul_2024_primaquine_motherinfant.R` (`CF_PQ = 0.898`, `CF_CPQ = 1.06` per Wattanakul 2024 Table 2; the associated observation variables are `Ccap` and `Ccap_cpq`).
- **Notes:** Capillary sampling is standard in field malaria and paediatric pharmacokinetics, so this is expected to recur. Do NOT reuse `cfcap` for a plasma:whole-blood or plasma:serum conversion; those are different matrices and should get their own canonical.

### cfven, cfven_max, cfven_t50 (**canonical venous:arterial concentration-ratio parameters**)
- **Type:** paper-named-param
- **Role:** Scale a model's ARTERIAL concentration prediction `Cc` to the venous-plasma prediction `Cvenous = Cc * ratio_ven` when a pooled dataset mixes arterial and venous samples and the source accounts for the arterio-venous difference empirically, in the observation model, rather than with a physiological mixing model. `cfven` is the constant venous:arterial ratio applied after the end of an infusion or bolus (unitless). `cfven_max` and `cfven_t50` parameterise the during-infusion branch, an Emax function of the time since the start of the infusion, `ratio_ven = cfven_max * tslc / (tslc + cfven_t50)`, where `cfven_max` is the maximum ratio (unitless) and `cfven_t50` the time to half of it (model time units). Arterial samples take a ratio of 1, i.e. they are observed through `Cc` itself.
- **Source aliases:** `RATIO2`, `RMAX`, `T50` (Zhou 2021 Figure S3 `$ERROR`).
- **Example models:** `Zhou_2021_remimazolam.R` (founding example; `cfven` = 1.28, `cfven_max` = 1, `cfven_t50` = 1.63 min, all fixed from a pilot fit of two infusion studies; one proportional sigma is shared by `Cc` and `Cvenous`).
- **Notes:** The venous counterpart of `cfcap`, with the opposite reference: `cfcap` scales a VENOUS `Cc` to a capillary `Ccap`, whereas `cfven` scales an ARTERIAL `Cc` to a venous `Cvenous`. Do not use `cfcap` for this -- the reference matrix differs and so does the sign of any deviation from 1. A source that estimates a single constant ratio at all times needs only `cfven`; the `_max` / `_t50` pair is needed only when the ratio is time-dependent during administration. The during-infusion flag needs the infusion duration as the `TINF` covariate column, because rxode2 does not expose a dose record's duration to `model()`.

### kmilkinf (**canonical breast-milk-to-infant transfer rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1/time) transferring drug from a mother's `milk` compartment into the breastfed infant's `infant_depot` compartment during a feeding window in a mother-to-infant dyad model. Normally fixed to a large value so that essentially all of the milk-compartment amount transfers within the window rather than estimated, because the feed is fast relative to every other process in the model.
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine_motherinfant.R` (`MTINF_PQ = MTINF_CPQ = 100 /h`, fixed high so that more than 95% of the amount in the breast-milk compartment is transferred during the 24-minute feeding window per Wattanakul 2024 Results, 'Predicting infant concentrations'); `Dickinson_2021_dolutegravir_motherinfant.R` (`kBM-INF = 3.22 /h`, ESTIMATED, a continuous first-order input `kmilkinf * milk` straight into `infant_central` with no feeding gate and no infant absorption compartment, and not draining `milk` -- see Notes).
- **Notes:** Two structural forms share this name, and a model must say which it uses. In the gated form (Wattanakul 2024) the transfer drains `milk` into `infant_depot` during each feed, so the constant is a fast mass transfer and is fixed. In the continuous form (Dickinson 2021) the constant is an empirical input rate estimated from infant plasma, applied to the milk AMOUNT of a maternal model whose milk compartment was fixed when the infant model was fitted; there it does not remove drug from `milk` (a literal drain at 3.22 /h from a 0.125 L compartment would imply about 9.7 L of milk a day) and it absorbs the infant's oral bioavailability, which is also why the infant volume is apparent (`VINF/F`). A third, lumped form (Liu 2019) has no `milk` state at all: milk is pooled with the mother's body water, `kmilkinf <- cl_milk / vc` is derived from the lactation clearance `lcl_milk`, and it moves tracer from `central` to `infant_central` as part of, not in addition to, the mother's total elimination (`Liu_2019_deuterium.R`).

### feed_n, feed_window, feed_first, milk_intake (**canonical breastfeeding-pattern constants**)
- **Type:** paper-named-param
- **Role:** The four design constants that define a breastfeeding schedule in a lactation-transfer model. `feed_n` is the number of feeds per day (giving a feeding cycle of `24 / feed_n` hours); `feed_window` is the duration of each feed (time); `feed_first` is the time of the first feed after time zero (time); `milk_intake` is the average daily breast-milk intake per kg of infant body weight (volume / mass / time), from which the milk-compartment volume is derived as `milk_intake * WT_INFANT / feed_n`. All four are normally `fixed` -- they describe the simulated feeding scenario, not an estimated property of the drug -- and are the natural handles for a feeding-pattern sensitivity analysis.
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine.R`, `Wattanakul_2024_primaquine_motherinfant.R` (`feed_n = 10` feeds/day, `feed_window = 0.4` h, `feed_first = 1` h, `milk_intake = 0.15` L/kg/day, giving a 2.4 h cycle with a 24-minute feeding window; Wattanakul 2024 Eq. 1 and Results, 'Predicting infant concentrations').
- **Notes:** Kept as separate scalars rather than folded into one schedule object so that each can be varied independently in a sensitivity analysis, which is exactly what the founding paper does (Supplementary Figs. 2-4 vary feeding frequency and volume per feed).

### water_intake (**canonical daily drinking-water uptake**)
- **Type:** paper-named-param
- **Role:** Daily drinking-water uptake per kg of body weight (volume / mass / time, e.g. mL/kg/24h) in a drinking-water ("drinking behaviour PK", DBPK) model of a drug given in medicated drinking water. Multiplies the oral bioavailability of the drinking-water input, `f(depot) = F * water_intake`, so that dose records can carry the drug concentration of the water (mass / volume) times the fraction of the day's water drunk in each dosing period, and the product gives the dose per kg actually ingested. Unlike `milk_intake`, it is estimated (with between-animal variability) rather than fixed, because it is the per-animal quantity that the drinking-water concentrations identify.
- **Source aliases:** `Drink`, `tvDrink` (Temmerman 2021 Eq. 5-6, Table 1).
- **Example models:** `Temmerman_2021_enrofloxacin_chicken.R` (founding example; `water_intake = 193.9` mL/kg/24h at the mean drinking-water dose of 10.5 mg/kg/24h, with an ADDITIVE eta `etawater_intake` of variance 1542.23 on the mL/kg/24h scale, and a linear dose slope `e_dose_water_intake = -1.849` (mL/kg/24h) per (mg/kg/24h) on `DOSE_ENROFLOXACIN_MGKG` centred at 10.5, the paper's `dVddose`; Temmerman 2021 Table 1 step 2 and Table 2).
- **Notes:** The water-uptake sibling of `milk_intake`: both are a daily intake of a vehicle per kg that converts a vehicle concentration into a dose. The parameter is on its natural (linear) scale because the founding paper estimated it additively with an additive BSV; a source that estimated it log-normally would use `lwater_intake` with `etalwater_intake`. The dose slope follows the usual `e_<covariate>_<parameter>` covariate-effect form, shortened to `e_dose_water_intake` for the drinking-water dose level. An in-feed analogue (medicated feed) would take `feed_intake` rather than extending this name.

### lmtt_infant (**canonical log-transformed breastfed-infant mean transit time**)
- **Type:** log-transformed-pk
- **Role:** Mean transit absorption time of the breastfed infant in a mother-to-infant dyad model, when the infant's absorption is not scaled from the mother's but taken from a separate paediatric source. Uses the `_infant` suffix in the same sense as the `infant_<canonical>` compartment namespace and the `WT_INFANT` / `AGE_INFANT` covariates: it marks the quantity as belonging to the dyad PARTNER rather than to the modelled subject, whose own mean transit time is the plain `lmtt`.
- **Source aliases:** none.
- **Example models:** `Wattanakul_2024_primaquine_motherinfant.R` (`MTT_infant = 0.706 h`, fixed from a paediatric literature model to account for more rapid absorption in infants, with 2 transit compartments so `ktr_infant = 3 / MTT_infant`; Wattanakul 2024 Methods, 'Predicting infant concentrations').
- **Notes:** Any other canonical parameter that a dyad model must carry separately for the infant partner takes the same `_infant` suffix; parameters that are merely SCALED from the mother's (allometric clearances and volumes) do not get their own `ini()` name at all, because they are derived inside `model()`.

### lcl_infant (**canonical log-transformed breastfed-infant clearance**)
- **Type:** log-transformed-pk
- **Role:** Clearance (volume / time) of drug or tracer out of the breastfed infant's `infant_central` compartment in a mother-to-infant dyad model, when the infant clearance is estimated rather than scaled from the mother's. The `_infant` member of the plain `lcl`; the bare `cl_infant` is used inside `model()`, with `kel_infant <- cl_infant / vc_infant`.
- **Source aliases:**
  - `CLbo` -- Liu 2019 (J Pharmacokinet Pharmacodyn) Eq. 1, 'water clearance from infant to out'.
- **Example models:** `Liu_2019_deuterium.R` (deuterium oxide; `CLbo = 0.864 L/day` population mean at 5 kg infant weight, log-scale mean -0.16, power exponent 0.17 on infant weight `WT_INFANT` via `e_wt_infant_cl_infant`), `Liu_2019b_deuterium.R` (nine-country refit; log-scale mean -0.16 at 5 kg, exponent 0.55).
- **Notes:** Follows the `_infant` suffix rule stated under `lmtt_infant`. Compare `lkel_infant` (`Dickinson_2021_dolutegravir_motherinfant.R`), the rate-constant form used when the source estimates the infant elimination rate constant instead of a clearance.

### lmtt_bile (**canonical log-transformed bile-duct sub-compartment residence time**)
- **Type:** log-transformed-pk
- **Role:** Residence time of **one** sub-compartment of a `bile_transit<n>` bile-duct delay chain, physically bile volume divided by bile flow rate (time). The bare counterpart inside `model` is `mtt_bile`, and the chain equations are `d/dt(bile_transit1) <- ram - bile_transit1 / mtt_bile` and `d/dt(bile_transit_j) <- (bile_transit_(j-1) - bile_transit_j) / mtt_bile`, delivering `bile_transit_n / mtt_bile` to `gut_lumen`.
- **Source aliases:**
  - `Rt` -- Law et al. (2017) Table 3 (rat) and Table 5 (human), Appendix eq A5.
- **Example models:** `Law_2017_egcg_rat_pbpk.R` (founding example; `Rt` = 3.00 min), `Law_2017_ecg_rat_pbpk.R` (0.30 min), `Law_2017_ec_rat_pbpk.R` (2.00 min), `Law_2017_egcg_human_pbpk.R`, `Law_2017_egc_human_pbpk.R`, `Law_2017_ec_human_pbpk.R` (0.03 h).
- **Notes:** Filed under the existing `lmtt_<context>` family by the maintainers' ruling 2026-09-21 (PMC5464336), in preference to a new `lrt_<context>` family. **Read the quantity carefully:** unlike the plain `lmtt` and unlike `lmtt_rbc` / `lmtt_infant`, which name a *total* mean transit time, `lmtt_bile` is the **per-sub-compartment** residence time -- the chain's total delay is `n * mtt_bile`, where `n` is the chain length. A model that reports only a total bile-duct delay should divide by its chain length before populating this parameter, and a model that lumps the delay into a single `bile_transit1` state has `n = 1` so the two readings coincide. The chain length and `mtt_bile` are not separately identifiable from a plasma profile, so both come from the source rather than from a fit. Pairs with `lkreab` (the reabsorption leg the delayed flux feeds) and the `bile_transit<n>` compartment family in `compartment-names.md`.

### kin (**canonical indirect-response production rate**)
- **Type:** paper-named-param
- **Role:** Zero-order production rate of an indirect-response / turnover pool (Dayneka 1993; Jusko traditions).
- **Source aliases:**
  - `k f,on` -- Lee 2018 Table 4 and Equation (15), the onset rate constant of the testosterone feedback pool (`kin_moderator1`).
  - `Kpt` / `Ktb` -- Jiang 2024 Supplementary Methods, the uptake of unbound plasma drug into tumour and the removal of drug from tumour (`kin_tumor` / `kout_tumor`).
- **Example models:** indirect-response PD models; `Lee_2018_leuprolide_iv_rat.R` and siblings (`kin_moderator1` / `kout_moderator1`, the moderator-pool form -- see the Notes); `Jiang_2024_daraxonrasib_mouse.R` and `Jiang_2024_daraxonrasib_human.R` (`kin_tumor` / `kout_tumor` fill and empty the single well-stirred `tumor_tissue` state, `d/dt(tumor_tissue) = kin_tumor * Cu - kout_tumor * tumor_tissue`, where `Cu` is the unbound plasma concentration; the influx acts on a concentration, so both rate constants are 1/time. The same files also carry a bare `kin` / `kout` pair for the DUSP6 indirect-response pool -- the suffixed and bare members coexist because they name different pools).
- **Notes:** Codified 2026-05-28 per the naming audit. The compartment-suffixed forms `kin_<compartment>` / `kout_<compartment>` (with `lkin_<compartment>` / `lkout_<compartment>` as the log-transformed primaries) are the canonical family for **tissue-exchange rate constants** in semi-physiologic / dosimetry models that parameterise transport as first-order rate constants rather than as clearances: `kin_<tissue>` is central-to-tissue uptake and `kout_<tissue>` is tissue-to-central return, both 1/time. `<compartment>` must be a canonical compartment from `compartment-names.md`. Prefer these role-based names over the source paper's numeric micro-constants (`k12`, `k21`, `k13`, ...) whenever the compartments are anatomically named -- the canonical `k12` / `k21` / `k13` / `k31` entries mean central-to-`peripheral1` / `peripheral2` exchange specifically, so reusing them for organ compartments would silently mislead. Founding examples: `Lindauer_2017_pembrolizumab.R` and `Yamazaki_2008_crizotinib_mouse.R` (`kin_tumor` / `kout_tumor`); `Siebinga_2023_lu177psma617.R` (`kin_salivary_gland`, `kin_kidney`, `kin_liver`, `kin_tumor`, `kin_other` and their `kout_` partners, replacing Siebinga's `k12`/`k21`/`k13`/`k31`/`k14`/`k41`/`k15`/`k51`/`k16`/`k61`); `Nguyen_2026_linezolid.R` (`kin_saliva` / `kout_saliva`, replacing Nguyen's `Kabs` / `Kreabs`, i.e. `K23` / `K32`). The family name carries no commitment to mass balance: Nguyen 2026's saliva state is a DRIVEN (non-depleting) hypothetical effect compartment, so `kin_saliva * central` appears only in the saliva equation and `kout_saliva * saliva` appears in neither the central equation nor anywhere else -- the paired name still records which direction each rate constant describes, which is the point. A second, non-anatomical member of the same suffixed family is the **moderator-pool** form `kin_moderator<n>` / `kout_moderator<n>`, for the production and loss rate constants of a Gabrielsson-Hjorth `moderator<n>` tolerance pool. It is needed whenever one model carries both a biomarker turnover pool and a moderator that gates it, because the bare `kin` / `kout` can then belong to only one of them: `Lee_2018_leuprolide_iv_rat.R` and its three siblings pair `kin_tt` / `kout_tt` (testosterone) with `kin_moderator1` / `kout_moderator1` (Lee 2018's `kf,on` / `kf,off`, the onset and offset rate constants of the feedback pool of its Equation (15)). As with the saliva case, the name commits to nothing about the functional form the rate constant enters in -- Lee 2018's production term is `kin_moderator1 / TT` rather than a bare zero-order rate, which also means `kin_moderator1` carries the pool's units times concentration per time rather than 1/time. Read the model body, not just the name. Distinct from `ktol`, which is the single symmetric turnover rate of a moderator CHAIN whose stages share one constant (`Rognas_2025_bitopertin.R`, `Ahlstrom_2010_nicotinicAcid_rat.R`), and from `smod`, which scales a driver's effect on such a pool rather than naming one of its own legs.

### kout (**canonical indirect-response elimination rate**)
- **Type:** paper-named-param
- **Role:** First-order elimination rate of an indirect-response turnover pool (1 / time). Also the tissue-to-central return leg of the `kin_<compartment>` / `kout_<compartment>` tissue-exchange family -- see the `kin` entry above.
- **Source aliases:**
  - `k f,off` -- Lee 2018 Table 4 and Equation (15), the offset rate constant of the testosterone feedback pool (`kout_moderator1`).
- **Example models:** indirect-response PD models; `Lee_2018_leuprolide_iv_rat.R` and siblings (`kin_moderator1` / `kout_moderator1`, the moderator-pool form); `Lindauer_2017_pembrolizumab.R`, `Siebinga_2023_lu177psma617.R` (tissue-exchange form), `Nguyen_2026_linezolid.R` (`kin_saliva` / `kout_saliva`, the central-to-saliva secretion and saliva-to-central reabsorption legs of a saliva-TDM model), `Kreuer_2014_propofol_lungcmt.R` (`kin_lung` / `kout_lung`, Kreuer 2014's `k1L` / `kL1`, the in and out legs of a plasma-driven lung concentration that does not deplete `central`), `Goryanin_2026_semaglutide_aging_qsp.R` (`kout_nausea`, the first-order resolution of nausea prevalence, and the biomarker turnover pairs `kin_cysc` / `kout_cysc` and `kin_leptin` / `kout_leptin`).

### lkout_bcell_periph_ratio, kout_bcell_periph_ratio (**canonical log-transformed ratio of the peripheral B-cell pool turnover rate to the circulating removal rate**)
- **Type:** paper-named-param
- **Role:** Log of the factor by which the individual circulating B-cell removal rate `kout` is multiplied to give the turnover rate of the extra-circulatory `bcell_periph` pool, `kout_bcell_periph <- exp(lkout_bcell_periph_ratio) * kout` (unitless). Used when the source estimates the peripheral rate as a fraction of the circulating one rather than as a free rate, so the IIV and covariate effects on `kout` carry through to `kout_bcell_periph`. Same `<param>_ratio` construction as `lvp_ratio`.
- **Source aliases:**
  - `Ratio KP/KM`, `KP = theta x KM` -- Dimelow 2023 Table 2 and Results 'Parameter identifiability'.
- **Example models:** `Dimelow_2023_belimumab.R` (`lkout_bcell_periph_ratio = log(0.0237)`, no IIV).
- **Notes:** The derived `kout_bcell_periph` follows the `kout_<compartment>` family, read as the rate of leaving the suffixed pool. In the founding model this flux is not mass-balanced into `bcell`: the circulating input is `kout * rbase * stim * bcell_periph`. Use a free `lkout_bcell_periph` instead whenever the source estimates the peripheral rate as its own parameter. Ratified 2026-11-06 with the Dimelow 2023 extraction.

### lkin_te, kin_te, lkin_te_ss, kin_te_ss (**canonical endogenous testosterone production rates: baseline and steady-state**)
- **Type:** paper-named-param
- **Role:** Zero-order endogenous testosterone input into the central compartment (amount / time). `kin_te` is the basal (predose, or drug-independent) rate and `kin_te_ss` the steady-state rate that production returns to during chronic exogenous testosterone. `lkin_te` / `lkin_te_ss` are the log-transformed `ini()` primaries.
- **Source aliases:**
  - `b base` -- Bi 2018 Table 2, basal LH-independent secretion rate (`kin_te`).
  - `Rb`, `Rss` -- Pastuszak 2021 Table 2 and the Results equation `R = Rb*exp(-K1*TIME) + Rss*(1 - exp(-K2*TIME))` (`kin_te`, `kin_te_ss`).
- **Example models:** `Bi_2018_testosteroneCypionate.R` (`kin_te` = 6.24 mg/day, plus an LH-driven Emax increment); `Pastuszak_2021_testosteroneUndecanoate.R` (founding example for `kin_te_ss`; `kin_te` = 0.445 mg/h also sets the predose initial condition `central(0) = kin_te / kel`, and `kin_te_ss` = 0.572 mg/h).
- **Notes:** A testosterone-suffixed member of the `kin` production-rate family (`_te` as in Bi 2018). The `_ss` token means "steady-state", as in `lcl_ss`. Pairs with `lk_suppression_te` / `lk_recovery_te` (next entry) when production is switched between the two rates over time.

### lk_suppression_te, k_suppression_te, lk_recovery_te, k_recovery_te (**canonical rate constants for suppression and recovery of endogenous testosterone production**)
- **Type:** paper-named-param
- **Role:** First-order rate constants (1 / time) of a time-varying endogenous production rate: `k_suppression_te` is how fast the baseline rate `kin_te` falls after exogenous testosterone starts, and `k_recovery_te` how fast production rises to `kin_te_ss`. Together: `R(t) = kin_te * exp(-k_suppression_te * t) + kin_te_ss * (1 - exp(-k_recovery_te * t))`, with `t` the time since the first dose. Log-transformed `ini()` primaries are `lk_suppression_te` / `lk_recovery_te`.
- **Source aliases:**
  - `K1`, `K2` -- Pastuszak 2021 Table 2 (units misprinted 'L/h'; they are 1/h) and the Results equation.
- **Example models:** `Pastuszak_2021_testosteroneUndecanoate.R` (founding example; `k_suppression_te` = 10 1/h FIXED, effectively an immediate switch-off; `k_recovery_te` = 0.000727 1/h, a recovery half-life of about 40 days).
- **Notes:** Spelled-out stems, per the maintainers' ruling. These describe an empirical change over time in a production rate, not a drug-concentration-driven feedback loop: no state carries the suppression. Distinct from `lkrec` / `lthalfrec` (recovery of an effect-compartment or indirect-response pool) and from the `_kdes` decay rate of a time-varying clearance (`cl_exp_kdes`). For another hormone, swap the analyte suffix (e.g. `lk_recovery_<analyte>`).

### lk_recovery_egfr, k_recovery_egfr, lk_decline_egfr, k_decline_egfr (**canonical rate constants for early graft recovery and long-term decline of eGFR**)
- **Type:** paper-named-param
- **Role:** First-order rate constants (1 / time) of an empirical eGFR trajectory after kidney transplantation: `k_recovery_egfr` is how fast eGFR rises to its peak as the graft recovers function, and `k_decline_egfr` how fast it then falls towards the plateau `rmin_egfr`. Together: `egfr(t) = (rmin_egfr + amp_decline_egfr) * (1 - exp(-k_recovery_egfr * t)) + amp_decline_egfr * (exp(-k_decline_egfr * t) - 1)`, with `t` the time since transplant. Log-transformed `ini()` primaries are `lk_recovery_egfr` / `lk_decline_egfr`.
- **Source aliases:**
  - `ka`, `ke` -- Kosinski 2023 Table 1 and Table 2 ('rate of exponential growth and decay').
- **Example models:** `Kosinski_2023_kidneyTransplant_egfr.R` (founding example; `k_recovery_egfr` = 44.7 1/year, a recovery half-life of about 6 days for a deceased-donor graft; `k_decline_egfr` = 0.0034 1/year).
- **Notes:** Spelled-out stems, as for `lk_recovery_te` / `lk_suppression_te`. The source's `ka` / `ke` are NOT absorption and elimination rate constants -- nothing is dosed -- so `lka` / `lkel` would mislead. Distinct from `lkrec` / `lthalfrec` (recovery of an effect-compartment or indirect-response pool). For another endpoint, swap the output suffix.

### lkin_stomach_deep, lkout_stomach_deep, kin_stomach_deep, kout_stomach_deep (**canonical stomach deep-pool exchange rate constants**)
- **Type:** paper-named-param
- **Role:** First-order rate constants (1 / time) for reversible, LINEAR partitioning of drug between a stomach precursor pool and a stomach deep pool in which it interacts non-specifically with cellular components. Members of the `kin_<compartment>` / `kout_<compartment>` tissue-exchange family: `kin_` names the leg INTO the suffixed compartment and `kout_` the leg back out, exactly as for `kin_tumor` / `kout_tumor`. The family entry's instruction to "prefer these role-based names over the source paper's numeric micro-constants" is what selects them over the source's `kass` / `kdis`, which say only that the process is an association / dissociation and not which compartment it fills.
- **Source aliases:** `kass` (precursor-to-deep), `kdis` (deep-to-precursor) -- Yoshii 2016 Table I and eqs. (4), (5), (6).
- **Example models:** `Yoshii_2016_acotiamide_rat_pbpk.R` (`kass` = 3.20e-5 1/min, `kdis` = 4.85e-6 1/min, both fitted).
- **Notes:** Two cautions. First, the suffixed compartment here is a `paper_specific_compartments` state rather than a canonical one, which the `kin` entry's "must be a canonical compartment" wording does not anticipate; the `lv_ulf1` / `lv_ulf2` precedent already establishes that a volume / rate token may follow a paper-specific state, and the alternative -- keeping the paper's bare `kass` / `kdis` -- would put two entirely generic names into the register. Second, this pair can coexist in ONE model with the bare indirect-response `kin` / `kout`, which mean something different (zero-order production and first-order loss of a turnover pool). The founding example carries both: `kin` / `kout` drive acetylcholine turnover while `kin_stomach_deep` / `kout_stomach_deep` move acotiamide between two drug pools. Always read the suffix before assuming which family a `kin` belongs to.

### lkel_saliva, kel_saliva (**canonical irreversible salivary elimination rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for IRREVERSIBLE loss of drug out of the `saliva` compartment -- physically swallowing plus salivary flow past the sampling site. It is the third leg of a saliva-TDM compartment, alongside the `kin_saliva` / `kout_saliva` pair from the `kin_<compartment>` / `kout_<compartment>` tissue-exchange family: `d/dt(saliva) = kin_saliva * central - (kout_saliva + kel_saliva) * saliva`. `lkel_saliva` is the log-transformed `ini()` primary and `kel_saliva` the bare form used inside `model()`.
- **Source aliases:**
  - `Kel` -- Nguyen 2026 Table 2 and Figure 1 ("Kel salivary elimination rate"); `K30` in that paper's supplementary Table S7 control stream.
  - `Kel saliva` -- Kruizinga 2022 Table 2 and Equation 1.
- **Example models:** `Nguyen_2026_linezolid.R` (founding example; `kel_saliva` = 2.13 1/h), `Kruizinga_2022_clonazepam.R` (`kel_saliva` = 1.95 1/h with IIV; empties oral-solution residue from a saliva compartment that receives no drug from `central`).
- **Notes:** The compartment suffix is what makes this name necessary rather than a convenience. The source paper's own symbol for the term is "Kel", which is the same word as the canonical bare central elimination rate constant `kel`; writing it unsuffixed in a model that also carries `kel <- cl / vc` would be a silent collision between two different physical processes. Registered as a compartment-suffixed member of the existing `kel_<suffix>` pattern (`kel_renal`, `kel_other`, `kel_gx`, `kel_dihydroart`, drug-suffixed `kel_<drug>`), and it generalises to any second sampling matrix with a one-way loss path -- a future `kel_<compartment>` for another matrix takes the same form. Note that `kout_saliva` and `kel_saliva` are NOT interchangeable even though both appear as first-order losses from the same state: `kout_saliva` is return towards plasma and `kel_saliva` leaves the system, and it is their sum that sets the saliva disposition rate while the RATIO to `kin_saliva` sets the steady-state saliva:plasma exposure ratio. Ratified 2026-09-02 with the Nguyen 2026 extraction; see `saliva` in `compartment-names.md`.

### lkel_peripheral1, kel_peripheral1 (**canonical irreversible elimination rate constant from the first peripheral compartment**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for IRREVERSIBLE loss of drug out of `peripheral1`, i.e. elimination from the tissue compartment rather than return to `central`: `d/dt(peripheral1) <- k12 * central - kel_peripheral1 * peripheral1` (plus `- k21 * peripheral1` when the model also has redistribution). `lkel_peripheral1` is the log-transformed `ini()` primary and `kel_peripheral1` the bare form used inside `model()`.
- **Source aliases:**
  - `kd` -- Shenoy 2024 Annexures 1 and 2 (MATLAB script, `kd = 3E-6 * mw`).
- **Example models:** `Shenoy_2024_morphine.R` (founding example; `kel_peripheral1` = 8.56e-4 1/min), `Shenoy_2024_fentanyl.R` (1.01e-3 1/min).
- **Notes:** A compartment-suffixed member of the `kel_<compartment>` pattern documented under `lkel_saliva`. Not interchangeable with `k21`: `k21` returns drug to `central`, `kel_peripheral1` removes it from the system. Generalises to `kel_peripheral2` for loss out of a second peripheral compartment.

### lsmax, smax (**canonical maximum zero-order production rate of a drug-STIMULATED turnover pool**)
- **Type:** paper-named-param
- **Role:** Saturating maximum of the zero-order PRODUCTION term of an indirect-response pool whose synthesis is stimulated by drug, entering as `d/dt(<pool>) <- smax * Cc / (ec50 + Cc) - kout * <pool>` (or the sigmoid form with `lhill`). Unlike the unitless `Imax`-style fractional multipliers, `smax` carries the pool's own rate units -- `[pool concentration] / time` (IU/mL/h in the founding example) -- because it IS the production rate rather than a scale factor on one. Inside `model()` the bare name is `smax`; the log-transformed `lsmax` form is the `ini()` primary, since a production rate is strictly positive. Pairs with `lec50` (the half-maximal driving concentration) and `lkout` (the pool's first-order elimination rate).
- **Source aliases:**
  - `Smax` -- Benson 2010 Table 2 and equation 1 ("Smax is the maximum rate of synthesis of IFN-alpha (in international units per milliliter per hour)").
  - `SC50` -- the partner half-maximal concentration in the same `Smax` / `SC50` notational convention; maps to the registered `lec50` / `ec50`, NOT to a new name.
- **Example models:** `Benson_2010_bhma_mouse.R` (founding example -- `lsmax <- log(294)` IU/mL/h, the maximum IFN-alpha synthesis rate induced in mice by the TLR-7 agonist BHMA, with `lec50 <- log(135)` ng/mL and `lkout <- log(0.958)` 1/h; the paper's own consistency check is that the maximum attainable response is `smax / kout` = 306 IU/mL).
- **Notes:** Ratified by the maintainers 2026-09-02 (PMC2825998). Deliberately NOT `kin`: the registered `kin` is the DRUG-FREE baseline production rate of a turnover pool, and reusing it for a quantity that is zero in the absence of drug would invert its meaning -- in the founding model the baseline production is exactly zero (unstimulated IFN-alpha was below the assay LOQ), so there is no `kin` to speak of. Deliberately NOT `emax` either: the maintainers' ratification records that `emax` / `lemax` has no entry in this register at all, and the `emax`-shaped names that do appear in model files are unitless fractional multipliers, so overloading that stem with rate units would mislead. The paper-named `smax_<suffix>` forms already in the registry (`Cao_2025_ferricCarboxymaltose_rat.R` `lsmax_iron`, `Garonzik_2016_daptomycin.R` `smax_s`, `Guiastrennec_2016_gastric_emptying.R` `smax_cckf`) are the multi-arm extension of this bare canonical: a model with a single stimulated pool uses `lsmax` / `smax`, and only a model that must carry two or more stimulated production maxima jointly takes the `_<suffix>` form. Where a paper's `Smax` carries `1/time` units because it scales a first-order rather than a zero-order term, it is a rate CONSTANT and belongs under a `kmax`-style name instead -- see `Mody_2023_doxorubicin_dexrazoxane_mdamb468.R`, which maps "Smax,DOX (1/h)" onto `lkmax_dox` for exactly this reason.

### lkinf_rbc, kinf_rbc (**canonical first-order influx rate constant into the red-cell analyte pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for LINEAR influx of drug or active metabolite from plasma into the intracellular red-cell pool (`rbc_<analyte>`, see `compartment-names.md`). Enters as `d/dt(rbc_<analyte>) = kinf_rbc * Cc - keff_rbc * rbc_<analyte>`, so the plasma concentration `Cc` must be expressed in the same concentration units as the red-cell state for the term to be dimensionally consistent.
- **Source aliases:**
  - `Kin` -- used in `Gebhard_2023_methotrexate.R` (paper symbol `K_in^MTX`).
- **Example models:** `Gebhard_2023_methotrexate.R` (`K_in^MTX = 0.031 1/day`), `Gebhard_2023_mercaptopurine_anc.R`, `Yu_2026_tenofovir.R` (`K_TFV-TFVdp-DBS = 0.0068 1/h`, driven by plasma tenofovir in a file whose dosed parent is tenofovir alafenamide -- see the Notes).
- **Notes:** The `kinf` stem is deliberately NOT `kin`: the canonical `kin` is a ZERO-ORDER production rate into an indirect-response turnover pool, which is a different quantity with different units, so reusing that stem would actively mislead. Distinct also from `clin` / `clef` (`Campagne_2019_cyclophosphamide_mouse.R`), which are plasma-to-tissue influx / efflux CLEARANCES (volume / time) paired with an `ecf` compartment; `kinf_rbc` / `keff_rbc` are first-order RATE CONSTANTS. The `_rbc` suffix marks the destination pool; no analyte suffix is carried because each model file holds a single drug arm. A future model fitting two red-cell INFLUX ARMS jointly would extend to `lkinf_rbc_<analyte>` -- but only then. A ruling by the maintainers (PMC12783228) settled the adjacent case: a model file that carries two prodrug arms but only ONE red-cell influx keeps the registered bare `lkinf_rbc` / `lkeff_rbc`, with the driving analyte named in the `label()` and the source-trace comment, because forking to a suffixed name away from an entry that already exists is the opposite of reuse-before-register. `Yu_2026_tenofovir.R` is that case: tenofovir alafenamide is the dosed parent and holds the bare compartment names, yet the single red-cell influx is driven by plasma tenofovir and is still `lkinf_rbc`. When a second influx genuinely does appear, add the suffixed sibling ALONGSIDE the bare entry rather than replacing it -- which is exactly how the [[lkinf_pbmc]] / [[lkinf_pbmc_<analyte>]] pair is structured.

### lkeff_rbc, keff_rbc (**canonical first-order efflux / elimination rate constant out of the red-cell analyte pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for loss of drug or active metabolite from the intracellular red-cell pool (`rbc_<analyte>`), combining efflux back to plasma, intracellular catabolism, and red-cell turnover into a single lumped rate. Enters as the `- keff_rbc * rbc_<analyte>` term of the red-cell ODE.
- **Source aliases:**
  - `Keff` -- used in `Gebhard_2023_methotrexate.R` and `Gebhard_2023_mercaptopurine.R` (paper symbols `K_eff^MTX`, `K_eff^6MP`).
- **Example models:** `Gebhard_2023_methotrexate.R` (`K_eff^MTX = 0.018 1/day`), `Gebhard_2023_mercaptopurine.R` (`K_eff^6MP = 0.041 1/day`), `Gebhard_2023_mercaptopurine_anc.R` (`K_eff^6MP = 0.050 1/day`), `Liu_2020_hydroxychloroquine_monkey.R` (`Kbc = 0.718 1/h`, a pure return of hydroxychloroquine from the red-cell pool to plasma).
- **Notes:** Because the rate is lumped, its reciprocal half-life is a red-cell residence property rather than a pure membrane-transport property -- Gebhard 2023's Discussion validates `K_eff^MTX = 0.018 1/day` against literature red-cell methotrexate half-lives of 30-40 days (0.017-0.023 1/day).

### lkinf_pbmc, kinf_pbmc (**canonical first-order influx rate constant into the PBMC analyte pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for LINEAR influx of drug or active metabolite from plasma into the intracellular peripheral-blood-mononuclear-cell pool (`pbmc_<analyte>`, see `compartment-names.md`). The PBMC parallel of `lkinf_rbc`: it enters as `d/dt(pbmc_<analyte>) = kinf_pbmc * Cc - keff_pbmc * pbmc_<analyte>`, so the plasma concentration driving it must be expressed in the same concentration units as the PBMC state. The BARE form names the influx driven by the dosed PARENT, per the standing parent-wins naming rule; when a single model file carries two prodrug or two parent arms feeding the same PBMC pool, the second influx takes the source-analyte suffix `lkinf_pbmc_<analyte>` (see the next entry).
- **Source aliases:**
  - `K_TAF-TFVdp-PBMC` -- used in `Yu_2026_tenofovir.R` (Yu 2026 Results 3.2.1 / Table 2, "intracellular uptake and activation rate from plasma TAF to PBMC TFV-dp").
- **Example models:** `Yu_2026_tenofovir.R` (`K_TAF-TFVdp-PBMC = 1.59 1/h`, the cathepsin-A-mediated route that makes tenofovir alafenamide load PBMCs far more efficiently than tenofovir disoproxil fumarate does), `Tang_2026_zidovudine.R` (Table 2 `kin = 1.22 ng/10^6 cells/uM/h`, driven by `CP_ZIDOVUDINE_UM`; the coefficient carries mixed units because the PBMC state is in ng per 10^6 cells while plasma is in umol/L).
- **Notes:** The `kinf` stem is deliberately NOT `kin`: the canonical `kin` is a ZERO-ORDER production rate into an indirect-response turnover pool, a different quantity with different units. Distinct from `clin` / `clef` (`Campagne_2019_cyclophosphamide_mouse.R`), which are plasma-to-tissue influx / efflux CLEARANCES (volume / time). The `_pbmc` suffix marks the destination pool and must match the canonical compartment stem `pbmc`. Intracellular PBMC nucleotide-analogue pools are a recurring shape in the HIV treatment and PrEP literature (Baheti 2011, Chen 2016, Yu 2026), so this family is expected to be reused rather than re-invented per paper.

### lkinf_pbmc_<analyte>, kinf_pbmc_<analyte> (**canonical source-suffixed PBMC influx rate constant**)
- **Type:** paper-named-param
- **Role:** The `lkinf_pbmc` influx rate constant, disambiguated by the plasma SOURCE species that drives it, for models in which more than one circulating moiety feeds the same PBMC pool. `<analyte>` is a registered metabolite suffix from `compartment-names.md`. The bare `lkinf_pbmc` is reserved for the parent-driven influx in the same file, so a file that carries both an `lkinf_pbmc` and an `lkinf_pbmc_<analyte>` reads unambiguously: bare means parent-driven, suffixed means driven by the named analyte.
- **Source aliases:**
  - `K_TFV-TFVdp-PBMC` -- used in `Yu_2026_tenofovir.R` as `lkinf_pbmc_tfv` (Yu 2026 Results 3.2.1 / Table 2, "intracellular uptake and activation rate from plasma TFV to PBMC TFV-dp").
- **Example models:** `Yu_2026_tenofovir.R` (`lkinf_pbmc_tfv`, `K_TFV-TFVdp-PBMC = 0.0116 1/h`, two orders of magnitude below the parent-driven `lkinf_pbmc`; the two rate constants together give a PBMC pool that is about 98% tenofovir-alafenamide-driven after a tenofovir alafenamide dose).
- **Notes:** This is the PBMC realisation of the extension axis the `lkinf_rbc` entry anticipated ("a future model fitting two red-cell arms jointly would extend to `lkinf_rbc_<analyte>`"). Add such a suffixed sibling ALONGSIDE the bare entry, never as a replacement for it -- the same ruling determined that a red-cell pool with a single influx keeps the registered bare `lkinf_rbc` even when the file's dosed parent is a different species, with the driving analyte stated in the `label()` and source-trace comment instead.

### lkeff_pbmc, keff_pbmc (**canonical first-order efflux / elimination rate constant out of the PBMC analyte pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for loss of drug or active metabolite from the intracellular PBMC pool (`pbmc_<analyte>`), lumping efflux back to plasma, intracellular dephosphorylation or catabolism, and cell turnover into a single rate. Enters as the `- keff_pbmc * pbmc_<analyte>` term of the PBMC ODE. A pool has only one loss term, so this name stays bare even when the pool has two named influxes.
- **Source aliases:**
  - `Kel-PBMC` -- used in `Yu_2026_tenofovir.R` (Yu 2026 Results 3.2.1 / Table 2, "elimination rate from PBMC").
- **Example models:** `Yu_2026_tenofovir.R` (`Kel-PBMC = 0.0127 1/h`), `Tang_2026_zidovudine.R` (Table 2 `kout = 3.76 1/h`, pure efflux of parent zidovudine back to plasma; the phosphorylated pools leave only by dephosphorylation back to it).
- **Notes:** The PBMC parallel of `lkeff_rbc`, and lumped in the same sense: `log(2) / keff_pbmc` is an intracellular residence half-life rather than a pure membrane-transport property. Yu 2026 quotes a PBMC tenofovir-diphosphate half-life of 60 h against `log(2) / 0.0127 = 54.6 h`, because the published figure is an effective half-life read from the simulated concentration-time profile rather than `log(2) / k`.

### lkeff_milk, keff_milk (**canonical first-order elimination rate constant out of the breast-milk compartment**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for loss of drug out of the canonical `milk` compartment to a sink, lumping removal of milk from the breast by feeding or expression together with milk turnover into a single rate. Enters as the `- keff_milk * milk` term of the milk ODE, exactly as its `lkeff_rbc` / `lkeff_pbmc` siblings enter theirs. Use it only for a UNIDIRECTIONAL milk model in which nothing returns from milk to plasma; when the milk compartment exchanges back with `central`, the transfer is a `k_<from>_<to>` pair (`k_central_milk` / `k_milk_central`) or a `q_milk` / `pcmilk` clearance parameterisation instead.
- **Source aliases:**
  - `kmilk_e` -- used in `Baklouti_2026_amoxicillin.R` (paper symbol `k_milk,e`, "the elimination rate constant of amoxicillin from milk").
- **Example models:** `Baklouti_2026_amoxicillin.R` (`kmilk_e = 0.33 1/h`).
- **Notes:** Registered by the maintainers 2026-09-02 (PMC13206287). Extends the `keff_<pool>` efflux family from intracellular analyte pools (`rbc_<analyte>`, `pbmc_<analyte>`) to a secretory matrix compartment; the family's Role sentence already described the quantity verbatim. Distinct from `kmilkinf` (`Wattanakul_2024_primaquine_motherinfant.R`), which is the dyad milk-to-infant-depot transfer normally fixed high, and from `k_milk_central`, which returns drug to plasma. Lumped in the same sense as its siblings, and in this founding case deliberately so: Baklouti 2026's Discussion notes that "in our model, the drug is continuously eliminated from the milk compartment, whereas in reality, this elimination occurs only at the time of feedings", which makes the resulting relative-infant-dose estimate conservative. The ratio `k_central_milk / keff_milk` is the model's steady-state milk:plasma AUC ratio whenever `vmilk == vc`, which is the natural closed-form falsifier for an extraction using this name.

### lkeff_elf, keff_elf (**canonical first-order elimination rate constant out of the epithelial-lining-fluid compartment**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for loss of drug out of the canonical `elf` compartment to a sink, with nothing returning to plasma. Enters as the `- keff_elf * elf` term of the ELF ODE, paired with the `k_central_elf` influx that drains `central`; the steady-state ELF:plasma concentration ratio is `k_central_elf / keff_elf` when the ELF concentration is the ELF amount divided by `vc`. Use it only for a UNIDIRECTIONAL ELF compartment; when ELF exchanges back with `central`, the transfer is the `k_central_elf` / `k_elf_central` pair instead.
- **Source aliases:**
  - `K40` -- used in `Ganesan_2022_epetraborole.R` (Ganesan 2022 Table 2, "rate constant out of the ELF compartment", NONMEM general-linear notation for compartment 4 to the output compartment 0).
- **Example models:** `Ganesan_2022_epetraborole.R` (`K40 = 0.661 1/h`, with `K14 = 0.266 1/h` as `k_central_elf`).
- **Notes:** Pool-token sibling of `lkeff_milk` in the `keff_<pool>` family, whose Role sentence describes the same quantity for the breast-milk compartment. Distinct from `lke0`, which `Zhang_2021_tazobactam.R` uses for the elimination rate of an ELF link compartment that does not deplete `central`: there the ELF is an effect-compartment-style link, here the ELF is a real compartment through which drug leaves the body.

### lkeff_brain, keff_brain (**canonical first-order elimination rate constant out of the brain compartment**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for loss of drug out of the bare `brain` compartment to a sink, lumping efflux back to blood, clearance to the lymph nodes and local metabolism into one rate. Enters as the `- keff_brain * brain` term of the brain ODE, paired with the `k_central_brain` influx that drains `central`; nothing returns to `central` in the model. Use it only for a UNIDIRECTIONAL brain compartment; when the source fits a return leg, use a `k_brain_central` transfer instead.
- **Source aliases:**
  - `k30` -- Kaikousidis 2023 Figures 2 and 4 and Tables 2-4 ("brain elimination constant"; Section 3.1 lists the lumped processes).
- **Example models:** `Kaikousidis_2023_donepezil_oral_meandata_mouse.R` (`k30 = 0.325 1/min`) and its `_oral_rawdata_`, `_intranasal_meandata_`, `_intranasal_rawdata_` and `_combined_` siblings.
- **Notes:** Brain-compartment sibling of `lkeff_elf` / `lkeff_milk` in the `keff_<pool>` family. The founding paper adopts the lumped brain-elimination rate from Stevens et al. (2011), and notes the structure is the parent-metabolite one, in which only the ratio of the influx rate to the brain volume is identifiable unless the blood volume is fixed.

### kinf_liver, keff_liver (**canonical first-order blood-to-liver influx and liver-to-blood efflux rate constants of a PET liver-tissue model**)
- **Type:** paper-named-param
- **Role:** Bare first-order rate constants (1 / time) of the reversible exchange between the hepatic blood space and the `liver` tissue state in a PET tissue-kinetics model driven by a measured input function. `kinf_liver` multiplies the tracer AMOUNT in the hepatic blood space (`fvasc_liver * ORGVOL_LIVER * C_in`), so `d/dt(liver) = kinf_liver * xblood - (keff_liver + ...) * liver`; `keff_liver` returns tracer from tissue to blood.
- **Source aliases:**
  - `k1`, `k2` -- Hernandez Lozano 2019 Eqs. 4 and 15 and Tables I-IV (the conventional PET K1 / k2 symbols; the registered `k1` is a binding association rate constant, which is why the PET symbol is not reused).
- **Example models:** `HernandezLozano_2019_erlotinib_3c_aif.R`, `HernandezLozano_2019_erlotinib_3c_dif.R`, `HernandezLozano_2019_erlotinib_4c_aif.R`, `HernandezLozano_2019_erlotinib_4c_dif.R` (scan-condition means; e.g. 4C arterial input, erlotinib-study baseline k1 = 2.391 and k2 = 0.060 1/min).
- **Notes:** Liver-pool members of the `kinf_<pool>` / `keff_<pool>` family (`kinf_rbc`, `keff_rbc`, `keff_brain`). Because `kinf_liver` acts on the blood AMOUNT rather than on a concentration, the hepatic uptake clearance is `kinf_liver * fvasc_liver * ORGVOL_LIVER` (Hernandez Lozano 2019 Eq. 13 divides it by body weight); a model whose influx acts on a concentration needs its own entry.

### ktr_bile (**canonical first-order transfer rate constant out of a lumped bile-duct state**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) moving tracer or drug out of the bare lumped `bile_transit` state into the downstream biliary compartment (`gallbladder` or a gut lumen): `d/dt(bile_transit) = kbile * liver - ktr_bile * bile_transit`.
- **Source aliases:**
  - `k5` -- Hernandez Lozano 2019 Eq. 5-6 and Tables II / IV (intrahepatic bile duct to extrahepatic bile duct / gall bladder).
- **Example models:** `HernandezLozano_2019_erlotinib_4c_aif.R`, `HernandezLozano_2019_erlotinib_4c_dif.R`.
- **Notes:** The rate-constant counterpart of the residence time `mtt_bile` (`ktr_bile = 1 / mtt_bile` for a single lumped state); use `ktr_bile` when the source estimates and reports the rate constant, so the published value is carried without inversion. The hepatic efflux clearance of the founding model is `ktr_bile * V_ih` with the intrahepatic bile-duct volume fixed at 0.0032 mL per mL liver (Eq. 14).

### fha, fpv (**canonical hepatic-artery and portal-vein fractions of the liver blood supply**)
- **Type:** paper-named-param
- **Role:** Dimensionless fractions of the liver's blood supply delivered by the hepatic artery (`fha`) and the portal vein (`fpv`), used to build a dual input function `C_in = fha * C_HA + fpv * C_PV` for a liver tissue-kinetics model.
- **Source aliases:**
  - `f_HA`, `f_PV` -- Hernandez Lozano 2019 Eq. 3 (fixed at 0.25 and 0.75).
- **Example models:** `HernandezLozano_2019_erlotinib_3c_dif.R`, `HernandezLozano_2019_erlotinib_4c_dif.R`.
- **Notes:** Fractions of HEPATIC inflow, not of cardiac output; distinct from `fq_<organ>`. The two normally sum to 1, but both are registered because sources print and fix them separately.

### beta_pv (**canonical portal-vein impulse-response parameter of a mathematically derived portal input**)
- **Type:** paper-named-param
- **Role:** Parameter (time) of the gut-passage impulse-response function `h(t) = beta_pv / (beta_pv + t)^2` that converts the arterial tracer curve into a portal-vein curve by convolution, `C_PV(t) = integral_0^t h(t - tau) C_HA(tau) dtau` (Winterdahl et al. 2011). Larger values delay and flatten the portal curve.
- **Source aliases:**
  - `beta` -- Hernandez Lozano 2019 Eq. 2 and Tables I-IV.
- **Example models:** `HernandezLozano_2019_erlotinib_3c_dif.R`, `HernandezLozano_2019_erlotinib_4c_dif.R` (estimated per subject; scan-condition means 0.97-1.96 min).
- **Notes:** Not a mean transit time and not `mtt`: the kernel integrates to 1 but its mean is infinite (the tail decays as `t^-2`). The founding models evaluate the convolution as a 14-term sum-of-exponentials ODE quadrature of the kernel.

### lvmax_rbc, vmax_rbc (**canonical saturable-influx maximum rate into the red-cell analyte pool**)
- **Type:** paper-named-param
- **Role:** Maximum rate (concentration / time, e.g. umol/L/day) of SATURABLE Michaelis-Menten influx from plasma into the intracellular red-cell pool: `d/dt(rbc_<analyte>) = vmax_rbc * Cc / (km_rbc + Cc) - keff_rbc * rbc_<analyte>`.
- **Source aliases:**
  - `Vmm` -- used in `Gebhard_2023_mercaptopurine.R` (paper symbol `V_mm^6MP`).
- **Example models:** `Gebhard_2023_mercaptopurine.R` (`V_mm^6MP = 0.096 umol/L/day`), `Gebhard_2023_mercaptopurine_anc.R` (`V_mm^6MP = 0.21 umol/L/day`), `Liu_2020_hydroxychloroquine_monkey.R` (`Kcbmax = 2.48 mg/h`, an AMOUNT rate driven by the central AMOUNT because the red-cell state `rbc_hcq` is carried in mg), `Morse_2012_ghb_rbc_invitro.R` (`Vmax = 20.9 nmol/mg protein/min at pH 7.4`, `5.3` at pH 6.5; carried as the experimental-condition-suffixed pair `lvmax_rbc_ph74` / `lvmax_rbc_ph65`).
- **Notes:** Extends the blessed `vmax_<suffix>` / `km_<suffix>` disambiguation pattern to a saturable INFLUX. Distinct from the canonical bare `vmax` / log `lvmax`, which are registered for saturable ELIMINATION and carry amount/time units; `vmax_rbc` is an influx into a concentration state and therefore carries concentration/time units -- except where the destination `rbc_<analyte>` state is itself normalised per mg of red-cell protein, as in an in vitro uptake assay, in which case it carries amount / mass protein / time (see `rbc_ghb` in `compartment-names.md`). **Experimental-condition suffixes.** When a source fits the same influx structure independently under two or more deliberately varied experimental conditions, and shares no parameter between them, append a condition token to the registered stem -- `lvmax_rbc_ph74` / `lvmax_rbc_ph65`, and likewise for `lkm_rbc_*` and `lkinf_rbc_*` -- and switch on the corresponding covariate inside `model()`. This is the same device `HernandezLozano_2025_apramycin_invitro.R` uses for its per-strain-and-pH drug-effect parameters, and it is distinct from the `lkinf_rbc_<analyte>` extension reserved for a model fitting two red-cell influx ARMS jointly: a condition suffix indexes one arm characterised repeatedly, an analyte suffix indexes genuinely different arms. Keep the bare registered name whenever only one condition was studied.

### lkm_rbc, km_rbc (**canonical saturable-influx half-saturation concentration for the red-cell analyte pool**)
- **Type:** paper-named-param
- **Role:** Michaelis constant (concentration, e.g. umol/L) of the saturable influx into the intracellular red-cell pool; the plasma concentration at which influx reaches half of `vmax_rbc`.
- **Source aliases:**
  - `Kmm` -- used in `Gebhard_2023_mercaptopurine.R` (paper symbol `K_mm^6MP`).
- **Example models:** `Gebhard_2023_mercaptopurine.R` (`K_mm^6MP = 0.016 umol/L`), `Gebhard_2023_mercaptopurine_anc.R` (`K_mm^6MP = 0.14 umol/L`), `Liu_2020_hydroxychloroquine_monkey.R` (`Acb50 = 7.05 mg`, an AMOUNT in the central compartment).
- **Notes:** Paired with `lvmax_rbc`; both are meaningless alone.

### lvmax_plt, vmax_plt (**canonical maximum uptake rate into the platelet analyte pool**)
- **Type:** paper-named-param
- **Role:** Maximum first-order uptake rate (1 / time / volume) of free drug from the central compartment into the platelet pool `plt_<analyte>`: `uptake = vmax_plt * vc * (1 - plt_<analyte> / (km_plt + plt_<analyte>)) * central`. The rate is first order in the free central amount and shuts off as the pool fills.
- **Source aliases:**
  - `Vmax,p` -- Bihorel 2026 Table 1 ('Vmax,p: Maximum binding rate to platelets (1/day/L)') and Figure 1 ODEs.
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; 0.0310 1/day/L).
- **Notes:** Named after `lvmax_rbc`, but the units differ. `vmax_rbc` is a Michaelis-Menten maximum flux (concentration or amount / time); `vmax_plt` in the founding example multiplies an amount and a volume, so it carries 1 / time / volume. Read the units from `label()`.

### lkm_plt, km_plt (**canonical half-saturation amount of the platelet analyte pool**)
- **Type:** paper-named-param
- **Role:** Amount of drug in the platelet pool `plt_<analyte>` at which the uptake rate falls to half of its maximum. It saturates the uptake in the accumulated pool, not in the plasma concentration.
- **Source aliases:**
  - `Km,p` -- Bihorel 2026 Table 1 ('Km,p: Amount of free aflibercept at half Vmax,p (mg)').
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; 42.7 mg, RSE 159%).
- **Notes:** Paired with `lvmax_plt`; both are meaningless alone. Not a Michaelis constant on the driving concentration, unlike `km_rbc` and the bare `km`.

### lkel_plt, kel_plt (**canonical irreversible elimination rate constant from the platelet analyte pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) for irreversible loss of drug out of the platelet pool `plt_<analyte>`; nothing returns to plasma. `lkel_plt` is the log-transformed `ini()` primary and `kel_plt` the bare form inside `model()`.
- **Source aliases:**
  - `K70` -- Bihorel 2026 Table 1 ('K70: Elimination rate constant from platelet') and Figure 1 ODEs.
- **Example models:** `Bihorel_2026_aflibercept.R` (founding example; 0.0265 1/day).
- **Notes:** A compartment-suffixed member of the `kel_<suffix>` pattern (`kel_saliva`). Use `keff_plt` instead for a return flux to plasma, following `keff_rbc`.

### lvmax_saliva, vmax_saliva (**canonical maximum rate of saturable central-to-saliva transport**)
- **Type:** log-transformed-pk
- **Role:** Michaelis-Menten maximum rate (amount / time) of saturable transport of drug from the central compartment into the canonical `saliva` compartment: `d/dt(saliva) <- vmax_saliva * Cc / (km_saliva + Cc) - kel_saliva * saliva`. Paired with `lkm_saliva`; both are meaningless alone. Extends the blessed `vmax_<process>` / `km_<process>` disambiguation pattern (`vmax_reab` / `km_reab`, `vmax_rbc` / `km_rbc`) to salivary secretion.
- **Source aliases:**
  - `Vmax` -- Huang 2026 Table 3 (`theta_Vmax`, "the maximum reaction rate") and Equation 8.
- **Example models:** `Huang_2026_tiapride.R` (`Vmax = 34.7 mg/h`, estimated with RSE 13%; oral tiapride in children, plasma-saliva joint model).
- **Notes:** Distinct from the bare `vmax`, which is registered for saturable ELIMINATION. Saturable rather than linear transport is a substantive model-selection result, not a default: Huang 2026 reports that a linear plasma-to-saliva transfer "resulted in marked overprediction of saliva concentration in the high-concentration range", which is the signature of the ion-trapping ceiling the Discussion attributes to salivary buffering capacity and limited proton supply. Whenever a paper instead selects a plain saliva:plasma scale factor with no saliva kinetics, the right name is `fsaliva` / `lfsaliva`, not this pair.

### lkm_saliva, km_saliva (**canonical Michaelis constant for saturable central-to-saliva transport**)
- **Type:** log-transformed-pk
- **Role:** Michaelis-Menten constant of central-to-saliva transport -- the plasma concentration at which salivary secretion reaches half of `vmax_saliva`. Expressed as a concentration in the CENTRAL compartment, not in saliva. Paired with `lvmax_saliva`; both are meaningless alone.
- **Source aliases:**
  - `Km` / `KM` -- Huang 2026 Table 3 (`theta_Km`) and Equation 9.
- **Example models:** `Huang_2026_tiapride.R` (`Km = 762 ng/mL`, held constant because its estimated RSE was unacceptably high).
- **Notes:** Commonly unidentifiable and held constant, because a saturable secretion curve is only well determined when the observed plasma range straddles the constant. Check where it sits before trusting the saliva output: in the founding example `Km` = 762 ng/mL falls INSIDE the observed plasma range (Figure 4A spans roughly 0-1700 ng/mL), so the predicted saliva:plasma ratio varies severalfold across the data rather than behaving as a constant partition.

### lvmax_lung, vmax_lung (**canonical maximum rate of saturable central-to-lung transfer**)
- **Type:** log-transformed-pk
- **Role:** Maximum rate (amount / time) of saturable transfer of drug from the central compartment into the canonical `lung` tissue compartment. Paired with `lkm_lung`; both are meaningless alone. In the founding example the saturation is on the central AMOUNT: `vmax_lung * central / (km_lung + central)`.
- **Source aliases:**
  - `Kclmax` -- Liu 2020 Table 4 ("Maximum rate constant from the central compartment to lung"; no unit printed, "h-1" in the Results text) and Equation 1. Equation 1 and the Figure 2 arrow `Kclmax/(Acl50 + A1)` multiplying A1 make the flux an amount rate, so the value is carried in mg/h.
- **Example models:** `Liu_2020_hydroxychloroquine_monkey.R` (`Kclmax` = 1.92 mg/h; founding example).
- **Notes:** A well-formed member of the `vmax_<process>` / `km_<process>` disambiguation family (`vmax_rbc` / `km_rbc`, `vmax_saliva` / `km_saliva`, `vmax_reab` / `km_reab`), with the destination token taken from the canonical `lung` compartment. Distinct from the tissue-to-plasma partition coefficients `kp_lung` / `lkp_lung` and from the epithelial-lining-fluid family (`lq_elf`, `km_elf`). With saturable uptake and first-order return (`k_lung_central`) the lung amount plateaus at `vmax_lung / k_lung_central` under sustained high central amounts, independent of dose.

### lkm_lung, km_lung (**canonical half-saturation constant for saturable central-to-lung transfer**)
- **Type:** log-transformed-pk
- **Role:** Half-saturation constant of the saturable central-to-lung transfer: the central quantity at which the transfer reaches half of `vmax_lung`. Paired with `lvmax_lung`.
- **Source aliases:**
  - `Acl50` -- Liu 2020 Table 4 ("Amount of central compartment where the rate to lung is half-maximal").
- **Example models:** `Liu_2020_hydroxychloroquine_monkey.R` (`Acl50` = 0.498 mg; founding example).
- **Notes:** In the founding example this is an AMOUNT in the central compartment (mg), not a concentration. Most `km_<process>` entries are concentrations, so state the unit in the `label()`.

### lvmax_peripheral1, vmax_peripheral1 (**canonical maximum rate of saturable central-to-peripheral1 distribution**)
- **Type:** log-transformed-pk
- **Role:** Maximum rate (amount / time) of saturable Michaelis-Menten distribution from the central compartment into the canonical `peripheral1` compartment: `(vmax_peripheral1 * Cc) / (km_peripheral1 + Cc)`. Paired with `lkm_peripheral1`; both are meaningless alone.
- **Source aliases:**
  - `Tmax` -- Oostenbrink 2024 Table 1 and Online Supplementary Appendix p. 33 (`$DES`: `(TMAX*C1)/(TM+C1)`, "maximum transport rate of distribution towards peripheral compartment"); Ibrahim 2026 (`Tmax`).
  - `VMTR` -- Chen 2014 and Salem 2023 (`lvmtr` in pre-existing paclitaxel models).
- **Example models:** `Oostenbrink_2024_atlg.R` (`Tmax` = 1,790 mg/day, printed as AU/day in Table 1; founding example).
- **Notes:** Destination-compartment member of the `vmax_<process>` / `km_<process>` disambiguation family (`vmax_reab` / `km_reab`, `vmax_rbc` / `km_rbc`, `vmax_saliva` / `km_saliva`, `vmax_lung` / `km_lung`), naming the destination `peripheral1` so a three-compartment model with saturable distribution into a second peripheral compartment extends cleanly to `lvmax_peripheral2` / `lkm_peripheral2`. Distinct from bare `lvmax` (Michaelis-Menten elimination from central) and `ltmax_abs` (saturable absorption from depot).

### lkm_peripheral1, km_peripheral1 (**canonical half-saturation constant for saturable central-to-peripheral1 distribution**)
- **Type:** log-transformed-pk
- **Role:** Michaelis-Menten half-saturation concentration (or amount) in the central compartment at which saturable distribution into `peripheral1` reaches half of `vmax_peripheral1`. Paired with `lvmax_peripheral1`; both are meaningless alone.
- **Source aliases:**
  - `Tm` -- Oostenbrink 2024 Table 1 and Online Supplementary Appendix p. 33 (`$DES`: `(TMAX*C1)/(TM+C1)`, "Michaelis-Menten constant saturable distribution towards peripheral compartment").
  - `KMTR` -- Chen 2014 and Salem 2023 (`lkmtr` in pre-existing paclitaxel models).
  - `Kmt` -- Ibrahim 2026 (`lkmt` in pre-existing paclitaxel model).
- **Example models:** `Oostenbrink_2024_atlg.R` (`Tm` = 3,540 AU/mL, printed as AU/L in Table 1, with IIV `etalkm_peripheral1`; founding example).
- **Notes:** Paired with `lvmax_peripheral1`. Distinct from bare `lkm` (Michaelis-Menten elimination from central) and `lkt_abs` (saturable absorption from depot). Because `Tm` can lie well above typical peak concentrations when saturation is weak, check parameter RSE and bootstrap stability.

### lvsaliva, vsaliva (**canonical apparent saliva compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Apparent volume of the canonical `saliva` compartment, used to convert the salivary drug amount to the observed salivary concentration, `Csaliva <- saliva / vsaliva` (volume). Member of the `lv<compartment>` family that names a volume after the canonical compartment it scales, alongside `lvcsf` and `lvelf`.
- **Source aliases:**
  - The divisor `0.001` (L) in Kruizinga 2022 Equation 3, "the volume of the saliva compartment in litres", fixed to 1 mL (Results 3.1).
- **Example models:** `Huang_2026_tiapride.R` (`vsaliva = 1.35 L`, fixed; NOT reported by the paper and recovered from the published visual predictive check), `Kruizinga_2022_clonazepam.R` (`vsaliva = 0.001 L`, fixed and printed by the paper).
- **Notes:** Use only when the saliva state has its own scale. When the saliva compartment instead shares the central volume, write `Csaliva <- saliva / vc` and register no volume at all -- that is what `Nguyen_2026_linezolid.R` does. **This quantity is a known under-reporting trap.** Papers that fit a saliva compartment with the NONMEM ADVAN6 subroutine routinely tabulate the transport and elimination parameters while leaving the compartment's scaling term (`S3`, or an apparent volume) out of the parameter table entirely, because in the control stream it is a scale statement rather than a `$THETA`. The saliva concentration output is then not reconstructable from the published record at all: in the founding example, candidate recoveries spanned 1 L to 3.2 L, a range over which every reported saliva number moves more than threefold. Treat a missing saliva scale as a reporting gap to be recovered explicitly and annotated, never as a value to be assumed silently, and state the recovery and its uncertainty in the vignette Errata.

### lfcontam_saliva, fcontam_saliva (**canonical fraction of an oral dose left as residue in the saliva compartment**)
- **Type:** log-transformed-pk
- **Role:** Fraction of an oral dose that remains in the mouth as residue and contaminates the saliva samples, applied as a bioavailability on a duplicate dose record into the canonical `saliva` compartment: `f(saliva) <- fcontam_saliva`, with the same amount also dosed to `depot`. The residue then empties first-order through `kel_saliva`. `lfcontam_saliva` is the log-transformed `ini()` primary; IIV is `etalfcontam_saliva`.
- **Source aliases:**
  - `F saliva` -- Kruizinga 2022 Table 2 (0.033 in units printed as '% 1000^-1', i.e. per mille, so 3.3e-5 of the dose) and Results 3.1 ("a fraction of the full dose (F saliva) remained in this compartment").
- **Example models:** `Kruizinga_2022_clonazepam.R` (founding example; `lfcontam_saliva = log(0.033e-3)` with `etalfcontam_saliva ~ 0.28`).
- **Notes:** Deliberately NOT `fsaliva`: in this register `fsaliva` is the saliva:plasma concentration ratio of the `f<matrix>` family, and the founding paper's own symbol `F saliva` would collide with it. The residue does not pass through `central` and does not reduce the systemic dose, so the depot dose record keeps its full amount (`f(depot)` is unaffected). Applies to any oral liquid, buccal or sublingual formulation whose residue is measured in saliva early after the dose.

### linieff, inieff (**canonical mid-therapy initialisation fraction for a turnover / maturation chain**)
- **Type:** paper-named-param
- **Role:** Dimensionless fraction of the turnover baseline (`rbase`) at which a turnover or maturation chain is initialised when the observation record starts DURING ongoing therapy rather than at drug-free baseline. The terminal state is initialised at `inieff * rbase` and the upstream chain states at the steady-state values implied by that terminal value, so the chain begins at a treatment steady state carrying an unobserved historical drug effect rather than at the untreated baseline.
- **Source aliases:**
  - `inieff` -- used in `Gebhard_2023_mercaptopurine_anc.R` (Gebhard 2023 main text: "we assume to have reached a treatment steady state with an additional parameter `inieff` describing the drug effect at the initial time point and `X_ma(0) = inieff * base`").
- **Example models:** `Gebhard_2023_mercaptopurine_anc.R` (`inieff = 0.87`, RSE 22%, CV 54%; Friberg chain initialised mid-maintenance-therapy for childhood ALL).
- **Notes:** Estimated with IIV in Gebhard 2023, which is what distinguishes it from a fixed initialisation convention: it absorbs the between-patient spread in how suppressed each patient's ANC already was when their record began. A value of 1 recovers the ordinary drug-free-baseline initialisation. Distinct from `rbase`, which is the untreated baseline itself.

### kdeg (**canonical degradation rate**)
- **Type:** paper-named-param
- **Role:** First-order degradation rate constant (paper-synonym for elimination in turnover models). Also the chemical degradation rate constant of a drug in its prepared infusion solution, or in a biological matrix such as serum, where it contributes the clearance arm `kdeg * vc`.
- **Source aliases:** none.
- **Example models:** turnover PD models; `Tien_2024_meropenem.R` (in-container degradation of meropenem, linear-additive temperature and solution-strength effects plus an additive random slope, as fitted by `lmer`); `Liebchen_2021_meropenem.R` (spontaneous, non-enzymatic degradation of meropenem in buffered human serum at 37 degC, 0.025 1/h, fixed from an in vitro experiment and entering the body clearance as the additive arm `cl_decay = kdeg * vc`).

### lkdeg_<organ>, kdeg_<organ>, lkdeg_blood, kdeg_blood (**canonical per-organ and blood degradation rate constants of a carrier**)
- **Type:** paper-named-param
- **Role:** Organ-resolved members of `kdeg`: first-order degradation rate constant (1 / time) of a carrier (nanoparticle) in every pool of the named organ (vascular `<organ>_vas`, endothelial-bound `<organ>_ec`, tissue `<organ>`); `kdeg_blood` applies to the venous and arterial blood (`venous`, `arterial`). The `<organ>` token is a canonical bare organ compartment name.
- **Source aliases:**
  - `Kdeg_i`, `K_i_deg` -- Glass 2022 Equations 5-7 and Supplementary Table S4.
  - `Kdeg_vein`, `Kdeg_art`, `K_deg_vein` -- Glass 2022 Equations 3, 4, 8 and 9.
- **Example models:** `Glass_2022_icam1Nanoparticle_modelA_mouse.R`, `Glass_2022_icam1Nanoparticle_modelB_mouse.R`, `Glass_2022_icam1Nanoparticle_branched_mouse.R`.
- **Notes:** Use bare `kdeg` when a model has one degradation rate.

### lkup_<organ>, kup_<organ> (**canonical receptor-mediated endothelial-to-tissue uptake rate constants**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which carrier bound to the endothelial-cell surface of the named organ (`<organ>_ec`) is taken into the organ tissue (`<organ>`) by receptor-mediated endocytosis / transcytosis.
- **Source aliases:**
  - `Kup_i`, `K_i_up` -- Glass 2022 Equations 6, 7 and 32-33 and Supplementary Table S4.
- **Example models:** `Glass_2022_icam1Nanoparticle_modelA_mouse.R`, `Glass_2022_icam1Nanoparticle_modelB_mouse.R`, `Glass_2022_icam1Nanoparticle_branched_mouse.R`.
- **Notes:** Distinct from `kint`, which internalises a drug-target complex and removes it, and from `kphag`, phagocytic uptake by host cells. `kup` moves an endothelium-bound carrier into the tissue of the same organ.

### lkupns_<organ>, kupns_<organ> (**canonical non-specific vascular-to-tissue uptake rate constants**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which carrier in the vascular pool of the named organ (`<organ>_vas`) enters the organ tissue (`<organ>`) without receptor binding (passive transport through the endothelial intercellular cleft).
- **Source aliases:**
  - `KNS_i`, `K_NS` -- Glass 2022 Equations 5, 7 and 33 and Supplementary Table S4.
- **Example models:** `Glass_2022_icam1Nanoparticle_modelA_mouse.R`, `Glass_2022_icam1Nanoparticle_modelB_mouse.R`, `Glass_2022_icam1Nanoparticle_branched_mouse.R`.
- **Notes:** Not `kns`: that name is the linear non-saturable protein-binding constant. The `ns` qualifier on `kup` keeps the non-specific route beside the receptor-mediated `kup_<organ>`.

### np_diam (**canonical nanoparticle diameter**)
- **Type:** paper-named-param
- **Role:** Diameter (nm) of the nanoparticle, a fixed property of the formulation that sets size-dependent rate constants inside `model()` (in Glass 2022, the Stokes-Einstein binding on-rate and the size-dependent endothelial association constant that sets the off-rate). Carried as a fixed `ini()` value, not a covariate column, because it is a property of the dosed product; override it with `params` to simulate another size.
- **Source aliases:**
  - `a` -- Glass 2022 Section 2.5.2 and Supplementary Tables S1-S3 (4, 15, 50, 79 and 100 nm).
- **Example models:** `Glass_2022_icam1Nanoparticle_modelA_mouse.R`, `Glass_2022_icam1Nanoparticle_modelB_mouse.R`, `Glass_2022_icam1Nanoparticle_branched_mouse.R`.

### infusion_log_intercept (**canonical log-scale intercept of an in-container stability model**)
- **Type:** paper-named-param
- **Role:** Intercept of a first-order in-vitro stability model `log(C / C0) = infusion_log_intercept - kdeg * t`, i.e. the modelled log fraction of the initial concentration remaining at preparation (ideally 0). Enters the observable `infusion_fraction_remaining`; it does not scale the delivered dose.
- **Source aliases:**
  - `mu` / `(Intercept)` -- Tien 2024 Eq. 1 and S3 File `lmer` fit; `Tien_2024_meropenem.R` (with a random intercept `etainfusion_log_intercept` correlated with the random slope `etakdeg`).
- **Example models:** `Tien_2024_meropenem.R`.
- **Notes:** Signed and on the log scale already, so it is not log-transformed again. Pairs with `kdeg` for the in-container degradation rate constant and with the `infusion_container` state.

### kpin (**canonical precursor-pool production rate**)
- **Type:** paper-named-param
- **Role:** Production rate of a precursor pool in `indirect_prec_*` template family.
- **Source aliases:** none.
- **Example models:** indirect-response with precursor templates.

### kpout (**canonical precursor-pool loss rate**)
- **Type:** paper-named-param
- **Role:** Loss rate of a precursor pool in `indirect_prec_*` template family.
- **Source aliases:** none.
- **Example models:** indirect-response with precursor templates.

### hill (**canonical Hill / sigmoid-shape coefficient**)
- **Type:** paper-named-param
- **Role:** Hill / sigmoid-shape coefficient in sigmoidal Emax / Imax functions: `Cc^hill / (ec50^hill + Cc^hill)`. The same canonical covers a sigmoid whose driver is an AGE rather than a concentration, as in the Anderson-Holford postnatal-age maturation form `cl_pna0 + cl_matspan * PNA^hill / (pna50^hill + PNA^hill)`; there is no separate maturation-specific spelling. Log form `lhill`.
- **Source aliases:** none.
- **Example models:** sigmoidal Emax / Imax PD templates; `Kata_2025_ganciclovir_maturation.R` and `Wu_2024_gfr_maturation.R` (postnatal-age maturation sigmoids, `theta3` = 2.79 and `gamma` = 1.03 respectively).
- **Scale:** `ini()` carries the coefficient on the scale the source paper estimated it on (maintainers' ruling 2026-12-01). Bare `hill` is the default: natural-scale estimation (`HILL = THETA(n)`, `THETA(n)*EXP(ETA(n))`, a MU-referenced `MU_n = LOG(THETA(n))`, a Monolix `gamma_pop`), a fixed value, or a paper that does not say. A Hill coefficient can be negative, so unstated means bare. Use `lhill` (with `hill <- exp(lhill + etalhill)`) only where the paper estimated the logarithm (`HILL = EXP(THETA(n))`, nlmixr2 `lhill`, a table row labelled log / ln). Exponential IIV on a bare coefficient is `hill_i <- hill * exp(etahill)`. The same rule applies to every suffixed member (`hill_<suffix>` / `lhill_<suffix>`). Examples of the bare form after the 2026-12-01 pilot: `Kleijn_2011_sugammadex_rocuronium.R`, `Kim_2025_evogliptin.R` (control stream `HILL = THETA(3)`); of the log form: `Garcia_2025_garadacimab.R` (`HILL = EXP(THETA(5))`).
- **Notes:** Codified 2026-05-28 per the naming audit. Distinct from `gamma` for Friberg myelosuppression feedback / TGI power-law growth exponents, which retain `gamma` as a mechanistic-role designator. The maturation example models were added 2026-09-11 with the Kata 2025 extraction by the maintainers' ruling, so that the postnatal-age usage already shipped in `Wu_2024_gfr_maturation.R` stops being an informal precedent. See [[pna50]], [[cl_pna0]] and [[cl_matspan]] for the rest of that family.

### dispersion_gp (**canonical dispersion parameter of a generalized Poisson count distribution**)
- **Type:** paper-named-param
- **Role:** Unitless dispersion `delta` of the (Consul) generalized Poisson distribution, `P(Y = y) = lambda * (lambda + y * delta)^(y - 1) * exp(-lambda - y * delta) / y!`, with mean `lambda / (1 - delta)` and variance `lambda / (1 - delta)^3`. Positive values give overdispersion, negative values underdispersion and zero the Poisson, so it is carried on the linear scale with no log form.
- **Source aliases:**
  - `delta` -- Jonsson 2021 Eq. 6 and Table 2, used in `Jonsson_2021_emicizumab.R`.
  - `d1`, `d2` -- Sheng 2016 (`Sheng_2016_quinine_rat.R`), whose names collide with the canonical zero-order absorption durations and should migrate to this name.
- **Example models:** `Jonsson_2021_emicizumab.R` (founding example; daily treated-bleed count, `delta` = 0.0244).
- **Notes:** Not interchangeable with the negative-binomial overdispersion `ovdp` (variance `mu * (1 + ovdp * mu)`), which parameterizes a different distribution; the `_gp` suffix keeps the two apart. The spelled-out stem was chosen over an `ovdp_gp` form because the parameter can be negative, which "overdispersion" would misdescribe. The maintainers ratified the name (2026-12-07).

### iplac (**canonical constant fractional placebo inhibition of an IDR production rate**)
- **Type:** paper-named-param
- **Role:** Constant fractional inhibition of an indirect-response production rate attributable to the placebo / background effect, entering as `kin * (1 - iplac - <drug effect>)`. Unitless and bounded in [0, 1]; carries no driver (no concentration, no biomarker) and is therefore NOT a maximum. Used in placebo-controlled longitudinal disease-score IDR models where the total inhibition of the input function decomposes additively into a placebo term and a drug term.
- **Source aliases:**
  - `PLAC`, `TVPLAC` -- Zhang 2023 NONMEM control streams (`PLAC = TVPLAC + ETA(9)`; `DADT(4) = KIN*(1-PLAC-EFF) - KOUT*A(4)`).
  - `Inhibitory placebo effect` -- Zhang 2023 Table 2 row label.
- **Example models:** `Zhang_2023_brazikumab_il22.R` (`iplac = 0.209`, i.e. placebo inhibits the CDAI input rate by 20.9%), `Zhang_2023_brazikumab_crp.R` (`iplac = 0.178`).
- **Notes:** Kept on the bare (untransformed) linear scale rather than log-transformed because the published between-subject variability on it is ADDITIVE (Zhang 2023 Methods: "the placebo effect... is modeled to have an additive variability (i.e., PLAC_i = PLAC_TV + eta_i), with the assumption that the placebo effect in any individual may be higher or lower than the typical value... by an equal probability"), so an `etaiplac` enters as `iplac + etaiplac`. Distinct from `imax`, which is the MAXIMUM of a driver-dependent (sigmoid) inhibition; `iplac` is a driver-free constant. Distinct also from `lplac` as used in `Schoemaker_2018_levetiracetam.R`, which is a log-scale placebo effect on a seizure RATE rather than a fractional inhibition of an IDR input function. Later placebo-controlled IDR extractions in the IBD / CDAI family (certolizumab, ustekinumab, mirikizumab,...) should reuse this canonical.

### fcl_noinh (**canonical bare fraction of clearance not subject to inhibition**)
- **Type:** paper-named-param
- **Role:** In a time-dependent auto-inhibition (or inhibition) model where a clearance is multiplied by a driver-dependent inhibition factor, `fcl_noinh` is the FLOOR of that factor -- the share of the uninhibited clearance that remains no matter how completely the inhibitory driver saturates. Unitless, bounded in `[0, 1]`. The canonical shape inside `model` is

  ```
  inh <- fcl_noinh + (1 - fcl_noinh) * ic50 / (ic50 + effect)
  cl  <- cl0 * inh
  ```

  so `inh = 1` (no inhibition) when the inhibition compartment is empty and `inh -> fcl_noinh` as it fills. The complement `(1 - fcl_noinh)` is the maximally inhibitable share; the two published models that use this canonical both estimate the *residual* rather than the complement, which is why the residual carries the name.
- **Source aliases:**
  - `RCLF` -- Kim 2019 notation ("the fraction of clearance which cannot be inhibited", Table 2 / Equation 2).
  - `FCLp` -- Abduljalil 2009 notation ("fraction of CLp not subject to inhibition", Table 1). The trailing `p` denotes the parent drug in a parent + metabolite model and is dropped in the canonical, which carries no analyte token.
- **Example models:** `Kim_2019_voriconazole.R` (founding example; `lfcl_noinh = log(0.162)` for CYP2C19 extensive metabolizers, with IIV 54.4% CV and two exponential CYP2C19 covariate effects `e_cyp2c19_im_fcl_noinh = -0.51` / `e_cyp2c19_pm_fcl_noinh = -0.44`), `Abduljalil_2009_clarithromycin.R` (`logitfcl_noinh = log(0.10 / 0.90)`, i.e. FCLp = 0.10, no IIV).
- **Notes:** Ratified by the maintainers 2026-09-22 with the Kim 2019 voriconazole extraction (PMC6406770); the same ruling migrated the pre-existing `Abduljalil_2009_clarithromycin.R` spelling `fclp` / `logitfclp` onto this canonical at the same time, so there is no legacy spelling left in the library. Distinct from four neighbours that are all *some* kind of fraction or plateau:
  - `limax` / `lemax` -- the maximal drug-effect INCREMENT, and the register's own Notes there already warn against using `lemax` for an attained plateau LEVEL. `fcl_noinh` is neither: it is an attained fractional FLOOR, and `1 - fcl_noinh` (not `fcl_noinh`) is the quantity that plays the `imax` role. Reparameterising a paper's `fcl_noinh` onto `limax` is a different model whenever the paper puts IIV or covariate effects on the residual, because those effects would move onto the complement.
  - `iplac` -- a driver-free CONSTANT fractional inhibition of an IDR production rate. `fcl_noinh` is the residual of a driver-DEPENDENT inhibition and is meaningless without its `ic50` / driver state.
  - `frac` -- a generic mixture weight / fraction-of-arm, a population-partition quantity rather than a per-subject clearance property.
  - `fm` / `fm_<pathway>`, `fe`, `fu`, `fsen`, `frel`, `fdepot` -- the other fraction families, none of which covers a non-inhibitable clearance share.
  Use the log form `lfcl_noinh` in `ini()` when the paper's variability is reported as a log-normal %CV, and the logit form `logitfcl_noinh` when the paper's own estimation bounded the fraction in (0, 1); both are registered below and the choice is a legitimate per-paper difference, not a convention drift. Covariate effects follow the standard `e_<cov>_<param>` grammar on the bare root (`e_cyp2c19_im_fcl_noinh`), which matches `covEffectPattern` without needing its own entry.

### lfcl_noinh (**canonical log-transformed fraction of clearance not subject to inhibition**)
- **Type:** paper-named-param
- **Role:** Log-transformed counterpart of `fcl_noinh` for use in `ini`. Individual value `fcl_noinh_i = exp(lfcl_noinh + etalfcl_noinh) * exp(<covariate effects>)`.
- **Source aliases:** none.
- **Example models:** `Kim_2019_voriconazole.R`.
- **Notes:** See `fcl_noinh` for the full role description. As with `lfsen`, a log encoding of a bounded fraction can in principle exceed 1 for an extreme eta; it is used here because Kim 2019 reports the between-subject variability on RCLF as a log-normal %CV (Table 2, 54.4%) and reinterpreting that on a logit scale would not reproduce the published variability. Prefer `logitfcl_noinh` when the source paper's own estimation held the fraction on the logit scale.

### logitfcl_noinh (**canonical logit-transformed fraction of clearance not subject to inhibition**)
- **Type:** paper-named-param
- **Role:** Logit-transformed counterpart of `fcl_noinh` for use in `ini`, with the bare form recovered inside `model` as `fcl_noinh <- expit(logitfcl_noinh)`. Used when the source paper's estimation bounded the fraction in (0, 1), so that covariates and etas cannot push it outside the feasible range.
- **Source aliases:** `FCLp` -- Abduljalil 2009 notation; see `fcl_noinh`.
- **Example models:** `Abduljalil_2009_clarithromycin.R` (`logitfcl_noinh <- log(0.10 / (1 - 0.10))`, whose inverse-logit is exactly the published FCLp = 0.10, 95% CI 0.02-0.17).
- **Notes:** Follows the `logit` transform-prefix family (`logitfm`, `logitfrel`, `logitffo`, `logitfdepot`) applied to the `fcl_noinh` root. See `fcl_noinh` for the full role description and for when to prefer the `l` form instead.

### lfcl_vagina, lfcl_cervix, lfcl_rectum (**canonical log-transformed fractions of the total plasma clearance routed into a mucosal tissue**)
- **Type:** paper-named-param
- **Role:** Fraction of the total plasma clearance `cl` that transfers drug from `central` into the `vagina`, `cervix` or `rectum` mucosal-tissue compartment (unitless, in (0, 1)), with the remainder `1 - fcl_vagina - fcl_cervix - fcl_rectum` eliminated from the body. Inside `model()` the bare forms are `fcl_vagina` etc., and the plasma-to-tissue rate constant is `fcl_<tissue> * cl / vc`. The name follows the `fcl_<qualifier>` "fraction of clearance" shape of `fcl_noinh`; the tissue token is the receiving compartment.
- **Source aliases:**
  - `Fv`, `Fe`, `Fr` -- Leung 2023 Table 1 and Equation 1 (fraction of CLtt into vaginal, cervical, rectal tissue).
- **Example models:** `Leung_2023_tenofovir.R` (Fv 7.90e-5, Fe 1.50e-5, Fr 7.00e-5 fixed), `Leung_2023_emtricitabine.R` (Fv 1.31e-3, Fe 6.90e-5, Fr 4.01e-3).
- **Notes:** Ratified by the maintainers 2026-11-06 with the Leung 2023 extraction (PMC10725258). Log-transformed because the fractions are orders of magnitude below one, so a logit and a log encoding are numerically identical at the typical value; the source carried no IIV on them. Distinct from `fcl_noinh`, which is a floor of an inhibition factor rather than a routed share, and from `fm_<pathway>`, which splits a clearance by the metabolite it forms.

### rbase (**canonical baseline-value parameter**)
- **Type:** paper-named-param
- **Role:** Baseline-value parameter for IDR / turnover state initial conditions and TGI initial tumour sizes.
- **Source aliases:**
  - `r0` -- legacy.
  - `bl` -- legacy.
  - `base` -- legacy.
  - `s0` -- legacy.
  - `ts0` -- legacy.
- **Example models:** IDR / TGI template family.
- **Notes:** Codified 2026-05-28 per the naming audit (replaces the five legacy names listed above).

### fe (**canonical fraction of drug excreted unchanged in urine**)
- **Type:** paper-named-param
- **Role:** Fraction of systemically available drug excreted unchanged in the urine; unitless, in [0, 1]. The renal share of total clearance, and therefore the natural coefficient for splitting a total clearance into a renal and a non-renal (usually hepatic-metabolic) arm: `CLi = CL * (fe * RENALFUNC_REL + (1 - fe) * HEPFUNC_REL)`. Normally held `fixed`, because it is a mass-balance property of the compound (a urinary-recovery or radiolabel ADME measurement, or -- where no human value exists -- an animal renal-clearance-to-total-clearance ratio) rather than a quantity the model estimates.
- **Source aliases:**
  - `NFE` / `nfe` -- "normal fraction excreted unchanged (in healthy volunteers)", the Edsim++ / MwPharm `ORG` organ-function-object symbol. Same orientation and scale, no transformation. The "normal / healthy volunteer" qualifier is a statement about the *study population* the value was measured in, not a different quantity: record it in the model's `description` and in the parameter's source-trace comment, following the register's convention of carrying population context in `covariateData` / `description` rather than in the canonical name.
  - `fe,u`, `Fe`, `fu,r` -- assorted paper spellings for urinary recovery of unchanged drug.
- **Example models:** `Visscher_2025_parathyroidHormone.R` (founding example; `fe <- fixed(0.3)`, the healthy-subject renal share of rhPTH(1-84) total clearance, taken from Hruska et al's canine estimate that renal clearance is on average 30% of total clearance, and used as the reference against which `RENALFUNC_REL` scales the renal arm of Visscher 2025 Eq. 3).
- **Notes:** Distinct from `fu` (fraction unbound in *plasma*, a protein-binding property) and from `fm` (fraction metabolised through a named pathway): `fe` is a whole-body excretion mass-balance fraction. Distinct also from the covariates `RENALFUNC_REL` / `HEPFUNC_REL`, which are per-subject organ-function multipliers -- `fe` sets how much of the clearance each of those multipliers governs, while the covariates set how far that arm departs from normal. Pairs naturally with both.

### lclint_form_<metab> (**canonical log-transformed metabolite-formation unbound intrinsic clearance**)
- **Type:** log-transformed-pk
- **Role:** Unbound hepatic intrinsic clearance of the PARENT along the pathway that forms metabolite `<metab>`, in a well-stirred (or other physiological) liver model in which the parent's total intrinsic clearance is the sum of its formation pathways, `clint = sum(clint_form_<metab>)`, and the hepatic extraction ratio `eh = clint * fu / bp / (qh + clint * fu / bp)` is split between the metabolites in proportion to `clint_form_<metab> / clint`. The intrinsic-clearance counterpart of `lcl_form_<metab>`.
- **Source aliases:** `CLFM2`, `CLFOM20` -- Chigutsa 2020 control stream ('CLint to form M2 / M20 in liver', Table 2).
- **Example models:** `Chigutsa_2020_abemaciclib.R`, `Chigutsa_2020_abemaciclib_updated.R` (abemaciclib -> M2 and -> M20; founding example), `Chigutsa_2026_abemaciclib.R` (the same two parent pathways with the Chigutsa 2020 Table S2 values, inside a tumour-size / PFS model that carries no metabolite states).
- **Notes:** Distinct from `lclint_<metab>`, which by the metabolite-suffix convention is the metabolite's OWN unbound intrinsic clearance (its elimination), and which the founding models carry alongside (`lclint_m2`, `lclint_m20`). Distinct from `lcl_form_<metab>`, which is a formation clearance in flow units that does not pass through the well-stirred relation. The paired IIV is `etalclint_form_<metab>`.

### fu (**canonical fraction unbound in plasma**)
- **Type:** paper-named-param
- **Role:** Fraction unbound in plasma; fixed unitless multiplier (in [0, 1]) used in cerebral-microdialysis-style CNS-distribution models where only free drug crosses the BBB.
- **Source aliases:** none.
- **Example models:** `Campagne_2019_cyclophosphamide_mouse.R`, `Busse_2021_piperacillin.R` (estimated, 0.899, as linear plasma protein binding in a model parameterised on unbound drug: total plasma `Cc = Cu / fu`).
- **Notes:** Usually held fixed at the in-vitro equilibrium-dialysis-derived value. The BBB transfer term is `CLin * fu * Cp`. Distinct from `fe` (fraction excreted unchanged in urine, a whole-body mass-balance fraction). When the source reports fu as a *function of concentration* rather than a single number, use the saturable family `fumin` / `fumax` / `cup50` below instead of a scalar `fu`; the derived `model`-block quantity is still named `fu`.

### fu_ultrafiltrate, fu_microdialysis (**canonical method-specific fractions unbound in plasma**)
- **Type:** paper-named-param
- **Role:** Constant fraction unbound in plasma estimated separately for each method that measured the unbound concentration: `fu_ultrafiltrate` from in vitro ultrafiltration of plasma samples, `fu_microdialysis` from (recovery-corrected) intravascular microdialysate. Each scales the total concentration to its own unbound output, `Cu_ultrafiltrate <- fu_ultrafiltrate * Cc` and `Cu_microdialysis <- fu_microdialysis * Cc` (compartment-names.md). Estimated on the log scale as `lfu_ultrafiltrate` / `lfu_microdialysis`; a microdialysis value above 1 is possible because the recovery correction is imperfect.
- **Source aliases:** `FU UF` / `FU MD`, `fu,UF` / `fu,MD`.
- **Example models:** `Wulkersdorfer_2024_piperacillin.R` and `Wulkersdorfer_2024_tazobactam.R` (founding examples; each also split before and after albumin supplementation, `lfu_ultrafiltrate_before` / `lfu_ultrafiltrate_after`, `lfu_microdialysis_before` / `lfu_microdialysis_after`).
- **Notes:** Ratified 2026-12-10. Use the scalar `fu` when one method (or a single literature value) gives the unbound fraction. Spelled out rather than `fu_uf` / `fu_md` because `md` is a study stratum level (`STUDY_MD`), so `lfu_md` would be read as `lfu` in that study. Distinct from a tissue-specific unbound fraction (`fu_liver`) and from a concentration- or time-dependent fraction (`fumin` / `fumax` / `cup50`, `lfuA` / `lkfu` / `lfuB`).

### fumin, fumax, cup50 (**canonical saturable concentration-dependent unbound fraction**)
- **Type:** paper-named-param
- **Role:** Three-parameter description of an unbound fraction that *rises with concentration* because the binding protein saturates, as happens with drugs bound principally to alpha-1-acid glycoprotein (a low-capacity, high-affinity binder). The derived quantity inside `model` keeps the canonical name `fu`, computed on the total (not unbound) concentration in the units the source tabulates the binding data on:

  ```r
  fu <- fumin + (fumax - fumin) * cconc / (cup50 + cconc)
  ```

  `fumin` is the lower-asymptote unbound fraction approached at low concentration and `fumax` the upper asymptote approached at saturating concentration (both unitless, in [0, 1]); `cup50` is the total plasma concentration giving the half-maximal rise from `fumin` to `fumax`, and carries concentration units. All three are normally `fixed()`, because they are fitted to a printed in-vitro binding table rather than estimated from the PK data.
- **Source aliases:** none as distinct symbols -- sources almost always print a single column headed `fu` (or `fu,p`) tabulated against a concentration column, and leave the functional form implicit. Record the source's own concentration units in the `label()` for `cup50`, since papers move freely between mg/L and uM.
- **Example models:** `Jaiswal_2025_dordaviprone.R` (`fumin` 0.0283, `fumax` 0.0628, `cup50` 5.34 mg/L, fitted to the five printed fu-vs-concentration points in Jaiswal 2025 Table 1 and reproducing each within 4%).
- **Notes:** Load-bearing rather than cosmetic wherever apparent clearance is proportional to fu: in the founding example `CL/F = (CLint/F) * fu` exactly, so this one relationship reproduces the paper's own dose non-proportionality (its simulated CL/F rises about 16% from 125 to 625 mg, which the model reproduces to within one percentage point) and dropping it over-predicts the 625 mg AUC by about 26%. Distinct from `lbfu`, which is the slope of a *linearly time-varying* unbound fraction -- a different mechanism (fu drifting over time) and a different functional form; and distinct from the scalar `fu` above, which is the time- and concentration-invariant case. The names follow the Emax-family shape (`e0` / `emax` / `ec50`) but deliberately do not reuse it: `fumin` rather than `fu0` because the lower asymptote is a fitted limit rather than a value anchored at zero concentration, and `cup50` rather than `fuc50` because the quantity is a concentration, not a fraction.

### bpr (**canonical blood-to-plasma concentration ratio**)
- **Type:** paper-named-param
- **Role:** Ratio of the drug concentration in whole blood to that in plasma (unitless). Converts between a blood and a plasma concentration (`Cplasma = Cblood / bpr`) and, in PBPK and well-stirred liver models, between blood and plasma clearances or flows. Usually `fixed()` at an in-vitro or platform-predicted value; when the source makes it a function of concentration or of a covariate, the derived quantity inside `model()` keeps the name `bpr` (see `bpr0` / `imax_bpr` / `ic50_bpr` below).
- **Source aliases:** `B:P` / `BP` (Jiang 2024), `BLPLR`, `Rb` (shipped models' labels).
- **Example models:** `Chauzy_2022_metronidazole_pbpk.R`, `Luo_2024_perindopril_pbpk.R`, `Schlachter_2026_atogepant.R`, `Assmus_2022_emodepside.R`, and some thirty other shipped models; `Jiang_2024_daraxonrasib_mouse.R` and `Jiang_2024_daraxonrasib_human.R` derive it from concentration.
- **Notes:** A ratio, not a fraction: values above 1 (drug concentrated in red cells) are common. Distinct from `fu` (fraction unbound in plasma) and from `hct` (haematocrit), which appear with it in the red-cell partitioning identity `bpr = ep_ratio * hct + (1 - hct)`.

### bpr0, imax_bpr, ic50_bpr (**canonical concentration-dependent blood-to-plasma ratio**)
- **Type:** paper-named-param
- **Role:** Three-parameter inhibitory-Emax description of a blood-to-plasma ratio that *falls* with concentration because red-cell binding saturates. The derived quantity inside `model()` keeps the canonical name `bpr`:

  ```r
  bpr <- bpr0 - imax_bpr * Cc / (ic50_bpr + Cc)
  ```

  `bpr0` is the ratio at zero concentration and `imax_bpr` the maximal decrease from it (both unitless; the high-concentration asymptote is `bpr0 - imax_bpr`). `ic50_bpr` is the concentration giving half the maximal decrease, in the concentration units of the driving term (a blood concentration in the founding example). All three are normally `fixed()`, because they are fitted to in-vitro blood-partitioning data rather than to the PK data.
- **Source aliases:** `B:P0`, `Imax`, `IC50` -- Jiang 2024 Supplementary Methods Equation 1, `B:P = B:P0 - Imax*C_B/(IC50 + C_B)`, and the in-vitro fits that print the same three as `E0`, `Imax`, `IC50`.
- **Example models:** `Jiang_2024_daraxonrasib_mouse.R` (founding example; 5.5, 5.2, 1819 nmol/L) and `Jiang_2024_daraxonrasib_human.R` (5.7, 5.2, 963 nmol/L).
- **Notes:** The names keep the source's printed `B:P0 - Imax * C / (IC50 + C)` form rather than re-expressing it as upper and lower asymptotes, so the printed estimates go into `ini()` unchanged. This is the opposite shape to `fumin` / `fumax` / `cup50` above, which describe a quantity that *rises* with concentration and were fitted by the maintainers to a printed binding table. Distinct from the scalar `bpr`, which is the concentration-invariant case.

### fucoef, fupow (**canonical power-law concentration-dependent unbound concentration**)
- **Type:** paper-named-param
- **Role:** Two-parameter description of plasma protein binding in which the unbound concentration is a power function of the total concentration:

  ```r
  Cu <- fucoef * Cc^fupow
  ```

  `fucoef` is the unbound concentration at a total concentration of 1 in the units the source tabulates the binding on (equivalently, the unbound fraction at that concentration), so it carries units of concentration^(1 - fupow) and its `label()` must state the concentration units; `fupow` is the unitless exponent. With `fupow < 1` the implied unbound fraction `fu = fucoef * Cc^(fupow - 1)` FALLS as total concentration rises, monotonically and without an asymptote. When a derived fraction is wanted inside `model()` it keeps the canonical name `fu`. Both are normally `fixed()`, because they are carried from published binding data rather than estimated from the PK data.
- **Source aliases:** none as distinct symbols -- sources print the equation with literal constants (Ji 2025 supplement eq. 1, `C_u = 0.141 * C_tot^0.873`).
- **Example models:** `Ji_2025_eravacycline.R` (founding example; `fucoef` 0.141 and `fupow` 0.873 with concentrations in mg/L, giving fu of about 19% at 0.1 mg/L and 10.5% at 10 mg/L; drives the unbound plasma concentration from which the ELF concentration is scaled by `felf`).
- **Notes:** Distinct from `fumin` / `fumax` / `cup50`, a saturable Emax form in which fu RISES with concentration toward an upper asymptote; from the scalar `fu`, which is concentration-invariant; and from `lfuA` / `lkfu` / `lfuB` and `lbfu`, which make fu vary with TIME rather than concentration. The power law is dimensionally tied to the concentration units of the source: re-expressing a model in other units requires converting `Cc` before the power is taken, not rescaling `fucoef` alone.

### mic (**canonical minimum inhibitory concentration**)
- **Type:** paper-named-param
- **Role:** Minimum inhibitory concentration of the drug against the target pathogen, in the model's concentration units (note that mg/L and ug/mL are numerically identical, which is why antimicrobial papers move between them freely). Used as the denominator of the PK/PD indices that drive antimicrobial PK/PD-integration, probability-of-target-attainment and PK/PD-cutoff models: `AUC/MIC`, `fAUC/MIC`, `Cmax/MIC`, and as the threshold for `T>MIC` / `fT>MIC`. Normally held `fixed()`, because it is a measured property of the isolate (CLSI / EUCAST broth microdilution) rather than an estimated model parameter; papers that sweep a range of MICs expose it so the user can override it per simulation.
  Because the same isolate has different MICs by different reference methods, a model whose exposure-response was fitted against one susceptibility methodology must state which one in the `label()`; when a paper fits parallel exposure-response relationships against two methodologies, those are separate model files (see `Beredaki_2023_micafungin_clsi.R` / `..._eucast.R`).
- **Source aliases:**
  - `MIC` -- the near-universal paper symbol.
  - `MIC50`, `MIC90` -- population-distribution percentiles; use `mic` only for a single organism's own MIC, and record which percentile the value is in the `label` and the source-trace comment.
  - `MEC` -- minimum effective concentration, the echinocandin/mould analogue of the MIC, reported for filamentous fungi.
  - `IC90`, `IC90,plasma`, `IC50` -- the in vitro inhibitory-concentration analogue reported for intracellular protozoa and other organisms for which broth microdilution is not applicable, and which are assayed by image-based percent-inhibition readouts instead. Functionally identical in the model: a measured in vitro potency held `fixed()` and used as the threshold of a `T>threshold` index. Record the percent-inhibition level, the strain, the host-cell line, and any protein-binding correction in the `label()` and the source-trace comment, because an in vitro IC90 read in assay medium is not the same number as the plasma-equivalent threshold. Used in `Assmus_2025_benznidazole_mouse.R` (6.427 ug/mL: in vitro IC90 against *Trypanosoma cruzi* amastigotes, Tulahuen strain, in 3T3 host cells, corrected for protein binding to assay medium and mouse plasma).
- **Example models:** `Chen_2023_tilmicosin.R` (fixed at 0.25 ug/mL, the CLSI 2013 broth-microdilution MIC of *Pasteurella multocida* strain C44-15, serovar D:7; forms the `AUC24h/MIC` index that drives a sigmoidal Emax kill model), `Lallemand_2023_benzylpenicillin_horse.R` (fixed at 0.25 mg/L, the paper's concluded PK/PD cutoff, and overridden via `params = c(mic = ...)` to sweep 0.0625-2 mg/L; used both as the `fAUC/MIC` denominator and as the threshold integrated by the `t_above_mic` state), `Beredaki_2023_micafungin_clsi.R` (0.008 mg/L, CLSI M27 median MIC of *Candida albicans* CA 580) and `Beredaki_2023_micafungin_eucast.R` (0.016 mg/L, EUCAST E.Def 7.3 median MIC of the same isolate), both driving an `fAUC0-24/MIC` sigmoidal Emax.
- **Notes:** Keep the bare lower-case name -- do NOT log-transform (an `lmic` would imply the MIC is being estimated) and do NOT rename to a generic `thres` / `ec50`, which would lose the microbiological meaning and collide with the sigmoidal-PD canonicals. Distinct from `ec50` / `lec50`: `ec50` is the *fitted* index value producing half-maximal effect (and in an `AUC/MIC`-indexed model is unitless, or has units of time), whereas `mic` is a *measured* concentration used to form the index in the first place. Pair with `fu` when the index is defined on free rather than total drug: apply the unbound fraction to the exposure numerator and leave `mic` on the total-drug scale the susceptibility method actually reports, since the free-drug index `fu * Cc` against `mic` is equivalent to total `Cc` against `mic / fu`. For models that carry more than one pathogen or isolate, suffix per analyte in the usual way (`mic_<organism>`).

### tre (**canonical PK-PD efficacy threshold concentration derived from in vitro potency**)
- **Type:** paper-named-param
- **Role:** Fixed efficacy threshold concentration, defined as a stated multiple of an in vitro inhibitory concentration against the target organism (for example 2 x IC99), in the model's concentration units. Used as the denominator of the `Cmax/TRE` and `AUC/TRE` PK-PD indices and as the threshold of `%T>TRE`. Held `fixed()`: it is computed from a measured potency, not estimated in the exposure-response fit. Keep the bare lower-case name, not log-transformed.
- **Source aliases:**
  - `TRE` -- Lakshminarayana 2015 notation ('threshold'; TRE = 2 x the ex vivo *Plasmodium berghei* IC99).
- **Example models:** `Lakshminarayana_2015_cipargamin_cmaxtre.R`, `Lakshminarayana_2015_cipargamin_auctre.R` (fixed at 0.048 ug/mL = 2 x the 61.6 nM *P. berghei* IC99 of cipargamin; divides the `CMAX` and `AUC_CIPARGAMIN` covariates to form the indices that drive a sigmoid model of day-4 percent parasitemia in mice; founding examples).
- **Notes:** Sibling of `mic`, kept distinct because the threshold is a chosen multiple of an inhibitory concentration (the multiple is part of the definition and is stated in the `label()`), not the organism's own MIC or a single in vitro IC90 used as-is. Distinct from `cthres`, which is an *estimated* hard-switch gate below which the drug has no effect; `tre` only normalises an exposure metric and does not gate the response. A user re-targeting the model to another parasite or strain overrides it, for example with the human-relevant 2 x *P. falciparum* IC99 of 1 ng/mL that Lakshminarayana 2015 quotes for cipargamin.

### f<matrix> (**canonical secondary-matrix:plasma equilibrium concentration ratio**)
- **Type:** paper-named-param
- **Role:** Unitless multiplicative scale factor converting a plasma / central-compartment concentration into the concentration observed in a second sampling matrix that is **not** modelled as a kinetically distinct compartment: `C<matrix> <- f<matrix> * Cc` (or `f<matrix> * <state> / v<state>` when the matrix has its own volume). The log-transform prefix is `lf<matrix>`; IIV, when the source paper estimates it, is `etalf<matrix>`. Named for the matrix, not the drug: `fsaliva`, `fcortical`, `fcancellous`. Use this whenever a paper concludes that a secondary matrix equilibrates rapidly enough with plasma that a scale factor outperforms a separate compartment -- the pairing with the `C<matrix>` output name and a `propSd_C<matrix>` residual is what makes the encoding self-describing.
- **Source aliases:**
  - `scale-factor` / `Scale-factor` -- Xu 2023 Table 3 and Figure 1 (saliva).
  - `bone:serum ratio` -- Landersdorfer 2009 Table 1 (cortical and cancellous bone).
  - `Ratio` -- Ji 2025 Table 1 and supplement eq. 12 (ELF distribution ratio, `C_free,ELF / C_free,central`).
  - `Rss` (steady-state urine-to-plasma ratio) -- Kuroda 2022 flunixin Tables 2 and 3 (urine).
- **Example models:** `Landersdorfer_2009_moxifloxacin.R` (founding example: `lfcortical` = log(0.803) and `lfcancellous` = log(0.775), the cortical- and cancellous-bone:serum equilibrium concentration ratios, each with estimated IIV), `Xu_2023_busulfan.R` (`lfsaliva` = log(0.88), the saliva:plasma ratio; no IIV, the authors' estimate shrank 100% and was dropped), `Ji_2025_eravacycline.R` (`lfelf` = log(8.26), the ELF:plasma ratio of UNBOUND concentrations, so the scaled quantity is the unbound plasma concentration `Cu` rather than `Cc`: `Celf <- felf * Cu`; no IIV), `Kuroda_2022_flunixin_horse.R` (`lfurine` = log(36.8), the steady-state urine:plasma ratio of flunixin in horses, fitted only to urine collected from 24 h after a dose; IIV 55.5% CV).
- **Notes:** Distinct from `sf<n>` (which corrects a bottom-up *predicted* PBPK partition coefficient and is cluster-indexed, not matrix-named) and from `kpu<n>` / `kp_<tissue>` (unbound tissue:plasma partition coefficients inside a mechanistic distribution model, which carry real tissue kinetics). Also distinct from `cal_slope_<assay>` / `cal_int_<assay>`: those recalibrate two *assays* measuring the same physical state onto a common scale and describe the measurement process, whereas `f<matrix>` is a biological distribution ratio between two genuinely different matrices and takes no intercept. `f<matrix>` deliberately implies **no** kinetics: the ratio is time-invariant, so the matrix profile is the plasma profile rescaled and the two are parallel on a log scale. Do not use it when the paper retains a separate compartment for the matrix with its own transfer and elimination rate constants -- that is an ordinary compartment plus a penetration ratio (see `csf`, `lesion`, `ecf` in `compartment-names.md`). Documented alongside the Xu 2023 busulfan saliva extraction; the pattern itself dates to the Landersdorfer 2009 moxifloxacin extraction.

### lfsaliva_max, fsaliva_max, lkm_fsaliva, km_fsaliva (**canonical maximum and half-saturation concentration of a SATURABLE saliva:plasma ratio**)
- **Type:** log-transformed-pk
- **Role:** Concentration-dependent generalisation of the `f<matrix>` scale factor for saliva, in which the saliva:plasma ratio rises with plasma concentration towards a ceiling: `fsaliva <- fsaliva_max * Cc / (Cc + km_fsaliva)`, then `Csaliva <- ... + Cc * fsaliva`. `fsaliva_max` is the unitless maximum ratio and `km_fsaliva` the plasma concentration (same units as `Cc`) at which the ratio is half its maximum. `lfsaliva_max` and `lkm_fsaliva` are the log-transformed `ini()` primaries; the derived ratio keeps the bare `fsaliva` name inside `model()`. The pair is meaningless alone.
- **Source aliases:**
  - `RatioMAX`, `RatioKM` -- Kruizinga 2022 Table 2 and Equation 2 (`saliva:plasma ratio = ratioMAX * CPLASMA / (CPLASMA + ratioKM)`).
- **Example models:** `Kruizinga_2022_clonazepam.R` (founding example; `fsaliva_max` = 0.195, `km_fsaliva` = 2.581 ug/L, no IIV).
- **Notes:** Distinct from `lvmax_saliva` / `lkm_saliva`, which describe saturable TRANSPORT of drug from `central` into a `saliva` compartment; there the saliva:plasma ratio FALLS as concentration rises, whereas here the ratio RISES and there is no transport at all -- the plasma-driven part of the saliva concentration is algebraic. A constant ratio is the `fsaliva` member of `f<matrix>`. The founding paper selected the saturable ratio over a constant one (dOFV = -16.65). A future matrix needing the same form takes `f<matrix>_max` / `km_f<matrix>`.

### f<analyte> (**canonical co-measured-analyte:parent mass ratio**)
- **Type:** paper-named-param
- **Role:** Unitless, time-invariant mass ratio converting a parent-drug concentration into the concentration of a **second analyte measured in the same matrix** that is not produced by kinetics the model resolves: `C<analyte> <- f<analyte> * Cc`. The log-transform prefix is `lf<analyte>`; IIV, when the source estimates it, is `etalf<analyte>`. Named for the analyte, and the analyte token must be a registered metabolite / sibling-analyte suffix from `R/conventions.R::registeredMetabolites` (so `fsn38`, not `fcontaminant`). Use this when a measured analyte has a component that the paper models as a fixed proportion of the parent rather than as a state with its own formation and elimination -- the classic case being a co-formulated or co-encapsulated contaminant that the bioanalytical assay cannot distinguish from the kinetically formed species.
- **Source aliases:**
  - `fSN38` / `Fraction of SN38 per unit of irinotecan` -- Adiwijaya 2017 Table S7 row label, reported in the mixed unit `ng (SN-38)/ug (irinotecan)`; divide by 1000 to obtain the unitless w/w ratio the parameter carries.
- **Example models:** `Adiwijaya_2017_irinotecan_liposomal.R` (founding example: `lfsn38 = log(9.0e-5)`, the encapsulated-SN-38 to total-irinotecan mass ratio in nanoliposomal irinotecan, with estimated IIV of 0.500 and a manufacturing-site covariate. The measured total SN-38 is the sum of this contaminant term and the kinetically formed unencapsulated SN-38, `Cc_sn38 <- Cu_sn38 + Ce_sn38`; the paper supports the split with in vitro measurement of the contaminant at 0.015% and with the absence of the glucuronide SN-38G in the first 12 h after dosing, which shows the encapsulated fraction is not available for metabolism).
- **Notes:** Distinct from `fm` and `fm_<pathway>`, which are fractions of a *clearance* and therefore describe where eliminated parent mass goes; `f<analyte>` describes what a single plasma sample *contains* and consumes no parent clearance. Distinct from `f<matrix>` (`fsaliva`, `fcortical`), which is the same algebra applied across two sampling **matrices** for one analyte, whereas this is two **analytes** in one matrix -- the two families are deliberately parallel in shape because both encode "a second measurement that is the first one rescaled, with no kinetics of its own". Distinct from `fu` (fraction unbound), which partitions one analyte's concentration into bound and free within the same molecular species. Because the ratio is time-invariant, the contaminant term is exactly parallel to the parent on a log scale; this is what lets it dominate the early profile of the summed observation -- in the founding example the total-SN-38 peak is almost entirely contaminant, and reproducing the paper's published total-SN-38 Cmax is a direct test of this parameter.

### kpu<n> (**canonical clustered unbound tissue:plasma partition coefficient**)
- **Type:** paper-named-param
- **Role:** Estimated unbound tissue-to-plasma partition coefficient (Kpu) shared by a *cluster* of PBPK tissues, numbered `kpu1`, `kpu2`, `kpu3`, `kpu4`,... (log-transform prefix `lkpu<n>`). Unitless. Used by "steady-state commonality" PBPK simplifications that keep the full whole-body kinetic structure but reduce the number of unknown distribution parameters by assigning one common Kpu to every tissue in a composition-derived cluster. The numeric suffix indexes the cluster, not a compartment; the cluster-to-tissue mapping must be written out explicitly in `model()` (e.g. `kpu_bone <- kpu1`) and cited to the source table footnote. Convert to the tissue:blood coefficient with `kb = kpu * fu_p / BP`.
- **Source aliases:**
  - `KPU1` .. `KPU4` -- NONMEM `$PK` names in Yau 2023 Appendix S1.
  - `Kpu1` .. `Kpu4` -- Yau 2023 Table 2 / Table S6.
- **Example models:** `Yau_2023_diazepam_pbpk_kpu_human.R`, `Yau_2023_diazepam_pbpk_kpu_rat.R`, `Yau_2023_diazepam_pbpk_lumped_human.R`, `Yau_2023_diazepam_pbpk_lumped_rat.R`.
- **Notes:** Distinct from the per-tissue `kp_<tissue>` family (a separate Kp value named for one specific organ, as in the Gaohua 2012 pregnancy PBPK models) -- `kpu<n>` is deliberately cluster-indexed because the whole point of the parameterisation is that several anatomically distinct tissues share one estimate. Also distinct from `sf<n>` below, which scales a *predicted* Kpu rather than replacing it. In kinetically lumped models the same `kpu<n>` names index the lumped compartments (`kpu1` = central lump, `kpu2` = peripheral1 lump,...). Introduced 2026-07-26 with the Yau 2023 diazepam PBPK extraction.

### sf<n> (**canonical clustered Kpu scaling factor**)
- **Type:** paper-named-param
- **Role:** Estimated multiplicative correction factor applied to a *bottom-up predicted* unbound tissue:plasma partition coefficient, shared by a cluster of PBPK tissues and numbered `sf1`, `sf2`, `sf3`, `sf4`,... (log-transform prefix `lsf<n>`). Unitless. Implements `Kpu_i = Kpu_pred,i * SF_cluster(i)`, where `Kpu_pred,i` comes from a mechanistic tissue-composition model (Rodgers and Rowland, Poulin and Theil, Berezhkovskiy,...) evaluated inside `model()`. The scalar therefore *quantifies the systematic bias* of the bottom-up prediction instead of discarding it, which is what makes this parameterisation attractive for interspecies translation (the bias is assumed to be conserved across species while the composition inputs change).
- **Source aliases:**
  - `SF1`.. `SF4` -- Yau 2023 Table 2 / Table S6 and Eq 10.
- **Example models:** `Yau_2023_diazepam_pbpk_scalar_human.R`, `Yau_2023_diazepam_pbpk_scalar_rat.R`.
- **Notes:** A value of 1 means the bottom-up prediction needs no correction, so `sf<n>` estimates are directly interpretable as fold-bias. Do NOT reuse `sf<n>` for a generic "scaling factor" on a non-partition-coefficient parameter -- allometric exponents use `e_wt_<param>`, and covariate multipliers use the wider `e_<cov>_<param>` family that `e_wt_<param>` belongs to. Paired with the `kpurr_<tissue>` derived `model` quantities in the founding examples. Introduced 2026-07-26 with the Yau 2023 diazepam PBPK extraction.

### eh (**canonical hepatic extraction ratio**)
- **Type:** paper-named-param
- **Role:** Hepatic extraction ratio in the well-stirred liver model (`CL_H = FQ * eh`, `F_HEP = 1 - eh`). Unitless, bounded in [0, 1]. Use whenever a paper parameterises hepatic clearance through the extraction-ratio physiology rather than through `lcl` / `lcl_nonren` directly. The companion log-transform prefix is `logiteh` (logit-scale `ini()` typical value) because the linear-scale `eh` is bounded; logit-additive eta on `logiteh` keeps every individual `eh_i` inside the (0, 1) box.
- **Source aliases:** `EH` -- used in `Chan_2008_maraviroc.R` and Brussee 2018 mAb PBPK (the latter as a derived `model()`-block quantity rather than an `ini()` parameter, so the canonical applies to the `ini()` use case introduced by Chan 2008).
- **Example models:** `Chan_2008_maraviroc.R` (estimated `logiteh = logit(0.662)` with logit-additive IIV per Chan 2008 Eq 9; downstream `eh` enters `clh = fq * eh` and `fhep = 1 - eh`).
- **Notes:** Paired with the canonical compartment / pseudo-parameter `fq` (hepatic plasma flow, fixed at a literature value) and the canonical `clr` (renal clearance, often fixed) when the paper decomposes total CL into renal + hepatic with hepatic-extraction physiology. Distinct from `lcl_nonren` (additive renal + non-renal CL decomposition without an explicit extraction-ratio bound): use `eh` only when the source paper writes hepatic clearance as `CL_H = FQ * E_H` and constrains E_H in [0, 1] (e.g., via a logit-form IIV transformation). The gut-wall sibling is `egut` below; an oral model that resolves first-pass loss into its two anatomical sites carries both.

### egut (**canonical gut-wall extraction ratio**)
- **Type:** paper-named-param
- **Role:** Gut-wall (enterocyte) extraction ratio, the fraction of an absorbed oral dose lost to intestinal metabolism on first pass. Unitless, bounded in [0, 1]; gut availability is `F_GUT = 1 - egut`. The exact anatomical sibling of `eh`: together with the fraction absorbed they factor oral bioavailability as `F = f_a * (1 - egut) * (1 - eh)`. Use whenever a paper resolves first-pass loss into its gut and hepatic components rather than reporting a single lumped `F`, which is the norm for CYP3A4 substrates because the gut wall carries a large share of CYP3A4 activity.
- **Source aliases:** `FG` / `F_gut` -- the usual paper symbols for the *availability* `1 - egut` rather than the extraction ratio itself; convert before use. `EG` -- the extraction ratio directly.
- **Example models:** `Jaiswal_2025_dordaviprone.R` (`egut` 0.149 fixed, with `eh` 0.220, jointly pinned by the printed CL/F and the calibrated baseline bioavailability; both scale with a coadministered CYP3A4 modulator's relative activity through the well-stirred relation). `vandenBerg_2021_uprifosbuvir_pbpk.R` uses the identical name as a bare derived `model()` quantity computed from `egut <- (fug * cl_int_g) / (qgut + fug * cl_int_g)`.
- **Notes:** Registering this is largely a backfill -- the name was already shipping bare in `vandenBerg_2021_uprifosbuvir_pbpk.R` before it had a register entry. Keep `egut` for the extraction *ratio* and never for the availability, so that the `1 - e` convention reads the same way for gut and liver; a paper that prints only `FG` should be transcribed as `egut = 1 - FG` with the arithmetic shown in the source-trace comment. A DDI model scales the underlying intrinsic clearance and re-derives the ratio through the well-stirred relation (multiplying intrinsic clearance by A takes E to `E*A / (1 - E + E*A)`), rather than scaling the ratio directly, which would let availability leave [0, 1].

### clint (**canonical unbound intrinsic clearance**)
- **Type:** paper-named-param
- **Role:** Intrinsic clearance defined on *unbound* drug, i.e. the fu-independent term that must be multiplied by an unbound fraction to become a clearance: `CL = clint * fu`. Volume/time units. The log-transformed form `lclint` is the usual `ini` encoding. Use whenever the model needs clearance to respond to a varying unbound fraction -- for the founding example a *concentration-dependent* fu (see `fumin` / `fumax` / `cup50`), but equally a covariate-driven or disease-driven one. In an oral model written in apparent parameters the entry is `clint/F` and the label should say so.
- **Source aliases:** `CLint`, `CL_int`, `CLu,int` -- standard notation across PBPK and hepatic-clearance papers.
- **Example models:** `Jaiswal_2025_dordaviprone.R` (`lclint` = log(968.18) L/h apparent, set so the model returns the printed CL/F of 29 L/h at 125 mg), `Pei_2023_tacrolimus_pbpk.R` (`lclint` = log(11535)), `Mehta_2023_bedaquiline_mpbpk.R` (`lclint` = log(60.3) with allometric weight scaling and IIV `etalclint`).
- **Notes:** Distinct from `lcl` (total clearance already inclusive of binding) and from the `lcl_<component>` arms (`lcl_renal`, `lcl_nonren`, `lcl_2b6`,...), which are clearances in flow units that sum to a total: `clint` does not become a clearance until multiplied by fu, so the two are not interconvertible without knowing the binding. Pairs naturally with `eh` / `egut`, since the well-stirred model expresses each extraction ratio in terms of `fu * clint` against the relevant flow. **Name collision to be aware of:** `Rymut_2023_anti_tryptase.R` also carries an `lclint`, but there it denotes the internalisation clearance of a drug-target complex (L/day) and is *not* an unbound intrinsic clearance; that model predates this entry and is not retrofitted here.

### lcl_int_g, lcl_int_g_cyp2c9, lcl_int_g_cyp3a4, lcl_int_g_other (**canonical log-transformed gut-wall unbound intrinsic clearance, whole or split by pathway**)
- **Type:** log-transformed-pk
- **Role:** Unbound intrinsic clearance of the gut wall (enterocytes), in volume/time units, feeding the well-stirred "Qgut" relation `egut = fu_gut * cl_int_g / (qgut + fu_gut * cl_int_g)` that turns it into a gut-wall extraction ratio. Use whenever an oral model needs intestinal first-pass loss to RESPOND to something -- a coadministered enzyme modulator, a genotype, a disease state -- because the register's `egut` entry requires that the response be applied to the intrinsic clearance and the ratio re-derived, never applied to the ratio directly (which would let availability leave [0, 1]). The bare `lcl_int_g` carries the whole gut-wall intrinsic clearance; the `lcl_int_g_<pathway>` members split it across named intestinal routes so that a perpetrator can scale only the route it acts on. The family shape follows `fm_<pathway>`: `<pathway>` is a lowercase token naming an intestinal enzyme, with `_other` reserved (singular) for the pooled unmodulated remainder.
- **Source aliases:**
  - `CLint,G`, `CL_int,G`, `CLu,int,G` -- the standard notation in the Yang 2007 "Qgut" literature and in Simcyp / PK-Sim compound tables.
  - `Additional CLint (HIC EL)` -- Ezuruike 2018 Table 4 notation for the intestinal-cytosolic (sulfation) arm assigned after the enzyme-specific arms are accounted for.
  - `TH(8)` -- van den Berg 2021 Table 1 position for the whole-gut value.
- **Example models:** `vandenBerg_2021_uprifosbuvir_pbpk.R` (bare `lcl_int_g` = log(15.5) L/h on an unbound-blood basis, with a coadministered-itraconazole multiplicative factor `e_itra_cl_int_g` = 0.444 applied to it and `egut` re-derived in `model()`), `Ezuruike_2018_ethinylestradiol.R` (three-way split: `lcl_int_g_cyp3a4` = log(2.518), `lcl_int_g_cyp2c9` = log(1.171) and `lcl_int_g_other` = log(5.535) L/h, summing to the 9.224 L/h that the printed `qgut` of 11.74 L/h and gut availability of 0.56 imply, so the baseline `egut` re-derives to exactly the published 0.44; a coadministered CYP3A4 modulator scales only the first arm, and the hypothetical pan-CYP inhibitor also scales the second).
- **Notes:** Registering the bare name is partly a backfill -- it was already shipping in `vandenBerg_2021_uprifosbuvir_pbpk.R` before it had an entry. Two boundaries matter. **(1) Not `clint`.** The registered `clint` is the systemic (hepatic) unbound intrinsic clearance; the gut-wall quantity is a different organ against a different flow (`qgut` rather than hepatic blood flow), so a model that resolves first-pass loss into its two anatomical sites carries both names, exactly as it carries both `eh` and `egut`. **(2) Not `fm_<pathway>`.** A pathway's share of gut-wall intrinsic clearance is NOT a share of total systemic clearance, and gut-wall extraction is a bioavailability term rather than an elimination term, so naming an intestinal route `fm_<enzyme>` would misstate the denominator in exactly the way the `fm_` entry's own `f_mass_1ohm` / `clrat_<metab>` rename precedents warn against. Carrying the split as explicit clearances in flow units avoids the question entirely and keeps every arm individually source-traceable. A new pathway member may be added to this heading without a naming ruling under the same condition the `fm_` family sets: `<pathway>` lowercase and naming the enzyme (or the canonical metabolite suffix) it describes.

### qgut (**canonical composite enterocytic blood flow / permeability term**)
- **Type:** paper-named-param
- **Role:** The "Qgut" term of Yang et al. 2007, a composite of villous blood flow and the drug's effective intestinal permeability, in volume/time units. It is the flow against which gut-wall intrinsic clearance competes in the well-stirred gut relation `egut = fu_gut * cl_int_g / (qgut + fu_gut * cl_int_g)`, and it is the gut-wall analogue of hepatic plasma flow (`fq`) in the well-stirred liver model. Usually fixed at a predicted or published value rather than estimated.
- **Source aliases:**
  - `Qgut`, `Q gut`, `Q_gut` -- the usual compound-table spellings.
- **Example models:** `Ezuruike_2018_ethinylestradiol.R` (`qgut` fixed at 11.74 L/h per Ezuruike 2018 Table 4, Simcyp-predicted from polar surface area and hydrogen-bond donor count), `vandenBerg_2021_uprifosbuvir_pbpk.R` (derived inside `model()` rather than carried in `ini()`, as the harmonic combination `qgut <- (qvi * cl_per) / (qvi + cl_per)` of villous blood flow and permeability clearance -- which is the definition this canonical names).
- **Notes:** Distinct from `fq` (hepatic plasma flow, the liver's analogue) and from any anatomical `q_<organ>` blood-flow parameter of a whole-body PBPK model: `qgut` is NOT a blood flow, it is a flow-and-permeability composite that is always less than or equal to villous blood flow. Pairs with `fu_gut` (the unbound fraction in the enterocyte, commonly assumed to be 1) and with `cl_int_g` / `egut`. A model that prints only the gut availability `FG` and `qgut` can back-calculate `cl_int_g` as `qgut * (1 - FG) / FG` with `fu_gut = 1`; show that arithmetic in the source-trace comment.

### fa (**canonical fraction of the oral dose absorbed from the gut lumen**)
- **Type:** paper-named-param
- **Role:** Fraction of an administered oral dose that crosses the apical enterocyte membrane, i.e. the first of the three factors of oral bioavailability `F = fa * (1 - egut) * (1 - eh)`. Unitless, bounded in [0, 1]. Distinguished from bioavailability itself because a first-pass-resolved oral model needs the absorption step to stay separate from the two metabolic-extraction steps, so that a coadministered enzyme modulator changes only the latter.
- **Source aliases:**
  - `fa`, `f_a`, `Fa`, `F_abs` -- the usual compound-table and PBPK spellings.
- **Example models:** `Ezuruike_2018_ethinylestradiol.R` (`fa` fixed at 0.948 per Ezuruike 2018 Table 4, Simcyp-predicted from polar surface area and hydrogen-bond donor count; Figure 3a of the same paper rounds it to "Fa = 1").
- **Notes:** Distinct from `lfdepot` / `fdepot`, which carry RELATIVE bioavailability (an apparent, often covariate-driven scaling of the whole depot input) rather than the mechanistic absorbed fraction: a model can carry both, with `fdepot` computed in `model()` as the `fa * (1 - egut) * (1 - eh)` product. Distinct also from `fg`, used in `Pei_2023_tacrolimus_pbpk.R` for the fraction of the oral dose absorbed INTO a modelled gut compartment of a whole-body PBPK, where the subsequent gut-wall loss is carried by the gut compartment's own ODE rather than by an extraction ratio. Reserve `fa` for the lumen-to-enterocyte step of the three-factor bioavailability product.


### nowsmax (**canonical bare NAS-natural-history maximum-baseline term**)
- **Type:** paper-named-param
- **Role:** Multiplicative baseline of the natural neonatal-abstinence-syndrome (NAS) severity-decay-with-postnatal-age term `NOWST = nowsmax * exp(-nowsm * PNA_days)` used inside the Eudy-Byrne 2021 buprenorphine indirect-response PD model of MOTHER NAS scores. `nowsmax` is unitless (a multiplier on `kin/kout`) and enters both the ODE production term `kin * (1 + nowst)` and the drug-free quasi-steady-state initial condition `nows(0) = kin * (1 + nowst) / kout`. Log-transformed form is `lnowsmax`.
- **Source aliases:**
  - `NOWSMAX` -- Eudy-Byrne 2021 Table S3 notation (all-caps).
- **Example models:** `EudyByrne_2021_buprenorphine.R` (typical `nowsmax = 1.92`, unitless; 95% CI 1.76-2.08; log-normal IIV omega^2 = 1.14).
- **Notes:** Paired with `nowsm` (natural decay rate) and the canonical PD state / observation `nows`. Distinct from `rbase` (generic IDR baseline) because `nowsmax` multiplies an exponential decay with postnatal age rather than being a fixed steady-state baseline.

### lnowsmax (**canonical log-transformed NAS-natural-history maximum-baseline term**)
- **Type:** paper-named-param
- **Role:** Log-transformed form of `nowsmax` for `ini` with log-normal IIV. Inside `model` the bare name is `nowsmax = exp(lnowsmax + etalnowsmax)`.
- **Source aliases:**
  - `log NOWSMAX`, `lNOWSMAX` -- equivalent paper notation.
- **Example models:** `EudyByrne_2021_buprenorphine.R`.

### nowsm (**canonical bare NAS-natural-history decay rate with postnatal age**)
- **Type:** paper-named-param
- **Role:** First-order decay rate constant (1/day) of the natural NAS-severity term `NOWST = nowsmax * exp(-nowsm * PNA_days)` with chronological postnatal age. As PNA grows, NOWST decays toward zero and the drug-free quasi-steady-state NAS score `nows0 = kin * (1 + nowst) / kout` approaches its long-term floor `kin / kout`. Log-transformed form is `lnowsm`.
- **Source aliases:**
  - `NOWSM` -- Eudy-Byrne 2021 Table S3 notation (all-caps).
- **Example models:** `EudyByrne_2021_buprenorphine.R` (typical `nowsm = 0.107 1/day`; 95% CI 0.102-0.112; log-normal IIV omega^2 = 1.42; correlated with `nowsmax` at corr = 0.778).
- **Notes:** Units are 1/day. When paired with the canonical `PNA` covariate (which is in MONTHS), inside `model` compute `pna_days = PNA * 30.4375` before use so the exponent stays dimensionless (same pattern as Zhao 2018).

### lnowsm (**canonical log-transformed NAS-natural-history decay rate**)
- **Type:** paper-named-param
- **Role:** Log-transformed form of `nowsm` for `ini` with log-normal IIV. Inside `model` the bare name is `nowsm = exp(lnowsm + etalnowsm)`.
- **Source aliases:**
  - `log NOWSM`, `lNOWSM` -- equivalent paper notation.
- **Example models:** `EudyByrne_2021_buprenorphine.R`.

### cal_slope_<assay> (**canonical assay cross-calibration slope**)
- **Type:** paper-named-param
- **Role:** Slope of a linear recalibration mapping one measurement modality's predictions onto another modality's scale, used when a single structural state is observed by two assays with different bias / gain and the paper estimates the mapping as part of the model: `pred_reference = cal_slope_<assay> * pred_<assay> + cal_int_<assay>`. Unitless. `<assay>` is a short lower-case token naming the *non-reference* modality (`spect`, `pet`, `dbs`, `saliva`,...).
- **Source aliases:**
  - `beta` -- Siebinga 2023 Equation 1 (`Cpred = Cpred_SPECT * beta + alpha`).
  - `CORR` -- Lu 2016 Equation 5 (`Cpredicted = CORR * Cmodel`), the ADC assay-correction factor.
- **Example models:** `Siebinga_2023_lu177psma617.R` (`cal_slope_spect` = 0.828, fixed; recalibrates SPECT/CT-derived blood activity onto the blood-sample scale). `Lu_2016_pinatuzumab_polatuzumab.R` (`cal_slope_acmmae_pina` = 1.31 and `cal_slope_acmmae_pola` = 1.45, both estimated; reconciles the antibody-conjugated-MMAE prediction, whose scale is set by the mean drug-to-antibody ratio measured in the dosing solution by hydrophobic interaction chromatography, with the LC-MS/MS assay that measures acMMAE in patient plasma -- without it the model underestimated acMMAE and overestimated total antibody at every timepoint).
- **Notes:** Distinct from a covariate effect (`e_<cov>_<param>`): the calibration parameters describe the *measurement* process, not a biological source of variability, and belong with the residual-error block rather than with the structural PK. Typically fixed after estimation in a data-source-only sub-model, but estimated jointly with the structural parameters in Lu 2016. A member with no intercept takes `cal_slope_<assay>` alone and no `cal_int_<assay>` partner. A model estimating the slope separately in two or more strata appends the stratum suffix after the assay token (`cal_slope_acmmae_pina`). A slope that carries a log-normal IIV takes the log form `lcal_slope_<assay>` with IIV partner `etalcal_slope_<assay>`, and its covariate effects follow the usual `e_<cov>_cal_slope_<assay>` pattern: `Rathi_2021_belantamab.R` (`lcal_slope_tab` = log(1.14), the total-antibody correction factor CORR with 7.58 percent IIV and DREAMM-1 and dose-below-1-mg/kg factors, `e_study_dreamm1_cal_slope_tab` and `e_dose_low_cal_slope_tab`; Rathi 2021 attributes the consistent under-prediction of total antibody to the different ADC and total-antibody assays). The same model also carries the fixed pair `cal_slope_vala` = 1.486 / `cal_int_vala` = -0.008 nM, which maps the cys-mcMMAF prediction onto the DREAMM-1 VALA assay (Rathi 2021 Methods equation 1). A NON-LINEAR mapping keeps the family name for its linear coefficient and appends the `_quad` shape token for the squared term: `Kreuer_2014_propofol_lungdelay.R` and `Kreuer_2014_propofol_lungcmt.R` carry `cal_slope_breath` / `cal_slope_breath_quad` (and `cal_slope_breathv` / `cal_slope_breathv_quad` for the raw volt signal) for Kreuer 2014's zero-intercept polynomial `lung = q * x^2 + s * x`, which maps the measured breath reading x (ppb, or ion-mobility-spectrometer peak height in V) onto the model's lung-concentration scale; the reference here is the model-predicted lung concentration rather than a second assay, the coefficients carry units (ug/mL per ppb, per ppb^2), and the model inverts the polynomial to predict the breath outputs `Cbreath` / `Cbreath_volt`.

### cal_int_<assay> (**canonical assay cross-calibration intercept**)
- **Type:** paper-named-param
- **Role:** Intercept of the linear recalibration described under `cal_slope_<assay>`, in the units of the observation.
- **Source aliases:**
  - `alpha` -- Siebinga 2023 Equation 1.
- **Example models:** `Siebinga_2023_lu177psma617.R` (`cal_int_spect` = 6.27 MBq/L, fixed).

### cal_bias_<matrix> (**canonical structural measurement bias**)
- **Type:** paper-named-param
- **Role:** Additive structural measurement offset applied to the model prediction for a given sampling matrix before the residual-error model, in the units of the observation. Encodes a known / assumed systematic difference between the measured and the true quantity (assay calibration bias, matrix interference, background signal) that the paper estimates as a structural parameter rather than absorbing into the residual error. `<matrix>` names the sampling matrix (`blood`, `plasma`, `urine`,...).
- **Source aliases:**
  - `gamma` -- Siebinga 2023 Equation 2 (`Cobs = (Cpred + gamma) * (1 + eps_p) + eps_add`).
- **Example models:** `Siebinga_2023_lu177psma617.R` (`cal_bias_blood` = 0.273 MBq/L, fixed; the paper attributes it to calibration uncertainty from extreme calibration ranges for blood samples).
- **Notes:** A positive `cal_bias_<matrix>` raises the prediction, so it forces predictions above the drug-free baseline; Siebinga 2023 notes this is the source of the apparent under-prediction of low blood observations in its CWRES plots.

### kaff (**canonical equilibrium affinity constant of a saturable binding site**)
- **Type:** paper-named-param
- **Role:** Equilibrium *affinity* constant of a saturable (Langmuir) plasma- or blood-protein binding site, in reciprocal-concentration units (1 / concentration), so that `kaff * C` is dimensionless. It is the reciprocal of a dissociation constant (`kaff = 1 / kd`) and appears in the affinity-parameterised binding form `Ctot = Cu * (1 + bmax / (1 + kaff * Cu) + kns)`, where the saturable term falls from `bmax` at `Cu << 1 / kaff` toward zero at `Cu >> 1 / kaff`. Pairs with `bmax` / `lbmax` (capacity) and `kns` (linear non-saturable term).
- **Source aliases:**
  - `K1` -- Bouazza 2025 Table 2 and Petersen et al.'s prednisolone corticosteroid-binding-globulin (CBG) binding model; the same symbol appears in the wider corticosteroid-binding literature.
  - `Ka`, `K_A` -- general Langmuir / Scatchard notation for an association-equilibrium constant.
- **Example models:** `Bouazza_2025_prednisolone.R` (`kaff = fixed(0.0095)` L/nmol, CBG affinity fixed from Petersen et al.; used to recover total prednisolone from the unbound concentration the disposition is parameterised on).
- **Notes:** **Do NOT reuse `k1` for this role.** The registered `k1` is a second-order *association rate* constant with units 1 / (concentration * time), paired with `k2` and `kd = k2 / k1`; an equilibrium affinity constant has units 1 / concentration and no time dimension, so reusing `k1` would be a genuine role collision of exactly the kind that entry's Notes warn about. `kaff` and `kd` are algebraically interchangeable (`kd = 1 / kaff`, with the capacity rescaling `bmax_conc = bmax / kaff` when moving between the dimensionless-`bmax` affinity form and the concentration-`bmax` dissociation form), so a paper that prints the dissociation constant should use the already-registered `kd` / `lkd` and only a paper that prints the affinity constant should use `kaff`. Preferring the form the paper prints keeps every `ini()` value readable straight off the source table instead of requiring the reader to redo the algebra -- which is the reason this canonical was ratified rather than reparameterising Bouazza 2025 onto `bmax` + `kd`. Held `fixed()` whenever the constant is carried in from an external in-vitro or literature binding study rather than estimated from the popPK data.

### kns (**canonical linear non-saturable protein-binding constant**)
- **Type:** paper-named-param
- **Role:** Dimensionless constant of the *linear*, non-saturable arm of a saturable-plus-linear protein-binding model -- typically albumin binding, which does not saturate over the clinical concentration range, sitting alongside a saturable high-affinity site (CBG, alpha-1-acid glycoprotein, an erythrocyte binder). In the affinity form `Ctot = Cu * (1 + bmax / (1 + kaff * Cu) + kns)` it is the concentration-independent floor of the total:unbound ratio: as the saturable site saturates, `Ctot / Cu` approaches `1 + kns`. In the dissociation form `Cbound = bmax * C / (kd + C) + kns * C` it is the slope of the non-saturable bound-vs-free line.
- **Source aliases:**
  - `Kns` -- Bouazza 2025 Table 2 (prednisolone albumin binding, from Petersen et al.); also `TerHeine_2018_everolimus.R`, which hardcodes it as a literal inside `model` because there it is a pre-fit data transform rather than a parameter of the fitted model.
  - `Nplasma` -- `Sikma_2020_tacrolimus_unbound_plasma.R` used this name (as `lnplasma`) for the same linear non-saturable role. Note the offset differs by parameterisation: Sikma's `Nplasma` is the full total:unbound ratio of the non-saturable arm (`Ctpc = nplasma * Cupc`), whereas `kns` is that ratio minus the unbound contribution already carried by the leading `1` in the Bouazza / Petersen form. Convert accordingly rather than transcribing the number across parameterisations. Existing files are not migrated.
- **Example models:** `Bouazza_2025_prednisolone.R` (`kns = fixed(0.8)`, albumin binding fixed from Petersen et al.).
- **Notes:** Unitless by construction, so it takes no `l` prefix requirement and is written bare in `ini()`. Usually `fixed()` from an external binding study. Before proposing any *further* canonical for a "scale factor" in a protein-binding equation, check for the molecular-weight-ratio signature `MW_drug / MW_protein * 1e6`: `Said_2025_imatinib.R`'s `L = 11700` looks like a new binding parameter but is a unit conversion (493.6 / 42000 * 1e6), correctly hardcoded in `model()` with the arithmetic in a comment.

### kaff2 (**canonical equilibrium affinity constant of a second binding-site class**)
- **Type:** paper-named-param
- **Role:** Equilibrium affinity constant of the *second* class of binding sites in a two-class (biphasic) protein-binding model, in the same reciprocal-concentration units as `kaff`, so that `kaff2 * Cu` is dimensionless. Use it when a source paper prints both `Ka1` and `Ka2` for one protein -- the Rosenthal / Scatchard plot is biphasic -- and both constants are needed to reconstruct the binding. Follows the established numbering idiom for a second instance of one role (`vp` / `vp2`, `q` / `q2`): the first class keeps the bare `kaff` and the second takes the `2` suffix, so the two read straight off the paper's own `Ka1` / `Ka2` labels.
- **Source aliases:**
  - `Ka2` -- Li 2017 Table 1 (naproxen binding to rat plasma albumin, second class of sites).
- **Example models:** `Li_2017_naproxen_rat.R` (`kaff2_cf` = 0.0041, `kaff2_hf` = 0.0043, `kaff2_cm` = 0.0056, `kaff2_hm` = 0.0054 L/umol, all `fixed()` from Table 1 and selected in `model()` by `SEXF` and `DIS_CIA`; paired with `kaff_*` for `Ka1`).
- **Notes:** Ratified 2026-09-02 (PMC5399645). Naming a second affinity constant is what lets the *capacity* of each class stay proportional to a live protein covariate: in Li 2017 the linear arm is `kns = n2 * Pt * Ka2`, built inside `model()` from the canonical `ALB` column, so freezing the arm as a per-group `kns` constant would have made the paper's own mechanism -- albumin drives the nonlinearity -- unexercisable. Check the `kns` entry's warning before minting any further binding-equation scalar: a "constant" of the form `MW_drug / MW_protein * 1e6` is a unit conversion and belongs hardcoded in `model()`, not in `ini()`. A second class that the source paper's own approximation collapses to a *linear* arm (Li 2017's stated `Ka2 * Cup << 1`) still keeps `kaff2` rather than being folded into a bare `kns`, because the printed table value is the affinity constant. Do not extend past `kaff2` without a ruling from the maintainers: a third class of sites is rare enough that the naming should be decided against the paper that needs it.

### f_alb_isf (**canonical interstitial-fluid-to-plasma albumin concentration ratio**)
- **Type:** paper-named-param
- **Role:** Unitless ratio of the albumin (binding-protein) concentration in tissue interstitial fluid to that in plasma, used to scale a plasma-derived binding capacity to the interstitial space so that one set of binding constants serves both compartments. Sits in the `f_` family of unitless fractional scalars (`f_pah`, `f_ntcp`, `f_venous`, `f_exposed_bone`) and is always below 1 in the published values. Distinct from the `kp_<tissue>` family, which is an equilibrium tissue:plasma ratio of the *drug*; `f_alb_isf` is a ratio of the *binding protein*. Sibling ratios for other proteins or spaces take the same shape, `f_<protein>_<space>`.
- **Source aliases:**
  - `E/P` -- Li 2017 Methods (after eq. 4) and Discussion; also the notation of Fleishaker and McNamara 1985 and Day et al. 1995, from which the human values are quoted.
- **Example models:** `Li_2017_naproxen_rat.R` (`f_alb_isf_cia` = 0.9, `f_alb_isf_healthy` = 0.5, both `fixed()` from the literature and selected by `DIS_CIA`; multiplies the albumin concentration in both the saturable capacity `n1 * Pt` and the linear arm `n2 * Pt * Ka2` when eq. 4 is re-solved for the tissue compartment).
- **Notes:** Ratified 2026-09-02 (PMC5399645). Typically `fixed()` from physiologic literature rather than estimated, since interstitial albumin is not observed in a PK study; a paper that does estimate it should still use this name, on the log scale (`lf_alb_isf`) only if it reports an exponential typical-value form. The ratio is disease-sensitive -- inflammation raises microvascular permeability and therefore interstitial protein -- so a model spanning inflamed and healthy cohorts is expected to carry two values selected by a disease indicator, as Li 2017 does (0.9 vs 0.5 in rats; the paper quotes 0.73 vs 0.32 for human RA patients and healthy subjects). Rejected alternative recorded so it is not re-opened: `kp_alb_isf` would overload `kp_<tissue>`, which the register defines for drug tissue:plasma ratios, and the register additionally bounds that family away from bare `kp_*` names that qualify rather than name a tissue.

### kurine (**canonical urinary-excretion rate constant**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) moving parent drug or a metabolite out of a plasma compartment and into the matching canonical `urine` / `urine_<metab>` cumulative-excretion compartment, used when the source paper carries urinary excretion as a primary estimated rate constant rather than deriving it from a renal clearance. Per-metabolite members take the registered metabolite suffix: `kurine_<metab>`.
- **Source aliases:**
  - `K14`, `K35` -- Thoueille 2026 Data S1 `$PK` / `$DES` (parent and metabolite urinary excretion respectively); Table 2 prints them as `k14` and `k35`.
- **Example models:** `Thoueille_2026_salmeterol.R` (`kurine = 0.000943 1/h` for salmeterol and `kurine_ohsal = 0.0147 1/h` for alpha-hydroxysalmeterol, each feeding its own cumulative urine compartment; the parent constant carries an athlete covariate effect and its own IIV; founding example). Also has a log-transformed primary form `lkurine` / `lkurine_<metab>`.
- **Notes:** Named for the destination compartment it feeds, mirroring how the registered biliary canonical `kbm` names the biliary route. **Do NOT reparameterise onto the registered `lcl_renal`.** The two are algebraically related (`cl_renal = kurine * vc`) but not interchangeable when the paper estimates the rate constant directly: a derived `kurine = cl_renal / vc` inherits the volume's random effect, so in the founding example the IIV on the excretion constant would inflate from variance 0.081 to 0.081 + 0.0262 and the model would no longer reproduce the published parameter table. Use `lcl_renal` when the paper reports a renal *clearance* and `kurine` when it reports a *rate constant*. The alternative spellings `kue` (opaque) and `kren` (invites confusion with `cl_renal`, a different quantity) were both considered and rejected.

### urprod (**canonical urine-production rate**)
- **Type:** paper-named-param
- **Role:** Zero-order rate of urine production (volume / time) driving the canonical `urine_vol` compartment, so that `d/dt(urine_vol) <- urprod` accumulates the volume voided since the last micturition and a urinary concentration can be formed as `urine / urine_vol`. Use when the paper *estimates* the production rate from the data; the log-transformed primary form is `lurprod`.
- **Source aliases:**
  - `UR_PROD` -- Thoueille 2026 Data S1 `$PK` / `$DES` and Table 2.
- **Example models:** `Thoueille_2026_salmeterol.R` (`urprod = 0.079 L/h`, i.e. 79 mL/h, estimated jointly with the PK to approximate physiologic micturition for the studies that did not record urine volumes; IIV of 73% CV retained only for records whose concentration was not corrected for urine specific gravity; founding example).
- **Notes:** Registered in the unpunctuated bare form `urprod` rather than the underscored `ur_prod`, consistent with the register's bare-PK style (`fdepot`, `bmax`, `vmax`) and with the `fumin` / `fumax` ruling. `Heuberger_2018_salbutamol.R` writes a `ur_prod_h` local inside `model()` for the same physical quantity, but there it is *derived* from cardiac-output physiology rather than estimated, so it is a `model()` intermediate and not an `ini()` parameter; that file is not migrated. **Do NOT reuse the registered `kpro`**: that canonical is a first-order biological-synthesis rate constant for a paper-mechanistic production term, and overloading it with a zero-order urine-volume rate would give one name two meanings and two dimensionalities -- the pattern rejected for `enzyme_liver`, `ppc` and `thres`.

### sdep_gsh (**canonical glutathione-pool depletion scaling factor**)
- **Type:** paper-named-param
- **Role:** Founding member of an `sdep_<pool>` family -- "Scaling factor coupling metabolic flux to DEPletion of a named co-substrate pool". It converts the rate at which a drug is metabolised into the rate of change of the paired baseline-normalised `<pool>_pool` compartment, in the form `d/dt(gsh_pool) <- (sdep_gsh / vc) * gsh_pool * kel * central`. Units are volume per amount (L/mg in the founding example), since the pool itself is dimensionless and the flux `kel * central` has units of amount per time.
- **Source aliases:**
  - `S_GSH` / `SGSH` -- Cao 2025 Equation 2, Table 2, and Supplementary Text S2 `$PK` (`TVS_GSH = THETA(9)`).
  - `S GSH` / `SGSH` -- Langenhorst 2020 Equations 5-7 and Table 2 (printed in units of h/mg; the dimensionally consistent unit for this form is L/mg).
- **Example models:** `Cao_2025_busulfan.R` (`sdep_gsh = fixed(0.00259)` L/mg, carried over from Langenhorst 2020, with the covariate effect `e_gst_sdep_gsh = 0.28` on baseline GST activity), `Langenhorst_2020_busulfan.R` (the originating estimate, `sdep_gsh = 0.00259` L/mg for age <= 40 years, Table 2, with a hinge-linear age effect `sdep_gsh * (1 + e_age_sdep_gsh * max(AGE - 40, 0))`, `e_age_sdep_gsh = 0.0419` per year). The sign of the pool equation differs between the two: Langenhorst 2020 is encoded as depletion, `d/dt(gsh_pool) <- -(sdep / vc) * gsh_pool * kel * central`, which its text and Figure 3 require; Cao 2025 keeps the positive sign of its own control stream.
- **Notes:** Written bare (no `l` prefix) because it is a mechanistic constant reported as a point value rather than an estimated positive-constrained parameter, per the "Endogenous / mechanistic parameters" guidance. Two rejected alternatives are recorded here so the next reader does not re-open them: `s_gsh` (verbatim from the paper) founds an `s_` prefix with no precedent in this register AND collides visually with NONMEM `$PK` compartment *scale* factors, which appear in this very control stream as `S1 = V1/1000`; and `kdep_gsh` would sit visually with the registered `kdeg` / `kdes` / `kint` / `krel` family, but every member of that family is a first-order RATE constant with units 1/time, whereas this parameter is a scaling factor with units L/mg -- naming it `k*` would be a units lie. Pairs 1:1 with the `gsh_pool` compartment (see `compartment-names.md`); a new co-substrate takes a matched `sdep_<pool>` / `<pool>_pool` pair. The covariate effect follows the ordinary `e_<cov>_<param>` grammar with a shortened covariate token, `e_gst_sdep_gsh`, matching the `e_dpp4_bmaxc` precedent in `Retlich_2015_linagliptin.R` rather than spelling out the full `GST_BL_NMOL_MIN_ML` column name.

### h_<process> (**canonical fractal-kinetics heterogeneity exponent**)
- **Type:** paper-named-param
- **Role:** Heterogeneity (fractal) exponent of a Kopelman fractal-kinetics rate, in which a constant first-order rate constant is replaced by the time-dependent *instantaneous rate coefficient* `rate(t) = q / t^h`. Unitless and conventionally bounded in `[0, 1]`, with `h = 0` recovering ordinary Fick / constant-rate kinetics and larger `h` giving a rate that decays faster with elapsed time. The `<process>` suffix names the process whose rate is made fractal, so a model may carry more than one: `h_abs` for an absorption / release rate, `h_caseum` for anomalous diffusion into a granuloma caseous core. Because `h` scales a rate coefficient rather than being one, it is written bare (no `l` prefix) even when the paper estimates it on a bounded interval.
- **Source aliases:**
  - `h` -- Jung 2023 Eq. (1) and Supplementary Tables S1-S5; `H = THETA(n)` in Codes S3, S5, S7, S9, S11.
  - `h` -- Karakitsios 2025 equation (S15), Table S13.
- **Example models:** `Karakitsios_2025_bedaquiline_mouse_pbpk.R` and `Karakitsios_2025_bedaquiline_human_pbpk.R` (`h_caseum = 0.75`, anomalous diffusion through the necrotic caseum rings; founding usage), `Jung_2023_donepezil_singledose.R`, `Jung_2023_im_depot.R`, `Jung_2023_anakinra.R` (`h_abs`, fractal absorption / release; the founding usage of the `h_abs` member).
- **Notes:** Registered with the Jung 2023 extraction to formalise a naming pattern the library was already using: `h_caseum` / `tau_caseum` shipped with the Karakitsios 2025 bedaquiline models without a register entry, so a later extraction had no way to discover the precedent except by grepping `inst/modeldb/`. The exponent is deliberately NOT folded into `hill`: a Hill coefficient shapes a concentration-response sigmoid, whereas this exponent shapes the *time* dependence of a rate coefficient, so sharing a name would give one canonical two dimensions of meaning -- the pattern rejected for `thres` / `cthres`. Note that a paper may put a random effect on `h`, and the two published forms differ: Jung 2023 Code S11 uses a multiplicative log-normal eta (`H = THETA*EXP(ETA)`) while Code S7 uses an additive one (`H = THETA + ETA`), which can drive individual `h` negative. Reproduce whichever form the source used rather than normalising to the usual `exp(l... + eta)` idiom, and say so in the model file.

### tau_<process> (**canonical fractal-kinetics onset-time regulariser**)
- **Type:** paper-named-param
- **Role:** Small positive constant added to elapsed time in a fractal rate, `rate(t) = q / (t + tau)^h`, so the coefficient is finite at `t = 0`. Units are those of time. Paired 1:1 with the matching `h_<process>`.
- **Source aliases:**
  - `TAU` -- Jung 2023 Code S5 (`TAU = 0.0000001`; `KF = EXP(LOG(THETA(8)) - H*LOG(TIME - TD + TAU))`).
  - `tau` -- Karakitsios 2025 equation (S15) ("critical time tau was fixed to a very small positive constant").
- **Example models:** `Karakitsios_2025_bedaquiline_mouse_pbpk.R` (`tau_caseum = fixed(1e-3)` h), `Jung_2023_donepezil_multipledose.R` (`tau_abs = fixed(1e-7)` h, the authors' own value).
- **Notes:** Include this parameter **only when the source paper specifies it**. Because `h < 1` makes the `t^-h` singularity integrable, an ODE solver reproduces the unregularised form without it: for Jung 2023 Case 1, adding `tau = 1e-7` moves the simulated concentration by about 4 parts per million, so a regulariser invented by the extractor would be an unsourced parameter buying nothing. Of the five Jung 2023 cases only Case 2 -- the multiple-dose model, where the rate is restarted at each new dose -- carries a `TAU`, and only that model records one here.
### sd_ratio_cl_m5, sd_ratio_kgrow (**canonical ratio of two random-effect standard deviations sharing one eta**)
- **Type:** paper-named-param
- **Role:** Multiplier applied to a shared eta so that a second parameter carries a *different* IIV magnitude while remaining perfectly correlated with the first. Used when a source paper cannot estimate a second variance reliably (zero gradients, a near-singular OMEGA block, or a correlation that estimates to 1) and therefore reduces the model to one random effect plus a scale factor. The family shape is `sd_ratio_<param>`, where `<param>` is the canonical name of the parameter whose IIV is being *rescaled*; the eta that appears in the expression belongs to the other, reference parameter. Carried on the LINEAR scale, and encoded as `<param> <- exp(l<param> + sd_ratio_<param> * eta<reference>)`. Because the ratio is of standard deviations, the implied variance is `sd_ratio^2` times the reference variance -- the identity papers usually print as a footnote.
- **Source aliases:**
  - `Factor IIV CL_M-5` -- Keunecke 2020 Table 3 row label.
- **Example models:** `Courlet_2023_cabamiquine.R` (`sd_ratio_kgrow = fixed(0.9171881)`, the liver-to-blood growth-rate IIV SD ratio, derived as `sqrt(0.0120274 / 0.0142973)` from Table 1 with the correlation fixed at 1; founding example), `Keunecke_2020_regorafenib_phase3.R` (`sd_ratio_cl_m5 = 2.21`, RSE 3.41%, so that `cl_m5 <- exp(lcl_m5 + sd_ratio_cl_m5 * etalcl_m2) * sex_cl_m5`; the Table 3 footnote's `0.385 * 2.21^2 = 1.88` is the implied M-5 variance; doi:10.1111/bcp.14334).
- **Notes:** Heading added 2026-09-02 alongside the Keunecke 2020 regorafenib extraction, registering a shape that `Courlet_2023_cabamiquine.R` had already shipped unregistered -- per the register's "extend, never duplicate" rule, rather than founding a second name for the same construct. Distinct from a correlated omega block (`etaA + etaB ~ c(...)`), which estimates the covariance: `sd_ratio_<param>` is the *reduced* form used when that block is not identifiable, and it forces the correlation to exactly 1, so the second parameter's eta is deterministic given the first. Prefer the full omega block whenever the paper reports one; reach for this name only when the paper itself reports the reduction. Do not use `f_` (reserved for fractions and bioavailability) or a `k`-prefix (reserved for rate constants with 1/time units) -- the quantity is a unitless ratio.

### ldr50, dr50 (**canonical half-maximal receptor-activation-fraction difference for agonist-induced receptor downregulation**)
- **Type:** paper-named-param
- **Role:** The value of the *excess* receptor-activation fraction above baseline, `FRAC - FRAC_0`, that elicits a half-maximal reduction in the receptor synthesis rate. Unitless (the driver is a fraction, so `dr50` lies in the same 0-0.5 range), strictly positive, so the log-transformed `ldr50` carries the `ini()` typical value and any exponential IIV. The term is INHIBITORY with an implicit maximum of 1 and is written `DRR = dr50^hill_dr / (dr50^hill_dr + max(0, frac - frac0)^hill_dr)`, multiplying the receptor synthesis rate `kin_rt`; the `max(0, ...)` reproduces the source guard that holds `DRR = 1` whenever occupancy has not risen above baseline.
- **Source aliases:**
  - `DR50` -- Snelder 2019 Equation 1 and Table 3; Romero 2012 triptorelin, the model Snelder 2019 adapts.
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `DR50` = 0.0486, RSE 22.6%, with `omega^2` = 0.696 and a full covariance block against `Kd`, `KoutT`, `BSLT`, `CPA` and `nHT`).
- **Notes:** Ratified 2026-09-02 alongside the Snelder 2019 leuprorelin extraction (PMC6533438; ratified by the maintainers). Deliberately NOT folded into the registered `ki50`: `ki50`'s documented form is *stimulatory*, `rate = rmax * I^hill/(ki50^hill + I^hill)`, so reusing it would silently re-label an Imax-type term as an Emax-type one, and its axis is a biomarker readout rather than a receptor-occupancy fraction. Distinct from `lec50` for the same reason -- the driver here is not a concentration. The concept recurs across the GnRH-agonist downregulation family (Romero 2012 triptorelin, Gries 1999 hCG), so a future extraction of either should reuse this name. The Snelder 2019 Discussion warns that `dr50` (with `kd` and `hill_dr`) is conditional on the assumption `agonist_kd_ratio = 1` and "should not be used outside the context of the model".

### hill_dr, lhill_dr, hill_psa, lhill_psa (**canonical suffixed Hill coefficients of two distinct sigmoids in one model**)
- **Type:** paper-named-param
- **Role:** Sigmoidicity exponents of, respectively, the receptor-downregulation sigmoid driven by a receptor-activation-fraction difference (`hill_dr`, paired with `dr50`) and the biomarker-to-biomarker sigmoid driven by a downstream analyte concentration (`hill_psa`, paired with `lemax` / `lec50`). Both unitless; `ini()` carries each on the scale the paper estimated it on (see [[hill]]), and in the founding example both are bare (`hill_dr`, `hill_psa`, with `etahill_dr` / `etahill_psa`), because Snelder 2019 Supplement 4 estimates `TVNHP = THETA(6)` on the natural scale and prints nHT without a scale. Suffixed members of the registered `hill` family, following the same `<stem>_<suffix>` convention as `cl_time_hill` and `ec50_time_hill`.
- **Source aliases:**
  - `nHT` -- Snelder 2019 Equation 1 and Table 3 (the downregulation sigmoid).
  - `nHP`, `nHp` -- Snelder 2019 Equation 5 and Table 4 (the testosterone-to-PSA sigmoid).
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `nHT` = 2.05, RSE 9.90%, and `nHP` = 2.49, RSE 13.8%, in one joint model).
- **Notes:** Ratified by the maintainers 2026-09-02 alongside the Snelder 2019 leuprorelin extraction. Registered because a single model carrying TWO Hill coefficients cannot use the bare canonical `hill` for both, and leaving one bare while suffixing the other is the "none keeps the bare canonical" ambiguity the stratum-suffix rule warns against. The suffix names the sigmoid, not the paper's symbol: `_dr` for a downregulation sigmoid, `_psa` for a sigmoid whose *output* is PSA. A model with only one sigmoid should keep the bare `hill`. Distinct from `gamma`, which stays a mechanistic-role designator for Friberg feedback and TGI power-law exponents.

### lhill_late, hill_late (**canonical post-inflection Hill coefficient of an asymmetric sigmoid**)
- **Type:** paper-named-param
- **Role:** Hill coefficient that applies AFTER the inflection point of a single asymmetric sigmoid whose shape differs on the two sides of its half-maximal point: `f = (x/x50)^hill / (1 + (x/x50)^hill)` for `x <= x50` and `f = 1 / (1 + (x50/x)^hill_late)` for `x > x50`. Both branches equal 0.5 at `x = x50`, so the curve is continuous. Unitless; `ini()` carries it on the scale the paper estimated it on (see [[hill]]). Ramesh 2025's Monolix project estimates `gamma1_pop` and `gamma2_pop` on the natural scale, so `Ramesh_2025_adtkd_umod_egfr.R` carries bare `hill` / `hill_late` with `etahill_late`; `Ramesh_2025_adtkd_muc1_egfr.R` still carries the log forms pending the library-wide Hill-scale sweep.
- **Source aliases:**
  - `gamma2`, `TV_gamma2` -- Ramesh 2025 Table 2A and Supplementary S2 'Asymmetrical_Model_Code' (`gamma1` before DPT50, `gamma2` after it).
- **Example models:** `Ramesh_2025_adtkd_umod_egfr.R` (founding example; `gamma2` = 6.34 against `gamma1` = 1.12), `Ramesh_2025_adtkd_muc1_egfr.R` (`gamma2` = 10.2).
- **Notes:** Follows the `lcl_late` convention: only the post-breakpoint arm carries the `_late` suffix and the pre-inflection coefficient keeps the bare `hill` / `lhill`, so a covariate on the early arm takes the ordinary shape (`e_<cov>_hill`) and one on the late arm `e_<cov>_hill_late`. Distinct from `hill_dr` / `hill_psa`, which belong to two DIFFERENT sigmoids in one model; `hill_late` is the second half of the SAME sigmoid.

### lt50max, t50max (**canonical age or time at half of the maximum change of a disease-progression sigmoid**)
- **Type:** paper-named-param
- **Role:** The value of the sigmoid's driver (in the founding examples, the subject's age in years, which is also the model time) at which half of the maximum change `dmax` / `imax` of a disease-progression measure has occurred: `S = S0 * (1 - imax * age^hill / (t50max^hill + age^hill))` for a decline, or `S0 + dmax * ...` for a rise. Log form `lt50max` carries the `ini()` typical value and the exponential IIV `etalt50max`; covariate effects are `e_<cov>_t50max`.
- **Source aliases:**
  - `DPT50`, `TV_DPT50` -- Ramesh 2025 Table 2A (age at half of the maximum fractional eGFR decrease).
  - `T50`, `$THETA(3)` -- Harun 2019 Table E3 (age at which 50% of the maximum FEV1% predicted change occurs).
- **Example models:** `Harun_2019_cysticFibrosis.R` (FEV1% predicted versus age in children with cystic fibrosis, `t50max` = 8.38 years), `Ramesh_2025_adtkd_umod_egfr.R` (39.76 years), `Ramesh_2025_adtkd_muc1_egfr.R`.
- **Notes:** Use for a disease-progression trajectory whose magnitude parameter is a fraction or an absolute span of the baseline measure. Distinct from the `age50_<param>` family, which is the hill = 1 half-point of a fractional age effect ON A PARAMETER (`kel`, `cl`), and from `cl_t50` / `ec50_t50`, which are half-times of a time-varying clearance or EC50. The name was first used in `Harun_2019_cysticFibrosis.R` and registered with the Ramesh 2025 extraction.

### agonist_kd_ratio (**canonical endogenous-agonist concentration relative to its own receptor Kd**)
- **Type:** paper-named-param
- **Role:** Unitless ratio of an endogenous agonist's (unknown) concentration to its dissociation constant for its own receptor, `[agonist] / Kd_agonist`, used to set baseline receptor occupancy in a competitive endogenous-agonist-versus-drug binding model. The two quantities are not separately identifiable from clinical data, so papers combine them into this single parameter and fix it, which fixes the baseline occupancy at `frac0 = agonist_kd_ratio / (1 + agonist_kd_ratio)`. Ligand-agnostic by design.
- **Source aliases:**
  - `GnRH` -- Snelder 2019 Methods 2.5 and Equation 1 ("Model parameter GnRH represents the ratio between the unknown GnRH concentration and its dissociation constant for the GnRH receptor ... arbitrarily fixed to 1 implying 50% activity of the GnRH receptors at baseline").
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `fixed(1)`, giving `frac0` = 0.5).
- **Notes:** Ratified by the maintainers 2026-09-02 alongside the Snelder 2019 leuprorelin extraction. Named for the concept rather than the ligand (`gnrh_kd_ratio` was the rejected alternative) so it generalises to any competitive endogenous-agonist receptor model -- Romero 2012 triptorelin and Gries 1999 hCG, both cited by Snelder 2019, share the construct. Distinct from `kd`, which is the dissociation constant itself and has concentration units, and from the occupancy-fraction names `RL_op` / `RL_antag`, which are ODE states rather than a fixed ratio. Whenever this parameter is fixed rather than estimated, every potency parameter estimated alongside it is conditional on the assumed value; say so in the model description and vignette Errata.

### lcpa, cpa (**canonical constant antiandrogen suppression factor on endogenous agonist activity**)
- **Type:** paper-named-param
- **Role:** Unitless, strictly positive suppression factor by which a co-administered antiandrogen divides the endogenous-agonist activity ratio: `agonist_kd_ratio / (1 + cpa * CONMED_CYPROTERONE)`. The fractional reduction in endogenous agonist activity is therefore `cpa / (1 + cpa)`. Carries no driver concentration -- it is a constant while the co-medication effect is in force, gated on and off by a time-varying `CONMED_*` covariate column rather than by a PK profile. The log-transformed `lcpa` carries the `ini()` typical value and any exponential IIV.
- **Source aliases:**
  - `CPA`, `CPA0` -- Snelder 2019 Table 3 and Supplement 4 control stream (`AGNN = AGN / (1 + CPA)`).
- **Example models:** `Snelder_2019_leuprorelin.R` (founding example; `CPA` = 4.13, RSE 17.1%, giving the paper's reported 80.5% reduction in endogenous GnRH activity and a consequent 67.3% reduction in typical testosterone; `omega^2` = 1.15 with covariances to every other testosterone-model eta).
- **Notes:** Registered 2026-09-02 alongside the Snelder 2019 leuprorelin extraction. Encoded as a structural parameter rather than through the `e_<cov>_<param>` covariate-effect grammar because the source reports it in the fixed-effects parameter table with its own IIV and a full covariance row set against the other mechanistic etas, and the covariate-effect grammar has no slot for a random effect. Closest registered sibling is `iplac`, likewise a driver-free constant fractional modifier of a rate; the difference is that `iplac` is bounded in [0, 1] and subtracts, whereas `cpa` is an unbounded positive divisor. Distinct from `imax`, which is the maximum of a driver-dependent sigmoid inhibition. A future antiandrogen or flare-prophylaxis model that reports a *dose*- or *concentration*-dependent effect should not reuse this name.

### led50 (**canonical log-transformed half-maximal DOSE**)
- **Type:** paper-named-param
- **Role:** Log-transformed administered DOSE producing a half-maximal response, i.e. the dose-axis sibling of `lec50`. Carries the units of the administered dose (mg, ug, umol/kg, ...), NOT concentration units. The founding use is a saturable relative bioavailability of the standard-saturation (`Emax`) form `frel = ed50 / (dose + ed50)`, which equals 1 as the dose approaches 0 and 0.5 at `dose = ed50`. Inside `model()` the bare name is `ed50`.
- **Source aliases:**
  - `D50` -- Kastrissios 2006 notation ("the dose at which `Frel` is half maximal"; Table IV row "D50 for F, mg" = 221 mg).
- **Example models:** `Kastrissios_2006_apricoxib.R` (founding example; `led50 <- log(221)` with `frel <- exp(e_evening_fdepot * evening) * ed50 / (podo(depot) + ed50)` applied via `f(depot)`, reproducing the paper's abstract claim of a "50% reduction at 221 mg").
- **Notes:** Ratified by the maintainers 2026-08-26 alongside the Kastrissios 2006 apricoxib (CS-706) extraction. Deliberately axis-agnostic in the same way `lki50` is: the name records only that the sigmoid's x-axis is the administered DOSE, so a future dose-response PD model whose half-maximal point is a dose rather than a plasma concentration can reuse it. Distinct from `lec50` / `lic50`, which are half-maximal CONCENTRATIONS -- reusing `lec50` for a dose would make the model's units incoherent and mislead a reader into treating the value as a plasma concentration. Distinct also from the covariate-effect family `e_<cov>_<param>`: `ed50` is a structural constant of the bioavailability (or dose-response) model, not a slope on a covariate. Not every dose-dependent-`F` model needs it -- `Wada_2023_sparsentan.R` and `Comisar_2025_rimegepant.R` both use power forms on the `DOSE` covariate and `Maleki_2024_brepocitinib.R` uses a `DOSE_HIGH` step; reach for `led50` only when the source reports a genuine half-maximal dose constant. A downstream user must read the dose units off `label()`, since they are model-specific by construction.

### ed50 (**canonical bare half-maximal DOSE**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `led50`; the half-maximal-response administered dose on the linear scale, for use inside `model()`.
- **Source aliases:**
  - `D50` -- Kastrissios 2006 notation.
- **Example models:** `Kastrissios_2006_apricoxib.R`, `Goryanin_2026_semaglutide_aging_qsp.R` (`EC50` 2.0 mg in the saturating exposure `D / (1 + D / ed50)`).

### ledk50 (**canonical log-transformed K-PD dose rate giving half-maximal effect**)
- **Type:** paper-named-param
- **Role:** Log-transformed dose RATE (amount / time) leaving the K-PD virtual compartment `depot_kpd` that produces half the maximal effect, i.e. the K-PD sibling of `lec50`: with `dr = kel * depot_kpd`, the effect is `emax * dr / (edk50 + dr)`. Carries amount-per-time units (mg/h, mg/week, ng/month), NOT concentration units. Inside `model()` the bare name is `edk50`.
- **Source aliases:**
  - `EDK50` -- the standard K-PD notation (Jacqmin et al. 2007); Carreno 2025 Table 2, Shoji 2017 Table 2.
  - `lekd50` -- letter-transposed spelling of the same quantity carried by `Mori_2018_zoledronicAcid.R` and `Wang_2023_zoledronicAcid_mbma.R`.
- **Example models:** `Carreno_2025_linerixibat.R` (founding example; `ledk50 <- log(3.03)` mg/h, the linerixibat dose rate giving half-maximal stimulation of C4 synthesis), `Shoji_2017_fosdagrocorat_oc.R`, `Shoji_2017_fosdagrocorat_p1np.R` (mg/week).
- **Notes:** Use with `lkel` and the `depot_kpd` compartment, which define `dr`. Distinct from `led50`, a half-maximal administered DOSE (amount), and from `lec50`, a half-maximal concentration; a K-PD model has no measured concentration, so reusing `lec50` would misstate the units. A downstream user must read the rate units off `label()`, since the time base depends on the model.

### edk50 (**canonical bare K-PD dose rate giving half-maximal effect**)
- **Type:** paper-named-param
- **Role:** Bare counterpart of `ledk50`; the half-maximal K-PD dose rate on the linear scale, for use inside `model()`.
- **Source aliases:**
  - `EDK50` -- standard K-PD notation.
- **Example models:** `Carreno_2025_linerixibat.R`, `Shoji_2017_fosdagrocorat_oc.R`, `Shoji_2017_fosdagrocorat_p1np.R`.


### la50, a50 (**canonical log-transformed K-PD compartment AMOUNT giving half-maximal effect**)
- **Type:** paper-named-param
- **Role:** Log-transformed AMOUNT of drug (or of a drug-elicited signal) in a K-PD virtual or transit compartment that produces half the maximal effect, i.e. the amount-axis sibling of `lec50` (concentration), `ledk50` (dose rate) and `led50` (administered dose): with `A` the amount in the compartment, the effect is `emax * A / (a50 + A)`. Carries the units of the dose (mg, MU, ...). Inside `model()` the bare name is `a50`.
- **Source aliases:**
  - `TR50`, `A50` -- Irurzun-Arana 2020 Eq. 15 and Table 3 ("TR50 (U x 10^6)"); Figure 2 caption ("A50, amount of drug producing 50% of the maximum elimination").
- **Example models:** `IrurzunArana_2020_interferon_alfa_2b_ldh_os.R` (founding example; `la50 <- fixed(log(23.7))` MU, the interferon alfa-2b amount in the K-PD transit compartment giving half the maximal tumour-activity kill rate), `IrurzunArana_2020_interferon_alfa_2b_mia.R`, `IrurzunArana_2020_interferon_alfa_2b_s100b.R`.
- **Notes:** A K-PD model has no volume, so the half-maximal point is an amount, not a concentration; reusing `lec50` would misstate its units. Distinct from `lvba50`, the central amount at half the maximal saturable-binding volume reduction. A downstream user must read the amount units off `label()`.

### lkkill, kkill (**canonical log-transformed maximal drug-induced kill rate of a tumour or cell state**)
- **Type:** paper-named-param
- **Role:** Log-transformed maximal first-order rate constant (1/time) at which a drug kills a tumour, tumour-activity or target-cell state, scaled by a dimensionless drug-effect function: `d/dt(tumor) <- p * tumor - kkill * E(drug) * tumor` with `E` in [0, 1] (Emax, linear or K-PD). Inside `model()` the bare name is `kkill`; drug-suffixed forms `lkkill_<drug>` name the kill rate of each agent in a combination.
- **Source aliases:**
  - `kkill_max` -- Irurzun-Arana 2020 Eq. 15 and Table 3.
  - `KD` -- Tan 2025 Table 4 ('Decay rate KD (day-1)').
- **Example models:** `IrurzunArana_2020_interferon_alfa_2b_ldh_os.R`, `IrurzunArana_2020_interferon_alfa_2b_mia.R`, `IrurzunArana_2020_interferon_alfa_2b_s100b.R` (Emax kill of a latent tumour activity by the K-PD interferon signal), `Tan_2025_pazopanib_tumor_mrcc.R`, `Tan_2025_pazopanib_tumor_sts.R`, `Tsai_2022_cart_pleural_tumor_mouse.R`, `Chigutsa_2026_abemaciclib.R`.
- **Notes:** Distinct from `lemax`, a maximal increment of a generic drug effect, and from the tumour-growth rate `lp` / `lkgrow`. `Ojara_2023_paclitaxel_tgi.R` uses the same name for a second-order constant multiplied by an exposure (units 1/(umol*h/L)/h); in that use the exposure units must be in the `label()`.

### lhaz_base, haz_base (**canonical log-transformed baseline hazard of a time-to-event model**)
- **Type:** paper-named-param
- **Role:** Log-transformed baseline hazard (1/time) of a parametric time-to-event sub-model: the hazard at the reference covariates and in the absence of drug, multiplied by `exp(...)` predictor terms. For a constant (exponential) baseline it is the whole time dependence; Weibull or Gompertz shapes add their own shape parameter. Inside `model()` the bare name is `haz_base`. An event suffix (`lhaz_base_os`, `lhaz_base_pfs`, `lhaz_base_hold`) names which event the hazard belongs to, and a period suffix (`lhaz_base_p1`) names one piece of a piecewise-constant baseline.
- **Source aliases:**
  - `lambda`, `lambda0`, `BaseHazard`, `theta_base` -- e.g. Irurzun-Arana 2020 Eq. 17 and Table 3 (OS 'lambda'); Jones 2019 Table 2 'BaseHazard'.
- **Example models:** `Jones_2019_olaratumab_os_cmin1.R`, `Jones_2019_olaratumab_pfs_cavg.R`, `Hong_2026_datopotamab_os.R`, `Hong_2026_datopotamab_pfs.R`, `Sheng_2026_sugemalimab_os.R`, `Sheng_2026_sugemalimab_pfs_bicr.R` (piecewise `lhaz_base_p1`, `_p2`), `Lacy_2018_cabozantinib_dose_modification.R` (`lhaz_base_hold`), `Wang_2022_aripiprazole_relapse.R`, `IrurzunArana_2020_interferon_alfa_2b_ldh_os.R` (`lhaz_base_os`, constant OS hazard multiplied by `exp(beta * relative change in LDH)`).
- **Notes:** Preferred over `llambda0_<event>`, because `llambda0` already has a non-hazard meaning in shipped models. The cumulative hazard it feeds is the `cumhaz` state.

### lkadair1, kadair1, lkadair2, kadair2 (**canonical constants of the Adair biphasic effect function**)
- **Type:** paper-named-param
- **Role:** The two denominator constants of an Adair biphasic (bell-shaped) drug-effect function, `Sd = Smax * C / (kadair1 + C + kadair2 * C^2)`. `kadair1` is the LINEAR denominator constant and carries concentration units; `kadair2` is the QUADRATIC self-inhibition constant and carries RECIPROCAL concentration units, and it is the term that creates the descending limb, so the effect peaks at `C = sqrt(kadair1 / kadair2)`. Both are strictly positive and are log-transformed in `ini()` as `lkadair1` / `lkadair2`, bare inside `model()`. `Smax` uses the existing `lsmax` / `smax` naming. Use this family for any biphasic concentration-response of Adair or substrate-inhibition shape, not only for the glucose-insulin case.
- **Source aliases:**
  - `k1` / `k2` -- Gao 2012 eq. 7 and Table 4 ("First receptor binding constant", "Second receptor binding constant").
- **Example models:** `Gao_2012_exenatide_glucose_insulin_rat.R` (`k1 = 0.826 nM`, `k2 = 0.0153 1/nM`; exendin-4's insulinotropic effect rises to a maximum near 7.4 nM and falls at higher concentrations, matching the bell-shaped in vitro and in vivo dose-response the paper cites; founding example).
- **Notes:** Ratified 2026-09-02 (PMC3336795). The `adair` infix is load-bearing and deliberately NOT the paper's bare `k1` / `k2`: this register already carries `k1` and `k2` as the ASSOCIATION and DISSOCIATION rate constants of reversible binding, which are 1/(conc*time) and 1/time, so reusing them here would give one name two dimensionalities -- and the numbered pair would additionally be read as the `k12` / `k21` micro-constants. The two constants are numbered rather than role-named (`kadair` / `kadair_inh` was the rejected alternative) to keep the direct visual mapping onto the paper's printed `k1` / `k2`; the role is recorded in the `label()`. Reusing `km` for `kadair1` was also considered and declined because `km` denotes a true Michaelis constant of a saturable process, whereas `kadair1` is a denominator coefficient of a stimulation factor. Note that the paper's own mechanistic reading of the two constants (Discussion: a 1:1 complex that may dissociate or bind a second drug molecule) is an interpretation of an empirical fit, not a separately identified binding model -- the TMDD `kon` / `koff` of the same paper are the real binding constants.

### lsstim_<driver>_<target>, sstim_<driver>_<target> (**canonical linear inter-pool stimulation factor**)
- **Type:** paper-named-param
- **Role:** Linear stimulation slope of one turnover pool on another pool's turnover, entering as `(1 + sstim_<driver>_<target> * (<driver> - <driver_baseline>))`. Units are the reciprocal of the DRIVER's concentration units, so two members of the same feedback loop routinely carry different scales. `<driver>` and `<target>` are the canonical compartment / analyte stems from `compartment-names.md`, named in that order, so the direction of the effect is readable without consulting the source. Log-transformed in `ini()` as `lsstim_<driver>_<target>`, bare inside `model()`. Pairs naturally with the `lkin_<analyte>` / `lkout_<analyte>` turnover family.
- **Source aliases:**
  - `SGlu` / `SIns` -- Gao 2012 eqs. 5-6 and Table 4 ("Stimulation factor of glucose on insulin secretion", "Stimulation factor of insulin on glucose disposal").
- **Example models:** `Gao_2012_exenatide_glucose_insulin_rat.R` (`sstim_glucose_insulin = 0.0684 1/mM`, `sstim_insulin_glucose = 0.157 1/nM`; founding example), `Bihorel_2017_LY2510924.R` (`sstim_signal_mob = 5.63`, unitless, the amplitude with which the empirical latent `signal` state stimulates CD34+ cell mobilisation from the precursor pool to blood), `Swierczek_2023_dexamethasone.R` (`sstim_il6_crp = 19.2 mL/pg`, IL-6 stimulating CRP production as `kin_crp * (1 + sstim_il6_crp * il6)`; the source applies the factor to the ABSOLUTE IL-6 concentration, so the driver baseline in the registered form is 0 even though IL-6 sits at a non-zero steady state).
- **Notes:** Ratified 2026-09-02 (PMC3336795). Extended 2026-09-21 (PMC5613202) to cover a LATENT empirical driver as well as a measured biomarker: in `Bihorel_2017_LY2510924.R` the driver is the dimensionless `signal` state built up by `lksig`, whose baseline is exactly 0, so the registered form `(1 + sstim * (driver - driver_baseline))` reduces to `(1 + sstim_signal_mob * signal)` and the algebra is unchanged. Two consequences of that extension are worth stating. First, the factor is UNITLESS whenever the driver is a dimensionless `[0, 1]` signal, which breaks the "units are the reciprocal of the driver's units" rule of thumb above. Second, the `<target>` token in that member is a flux (`mob`, the pool-to-blood mobilisation rate) rather than a compartment stem, because the stimulation acts on a transfer rate rather than on a pool's own turnover; prefer a compartment stem when one applies. The paper's own short names `sglu` / `sins` were declined because they do not say which pool is driver and which is target -- fatal in a feedback loop where both pools are simultaneously both. `lslope_<target>` was declined for the same ambiguity and because it would overload `slope`, which in this register denotes a concentration-response LINE (`lslope0` / `lslope_inf` in `Liesenfeld_2006_dabigatran_ECT.R`) or an assay cross-calibration slope (`cal_slope_<assay>`), neither of which is an indirect-response coefficient. Do NOT use this family for a drug's effect on a pool: a drug-driven stimulation of production or loss is `lsmax` / `lemax` with its own potency term. This family is specifically for a BIOMARKER driving another biomarker's turnover. When the driver's elevation is rectified at zero (the effect switching off below baseline), that gating belongs in `model()` as a `(delta > 0)` factor, not in a second parameter.

### kon_placebo, koff_placebo (**canonical placebo kinetic-system onset and offset rate constants**)
- **Type:** paper-named-param
- **Role:** The two first-order rate constants (1 / time) of a hypothetical placebo "kinetic" system: `kon_placebo` moves a dimensionless dummy dose out of `depot_placebo` into `central_placebo`, and `koff_placebo` removes it from `central_placebo` (see the `depot_placebo` / `central_placebo` pair in `compartment-names.md`). Together they set the time-course -- onset, peak and washout -- of the placebo term of the effect model, whose magnitude is set separately by `slope_placebo`. Strictly positive, so `ini()` normally carries the log-transformed `lkon_placebo` / `lkoff_placebo` form; use it whenever the source reports the IIV as a percent CV.
- **Source aliases:**
  - `k_on`, `KON` -- "rate constant for onset of placebo response" (Ravva 2015 Supplementary Table S1).
  - `k_off`, `KOFF` -- "rate constant for offset of placebo response" (Ravva 2015 Supplementary Table S1).
- **Example models:** `Ravva_2015_varenicline.R` (`lkon_placebo = fixed(log(0.0112))`, `lkoff_placebo = fixed(log(0.130))`, both fixed from a placebo-data-only fit before the combined drug fit).
- **Notes:** Ratified 2026-09-03 alongside the Ravva 2015 varenicline craving extraction (PMC4832970; ratified by the maintainers), spelled with the full `placebo` token to match `fpg_placebo` / `hba1c_placebo` / `skit_pla`; no `_pbo` suffix exists in these registers. The `_placebo` qualifier is what keeps these clear of the register's deliberate refusal to canonicalise a bare `kon` (see "Why `kon` is NOT canonicalised" below) -- these two carry exactly one dimensionality, 1 / time, because the driven quantity is a dimensionless dummy amount. Distinct from `k1` / `k2`, which are the association and dissociation rate constants of a real reversible binding reaction and whose association member is second-order. Distinct from `lkplacebo` in `Johnston_2019_empagliflozin.R` and `kpbo` in `Nguyen_2025_valbenazine_tmc.R`, which are single onset-rate constants of an *algebraic* asymptotic-exponential placebo term with no kinetic states behind them; use `kon_placebo` / `koff_placebo` only when the paper actually builds the two-state dummy-dose system, because only then does the rise-and-fall shape exist.

### slope_placebo, slope_drug (**canonical linear placebo and drug effect slopes**)
- **Type:** paper-named-param
- **Role:** The two coefficients of an additive linear effect model in which the response decomposes as baseline plus placebo plus drug, `E = e0 + slope_placebo * <placebo driver> + slope_drug * <drug concentration>`. `slope_drug` multiplies a real drug concentration, so its units are effect per concentration unit; `slope_placebo` multiplies the placebo kinetic-system driver `central_placebo`, so its units are effect per unit dummy amount and are only interpretable together with the unit-dose convention of that system. Both are kept on the bare, untransformed scale: published values are typically negative (an improvement), which forbids a log transform, and the accompanying IIV is additive.
- **Source aliases:**
  - `PSLP`, "placebo response parameter" -- Ravva 2015 Supplementary Table S1.
  - `DSLP`, "drug response parameter" -- Ravva 2015 Supplementary Table S1.
- **Example models:** `Ravva_2015_varenicline.R` (`slope_placebo = -3.32` and `slope_drug = -0.192`, both on the logit scale of a 0-100 craving score, each with an additive eta), `Hartmann_2026_nintedanib_fvcpp.R` (`slope_placebo = -4.74` percent predicted per year) and `Hartmann_2026_nintedanib_fvcz.R` (`slope_placebo = -0.308` Z-score per year), which use `slope_placebo` WITHOUT a `slope_drug` partner: the drug arm of those two models is a saturable `emax * CTROUGH / (ec50 + CTROUGH)` term rather than a second linear slope. That is the intended reading of the pair rule -- the qualified name is used because a distinct drug-effect term exists and the two must be told apart, not because the drug term is also linear. Both are disease-progression slopes acting on the *derivative* of the endpoint (`d/dt(fvcpp) <- slope_i + dreff`), so the units are endpoint per year and the accompanying eta is additive, exactly as the Notes below predict for a slope whose typical value is negative and small relative to its between-subject SD (-2.46 against 5.55 percent predicted per year, so an individual pediatric slope may take either sign). `vanEsdonk_2018_pregabalin_coldpressor.R` carries the pair in a THIRD shape, on a turnover model rather than an additive one: `slope_placebo = -0.07` s/h drifts the TARGET level of the cold pressor pain-tolerance threshold (`kin = kout * (rbase + slope_placebo * t) * (1 + slope_drug * Cc)`), and `slope_drug = 0.135` 1/(mg/L) is a linear FRACTIONAL stimulation of `kin` rather than an additive increment on the response. The units are the discriminator and are worth checking before assuming the additive form: a `slope_drug` whose units are reciprocal-concentration makes `slope_drug * C` dimensionless, so it must multiply, whereas one carrying endpoint-per-concentration adds. Both readings are in scope for this name -- what it denotes is a LINEAR drug-effect slope, not a particular placement.
- **Notes:** Ratified 2026-09-03 alongside the Ravva 2015 varenicline craving extraction (PMC4832970; the maintainers chose `slope_drug`, with its partner spelled `slope_placebo` to match the full-token placebo convention). The two are registered as a pair because the naming only makes sense as a pair -- a model with a single linear drug slope and no placebo arm should use the plain canonical `slope`. An additive eta is load-bearing rather than incidental when the typical slope is negative but small relative to its IIV: it lets a subject's individual slope take either sign, which is what per-subject IPRED panels of such papers show. When a paper fits several parallel linear models of different endpoints, suffix by endpoint (`slope_drug_<endpoint>`) the same way multi-output residual SDs are suffixed.

### logit_placebo (**canonical logit-scale placebo intercept or shift**)
- **Type:** paper-named-param
- **Role:** The placebo (vehicle) term of a logistic or cumulative-logit model on the bare logit scale: either the logit of the event probability on placebo (the intercept of a binary adverse-event model) or the shift of the cumulative logits that placebo produces at its onset. A negative value lowers the probability of the event or of the higher grades. Bare, untransformed, because it may take either sign. Its time-varying partner in a linear placebo model is `slope_placebo`.
- **Source aliases:**
  - `Vb`, 'Vehicle linear shift' -- Fidler 2018 Table 5 (shift of logit P(itching score >= s) at the instillation time).
  - 'Placebo' row of the adverse-event incidence tables -- Lalovic 2020 Table 4, converted with `qlogis()`.
- **Example models:** `Fidler_2018_olopatadine.R` (`logit_placebo = -4.98`, scaled by `(OCULAR_ITCH_BL / 2.8)^2.16` and drifting at `slope_placebo = 0.06` per hour after the vehicle drop), `Lalovic_2020_lemborexant_somnolence.R`, `Lalovic_2020_lemborexant_headache.R` and the other `Lalovic_2020_lemborexant_*` adverse-event models (placebo-arm intercept of a logistic incidence model).
- **Notes:** Ratified 2026-11-25 alongside the Fidler 2018 olopatadine extraction (PMC6061088), adopting the name the Lalovic 2020 models already used. Spelled with the full `placebo` token as `slope_placebo` and `kon_placebo` are. Its covariate effects follow the `e_<cov>_logit_placebo` pattern.

### slope_dose<N>mg (**canonical linear disease-progression slope at a fixed dose level**)
- **Type:** paper-named-param
- **Role:** The annual (or per-time-unit) rate of change of a disease-progression endpoint for patients on a fixed dose level `<N>` mg, estimated as its own parameter alongside `slope_placebo` rather than as a concentration-driven or offset term. Selected by a dose covariate (for example `DOSE_NINTEDANIB_MG`). Bare, untransformed scale; typically negative for a declining endpoint.
- **Source aliases:** `beta 50`, `beta 100`, `beta 150` -- Tang 2020 Supplementary Table S1 ('Slope for nintedanib 50 mg bid', ...).
- **Example models:** `Tang_2020_nintedanib_fvc.R` (`slope_dose50mg` -0.191, `slope_dose100mg` -0.114, `slope_dose150mg` -0.109 L/year), `Tang_2020_nintedanib_fvcpp.R` (-5.43, -3.54, -3.19 % predicted/year).
- **Notes:** Ratified 2026-12-07 with the Tang 2020 extraction. The `mg` unit token is part of the name to keep `slope_dose50` from reading as a half-maximal-dose (`_d50` / `dose50`) parameter. Keeps the printed absolute slopes as parameters; do not re-express them as offsets from placebo. An additive eta on the slope shared by all arms is named after `slope_placebo` (`etaslope_placebo`).

### lc0, c0 (**canonical log-transformed and bare baseline plasma concentration of the modelled analyte**)
- **Type:** paper-named-param
- **Role:** Baseline (time-zero, pre-first-dose) plasma concentration of the analyte the model predicts, carried in the model's own `units$concentration`. `lc0` is the log-transformed primary form in `ini()`; inside `model()` the bare name is `c0`. Distinct from `lrbase`, which is the baseline level of a PD / turnover / endogenous *state* in the units of that state and is explicitly not a concentration. Two applications are in use and the choice between them is a structural statement the model file must make explicit in a comment:
  - **Additive offset on the prediction** (`Cc <- central / vc + c0`) when the baseline is a genuinely endogenous pool that is continuously replenished and therefore does not wash out. Example: `Qi_2014_sapropterin.R` (endogenous BH4, `C0 = 16.6 ug/L`).
  - **Initial condition on the central compartment** (`central(0) <- c0 * vc`, with a unit-conversion factor when the concentration and amount units differ) when the baseline is residual drug from prior exposure and must decay with the model's own disposition. Example: `Hard_2017_aripiprazole_lauroxil.R` (`ARI(0) = 0.915 ng/mL`, carrying quantifiable pre-dose aripiprazole from pre-randomization oral tolerability doses).
- **Source aliases:**
  - `C0` -- Qi 2014 Table 3 theta5, Muntau 2017 Table 3.
  - `ARI(0)`, `<ANALYTE>(0)` -- NONMEM `A_0(<cmt>)` initial-amount notation, used by Hard 2017 (CNS Drugs ESM Supplemental Table 7) and its predecessor Hard 2017 (J Clin Psychopharmacol Supplemental Table 2). Both tables report the value in ng/mL even though their abbreviation lists gloss it as an "amount", so read the units column, not the gloss.
- **Example models:** `Qi_2014_sapropterin.R`, `Muntau_2017_sapropterin.R` (additive-offset form), `Hard_2017_aripiprazole_lauroxil.R` (initial-condition form), `Sun_2025_hydroxysafflorYellowA_calycosin_rat.R` (initial-condition form with no dose input: `central(0) <- c0` and `central_calycosin(0) <- c0_calycosin` are the fitted post-injection initial concentrations `C10`, `C20` of a model whose states are concentrations, so the injected dose is carried entirely by `c0`). `Skip_2014_cadmium.R` and `Skip_2014_nickel.R` (initial-condition form, `central(0) <- c0`, for a state that is a whole-body metal concentration; `c0` is the measured pre-exposure concentration CI0, held `fixed()`). `vanEsdonk_2020_bim23b065_gh.R` uses `lc0_growth_hormone` for the extra serum growth hormone above the basal level at the start of a single-ascending-dose record (`growth_hormone(0) <- rbase + c0`; NONMEM `A_0(8) = BASELINE + initA`, 0.0544 ng/mL).
- **Notes:** Documented 2026-09-16 alongside the Hard 2017 aripiprazole lauroxil extraction; `lc0` / `c0` was already in consistent use in the two sapropterin models without a register entry. May carry IIV as `etalc0` and may be `fixed()` when the source holds it constant. A very large IIV is common and is not a transcription error -- the quantity is a nuisance term mopping up a handful of quantifiable pre-dose samples, so the log-normal it is fitted with has a long tail (Hard 2017 reports a CV of 1898%). Do not use this name for the `c0` of a QSP cytokine baseline that is a state rather than a plasma concentration of the dosed analyte; those models (`Anbari_2023_atezolizumab_cibisatamab_qsp.R` and siblings) carry a paper-specific `c0` documented in their own files.

### lhaz_base, haz_base (**canonical log-transformed baseline hazard of a time-to-event model**)
- **Type:** paper-named-param
- **Role:** Log of the baseline hazard (1 / time) of a parametric time-to-event model: the hazard at the reference covariates with no drug effect, which the drug and covariate terms multiply. It is the time-constant hazard of an exponential model, which drug and covariate factors multiply (`haz_base <- exp(lhaz_base)`; `hazard <- haz_base * (1 + e_ecog_ge1_haz * ECOG_GE1) * ... * hr_drug`, `Jones_2019_olaratumab_os_cavg.R`) and the hazard at time zero of a Gompertz model (`Hong_2026_datopotamab_os.R`). Inside `model()` the bare name is `haz_base`. A Weibull scale parameter is `llam_haz`, not this.
- **Source aliases:**
  - `BaseHazard`, `BHZ`, `h0`, `lambda0`, `BL` -- source notation for a constant baseline hazard.
  - `theta_base` -- a baseline hazard printed on the log scale (`Lacy_2018_cabozantinib_dose_modification.R`, `Wang_2022_aripiprazole_relapse.R`, whose `ini()` value is the printed log value).
- **Example models:** `Jones_2019_olaratumab_os_cavg.R` (founding example of the family; 0.00203 1/day), `Jones_2019_olaratumab_os_cmin1.R`, `Jones_2019_olaratumab_pfs_cavg.R`, `Jones_2019_olaratumab_pfs_cmin1.R`, `Garcia_2025_garadacimab_hae_attack.R`, `Hong_2026_datopotamab_os.R`, `Hong_2026_datopotamab_pfs.R`, `Netterberg_2019_atezolizumab_il18_tgi.R`, `Sheng_2026_sugemalimab_os.R`, `Tarning_2014b_piperaquine.R`, `Wallender_2021_piperaquine_malaria.R`, `Wang_2022_aripiprazole_relapse.R`, `Lacy_2018_cabozantinib_dose_modification.R`, `Lin_2020_glasdegib_decitabine.R`, `Lin_2020_glasdegib_exposure.R`, `Lin_2020_glasdegib_treatment.R`, `Ojara_2023_paclitaxel_tgi.R` (dropout), `DAgate_2021_bph_aurs_mbma.R`, `Tan_2025_pazopanib_livertox.R` (Gompertz), `Chigutsa_2026_abemaciclib.R` (`lhaz_base_measurable` / `lhaz_base_nonmeasurable`).
- **Notes:** Registered 2026-12-09, recording a name already in use in 15 models; the seven Lin, Ojara, D'Agate, Tan and Chigutsa models used `llam_haz` for this quantity and were renamed 2026-12-11 (maintainers' ruling 2026-12-10). A model with more than one event type suffixes the event (`lhaz_base_os`, `lhaz_base_pfs`, `lhaz_base_dropout`); a model with one event keeps the bare name. A baseline hazard estimated once per subgroup takes a registered stratum level, symmetrically (`lhaz_base_measurable` / `lhaz_base_nonmeasurable`). Two other suffixes are in use: a hazard that depends on the subject's state (`lhaz_base_hold` for the dose-hold state, `Lacy_2018_cabozantinib_dose_modification.R`) and a piecewise-constant hazard over consecutive time windows (`lhaz_base_p1`, `lhaz_base_p2`, `lhaz_base_p3`, `Sheng_2026_sugemalimab_pfs_bicr.R`, `Sheng_2026_sugemalimab_pfs_inv.R`). Not `llambda0_`, which `Fan_2026` uses for a zero-order thymic output.

### llam_haz (**canonical log-transformed Weibull scale of a time-to-event hazard, as a rate**)
- **Type:** paper-named-param
- **Role:** Log of the scale `lambda` (1 / time) of a Weibull hazard written in the rate form, `hazard <- lam_haz * alfa_haz * (lam_haz * t)^(alfa_haz - 1)`, with cumulative hazard `(lam_haz * t)^alfa_haz`. Inside `model()` the bare name is `lam_haz` (or `lam`), paired with the Weibull shape (`alfa_haz`, `gam`). When the source prints the scale as a characteristic time `Te`, the rate form carries `lambda = 1 / Te` and `model()` rebuilds `te` where covariates act on it (`Ramesh_2025_adtkd_muc1_kf.R`).
- **Source aliases:**
  - `lambda`, `LAMBDA`, `lambda_OS`, `Scale` -- Weibull scale notation.
  - `1/Te` -- the reciprocal of a printed Weibull characteristic time, when the model is written in the rate form (`Ramesh_2025_adtkd_muc1_kf.R`). A model that keeps the printed `Te` in the form `(k / Te) * (t / Te)^(k - 1)` uses `lte_haz`.
- **Example models:** `Zecchin_2016_survival.R`, `Hansson_2013_sunitinib_os.R`, `Hansson_2013_sunitinib_svegfr3_os.R`, `Krishnan_2021_docetaxel_os.R`, `Ojara_2023_paclitaxel_os.R`, `Bukkems_2023_lonoctocogAlfa_bleed.R`, `Wong_2025_efanesoctocog_bleed_adult.R`, `Wong_2025_efanesoctocog_bleed_pediatric.R`, `Panjasawatwong_2020_tbm_mortality.R` (with per-grade `llam_haz_tbm_grade_ii` / `llam_haz_tbm_grade_iii`), `Morales_2023_type1Diabetes.R`, `Ramesh_2025_adtkd_muc1_kf.R`, `Ramesh_2025_adtkd_umod_kf.R`.
- **Notes:** Registered 2026-12-09, recording a name then in use in 24 models. `Kasai_2021_zoledronicAcid_fracture_bmd.R` and `Kasai_2021_zoledronicAcid_fracture_tracp5b.R` use the proportional-hazards form `hazard <- lam_haz * alfa_haz * t^(alfa_haz - 1)`, where the scale has units time^-alfa rather than 1 / time; their labels say so. Not for a constant (exponential) or Gompertz baseline hazard, which is `lhaz_base`, nor for a Weibull characteristic time, which is `lte_haz`; the ten models that used `llam_haz` for those were renamed 2026-12-11 (maintainers' ruling 2026-12-10).

### lte_haz, te_haz (**canonical log-transformed Weibull characteristic time of a time-to-event hazard**)
- **Type:** paper-named-param
- **Role:** Log of the Weibull scale written as a characteristic TIME `Te` (time units), in the form `hazard <- (k_haz / te_haz) * (t / te_haz)^(k_haz - 1)`, with cumulative hazard `(t / te_haz)^k_haz`; `te_haz` is the time by which the cumulative hazard reaches 1 (63.2% of subjects have had the event without covariates or drug). Inside `model()` the bare name is `te_haz`, paired with the Weibull shape (`k_haz` in the Cerou and Desmee models, `alfa_haz` in Baaz 2023).
- **Source aliases:**
  - `Te`, `lambda` (in time units) -- Monolix `Te` and the scale of the `(k / lambda) * (t / lambda)^(k - 1)` form.
- **Example models:** `Cerou_2024_amcenestrant.R` (`Te` = 297.73 day), `Cerou_2024_amcenestrant_ameera12.R` (165 day), `Desmee_2015_PSA_mCRPC.R` (2150 day), `Baaz_2023_panitumumab_folfox_dropout.R` (36 month).
- **Notes:** Registered 2026-12-11, recording a name `Baaz_2023` already used (maintainers' ruling 2026-12-10); the Cerou and Desmee models used `llam_haz` and were renamed. Kept on the source's time scale rather than reparameterised to `llam_haz = -lte_haz`, following the Chan 2021 ruling (a new canonical rather than a reparameterisation). Distinct from `llam_haz`, the same Weibull scale written as a rate (1 / time).

### rpg0_<sub>, rpg1_<sub>, rpg2_<sub>, rpg3_<sub> (**canonical Royston-Parmar restricted-cubic-spline survival coefficients**)
- **Type:** paper-named-param
- **Role:** Coefficients of a Royston-Parmar flexible parametric survival model, which writes the log cumulative hazard as a restricted cubic spline in log time: `log H(t) = rpg0 + rpg1 * log(t) + sum_j rpg<j+1> * v_j(log t)` with `S(t) = exp(-H(t))`. `rpg0` is the intercept (log cumulative hazard), `rpg1` the log-time coefficient, and `rpg2`, `rpg3`, ... multiply the spline basis functions `v_j(x) = (x - k_j)^3_+ - lam_j * (x - kmin)^3_+ - (1 - lam_j) * (x - kmax)^3_+`, `lam_j = (kmax - k_j) / (kmax - kmin)`, built from the knots `rpk*_<sub>`. With no internal knots only `rpg0` and `rpg1` exist and the model is a Weibull. `<sub>` is a short lower-case token naming the sub-model (disease stage, treatment arm); a model with a single survival curve may drop the suffix.
- **Source aliases:**
  - `gamma0`, `gamma1`, `gamma2`, `gamma3` -- Kudryashova 2024 Eqs. 2-6 and Supplementary Table S2a; also the flexsurv `flexsurvspline()` coefficient names.
- **Example models:** `Kudryashova_2024_nsclc_survival_mbma.R` (founding example; twelve NSCLC overall-survival sub-models with 0, 1 or 2 internal knots).
- **Notes:** Ratified by the maintainers 2026-09-11. The `rp` prefix marks the Royston-Parmar family; it is deliberately not a bare `g<n>_` (opaque) or a spline-generic `spl` prefix. Unitless apart from `rpg0`, which is on the log cumulative-hazard scale. Distinct from the Weibull `lambda` / shape parameterisation used by hazard-integrating TTE models (`cumhaz_*` states): a Royston-Parmar model is evaluated in closed form, not by integrating a hazard.

### rpkmin_<sub>, rpk1_<sub>, rpk2_<sub>, rpkmax_<sub> (**canonical Royston-Parmar spline knot positions**)
- **Type:** paper-named-param
- **Role:** Knot positions of the restricted cubic spline in a Royston-Parmar survival model, on the log-time scale (log of the model's time unit). `rpkmin` and `rpkmax` are the boundary knots, beyond which the spline is linear in log time; `rpk1`, `rpk2`, ... are the internal knots, in increasing order. Paired with the `rpg*_<sub>` coefficients of the same `<sub>`.
- **Source aliases:**
  - `k_min`, `k_1`, ..., `k_max` -- Kudryashova 2024 Eqs. 4-6 and Supplementary Table S2a (whose knot list includes both boundary knots).
- **Example models:** `Kudryashova_2024_nsclc_survival_mbma.R` (founding example).
- **Notes:** Ratified by the maintainers 2026-09-11. The `rp` prefix keeps knot names clear of the PK micro-rate-constant namespace, where a bare `k1_` / `k2_` would read as a transfer rate constant. For a Weibull sub-model (no internal knots) the boundary knots do not enter the survival function and need not be carried as parameters.

### util_<stage> (**canonical health-state utility score**)
- **Type:** paper-named-param
- **Role:** Dimensionless quality-of-life utility weight (typically 0-1) attached to a disease stage or health state, which multiplies time spent in that state to convert life-years into quality-adjusted life-years: `QALY = sum_n util_n * integral(frac_n * S_n(t) dt)`. `<stage>` is a short lower-case token naming the state (`stage1`, `stage3b4`).
- **Source aliases:**
  - `u_n`, 'Utility Score' -- Kudryashova 2024 Eq. 11 and Table 1.
- **Example models:** `Kudryashova_2024_nsclc_survival_mbma.R` (founding example; NSCLC stage I 0.87, II 0.87, IIIa 0.77, IIIb/IV 0.57).
- **Notes:** Ratified by the maintainers 2026-09-11 at SPECIFIC scope: it may later consolidate into a broader health-economics family, so do not treat it as a settled general canonical. Named for the multiplier, not for its product; `QALY_<stage>` was rejected because the values are dimensionless weights that multiply life-years to give QALYs.

### gomp_alpha_<bm>, gomp_beta_<bm>, gomp_gamma_<bm> (**canonical SReFT log-Gompertz biomarker shape parameters**)
- **Type:** paper-named-param
- **Role:** Shape parameters of the log-Gompertz curve that SReFT (Statistical Restoration of Fragmented Time course) fits to each biomarker on its log-standardized scale: `Y = gomp_alpha + gomp_beta / gomp_gamma * (exp(gomp_gamma * ftdis * t) - 1)`, with the linear limit `gomp_alpha + gomp_beta * ftdis * t` at `gomp_gamma = 0`. `gomp_alpha` is the level at disease time 0 (log-standardized, unitless), `gomp_beta` the initial slope (1/time) and `gomp_gamma` the curvature rate (1/time; positive accelerates, negative decelerates). `<bm>` is a short lower-case biomarker token (`updrs`, `scopaaut`, `datscan`, `asyn`). Random effects are additive (`etagomp_alpha_<bm>` etc.), declared in `paper_specific_etas` because the parameters are signed and not log-transformed.
- **Source aliases:**
  - `alpha`, `beta`, `gamma` (per biomarker j: `alpha_ij`, `beta_ij`, `gamma_ij`) -- Jin 2024 Methods Equation 1 and Table 2; `a(bm)`, `b(bm)`, `c(bm)` in the authors' Data S1 Fortran PRED.
- **Example models:** `Jin_2024_parkinson_progression.R` (founding example; four Parkinson's disease biomarkers).
- **Notes:** Ratified by the maintainers 2026-11-06. The `gomp_` prefix keeps the bare Greek names clear of `lalpha` / `alpha` (distribution-phase rate constants) and of `beta_<x>` effect names. The same group's SReFT analyses of Alzheimer's disease and COPD use the same three-parameter curve, so later SReFT models reuse this family with their own biomarker tokens.

### ftdis (**canonical SReFT disease-time progression factor**)
- **Type:** paper-named-param
- **Role:** Per-subject multiplier on disease time in a SReFT disease-progression model, `ftdis = 1 + sum_k e_<cov_k>_ftdis * COV_k`, so every biomarker is evaluated at `ftdis * t`. `ftdis < 1` is slower progression through all biomarkers at once (a covariate effect of -0.2 is 20% slower). Derived in `model()` from the covariate-effect parameters `e_<cov>_ftdis`; not itself an `ini()` parameter.
- **Source aliases:**
  - `dT` (`dT,i`, `dT,covariate`) -- Jin 2024 Methods Equation 1 and Table 2 'Effect on progression (dT)'; `covt` in the authors' Data S1 Fortran PRED.
- **Example models:** `Jin_2024_parkinson_progression.R` (founding example; effects of female sex, LRRK2 G2019S and LRRK2 rs76904798).
- **Notes:** Ratified by the maintainers 2026-11-06. Distinct from a disease-time offset: SReFT also aligns each subject on the disease-time axis by an offset that it solves by an inverse-Gompertz average rather than estimating as a random effect, so the library's SReFT models take disease time as the model time and do not carry the offset.

### ltsmax_updrs_part1, ltsmax_updrs_part2, ltsmax_updrs_part3 (**canonical log-transformed logistic carrying capacity of MDS-UPDRS part I, II and III scores**)
- **Type:** paper-named-param
- **Role:** Log-transformed natural-history carrying capacity (logistic saturation plateau `theta`, in score points) for the MDS-UPDRS Part I, Part II, and Part III (OFF) disease-progression states. Inside `model()` the bare names are `tsmax_updrs_part1`, `tsmax_updrs_part2`, and `tsmax_updrs_part3`. Part of the `ltsmax_<state>` carrying-capacity family (ceiling of a logistic growth curve, not limited to tumour volumes).
- **Source aliases:**
  - `theta` ('plateau' / 'saturation threshold') -- Ribba 2024 Eq. 1 and Table 1.
- **Example models:** `Ribba_2024_parkinson_updrs1.R`, `Ribba_2024_parkinson_updrs2.R`, `Ribba_2024_parkinson_updrs3.R`.
- **Notes:** Ratified by the maintainers 2026-12-19. Distinct from `lrmax_<output>`, which denotes the attainable plateau under maximal drug effect rather than an untreated natural-history carrying capacity.

### ltprog (**canonical log-transformed logistic disease-progression scale parameter**)
- **Type:** paper-named-param
- **Role:** Log-transformed progression scale parameter `Tprog` of a logistic disease-progression ODE `d/dt(S) = (log(2) / tprog) * S * (tsmax - S)`, where `tprog = exp(ltprog)` carries units of `score * time` (`points * year` in the founding models). The linearized progression half-time in Ribba 2024 Supplement is `tprog / (rbase + 0.5 * (tsmax - rbase))`.
- **Source aliases:**
  - `Tprog` -- Ribba 2024 Eq. 1 and Table 1.
- **Example models:** `Ribba_2024_parkinson_updrs1.R`, `Ribba_2024_parkinson_updrs2.R`, `Ribba_2024_parkinson_updrs3.R`.
- **Notes:** Ratified by the maintainers 2026-12-19. Distinct from a plain half-life (`lthalf`, `lt50max`), whose units are time alone: `tprog` carries `score * time` so that `log(2) / tprog` has units `1 / (score * time)`.

### dose_levodopa_equivalent_ref (**canonical reference levodopa-equivalent daily dose for normalisation**)
- **Type:** paper-named-param
- **Role:** Fixed reference levodopa-equivalent daily dose (mg/day) dividing `DOSE_LEVODOPA_EQUIVALENT_MGD` to form the dimensionless normalised symptomatic-therapy input `D(t) = DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref`.
- **Source aliases:**
  - 'median LEDD across the population is approximately 200 mg' -- Ribba 2024 Results p. 1229.
- **Example models:** `Ribba_2024_parkinson_updrs1.R`, `Ribba_2024_parkinson_updrs2.R`, `Ribba_2024_parkinson_updrs3.R`.
- **Notes:** Ratified by the maintainers 2026-12-19. Paired with the `DOSE_LEVODOPA_EQUIVALENT_MGD` covariate and the `e_dose_levodopa_equivalent_<output>` symptomatic-effect parameter.

### lv_spinal_cord, v_spinal_cord (**canonical log-transformed spinal-cord compartment volume**)
- **Type:** log-transformed-pk
- **Role:** Volume of the bare whole-tissue `spinal_cord` compartment (volume); the spinal-cord concentration is `spinal_cord / v_spinal_cord`. The bare form `v_spinal_cord` is used inside `model()`.
- **Source aliases:**
  - `Vspinal` -- Chiang 2024 Table III (0.6 mL, fixed to the measured rat spinal-cord volume).
- **Example models:** `Chiang_2024_ondansetron_male_rat.R`, `Chiang_2024_ondansetron_female_rat.R`.
- **Notes:** Ratified by the maintainers 2026-11-10 (PMC11263240). Member of the `lv_<space>` family (`lv_elf`, `lv_kidney`, `lv_brain`); the spinal-cord counterpart of `lv_brain`. Wrap in `fixed()` when the source fixes it from anatomy.

### ivivc_int, ivivc_slope, ivivc_tshift (**canonical IVIVC linear intercept, linear slope and time shift**)
- **Type:** paper-named-param
- **Role:** The three signed or identity-anchored factors of a Levy-type IVIVC time-scaling function, `rvivo(t) = ivivc_int + ivivc_slope * rvitro(tt)`, `tt = ivivc_tshift + ivivc_tscale * t^ivivc_tshape`: `ivivc_int` (`a1`, intercept, fraction released), `ivivc_slope` (`a2`, slope, unitless) and `ivivc_tshift` (`b1`, time shift, in vitro time). Identity values are 0, 1 and 0. Carried untransformed because `a1` and `b1` can be negative (the Gomeni 2019 control stream bounds `B1` in (-5, 5)).
- **Source aliases:**
  - `a1` / `A1`, `a2` / `A2`, `b1` / `B1` -- Gomeni 2019 Eq. 3 / Eq. 10, Table S3 and NONMEM control stream ('intercept', 'slope', 'time-shifting').
  - `AbsScale` (`ivivc_slope`) and `Tshift` (`ivivc_tshift = -Tshift`, because Eq. 5 subtracts it) -- Kushwah 2021 Eq. 5 and Section 3.3.3, Phoenix WinNonlin IVIVC Toolkit notation `Fabs = AbsScale * Diss(Tscale * Tvivo - Tshift)`.
- **Example models:** `Gomeni_2019_methylphenidate_ivivc.R` (founding example; all three `fixed()` at the identity, as in Table S3), `Kushwah_2021_rivaroxaban.R` (`AbsScale = 0.595` applied to the dissolved fraction, `Tshift = 0.188` h; no intercept term).
- **Notes:** Ratified by the maintainers 2026-11-25 with `livivc_tscale` / `livivc_tshape`. Where a control stream applies the linear factors to the UNRELEASED fraction rather than to the released fraction of the printed equation (Gomeni 2019: `FA = A1 + A2*VV` with `VV` the unreleased fraction), follow the code and say so in the model: the two forms agree only at the identity.

### ddi_ka, ddi_k12, ddi_k21, ddi_kel (**canonical linear drug-drug coupling slopes of one drug's rate constants on another drug's amount**)
- **Type:** paper-named-param
- **Role:** Signed slopes (1 / (amount * time)) that make a drug's micro rate constant a linear function of a co-administered drug's AMOUNT in the compartment the process leaves: `ka_X = ka + ddi_ka * depot_Y`, `k12_X = k12 + ddi_k12 * central_Y`, `k21_X = k21 + ddi_k21 * peripheral1_Y`, `kel_X = kel + ddi_kel * central_Y`. Negative values inhibit the process and positive values promote it; with either drug absent the slope multiplies zero and the single-drug model is recovered. The bare name modifies the unsuffixed drug's parameter; `ddi_<param>_<drug>` (e.g. `ddi_kel_captopril`) modifies the parameter of the drug carrying that registered suffix, driven by the unsuffixed drug's amount. Untransformed, because the sign carries the direction of the interaction.
- **Source aliases:**
  - `alpha00'`, `alpha12'`, `alpha21'`, `alpha10'` (effect of Y on X) and `beta00'`, `beta12'`, `beta21'`, `beta10'` (effect of X on Y) -- Huang 2026 equation 1, Table 8 and Supplementary S9 Table.
- **Example models:** `Huang_2026_metoprolol_captopril.R`, `Huang_2026_imeglimin_metformin.R` (founding examples; slopes in 1/(g*h) applied to amounts in g).
- **Notes:** Ratified by the maintainers 2026-11-20 (oasweep_PMC12890151). Distinct from `slope_drug` / `slope_placebo` (PD effect slopes on a concentration), `ka_slope` (time ramp of ka) and concentration-driven inhibition terms such as Hadigol 2026's `theta_slope`. A coupling on another drug's CONCENTRATION, or on a parameter outside the micro-rate set, should extend this family with the matching `<param>` token and state the driving quantity in its label.

### lpef_high, pef_high (**canonical log-transformed high-state mean peak expiratory flow of a two-state hidden Markov model**)
- **Type:** paper-named-param
- **Role:** Mean PEF (L/min) of the high-PEF ("normal health") latent state of a two-state hidden Markov model of home-measured peak expiratory flow; `pef_high = exp(lpef_high + etalpef_high)` is the individual value used in `model()`.
- **Source aliases:**
  - `m0`, `m_i,0`, `mu1` (transformed `log m0`) -- Jakobsson 2026 Section 2.3 and supplement Table S4.
- **Example models:** `Jakobsson_2026_velsecorat.R`.
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). The `_high` suffix names the latent state, so a future model with more states can add `pef_<state>`. Distinct from a PEF baseline of a continuous-time model, which is the value before treatment rather than the mean of one latent state.

### logitd_low, d_low (**canonical logit-transformed low-to-high state ratio of a two-state hidden Markov model**)
- **Type:** paper-named-param
- **Role:** Ratio d in (0, 1) of the low-state mean to the high-state mean of a two-state hidden Markov model, `pef_low = d_low * pef_high`; `d_low = expit(logitd_low + ... + etalogitd_low)`. A larger value is a milder worsened state.
- **Source aliases:**
  - `d`, `d_i`, `mu2` (transformed `logit d`; "drop parameter") -- Jakobsson 2026 Section 2.3 and supplement Table S4.
- **Example models:** `Jakobsson_2026_velsecorat.R`.
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). Parameterising the low state as a fraction of the high state, rather than as a second free mean, keeps the states ordered.

### lvar_pef, var_pef (**canonical log-transformed within-state PEF variance of a hidden Markov model**)
- **Type:** paper-named-param
- **Role:** Subject-specific within-state variance sigma^2 ((L/min)^2) of PEF measurements around the current latent state's mean; `sd_pef = sqrt(var_pef)` is passed to `PEF ~ add(sd_pef)`. It is a model parameter with IIV and a dose effect, which is why it is not encoded as the residual-error canonical `addSd`.
- **Source aliases:**
  - `sigma^2`, `sigma_i^2`, `mu3` (transformed `log sigma^2`; "inter-state variability" in Jakobsson 2026 Table 1 and Table S4).
- **Example models:** `Jakobsson_2026_velsecorat.R`.
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). Kept on the variance scale because the source estimates and reports the log variance.

### logit2p_hl, logit2p_lh, p_hl, p_lh (**canonical half-capped transition probabilities of a two-state discrete-time hidden Markov model**)
- **Type:** paper-named-param
- **Role:** Per-step probabilities of leaving the high state for the low state (`p_hl`) and of leaving the low state for the high state (`p_lh`) in a two-state discrete-time hidden Markov chain. The `logit2p` transform is `logit(2 p)`, so `p = expit(logit2p + eta) / 2` is capped at 0.5.
- **Source aliases:**
  - `p0,1`, `p_i,0,1`, `mu4` (transformed `logit(2 p01)`) -> `logit2p_hl`; `p1,0`, `p_i,1,0`, `mu5` (transformed `logit(2 p10)`) -> `logit2p_lh` -- Jakobsson 2026 Section 2.3 and supplement Table S4.
- **Example models:** `Jakobsson_2026_velsecorat.R` (one step = one twice-daily PEF measurement).
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). The probability is per record of the chain, not per unit time, so the step must be stated in the model's `description`. The `2` in the name records the 0.5 cap.

### emax_lvar, led50_lvar, emax_logit2p_lh, led50_logit2p_lh (**canonical dose Emax and log ED50 acting on a transformed hidden-Markov parameter**)
- **Type:** paper-named-param
- **Role:** Additive dose Emax term on a transformed parameter, `phi = mu + emax_<param> * DOSE / (exp(led50_<param>) + DOSE) + eta`. `emax_<param>` is the maximal shift on the transformed scale (unitless, signed); `led50_<param>` is the log of the dose giving half of it (log of the dose units).
- **Source aliases:**
  - `Emax,3`, `log(ED50,3)` -> `emax_lvar`, `led50_lvar`; `Emax,5`, `log(ED50,5)` -> `emax_logit2p_lh`, `led50_logit2p_lh` -- Jakobsson 2026 supplement Table S4.
- **Example models:** `Jakobsson_2026_velsecorat.R` (dose in ug).
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). The suffix names the transformed parameter the term is added to. `led50_<param>` reuses the dose-axis meaning of `led50`; `emax_<param>` is signed because the shift may lower the parameter (`emax_lvar` < 0 narrows the within-state spread).

### e_active_logitd (**canonical constant shift on logit(d) for any active dose**)
- **Type:** paper-named-param
- **Role:** Additive shift on `logitd_low` applied when the subject receives any active dose (`DOSE > 0`), with no further dependence on dose level.
- **Source aliases:**
  - `beta2` (Jakobsson 2026 'Constant' dose-response, `beta(x) = beta 1(x > 0)`, supplement Table S4).
- **Example models:** `Jakobsson_2026_velsecorat.R`.
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13245144). `active` is the indicator derived in `model()` from the dose covariate, not an input column.

### logit_tr_awake_deep, logit_tr_awake_moderate, logit_tr_awake_light, logit_tr_awake_rescue, logit_tr_light_deep, logit_tr_light_moderate, logit_tr_light_awake, logit_tr_light_rescue, logit_tr_moderate_deep, logit_tr_moderate_light, logit_tr_moderate_awake, logit_tr_deep_moderate, logit_tr_deep_light, logit_tr_deep_awake (**canonical multinomial-logit intercepts of a discrete-time Markov model of sedation states**)
- **Type:** paper-named-param
- **Role:** Log relative probability, without drug, of moving from the first-named sedation state to the second at one scoring versus staying in the first. The states are `awake` (not sedated), `light`, `moderate`, `deep` and the absorbing `rescue`; within a row `p_tr_<from>_<from> = 1 / (1 + sum exp(g))` and `p_tr_<from>_<to> = exp(g) * p_tr_<from>_<from>`, where `g` is the intercept plus drug, covariate and random-effect terms.
- **Source aliases:**
  - `G41`, `G42`, `G43`, `G46`, `G31`, `G32`, `G34`, `G36`, `G21`, `G23`, `G24`, `G12`, `G13`, `G14` (first digit previous RCMOAA state, second current; 4 = awake, 3 = light, 2 = moderate, 1 = deep, 6 = rescue) -- Zhou 2021 (Clin Transl Sci 14:1554) Table 1 and Figure S1.
- **Example models:** `Zhou_2021_remimazolam_moaas.R`.
- **Notes:** Ratified by the maintainers 2026-12-07. States are spelled out rather than numbered so the name reads without the scale's coding. A model with other states extends the family with its own state words. The derived per-scoring probabilities are output as `p_tr_<from>_<to>` (staying: `p_tr_<s>_<s>`).

### p_tr_moderate_rescue, p_tr_deep_rescue (**canonical fixed per-scoring rescue probabilities outside the multinomial logit**)
- **Type:** paper-named-param
- **Role:** Probability of moving to the absorbing rescue state from moderate or deep sedation at one scoring, held fixed at the observed frequency and added outside the softmax of that row.
- **Source aliases:**
  - `P26 = 9/7823`, `P16 = 1/2438` -- Zhou 2021 Figure S1 ('fixed probability based on the observations').
- **Example models:** `Zhou_2021_remimazolam_moaas.R`.
- **Notes:** Ratified by the maintainers 2026-12-07. Because they sit outside the softmax, the source rows sum to 1 plus this probability; the founding model normalises the row for its ordinal endpoint.

### emax_trdown, emax_trup (**canonical Emax drug terms shared by all downward or all upward Markov transitions**)
- **Type:** paper-named-param
- **Role:** Maximum drug effect on the transition logits, entering as `emax * U / (1 + U)` with `U` the (interaction-adjusted) normalised effect-site concentration: added to every downward (deeper-sedation) logit (`emax_trdown`) and subtracted from every upward (recovery) logit (`emax_trup`). Unitless, on the logit scale.
- **Source aliases:**
  - `EMAX1` (THETA(2), 'Emax for remimazolam, downward transitions'), `EMAX2` (THETA(21), 'upward transitions') -- Zhou 2021 Table 1 and Figure S1.
- **Example models:** `Zhou_2021_remimazolam_moaas.R`.
- **Notes:** Ratified by the maintainers 2026-12-07.

### etalogit_trdown, etalogit_trup (**canonical random effects shared by the downward or upward Markov transition logits**)
- **Type:** paper-named-param
- **Role:** Subject-level additive random effect on the logit scale, one shared by the downward transition logits and one by the upward ones. Declared in the model's `paper_specific_etas` because no single fixed effect pairs with it.
- **Source aliases:**
  - `ETA(3)` (downward: G43, G32, G21), `ETA(4)` (upward: G34, G23, G24, G12) -- Zhou 2021 Figure S1 and Table 1 ('IIV on downward transitions', '+/-0.453').
- **Example models:** `Zhou_2021_remimazolam_moaas.R`.
- **Notes:** Ratified by the maintainers 2026-12-07.

### e_age_logit_trup, e_placebo_logit_trrescue (**canonical covariate shifts on the upward or rescue Markov transition logits**)
- **Type:** paper-named-param
- **Role:** `e_age_logit_trup` is the slope of a scaled age term added to every upward transition logit (`e_age_logit_trup * (AGE - 54) / 54` in the founding model); `e_placebo_logit_trrescue` is an additive shift on the rescue logits for placebo subjects (`* PLACEBO`).
- **Source aliases:**
  - `SLOPE` (THETA(23), 'Slope of age effect on upward transitions'), THETA(22) ('Placebo dropout') -- Zhou 2021 Table 1 and Figure S1.
- **Example models:** `Zhou_2021_remimazolam_moaas.R`.
- **Notes:** Ratified by the maintainers 2026-12-07.

### ratio_cord_central (**canonical bare umbilical-cord : central (maternal plasma) concentration ratio**)
- **Type:** paper-named-param
- **Role:** Unitless fetal-to-maternal concentration ratio that derives the umbilical-cord venous concentration algebraically from the maternal central compartment when the fetus has no ODE state of its own: `Ccord <- ratio_cord_central * Cc`.
- **Source aliases:**
  - `FMR` -- Krzyzanski 2026 Eq 25 and Table 3 ('fetal-to-maternal DEX concentration ratio').
- **Example models:** `Krzyzanski_2026_dexamethasone_1cohort.R` and `Krzyzanski_2026_dexamethasone_3cohort.R` (founding examples; 0.329, RSE 7%, in both fits, estimated from one paired maternal and cord sample per woman at birth, no IIV).
- **Notes:** A bare member of the `lratio_<numerator>_<denominator>` family founded by `lratio_pbmc_central`, written bare like `ratio_isf_peripheral1` because the source estimates it on the natural scale with no random effect; a paper reporting an exponential typical value or IIV uses `lratio_cord_central`. Pair with the `Ccord` observable and its residual (`expSd_Ccord` / `propSd_Ccord`). Distinct from a cord compartment with its own transfer rate constants (`Muller_2009_amoxicillin.R`, `cord_venous` state), which models placental transfer kinetics rather than assuming instantaneous proportionality.

### p_cohort1, p_cohort2 (**canonical fixed mixing probabilities of a discrete cohort (mixture) population**)
- **Type:** paper-named-param
- **Role:** Probability (fraction) that a subject belongs to cohort 1, 2, ... of a finite mixture population, passed to rxode2's `mix()` as `cl <- mix(cl_cohort1, p_cohort1, cl_cohort2, p_cohort2, cl_cohort3)`; the last cohort takes the remainder, so an N-cohort model declares N - 1 of them. Cohorts are numbered in the order the source numbers its subpopulations (NONMEM `MIXNUM`).
- **Source aliases:**
  - `P(1)`, `P(2)`, `W1`, `W2` -- Krzyzanski 2026 Appendix 1 `$MIX` block (Gauss-Hermite weights `w_i / sqrt(pi)`).
- **Example models:** `Krzyzanski_2026_dexamethasone_3cohort.R` (founding example; fixed at the N = 3 Gauss-Hermite weights 0.2954089751509 / sqrt(pi) = 1/6 and 1.181635900604 / sqrt(pi) = 2/3, the third cohort 1/6).
- **Notes:** Ratified by the maintainers 2026-11-20 with the Krzyzanski 2026 extraction, the first library model to use native `mix()`. Wrap in `fixed()` when the source fixes the weights (Gauss-Hermite cohort populations always do); an estimated mixing fraction uses the same names unfixed. A `mixest` data column (1, 2, ...) pins a subject to a cohort at simulation time. Distinct from the latent-class covariate idiom (`MIX_FAST_ABS`, `lka_fastabs`), where the user supplies the class in the data, and from the generic `frac`.

### omega_cohort_lcl (**canonical between-cohort SD of log clearance in a Gauss-Hermite cohort population**)
- **Type:** paper-named-param
- **Role:** Standard deviation of log clearance across the cohorts of a Gauss-Hermite cohort population, estimated as a fixed effect: the cohort clearances are `exp(lcl + sqrt(2) * xi_i * omega_cohort_lcl)` at the quadrature nodes `xi_i`, and the cohort distribution has the mean and variance of a log-normal with variance `omega_cohort_lcl^2`. It stands in for between-subject variability, which the source fixes at zero.
- **Source aliases:**
  - `omega`, `OM1`, `THETA(5)` -- Krzyzanski 2026 Eq 26, Table 3 and Appendix 1.
- **Example models:** `Krzyzanski_2026_dexamethasone_3cohort.R` (founding example; 0.30, RSE 11%, giving cohort CL/F of 23.1 / 38.8 / 65.2 L/h).
- **Notes:** Ratified by the maintainers 2026-11-20 with the Krzyzanski 2026 extraction. Shape `omega_cohort_<param>`: a cohort SD on another log-scale parameter takes that parameter's name (`omega_cohort_lvc`). Distinct from an OMEGA variance (`etalcl ~ var`), which is a random-effect variance, not an `ini()` fixed effect.

### kbwloss, khba1cred, knausea (**canonical exposure-driven rate constants of semaglutide response states**)
- **Type:** paper-named-param
- **Role:** First-order rate constants (1 / time per unit exposure) with which a drug exposure term drives the `bwloss`, `hba1cred` and `nausea` states: `d/dt(bwloss) = kbwloss * E * (1 - bwloss / emax_bwloss)`, `d/dt(hba1cred) = khba1cred * E * (1 - hba1cred / emax_hba1cred)`, `d/dt(nausea) = knausea * E * (1 - moderator1) - kout_nausea * nausea`. Pattern `k<state>`: the rate constant that fills the named state.
- **Source aliases:**
  - `k_W` / `k_weight`, `k_A` / `k_HbA1c`, `k_N` / `k_nausea` -- Goryanin 2026 Table 2 / SBML.
- **Example models:** `Goryanin_2026_semaglutide_aging_qsp.R` (founding example; 0.20, 0.15 and 0.35 /week).
- **Notes:** The first-order loss of `nausea` is `kout_nausea`, a member of the `kin_<compartment>` / `kout_<compartment>` family.

### emax_bwloss, emax_hba1cred (**canonical plateau of a logistic approach-to-maximum response state**)
- **Type:** paper-named-param
- **Role:** Maximum attainable value of `bwloss` (% of baseline weight) and `hba1cred` (% points) in a logistic approach-to-maximum ODE `d/dt(x) = k * E * (1 - x / emax_x)`. The states start at zero, so the plateau level and the increment from baseline coincide, as for `lemax_elf`; that is why these are `emax_<output>` and not `lrmax_<output>`.
- **Source aliases:**
  - `Emax_W` / `Emax_weight`, `Emax_A` / `Emax_HbA1c` -- Goryanin 2026 Table 2 / SBML.
- **Example models:** `Goryanin_2026_semaglutide_aging_qsp.R` (founding example; 15% and 1.80% points).
- **Notes:** Positive by construction. The plateau does not depend on dose; only the approach rate does.

### lrho_bw, rho_bw (**canonical log-transformed energy-balance time constant of percent body-weight change**)
- **Type:** paper-named-param
- **Role:** Time constant (time) of the Hall-type energy-balance equation that converts a percent energy imbalance into a rate of percent body-weight change: `d/dt(bwcfb) = (energyintakecfb - eps_ee * bwcfb) / rho_bw`. Inside `model()` the bare name is `rho_bw`.
- **Source aliases:**
  - `rho` -- Zheng 2023 Methods Eq. 4 and Table 1 ('rho (day)').
- **Example models:** `Zheng_2023_compoundh_cyno.R` (founding example; 97 day), `Zheng_2023_dulaglutide_cyno.R` (149 day), `Zheng_2023_compoundh_human.R` (97 day, carried from the monkey fit).
- **Notes:** Ratified 2026-12-10 with the Zheng 2023 extraction (PMC10432867). The `_bw` qualifier keeps it apart from paper-local uses of a bare `rho` in other models (a sigmoidicity in `Weng_2015_PF05231023_dio_mouse_qsp.R`, a particle density in `Yu_2025_paliperidone_dog.R`). Pairs with `eps_ee` and `kcomp_ei`.

### leps_ee, eps_ee (**canonical log-transformed energy-expenditure change per percent body-weight change**)
- **Type:** paper-named-param
- **Role:** Unitless proportionality between the percent change in energy expenditure and the percent change in body weight in a Hall-type energy-balance model: `eecfb = eps_ee * bwcfb`. As weight falls, expenditure falls with it and slows further loss. Inside `model()` the bare name is `eps_ee`.
- **Source aliases:**
  - `epsilon` -- Zheng 2023 Methods Eq. 5 and Table 1 ('epsilon (unitless)').
- **Example models:** `Zheng_2023_compoundh_cyno.R` (founding example; 3.1), `Zheng_2023_dulaglutide_cyno.R` (7.2), `Zheng_2023_compoundh_human.R`.
- **Notes:** Ratified 2026-12-10 with the Zheng 2023 extraction. Distinct from the FGF21 energy expenditure per gram of fat that `Weng_2015_PF05231023_dio_mouse_qsp.R` names `eps` locally. Pairs with `rho_bw` and `kcomp_ei`.

### lkcomp_ei, kcomp_ei (**canonical log-transformed compensatory energy-intake change per percent body-weight loss**)
- **Type:** paper-named-param
- **Role:** Unitless appetite-feedback coefficient of a Hall-type energy-balance model: the percent change in energy intake is the drug effect minus `kcomp_ei` times the percent change in body weight, `energyintakecfb = effect - kcomp_ei * bwcfb`, so intake rises back as weight is lost. Inside `model()` the bare name is `kcomp_ei`.
- **Source aliases:**
  - `k comp`, `kcomp` -- Zheng 2023 Methods Eq. 6 and Table 1 ('k comp (unitless)').
- **Example models:** `Zheng_2023_compoundh_cyno.R` (founding example; 2.8), `Zheng_2023_dulaglutide_cyno.R` (2.8, fixed from the Compound H fit), `Zheng_2023_compoundh_human.R`.
- **Notes:** Ratified 2026-12-10 with the Zheng 2023 extraction. Pairs with `rho_bw` and `eps_ee`.

### ktol (**canonical tolerance-development rate constant**)
- **Type:** paper-named-param
- **Role:** Rate constant of a tolerance (`moderator<n>`) pool. Two uses are recorded: the single symmetric turnover rate shared by every stage of a moderator chain (`Rognas_2025_bitopertin.R`, `Ahlstrom_2010_nicotinicAcid_rat.R`), and the build-up rate of a bounded tolerance state driven by the response it attenuates, `d/dt(moderator1) = ktol * nausea * (1 - moderator1)` (`Goryanin_2026_semaglutide_aging_qsp.R`).
- **Source aliases:**
  - `k_T` / `k_tolerance` -- Goryanin 2026 Table 2 / SBML.
- **Example models:** `Rognas_2025_bitopertin.R`, `Ahlstrom_2010_nicotinicAcid_rat.R`, `Goryanin_2026_semaglutide_aging_qsp.R`.
- **Notes:** Units follow the driver: 1/time for a chain, 1/(time x driver units) when the driver multiplies the rate. Read the model body.

### kdam, krep_clear, krep_deg, krapa (**canonical damage-repair aging-layer rate constants**)
- **Type:** paper-named-param
- **Role:** Rate constants of the `damage` / `repair` pair of a damage-repair aging model: `d/dt(damage) = kdam * (1 - drug_d) - krep_clear * repair * damage` and `d/dt(repair) = krapa * drug_r - krep_deg * repair`. `kdam` is the zero-order damage accrual rate, `krep_clear` the second-order clearance of damage by repair capacity, `krep_deg` the first-order decay of repair capacity, and `krapa` the induction of repair capacity per unit of the repair-induction scalar `drug_r` (rapamycin / mTOR-inhibition in the founding model).
- **Source aliases:**
  - `k_dam` / `k_damage`, `k_rep` / `k_repair_clear`, `k_Rdeg` / `k_repair_decay`, `k_Rap` / `k_rapamycin` -- Goryanin 2026 Table 2 / SBML.
- **Example models:** `Goryanin_2026_semaglutide_aging_qsp.R` (founding example; 0.10, 0.80, 0.25 and 0.45).
- **Notes:** Arbitrary-unit states, so only the ratios carry meaning.

### kfra, kfra_rep, kbag (**canonical frailty and biological-age-gap rate constants**)
- **Type:** paper-named-param
- **Role:** Rate constants of the downstream aging states: `d/dt(frailty) = kfra * damage - kfra_rep * repair` and `d/dt(bioagegap) = kbag * (damage - 0.5 * repair)`. `kfra` is frailty induction by damage, `kfra_rep` frailty suppression by repair capacity, `kbag` the scale of the net damage-repair balance that drives the biological age gap.
- **Source aliases:**
  - `k_F` / `k_frailty`, `k_Frep` / `k_frailty_rep`, `k_B` / `k_BioAgeGap` -- Goryanin 2026 identifiability report S6 and SBML.
- **Example models:** `Goryanin_2026_semaglutide_aging_qsp.R` (founding example; 0.30, 0.50 and 0.40 /week).

### drug_d, drug_r (**canonical time-averaged combination-therapy scenario scalars**)
- **Type:** paper-named-param
- **Role:** Constant, time-averaged effects of a drug combination on a damage-repair aging model: `drug_d` is the fractional suppression of damage accrual (enters as `1 - drug_d`), `drug_r` the repair-induction input (enters as `krapa * drug_r`). They stand in for PK and are set per scenario rather than estimated.
- **Source aliases:**
  - `drug_D`, `drug_R` -- Goryanin 2026 Methods; `drug_D_ageing` / `drug_D_baseline`, `drug_R_ageing` / `drug_R_baseline` -- SBML.
- **Example models:** `Goryanin_2026_semaglutide_aging_qsp.R` (founding example; 0.40 / 0.10 for GLP-1 RA + SGLT2 inhibitor + metformin, 0.50 / 0.60 for GLP-1 RA + SGLT2 inhibitor + rapamycin).
- **Notes:** Wrap in `fixed()`: they are scenario inputs, not estimates. Override per scenario through `ini()`.

### lcurv_decline, lcurv_recovery (**canonical log-transformed curvatures of a piecewise-quadratic decline-and-recovery time course**)
- **Type:** paper-named-param
- **Role:** Log-transformed curvatures (output units per time^2) of an empirical response that falls along one parabola from its baseline to a nadir at `tnadir_anc` and recovers along a second parabola sharing the same vertex: `y = curv_decline * (t - tnadir_anc)^2 + base - curv_decline * tnadir_anc^2` for `t < tnadir_anc`, and the same with `curv_recovery` afterwards. Inside `model()` the bare names are `curv_decline` and `curv_recovery`.
- **Source aliases:**
  - `A1`, `A2` -- Morita 2026 Equations 2-9 ("slopes" of neutrophil decline and recovery).
- **Example models:** `Morita_2026_pemetrexed.R`.
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13516902). Distinct from a turnover `kout` or a linear slope: the parabola's depth at the nadir is `curv_decline * tnadir_anc^2`, so the two curvatures are not rates and their magnitudes are not comparable to first-order constants. Pairs with `ltnadir_anc`.

### ltnadir_anc (**canonical log-transformed time of the absolute-neutrophil-count nadir**)
- **Type:** paper-named-param
- **Role:** Log-transformed time, since the start of the treatment cycle, at which the absolute neutrophil count of an empirical time-course model reaches its minimum. Inside `model()` the bare name is `tnadir_anc`; each model states the time unit in its `units` and labels.
- **Source aliases:**
  - `B` -- Morita 2026 Equations 2-3 and 9 (week after the pemetrexed dose at which neutrophil recovery starts).
- **Example models:** `Morita_2026_pemetrexed.R` (weeks after the cycle-1 dose; vertex of the piecewise-quadratic neutrophil course).
- **Notes:** Ratified by the maintainers 2026-11-20 (PMC13516902). The `_anc` suffix is deliberate: the bare `ltnadir` is not canonical, because `GonzalezSales_2015_testosterone.R` uses it for a different quantity (the clock time of a circadian testosterone nadir), which gets its own disambiguated name when registered. A parameter of the response shape, not a covariate: compare the `t_nadir` covariate of `Srimani_2022_ixazomib_mprotein.R`, a per-patient nadir time derived before the PK/PD fit and supplied as data.

### tkchange (**canonical estimated switch time of the assimilation and elimination rate constants**)
- **Type:** paper-named-param
- **Role:** Time from the start of exposure (time) at which the assimilation and elimination rate constants step together from their first-stage arms (`kassim`, `kel`) to their `_late` arms while exposure continues. Carried on the linear scale.
- **Source aliases:**
  - `ts` -- Skip 2014 Table 1 ('switch time', estimated from the model) and Table 3.
- **Example models:** `Skip_2014_nickel.R` (founding example; ts = 1.978 day, estimated).
- **Notes:** Ratified by the maintainers 2026-11-25 with the Skip 2014 extraction. The rate-constant analogue of `tclchange` (a clearance-only step from treatment initiation) and of `tkacut` (an absorption-only switch measured from each dose). Use `ltkchange` if a future paper estimates the switch time on the log scale.

### cfood_uptake, cfood_depur (**canonical external (food / medium) exposure concentrations of an uptake-depuration experiment**)
- **Type:** paper-named-param
- **Role:** Measured concentration of the xenobiotic in the external medium (food, water or soil) during the uptake phase (`cfood_uptake`) and after transfer to uncontaminated medium (`cfood_depur`), in the model's concentration units. They are the exposure inputs of a `kassim * cfood - kel * central` model, not estimates, and are carried as `fixed()` scenario parameters so a user can override them to simulate another exposure.
- **Source aliases:**
  - `CEu`, `CEd` -- Skip 2014 Table 1 ('external metal concentration in the uptake / decontamination phase').
- **Example models:** `Skip_2014_cadmium.R` (founding example; 154.6 and 0.92 mg/kg), `Skip_2014_nickel.R` (2525 and 5.95 mg/kg), `Raths_2023_thiacloprid.R` (thiacloprid in water, 0.2206 and 0 umol/L), `Raths_2023_thiacloprid_dead.R` (0.2283 and 0 umol/L).
- **Notes:** Ratified 2026-11-25 with `lkassim`. The `food` token is kept even when the medium is water or soil, so that every exposure-concentration input of this model family shares one stem. A non-zero `cfood_depur` is what lets the body concentration settle at `cfood_depur * kassim_depur / kel_depur` instead of decaying to zero.

### tdepur (**canonical time of transfer to uncontaminated medium**)
- **Type:** paper-named-param
- **Role:** Experimenter-defined time from the start of exposure (time) at which the organism is moved to uncontaminated food or medium, ending the uptake phase and starting depuration. Carried on the linear scale as a `fixed()` scenario input.
- **Source aliases:**
  - `tc` -- Skip 2014 Table 1 ('time of changing the food from contaminated to uncontaminated').
- **Example models:** `Skip_2014_cadmium.R` (founding example; 90 day), `Skip_2014_nickel.R` (64 day), `Raths_2023_thiacloprid.R`, `Raths_2023_thiacloprid_dead.R` (2 day).
- **Notes:** Ratified 2026-11-25 with `lkassim`. A design value, not an estimate; contrast with the estimated `tkchange`.

### lkon_signal, kon_signal (**canonical log-transformed rate constant transforming a secondary signal into response production**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which a latent secondary-signal pool (the `signal` state) is transformed into production of the response in a secondary-signal / indirect-response model: the response gains `kon_signal * signal` per unit time and the signal pool loses the same amount. Inside `model()` the bare name is `kon_signal`.
- **Source aliases:**
  - `kon_s` -- Busso 2017 Equations 2-3 and Table 2.
- **Example models:** `Busso_2017_exerciseTraining.R` (founding example; `lkon_signal = log(0.00739)` 1/day, the median of the six individual estimates).
- **Notes:** Ratified by the maintainers 2026-11-25. Named after the pool it drains rather than as a bare `kon`, which is deliberately not canonicalised (see "Why `kon` is NOT canonicalised"): an on-rate of a binding model has other units and another meaning. Pairs with `lkout_signal`, the loss of the same pool that does not produce response.

### lkout_signal, kout_signal (**canonical log-transformed first-order dissipation rate of a secondary-signal pool**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) at which a latent secondary-signal pool (the `signal` state) dissipates without producing response, so the pool's total loss rate is `kout_signal + kon_signal` (times any inhibition factor on the production leg). Inside `model()` the bare name is `kout_signal`.
- **Source aliases:**
  - `kout_s` -- Busso 2017 Equation 2 and Table 2.
- **Example models:** `Busso_2017_exerciseTraining.R` (founding example; `lkout_signal = log(0.2915)` 1/day).
- **Notes:** Ratified by the maintainers 2026-11-25. Read as a member of the `kout_<compartment>` family ("rate of leaving the suffixed pool"; see the `kin` entry), here for a non-anatomical pool. Distinct from `kpout`, the loss rate of an `indirect_prec` precursor pool whose loss is the response's production; in a secondary-signal model the production leg is `kon_signal`, and `kout_signal` is the non-productive loss.

### lkinhib, kinhib (**canonical log-transformed linear inhibition slope per unit of driver**)
- **Type:** paper-named-param
- **Role:** Slope of a linear inhibition (or arrest) term, `inhib = kinhib * driver`, in units of 1 / (driver units). The driver is whatever the model says it is -- a training dose, an unbound drug concentration, a drug-effect fraction -- and the product is the dimensionless fraction removed from the inhibited process (`(1 - inhib)`) or a rate added to an arrest flux. Inside `model()` the bare name is `kinhib`; the log-transformed `lkinhib` is used in `ini()` when the slope is strictly positive.
- **Source aliases:**
  - `kin_i` -- Busso 2017 Equations 5 and 12 and Table 2, inhibition of performance production per training unit of the same day (1/tu). Not carried as `kin_i`, because `kin` is the canonical indirect-response production rate.
- **Example models:** `Busso_2017_exerciseTraining.R` (founding example; `lkinhib = log(0.00206)` 1/tu). The bare form is also used by `Gall_2023_doxorubicin_mouse.R`, `Gall_2023_doxorubicin_human.R`, `Gall_2023_fluorouracil_mouse.R` and `Gall_2023_fluorouracil_human.R` (`arrest <- kinhib * <driver>`).
- **Notes:** Ratified by the maintainers 2026-11-25. Distinct from `imax` / `ic50` (a saturable inhibition) and from a slope on a stimulation (`slope`-type effects): `kinhib` is linear and inhibitory. Read the model body to learn what the driver is and therefore what the units are.

### slope_shrink, slope_regrow (**canonical linear shrinkage and regrowth slopes of a piecewise-linear tumour-size model**)
- **Type:** paper-named-param
- **Role:** The two arms of a piecewise-linear tumour-size time course in which a lesion diameter falls at a constant rate under treatment and, after a switch time `tregrow`, rises at a constant rate as resistance emerges (tumour-size units / time, e.g. mm/day). Kept on the bare, untransformed scale: the source fits them with additive (normal) random effects and places no sign restriction on them, so an individual lesion may shrink with a positive `slope_shrink` or keep shrinking with a negative `slope_regrow`. Inside `model()` the individual values are `slope_shrink_i` / `slope_regrow_i`.
- **Source aliases:**
  - `d` ("decay rate"), `g` ("re-growth rate") -- Mistry 2018 notation.
- **Example models:** `Mistry_2018_vemurafenib_tumor.R`, `Mistry_2018_dabrafenib_tumor.R`, `Mistry_2018_trametinib_tumor.R`.
- **Notes:** Zero-order (linear-in-time) slopes, distinct from the first-order Stein rate constants `kse` / `kge` (1/time), which act on an exponential. The linear form follows from Mayneord's argument that a tumour grows from a thin proliferating rim, so its radius, not its volume, changes linearly in time.

### tregrow (**canonical switch time from tumour shrinkage to regrowth**)
- **Type:** paper-named-param
- **Role:** Time from treatment start at which a piecewise-linear tumour-size model switches from its shrinkage arm (`slope_shrink`) to its regrowth arm (`slope_regrow`) (time). Bare scale.
- **Source aliases:**
  - `sp` ("switching time-point") -- Mistry 2018 notation.
- **Example models:** `Mistry_2018_vemurafenib_tumor.R`, `Mistry_2018_dabrafenib_tumor.R`, `Mistry_2018_trametinib_tumor.R` (`tregrow = fixed(63)` day for all three drugs, chosen by log-likelihood from the grid 63 / 116 / 179 days rather than estimated).
- **Notes:** A population-level switch time, not an individual time to progression. Compare `ltclchange`, the breakpoint of a piecewise-constant clearance.

### gauss_center (**canonical peak location of a Gaussian exposure-response curve**)
- **Type:** paper-named-param
- **Role:** Peak location (`x0`) of a three-parameter Gaussian exposure-response curve `Y = a * exp(-0.5 * ((x - x0) / b)^2)`, where `a` is encoded with the ratified `lemax` (`emax`), `x0` is `gauss_center`, and `b` is `lgauss_sd` (`gauss_sd`). In the founding models, `x = log10(DOSE/MIC)` and `Y` is the 0-120 h area under the resistant-mutant curve (`AUBCM`, `auc_log_cfu`). Kept on the bare, untransformed scale because `x0` is signed (negative when the peak occurs at `DOSE/MIC < 1`, e.g. `-1.175` and `-0.955` in Strukova 2023). Units match the predictor `x` (`unitless` when `x` is a log-transformed ratio).
- **Source aliases:**
  - `x0` -- Strukova 2023 Section 4.5 Equation (1) and Figure 4(c)-(d) caption ("x0 is log (DOSE/MIC) that corresponds to the maximal value of Y").
- **Example models:** `Strukova_2023_doripenem_relebactam_mic1.R` (`gauss_center = -1.175`), `Strukova_2023_doripenem_relebactam_mic2.R` (`gauss_center = -0.955`).
- **Notes:** Ratified by the maintainers 2026-12-19 under the `gauss_` model-family prefix (parallel to `gomp_*`), paired with `lgauss_sd` / `gauss_sd` and reusing `lemax` for the peak amplitude `a`. Spelled-out `center` was chosen over plot-symbol notation (`gauss_x0`), matching the word-based style of `lph_ka_opt` / `lph_ka_width`.

### lgauss_sd, gauss_sd (**canonical log-transformed standard deviation of a Gaussian exposure-response curve**)
- **Type:** paper-named-param
- **Role:** Standard deviation (`b`) of a three-parameter Gaussian exposure-response curve `Y = a * exp(-0.5 * ((x - x0) / b)^2)`, where `a` is encoded with `lemax` (`emax`), `x0` is `gauss_center`, and `b` is `lgauss_sd` (`gauss_sd`). In the founding models, `x = log10(DOSE/MIC)` and `Y` is the 0-120 h area under the resistant-mutant curve (`AUBCM`, `auc_log_cfu`). Strictly positive, so `lgauss_sd` is used in `ini()` and exponentiated to `gauss_sd <- exp(lgauss_sd)` inside `model()`. Units match the predictor `x` (`unitless` when `x` is a log-transformed ratio).
- **Source aliases:**
  - `b` -- Strukova 2023 Section 4.5 Equation (1) and Figure 4(c)-(d) caption.
- **Example models:** `Strukova_2023_doripenem_relebactam_mic1.R` (`lgauss_sd = log(0.266)`), `Strukova_2023_doripenem_relebactam_mic2.R` (`lgauss_sd = log(0.451)`).
- **Notes:** Ratified by the maintainers 2026-12-19 under the `gauss_` model-family prefix alongside `gauss_center`. Named `_sd` rather than `_width` because the curve uses `exp(-0.5 * ((x - x0) / b)^2)`, so `b` is literally the Gaussian standard deviation -- distinguishing it from `lph_ka_width`, which uses `exp(-(x - x0)^2 / width^2)` (where `width = sqrt(2) * sd`).

## Nested (multi-level) random effects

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
cl <- exp(lcl + etalcl + etalcl_study) * (WT / ref_wt)^e_wt_cl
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

### boxcox_<param> (**canonical Box-Cox shape parameter for an interindividual random-effect distribution**)
- **Type:** paper-named-param
- **Role:** Estimated shape parameter (lambda) of a Box-Cox transformation applied to the *interindividual* random effect of `<param>`, used when a paper reports that the eta distribution deviates visibly from log-normal. Unitless and signed. Because rxode2's `boxCox` attaches to the residual-error model and cannot be applied to an eta, the transform is written out explicitly in `model` in the Petersson (2009) form `phi_<param> <- (exp(eta<param>)^lambda - 1) / lambda`, followed by `<param> <- exp(l<param> + phi_<param>)`. A Box-Cox shape is a structural THETA, so it belongs in `ini` (wrapped in `fixed` only when the paper fixed it).
- **Source aliases:**
  - `Box-cox shape parameter` -- Siebinga 2024 Table 3.
  - `LAMBDA`, `SHAPE` -- common NONMEM `$THETA` labels for the same quantity.
- **Example models:** `Siebinga_2024_lu177psmaIT.R` (`boxcox_lkgrow` = -0.822, RSE 28.3%, the shape of the PSA-growth-rate eta; the authors added it because the kG random effect deviated strongly from log-normal, dOFV -28.7); `Agergaard_2025_tacrolimus.R` (`boxcox_lratio_pbmc_central` = -2.50, RSE 26.7%, the shape of the eta on the PBMC:whole-blood concentration ratio; the negative lambda gives a long lower tail of the ratio); `Tanneau_2020_bedaquiline.R` (`boxcox_lhl` = 0.57, the shape of the eta on the half-life of the mycobacterial load; Tanneau 2020 Table 2 'BoxCox transformation IIV HL Bpatient').
- **Notes:** Name the entry after the parameter whose eta is transformed, spelled as that parameter appears in `ini()`, so `boxcox_lkgrow` transforms `etalkgrow`. **Distinct from `lambda_<output>`** -- e.g. `lambda_ca125` in `Wilbaux_2014_ovarianCancer_ca125.R`, which is a Box-Cox transform of the *residual error*, declared through `rxode2::boxCox()` inside the error model and carried in the `paper_specific_residual_sds` metadata field. That mechanism cannot express an eta transform, which is why this separate canonical exists; do not conflate the two.

### logitskew_<param>, logitwidth_<param> (**canonical shape parameters of a logit-transformed interindividual random-effect distribution**)
- **Type:** paper-named-param
- **Role:** The two estimated shape parameters of a logit transformation applied to the *interindividual* random effect of `<param>`, used when the eta distribution is skewed and bounded rather than normal. The individual value is `<param>_i = <param> + (expit(logitskew_<param> + eta<param>) - expit(logitskew_<param>)) * logitwidth_<param>`: `logitskew_<param>` (signed, on the logit scale) sets the skewness by choosing where on the logistic curve the typical subject sits, and `logitwidth_<param>` (in the units of `<param>`) sets the width of the bounded range that individual values can span. Both are structural THETAs in `ini`, wrapped in `fixed` only when the paper fixed them; the transform is written out explicitly in `model` because rxode2 cannot attach it to an eta.
- **Source aliases:**
  - `LGT1` (skewness), `LGT2` (width) -- Du 2026 Table 2 and Data S1 (`THETA(7)`, `THETA(8)`).
- **Example models:** `Du_2026_cendakimab.R` (`logitskew_logitrbase` = -2.419, `logitwidth_logitrbase` = 61.24 logit units, on the baseline logit of the daily dysphagia probability).
- **Notes:** Name the pair after the parameter whose eta is transformed, spelled as that parameter appears in `ini()` (so `logitskew_logitrbase` transforms `etalogitrbase`), as for `boxcox_<param>`. Distinct from `boxcox_<param>`, which is a one-parameter power transform of `exp(eta)`; the logit form is bounded on both sides. The `logit` in the prefix names the transform, not the scale the parameter is reported on.

### lkd_direct, kd_direct, lkd_delay, kd_delay (**canonical linear drug-effect coefficients on a turnover loss rate**)
- **Type:** paper-named-param
- **Role:** Proportionality coefficients of a *linear* drug effect that multiply a driving exposure to give a first-order loss rate out of a PD turnover compartment (`E = kd_<route> * C`, entering the response ODE as `- E * R`). Units are reciprocal exposure per unit time and therefore depend on the driver's units, so the `label` must state them explicitly. `kd_direct` is driven by the instantaneous concentration in the source compartment; `kd_delay` is driven by an effect-compartment concentration equilibrating at `ke0`, and is the form to use when a paper reports response continuing after the drug has washed out. Both are strictly positive, so the log-transformed `lkd_<route>` form carries the `ini` typical value and any exponential IIV.
- **Source aliases:**
  - `kD,direct` -- Siebinga 2024 Table 3 and Eq. 9.
  - `kD,delay`, `kD,delayed` -- Siebinga 2024 Table 3 and Eq. 12.
- **Example models:** `Siebinga_2024_lu177psmaIT.R` (`lkd_direct` = log(0.00335) L/day/GBq driven by the tumor radioactivity concentration, and `lkd_delay` = log(0.0000328) L/day/MBq driven by an effect compartment at `ke0` = 0.00128 1/h; both act on the PSA compartment, per Eq. 12).
- **Notes:** **Distinct from `kd`**, the mechanistic *dissociation* rate (1 / time) used in TMDD-type models: these are exposure-scaled slopes with different units, so do not alias them onto `kd`. The `_direct` / `_delay` suffixes name the driver and follow the register's established `<stem>_<suffix>` pattern (`lcl_renal` / `lcl_nonren`, `kge_ctdna` / `kse_ctdna`). Use these names only for the *linear* drug-effect form; when a paper instead fits an Emax or sigmoid-Emax effect, the potency and shape parameters belong to the `ec50` / `lec50` / `hill` family.

### lsmod, smod (**canonical moderator-pool stimulation scaling factor**)
- **Type:** paper-named-param
- **Role:** Scaling factor by which a driving model state stimulates the loss rate constant of a `moderator<n>` turnover pool: `d/dt(moderator1) = kin - kout * moderator1 * (1 + smod * <driver>)`. Units are the reciprocal of the driver's units, so the `label` must state them. A larger `smod` suppresses the pool faster and further for a given driver level, switching off the process the pool gates sooner.
- **Source aliases:**
  - `S` -- used in `SchaedeliStark_2024_balovaptan.R` (Table 2, "scaling factor for the effect of Aa on Kout").
- **Example models:** `SchaedeliStark_2024_balovaptan.R` (`S` = 22.0 1/mg, the depot amount stimulating the loss of the pool that gates gut extraction; founding example).
- **Notes:** Belongs with `kin` / `kout` and the `moderator<n>` compartment family. Distinct from the `e_<cov>_<param>` covariate-effect family: the driver here is a model state, not a data column, so no covariate-effect name applies.

### lkd_fu, kd_fu (**canonical dissociation constant per unit total plasma concentration**)
- **Type:** paper-named-param
- **Role:** Equilibrium dissociation constant expressed per unit **total** rather than free plasma concentration, i.e. `Kd / fu_plasma`, for a receptor-occupancy model driven by the free fraction: `RO = 100 * C * fu / (Kd + C * fu) = 100 * C / (kd_fu + C)`. Units are those of the total plasma concentration and the `label` must state them. Use this name when a source reports such an occupancy relationship but its free-fraction and dissociation-constant terms are **not separately identifiable** -- only their ratio is -- so that the name itself records why `kd` and `fu` were not stored separately.
- **Source aliases:**
  - `Kb`, `fu_plasma` -- used in `SchaedeliStark_2024_balovaptan.R` (Methods, p. 230); that paper prints the occupancy equation but reports neither constant anywhere.
- **Example models:** `SchaedeliStark_2024_balovaptan.R` (`kd_fu` = 3.16 ng/mL, back-solved from the seven paired concentration / occupancy medians of Table 3; founding example).
- **Notes:** A suffixed member of the `kd` family, following the same `<stem>_<suffix>` pattern as `lkd_direct` / `lkd_delay`; here the `_fu` suffix marks the normalisation rather than a driver. Prefer plain `kd` whenever the source reports the dissociation constant and the free fraction separately, and store `fu` in its own right; reach for `kd_fu` only when the ratio is all the source identifies.

### f_ffm_vp (**canonical fraction of a volume that scales with fat-free mass in the LBW/FM approach**)
- **Type:** paper-named-param
- **Role:** Unitless fraction (0-1) of the peripheral volume that scales with fat-free (lean) body mass, the remainder `1 - f_ffm_vp` scaling with fat mass, in the LBW/FM body-composition approach of Huisinga et al. 2012: `vp <- exp(lvp + etalvp) * (f_ffm_vp * FFM / ref_ffm + (1 - f_ffm_vp) * FM / ref_fm)`. Both reference values are the cohort medians the typical `vp` is quoted at.
- **Source aliases:**
  - `R` -- Bindellini 2025 Table 2 ('scaling factor in the LBW/FM approach (fraction scaled with LBW)').
- **Example models:** `Bindellini_2025_cefazolin.R` (founding example; `f_ffm_vp` = 0.764, so 23.6% of the cefazolin peripheral volume scales with fat mass; references FFM 64.3 kg and FM 41.5 kg).
- **Notes:** Ratified by the maintainers 2026-11-06 (PMC11947583). The `f_<covariate>_<param>` shape names the covariate share and the parameter it splits; a model applying the same split to another parameter takes the matching suffix (`f_ffm_vc`, `f_ffm_cl`). Distinct from the normal-fat-mass `ffat` approach (`NFM = FFM + ffat * FM`), which adds a weighted fat mass to the full fat-free mass and then applies one power exponent; here the two body-composition terms are separately normalised and linearly weighted.

### ratio_isf_peripheral1 (**canonical bare interstitial-fluid : peripheral-compartment concentration ratio**)
- **Type:** paper-named-param
- **Role:** Unitless ratio of the tissue interstitial-fluid concentration to the concentration in the model's `peripheral1` compartment, used to derive an observed interstitial-fluid concentration algebraically when the ISF has no ODE state of its own: `Cisf <- ratio_isf_peripheral1 * peripheral1 / vp`.
- **Source aliases:**
  - `TF` -- Bindellini 2025 Table 2 and Figure 1 ('tissue factor relating predicted concentrations in the peripheral compartment to ISF concentrations').
- **Example models:** `Bindellini_2025_cefazolin.R` (founding example; 0.655 for subcutaneous adipose-tissue ISF, estimated jointly from microdialysis and plasma data, no IIV); `Busse_2022_meropenem.R` (log form `lratio_isf_peripheral1` = log(0.372) with log-normal IIV `etalratio_isf_peripheral1`, 46.2% CV, and an anaesthesia effect `e_intra_anesthesia_ratio_isf_peripheral1` = 0.19).
- **Notes:** Ratified by the maintainers 2026-11-06 (PMC11947583). A bare member of the `lratio_<numerator>_<denominator>` family founded by `lratio_pbmc_central`: written bare because the source estimates it on the natural scale with no random effect; a paper reporting an exponential typical value uses `lratio_isf_peripheral1`. Distinct from `kp_<tissue>` (an equilibrium tissue:plasma partition coefficient whose denominator is plasma, not a model compartment) and from `f_alb_isf` (a ratio of the binding protein, not of the drug).

### rr_md, lrr_md, logitrr_md (**canonical microdialysis-probe relative recovery**)
- **Type:** paper-named-param
- **Role:** Fraction (0-1) of the interstitial-fluid concentration recovered in the microdialysate, `Cmd <- rr_md * Cisf`; also determines the retrodialysis loss, `C_RD / C_RP = 1 - rr_md`, so that one parameter links the microdialysis and retrodialysis observations. `lrr_md` is its log, used when the source reports an exponential typical value with log-normal variability (`etalrr_md`); `logitrr_md` is its logit, used when the source makes the variability logit-normal so that the recovery stays inside (0, 1) (`etalogitrr_md`, `etaiov_logitrr_md`); a cohort-specific typical value takes a qualifier suffix (`lrr_md_obese`), and a per-catheter random effect is declared with the `MD_CATHETER` nesting column (`etaiov_lrr_md ~ var | MD_CATHETER`).
- **Source aliases:**
  - `RR` -- Bindellini 2025 Table 2 and Figure 1 (RRnonobese, RRobese).
- **Example models:** `Bindellini_2025_cefazolin.R` (founding example; `lrr_md` = log(0.411) nonobese, `lrr_md_obese` = log(0.233) obese, IIV 43.3% CV, intercatheter variability 58.6% CV); `Busse_2022_meropenem.R` (logit form: `logitrr_md` = logit(0.553) nonobese, `logitrr_md_obese` = logit(0.310) obese, logit-scale inter-individual variance 0.388 correlated with the tissue factor, intercatheter variance 0.157).
- **Notes:** Ratified by the maintainers 2026-11-06 (PMC11947583). A probe property, not a drug property: it depends on the catheter, the membrane, the flow rate and the tissue, so a model that observes recovery-corrected tissue concentrations (most microdialysis models in this library) does not carry it. The `_md` suffix keeps it clear of other recovery or response-rate meanings of `rr`.

## Parameter label units

Every fixed-effect and residual-error parameter's `label()` ends in one
parenthesised **unit slot** that holds the unit and nothing else:

```r
lcl    <- log(4.2)  ; label("Apparent clearance at the 70 kg reference (L/h)")
lkon   <- log(0.31) ; label("Association rate constant; converted from 8.6e4 1/(M*s) (1/(nM*h))")
e_wt_cl <- 0.75     ; label("Allometric exponent on CL (unitless)")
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
  `labelUnitPrefixable` (g, L, mol, M, m, s, Da, Eq, osm, IU, U, V, Pa, Hz,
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

## Unit spellings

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

### Why `kon` is NOT canonicalised

A consumer asked for a canonical unit for "the kon concept". There isn't one,
because `kon*` is not one concept. Of the 91 parameters whose name starts
`kon` in this library:

- `kon51_col_atcc`, `kon52_col_aru` are an **EC50 in mg/L**, and
  `konca_col_atcc`, `koncp_col_aru` an **Emax in 1/h** -- `KON51` and `KONCA`
  are the source paper's own parameter names, not association rates.
- QSP 2D on-rates carry a **length** dimension:
`1/(micromolarity*nanometer*second)`.
- Opioid receptor-binding models use `pM^-n s^-1`, with a Hill-like exponent.
- Some are mass-concentration based: `(mg/L)^-1 day^-1`.
- The remainder are ordinary 3D molar rates: `1/(nM*day)`, `1/nM/h`,
`L/nmol/day`.

At least three distinct dimensionalities share the prefix. A blanket
canonicalisation would silently restate values -- the same trap as `lrbase`
(see #477), where 89 of 102 uses were indirect-response PD baselines rather
than target baselines. What *was* normalised in these labels is spelling and
separators only (`/hour` -> `/h`, `pM.day` -> `pM*day`, `mcmol` -> `umol`),
which cannot change a value.

A consumer that needs kon in one unit has to read the dimensionality per
model. That is a real cost, and it is smaller than the cost of being
confidently wrong.

## Permeability-limited whole-body PBPK parameters (Gaohua 2023)

Vocabulary for permeability-limited whole-body PBPK models, in which each tissue is resolved into residual blood cells, residual plasma, extracellular water and intracellular water (compartment suffixes `_bc` / `_plasma` / `_ew` / `_iw`; see `compartment-names.md`). Two conventions define the family. First, system physiology is carried as *fractions* -- `fvol_<organ>` of body weight and `fq_<organ>` of cardiac output -- so that a published table of percentages transcribes directly and both columns can be checked to sum to 100%. Second, every permeability-surface-area product and every clearance is expressed as a **fold-multiple of the compartment's own plasma flow** (`fold_*`), which is how these papers parameterise their what-if scenarios: one multiplier per mechanism, swept around the tissue blood flow.

### bw (**canonical body weight system constant**)
- **Type:** paper-named-param
- **Role:** Reference body weight (kg) of the simulated individual. In whole-body PBPK it is the normalising constant for `fvol_<organ>` and the denominator of the body-weight-normalised volume of distribution `Vdt`.
- **Source aliases:** `BW`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### qc (**canonical cardiac output**)
- **Type:** paper-named-param
- **Role:** Cardiac output (L/h); the normalising constant for `fq_<organ>`. Splits into a total plasma flow `(1 - hct) * qc` and a total blood-cell flow `hct * qc` when a model resolves the two blood phases separately.
- **Source aliases:** `Qc`, `CO`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### hct (**canonical haematocrit**)
- **Type:** paper-named-param
- **Role:** Haematocrit: the volume fraction of blood that is blood cells. Splits both blood volumes and blood flows into their blood-cell and plasma phases, and splits a tissue's residual blood volume into `<organ>_bc` and `<organ>_plasma`.
- **Source aliases:** `Haematocrit`, `HCT`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### density (**canonical tissue density**)
- **Type:** paper-named-param
- **Role:** Tissue and blood density (kg/L), converting an organ's share of body weight into a volume. Commonly assumed to be 1 kg/L, which makes tissue volumes in L numerically equal to their share of body weight in kg.
- **Source aliases:** `Density`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fvol_<organ> (**canonical fractional organ volume**)
- **Type:** paper-named-param
- **Role:** Volume of the named organ as a fraction of body weight (L per kg), so `v_<organ> = fvol_<organ> * bw / density`. One entry per organ, plus `fvol_blood` for total blood; the set is expected to sum to 1. Distinct from the `vp_<organ>` / `v_<organ>` *absolute* volumes, which are the derived quantities.
- **Source aliases:** `% of total body weight`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`, `Raths_2023_thiacloprid.R` and `Raths_2023_thiacloprid_dead.R` (`fvol_membrane_protein = 0.01`, the membrane-protein share of an amphipod's structure weight, a volume ratio at an assumed density of 1).

### fq_<organ> (**canonical fractional organ blood flow**)
- **Type:** paper-named-param
- **Role:** Blood flow to the named organ as a fraction of cardiac output, so `qplasma_<organ> = fq_<organ> * (1 - hct) * qc`. One entry per organ; the set covering the organs that drain directly to venous blood is expected to sum to 1. Where an organ has a dual blood supply the arterial share is named explicitly (e.g. `fq_liver_arterial`) and the portal share is derived from the splanchnic organs it collects.
- **Source aliases:** `% of total cardiac output`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fvasc_<organ> (**canonical in-vivo vascular (blood) volume fraction of an organ**)
- **Type:** paper-named-param
- **Role:** Volume of blood contained in the named organ in vivo, as a fraction of the organ volume (mL blood / mL organ). Weights the blood concentration in an organ-level signal (`C_organ_ROI = fvasc_<organ> * C_blood + tissue / V_organ`) or sets the organ's vascular sub-volume.
- **Source aliases:**
  - `Vb` -- Hernandez Lozano 2019 Eqs. 7, 11 and 19 (0.25 mL blood per mL liver).
  - `vliver`, `vspleen` -- Vasalou 2023 S3 parameter vector.
- **Example models:** `Vasalou_2023_dendriticNanoparticle_human.R` and its rat / dog / mouse siblings (`fvasc_liver`, `fvasc_spleen`), `HernandezLozano_2019_erlotinib_3c_aif.R`, `HernandezLozano_2019_erlotinib_3c_dif.R`, `HernandezLozano_2019_erlotinib_4c_aif.R`, `HernandezLozano_2019_erlotinib_4c_dif.R` (`fvasc_liver` = 0.25, the blood fraction of the liver PET region of interest).
- **Notes:** Distinct from `frb_<organ>`, which is the blood REMAINING in an organ after exsanguination (a tissue-harvest correction), and from `fv_<organ>`, which is an organ volume as a fraction of BODY weight.

### fblood_<organ> (**canonical organ share of the whole-body blood**)
- **Type:** paper-named-param
- **Role:** Fraction of the whole-body blood (and therefore of the blood-pool AMOUNT) that lies inside the named organ or its imaging region, so a measured organ activity or amount is `A_<organ> = <organ tissue states> + fblood_<organ> * central` when `central` is the whole blood pool. Reference values are regional blood volumes as a share of total blood volume (ICRP 89 Table 7.7.2).
- **Source aliases:** `f_s` and `Blood Fraction [%]` -- Neira 2021 Eq. 2 and Table 3 (printed in percent; carried as a fraction).
- **Example models:** `Neira_2021_i131iopofosine.R` (`fblood_heart`, `fblood_kidney`, `fblood_lung`, `fblood_liver`, `fblood_bonemarrow`, `fblood_spleen`).
- **Notes:** Not `fvasc_<organ>`. `fvasc_<organ>` is blood volume per ORGAN volume and multiplies a blood CONCENTRATION; `fblood_<organ>` is blood volume per TOTAL BLOOD volume and multiplies a blood AMOUNT. The two are related by `fblood_<organ> = fvasc_<organ> * V_<organ> / V_blood`. Also distinct from `frb_<organ>` (residual blood after exsanguination) and `fq_<organ>` (share of cardiac output).

### lambda_phy (**canonical radionuclide physical decay rate constant**)
- **Type:** paper-named-param
- **Role:** Physical decay rate constant of the radionuclide label (1/time), `ln(2) / T1/2,phys`. Normally `fixed()`. Subtracted as `lambda_phy * <state>` from every labelled state, so the model's amounts and concentrations are physical activities that are NOT decay-corrected; a model that works in decay-corrected units omits it.
- **Source aliases:** `lambda`, `lambda_phy`, `lambda_p`
- **Example models:** `Neira_2021_i131iopofosine.R` (131I, fixed from the ICRP 107 half-life because the paper does not print it), `Kletting_2016_lu177psmaIT_pbpk.R`, `Golzaryan_2025_lu177psmaIT_pbpk.R` (177Lu), `Budiansah_2025_dotatate_pbpk.R` (111In).
- **Notes:** `Kletting_2015_antiCD66_pbpk_model1.R` and `Kletting_2015_antiCD66_pbpk_model2.R` carry the same quantity as `lambdaPhy`, and `Zaid_2021_pb212dotamtate_mouse_pbpk.R` carries one decay constant per nuclide of a decay chain (`lam_pb`, `lam_bia`, `lam_bib`, `lam_tl`).

### frb_<organ> (**canonical residual blood volume fraction**)
- **Type:** paper-named-param
- **Role:** Volume of blood remaining in the named organ after bleeding, as a fraction of that organ's volume. Split by haematocrit into the `<organ>_bc` and `<organ>_plasma` subcompartment volumes. Conventionally sourced from rat tissue-residual-blood measurements.
- **Source aliases:** `residual blood`, `Vre`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### few_<organ> (**canonical extracellular water volume fraction**)
- **Type:** paper-named-param
- **Role:** Extracellular water of the named organ as a fraction of that organ's volume, giving the `<organ>_ew` volume. The intracellular water volume `<organ>_iw` is then usually taken as the remainder of the organ volume once residual blood and extracellular water are removed.
- **Source aliases:** `EW fraction`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### ps_bc_plasma (**canonical blood-cell / plasma permeability-surface area product**)
- **Type:** paper-named-param
- **Role:** Passive permeability-surface area product (L/h) between a compartment's residual blood cells and its residual plasma. Set to a deliberately large value when the source model assumes immediate equilibrium between the two blood phases, which collapses that pair into a single well-stirred space.
- **Source aliases:** `PStc/tp`, `PSrbc2plasma`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_ps_plasma_ew (**canonical vascular-membrane permeability fold multiplier**)
- **Type:** paper-named-param
- **Role:** Passive permeability-surface area product between residual plasma and extracellular water, expressed as a fold-multiple of the compartment's plasma flow (the vascular membrane). Paired with `fold_ps_ew_iw`; when the two differ, the smaller one is rate-limiting, which is what makes a distribution metric saturate as the other is increased.
- **Source aliases:** `FoldPlasmaEw`, `PS/Q`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_ps_ew_iw (**canonical cell-membrane permeability fold multiplier**)
- **Type:** paper-named-param
- **Role:** Passive permeability-surface area product between extracellular and intracellular water, expressed as a fold-multiple of the compartment's plasma flow (the cell membrane). For a typical small molecule the cell membrane is the less permeable of the two, so this is the multiplier a permeability sweep usually varies.
- **Source aliases:** `FoldEwIw`, `PS/Q`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_clint_iw_<compartment> (**canonical intracellular water metabolic-clearance fold multiplier**)
- **Type:** paper-named-param
- **Role:** Metabolic (intrinsic) clearance in the intracellular water of the named compartment, as a fold-multiple of that compartment's plasma flow. Resolved per compartment rather than globally because these papers apply metabolism both to every tissue at once and to a single organ (e.g. the liver) in isolation; setting every compartment to one value recovers the single global multiplier.
- **Source aliases:** `FoldClearanceIW`, `CL/Q`, `CLmet`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_clint_ew_<compartment> (**canonical extracellular water metabolic-clearance fold multiplier**)
- **Type:** paper-named-param
- **Role:** Metabolic (intrinsic) clearance in the extracellular water of the named compartment, as a fold-multiple of that compartment's plasma flow. Resolved per compartment rather than globally because these papers apply metabolism both to every tissue at once and to a single organ (e.g. the liver) in isolation; setting every compartment to one value recovers the single global multiplier.
- **Source aliases:** `FoldClearanceEW`, `CL/Q`, `CLmet`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_clint_plasma_<compartment> (**canonical residual plasma metabolic-clearance fold multiplier**)
- **Type:** paper-named-param
- **Role:** Metabolic (intrinsic) clearance in the residual plasma of the named compartment, as a fold-multiple of that compartment's plasma flow. Resolved per compartment rather than globally because these papers apply metabolism both to every tissue at once and to a single organ (e.g. the liver) in isolation; setting every compartment to one value recovers the single global multiplier.
- **Source aliases:** `FoldClearancePLASMA`, `CL/Q`, `CLmet`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_clint_bc_<compartment> (**canonical residual blood cells metabolic-clearance fold multiplier**)
- **Type:** paper-named-param
- **Role:** Metabolic (intrinsic) clearance in the residual blood cells of the named compartment, as a fold-multiple of that compartment's blood-cell flow. Resolved per compartment rather than globally because these papers apply metabolism both to every tissue at once and to a single organ (e.g. the liver) in isolation; setting every compartment to one value recovers the single global multiplier.
- **Source aliases:** `FoldClearanceRBC`, `CL/Q`, `CLmet`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_uptake (**canonical active uptake transporter fold multiplier**)
- **Type:** paper-named-param
- **Role:** Active uptake transporter clearance carrying drug from extracellular into intracellular water, as a fold-multiple of the compartment's plasma flow. Paired with `fold_efflux`; uptake raises the tissue/plasma partition coefficient and the volume of distribution, efflux lowers both.
- **Source aliases:** `FoldUptake`, `CLew/iw`, `Cluptake`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### fold_efflux (**canonical active efflux transporter fold multiplier**)
- **Type:** paper-named-param
- **Role:** Active efflux transporter clearance carrying drug from intracellular back to extracellular water, as a fold-multiple of the compartment's plasma flow. Paired with `fold_uptake`.
- **Source aliases:** `FoldEfflux`, `CLiw/ew`, `Clefflux`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`

### Kp_<organ> (**canonical dynamic tissue/plasma partition coefficient output**)
- **Type:** paper-named-param
- **Role:** Time-varying tissue/plasma partition coefficient of the named organ: the whole-tissue concentration (total amount across all four subcompartments divided by the total organ volume) divided by the venous plasma concentration. An algebraic **output** of a permeability-limited model, not an input -- which is what distinguishes it from the perfusion-limited `kp_<organ>` input parameter, where the partition coefficient is a fixed constant supplied to the model.
- **Source aliases:** `Kp(t)`, `Kpss`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`
- **Notes:** Capitalised `Kp_` deliberately, to keep the dynamic output visually distinct from the lowercase `kp_<organ>` perfusion-limited input parameter used by e.g. `Gaohua_2012_pregnancy_pbpk_midazolam.R`.

### Vdt (**canonical dynamic volume of distribution output**)
- **Type:** paper-named-param
- **Role:** Time-varying volume of distribution (L/kg): the total drug amount in blood and tissues divided by the venous plasma concentration and body weight. An algebraic output; its pseudo-steady-state value is the reported Vdss. Distinct from the registered `vd` (apparent volume of distribution as a fitted structural parameter) -- `Vdt` is a model prediction that changes over time, `vd` is an input.
- **Source aliases:** `Vd(t)`, `Vdss`
- **Example models:** `Gaohua_2023_permeabilityLimited_pbpk.R`
- **Notes:** Named `Vdt` rather than `vd` precisely so that the two never collide in one model.

---

## Extracorporeal circuit parameters (CRRT / ECMO / apheresis)

Prescription, geometry and transport parameters of an extracorporeal blood circuit carried as *structure* (see the `circuit_*` / `reservoir_*` compartment namespace in `inst/references/compartment-names.md`). Like that namespace these names are modality-neutral, so an ECMO oxygenator or an apheresis column reuses them. The five `q*` flows are the settings a clinician dials into the machine and are exposed as fixed `ini()` entries so a user can re-point a circuit model at a different prescription with `rxSolve(params = ...)` rather than editing the model. Registered 2026-09-02 alongside the compartment family (PMC13274749).

### qbfr (**canonical extracorporeal circuit blood flow rate**)
- **Type:** paper-named-param
- **Role:** Blood flow rate drawn from the patient (or the ex vivo reservoir) through the circuit. Splits on the systemic haematocrit into the red-cell and plasma delivery fluxes.
- **Source aliases:** `Q_BFR`, `BFR`, `blood flow rate`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example), `Gebreyesus_2024_cefazolin.R` (cardiopulmonary-bypass circuit; fixed to an adult cardiac output of 336 L/h, scaled allometrically to body weight and by `fcircuit`)
- **Notes:** Papers print this in mL/min while every other circuit flow is printed in mL/h; convert both to the model's `units$time` and say so in the parameter comment.

### qdia (**canonical dialysate flow rate**)
- **Type:** paper-named-param
- **Role:** Countercurrent dialysate flow rate through a hemofilter or dialyser. Enters the effluent flow, `qeff = qdia + qfil`.
- **Source aliases:** `Q_DIA`, `DIA`, `dialysate flow rate`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Zero for a pure hemofiltration (CVVH) prescription; non-zero for CVVHD and CVVHDF.

### qpbp (**canonical pre-blood pump flow rate**)
- **Type:** paper-named-param
- **Role:** Pre-blood pump replacement fluid flow rate, infused into the blood line upstream of the filter. Dilutes the blood entering the filter, which is why the pre-filter haematocrit is `hct * qbfr / (qbfr + qpbp)`.
- **Source aliases:** `Q_PBP`, `PBP`, `pre-blood pump`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)

### qrep (**canonical replacement fluid flow rate**)
- **Type:** paper-named-param
- **Role:** Total post-filter replacement fluid flow rate. Contributes to the blood-to-dialysate filtration flow `qfil = qpbp + qrep + qpfr` and is subtracted from the return-line flow.
- **Source aliases:** `Q_REP`, `REP`, `replacement fluids`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)

### qpfr (**canonical patient fluid removal rate**)
- **Type:** paper-named-param
- **Role:** Net ultrafiltration rate removed from the patient (fluid removal prescription). Contributes to `qfil` and is subtracted from the return-line flow. Zero in a bench circuit that is not net-removing fluid.
- **Source aliases:** `Q_PFR`, `UFR`, `QUF`, `patient fluid removal`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example); `Eloot_2016_urea.R` and its five protein-bound-solute siblings (net patient ultrafiltration during intermittent hemodialysis, `QUF` = 0.41 L/h held at the cohort mean and gated by `RRT_HEMODIAL_ACTIVE`; it drains the `fluid_balance` state, which shrinks the plasmatic and extraplasmatic volumes in proportion).
- **Notes:** Papers sometimes tabulate the same quantity as `UFR` (ultrafiltration rate); check whether the tabulated number is the *net* patient removal or the *gross* filtrate flow before mapping it here, because the gross flow is `qfil`, not `qpfr`. In a patient-side kinetic model with no circuit (Eloot 2016) `qpfr` is the rate at which the patient's body-fluid volume falls while a session runs; pair it with `qgain` for the interdialytic refill.

### qgain (**canonical interdialytic fluid regain rate**)
- **Type:** paper-named-param
- **Role:** Rate at which a dialysis patient's body-fluid volume is restored between sessions (volume / time), the counterpart of the intradialytic net ultrafiltration `qpfr`. Drives the `fluid_balance` state up while `RRT_HEMODIAL_ACTIVE = 0`.
- **Source aliases:** interdialytic weight gain expressed as a rate.
- **Example models:** `Eloot_2016_urea.R` and its five protein-bound-solute siblings (founding examples; not printed in the paper, set to the weekly ultrafiltrate of the 3 x 4 h schedule spread over the 156 interdialytic hours, 0.41 L/h x 12 h / 156 h, so the weekly fluid balance is zero).
- **Notes:** Schedule-dependent: when a simulation changes the session length or frequency, set `qgain` so that `qgain x interdialytic time = qpfr x dialysis time` per week, otherwise the volumes drift across weeks. Distinct from a fluid-intake covariate such as `FLUID_IN_24H`, which is a daily volume supplied as data rather than a structural rate. Ratified by the maintainers 2026-11-25 with the Eloot 2016 extraction.

### qeff_wt (**canonical weight-normalised CRRT effluent flow rate**)
- **Type:** paper-named-param
- **Role:** Weight-normalised total CRRT effluent flow rate (sum of replacement and filtration/dialysate flows per kg body weight, e.g. L/h/kg), multiplied by `WT` (and gated by `RRT_CRRT_STATUS` or `RRT_CRRT_ACTIVE`) inside `model()` to yield the absolute effluent flow `qeff`. Exposed as a fixed `ini()` parameter when the source fixes a per-kg CRRT prescription rather than carrying per-subject measured effluent flow as a covariate.
- **Source aliases:** `Q (L/h/kg)`, `Flow` -- Wang 2021 Methods ('45 ml/kg/h') and Table 4 ('0.045 * bodyweight fixed').
- **Example models:** `Wang_2021_meropenem.R` (founding example; `0.045 L/h/kg` fixed, multiplied by `WT` and `RRT_CRRT_STATUS`).
- **Notes:** Distinct from the `RRT_CRRT_EFFLUENT_FLOW` covariate (subject-supplied absolute effluent flow in mL/h, used when a paper varies or records per-patient effluent flows as data) and from the unnormalised machine dial flows `qdia` / `qrep` / `qpfr`. Ratified by the maintainers 2026-12-19 with the Wang 2021 meropenem extraction.

### sieving (**canonical extracorporeal hemofilter sieving coefficient**)
- **Type:** paper-named-param
- **Role:** Dimensionless fraction (0 to 1) of unbound/plasma drug cleared across a hemofilter or dialyser membrane during continuous renal replacement therapy, so that extracorporeal clearance is `sieving * qeff` and the fraction `(1 - sieving)` continues into the post-filter return limb.
- **Source aliases:** `SC` -- Wang 2021 Methods Equation 2, Figure 1, and Table 4 ('SC (%)' = 25.7, encoded as the fraction `0.257`).
- **Example models:** `Wang_2021_meropenem.R` (founding example; estimated `0.257`, CVVHDF with AN69 membrane).
- **Notes:** Bare `sc` is reserved as the subcutaneous route stratum level, so the hemofilter sieving coefficient uses `sieving`. Stored as a unitless fraction (0-1) even when a source table prints a percentage. Ratified by the maintainers 2026-12-19 with the Wang 2021 meropenem extraction.

### vreservoir (**canonical ex vivo blood reservoir volume**)
- **Type:** paper-named-param
- **Role:** Volume of the closed-loop blood reservoir of an ex vivo bench circuit; splits on the haematocrit into the `reservoir_plasma` and `reservoir_rbc` volumes.
- **Source aliases:** `reservoir volume`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)

### vfilter (**canonical circuit blood-side volume**)
- **Type:** paper-named-param
- **Role:** Blood-side volume of the circuit's drug-contacting body -- the hemofilter (or oxygenator) together with the tubing prime volume; splits on the mean filter haematocrit into the `circuit_plasma` and `circuit_rbc` volumes.
- **Source aliases:** `filter volume`, `Filter Blood Volume`, `Circuit Blood Volume`, `VCRRT` (Adamiszak 2025 Table 2)
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example), `Adamiszak_2025_ceftaroline.R` (estimated, so carried in the log form `lvfilter = log(2.69)`; the filter compartment lumps plasma and red cells)
- **Notes:** Device product guides tabulate the filter blood volume and the circuit blood volume separately; a model that lumps the tubing into the filter state should carry the *circuit* volume here and say which it used. A device constant is written bare; an estimated volume takes the log form `lvfilter`.

### vdialysate (**canonical hemofilter dialysate-side volume**)
- **Type:** paper-named-param
- **Role:** Dialysate-side volume of a hemofilter or dialyser; the volume of the `circuit_dialysate` state.
- **Source aliases:** `dialysate volume`, `filter prime volume`, `VEffluent` (Adamiszak 2025 Table 2; see the `circuit_dialysate` entry for why that paper's "effluent" volume belongs here)
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example), `Adamiszak_2025_ceftaroline.R` (estimated, log form `lvdialysate = log(0.60)`)

### vpostfilter (**canonical circuit post-filter return-limb volume**)
- **Type:** paper-named-param
- **Role:** Volume of the `circuit_postfilter` state -- the blood-side return limb between the device body and the patient. Sets the post-filter-to-patient return rate constant `qbfr / vpostfilter` and the post-filter concentration `circuit_postfilter / vpostfilter`.
- **Source aliases:** `VPost-filter`, `Vpost` -- Adamiszak 2025 Table 2 and mlxtran; `V2` -- Wang 2021 Methods and Table 4 ('0.025 fixed', volume of the post-CRRT pipeline).
- **Example models:** `Adamiszak_2025_ceftaroline.R` (founding example; estimated, log form `lvpostfilter = log(1.15)`), `Wang_2021_meropenem.R` (fixed device constant `vpostfilter = fixed(0.025)` L)
- **Notes:** Written bare as a device constant and as `lvpostfilter` when estimated, like `vfilter` / `lvfilter`. `Sime_2019b_ceftolozane.R` also uses the name `lvpostfilter`, for the volume of its paper-specific empirical `postfilter` compartment (~18 L, exchanging with the peripheral compartment); that is a fitted body-side volume, not a circuit limb.

### safilter (**canonical hemofilter membrane surface area**)
- **Type:** paper-named-param
- **Role:** Semipermeable membrane surface area of a hemofilter, dialyser or oxygenator. Enters the diffusive membrane transfer term `dfilter * safilter / thfilter`.
- **Source aliases:** `SA`, `Membrane Surface Area`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Printed in m2 by device product guides; carry it in whatever length unit makes `dfilter * safilter / thfilter` come out in the model's flow units, and record the conversion in the parameter comment.

### thfilter (**canonical hemofilter membrane thickness**)
- **Type:** paper-named-param
- **Role:** Semipermeable membrane (fiber wall) thickness of a hemofilter, dialyser or oxygenator; the diffusion path length in `dfilter * safilter / thfilter`.
- **Source aliases:** `h`, `membrane thickness`, `Fiber Wall Thickness`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)

### dfilter (**canonical membrane diffusion coefficient**)
- **Type:** paper-named-param
- **Role:** Diffusion coefficient of the drug across the hemofilter membrane (area / time). Together with `safilter` and `thfilter` it sets the diffusive permeability-surface product that drives drug from circuit plasma into the dialysate down the unbound concentration gradient.
- **Source aliases:** `D`, `MembraneDiffusionCoefficient`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Usually an *estimated* quantity (optimized against ex vivo circuit data) rather than a device constant, so it is drug-specific as well as filter-specific.

### thmonolayer (**canonical cell-monolayer thickness**)
- **Type:** paper-named-param
- **Role:** Thickness of a cell monolayer (length) across which a diffusion PDE is solved by the method of lines; the grid spacing is `thmonolayer / N` for an `N`-node `monolayer_slab<n>` chain. The barrier-tissue sibling of `thfilter`.
- **Source aliases:** `H` -- Tarnoki-Zach 2023 Table 3 (um).
- **Example models:** `TarnokiZach_2023_tb501_invitro.R` (founding example; 10 um, fixed from histology)

### perminsert (**canonical transwell insert-membrane permeability**)
- **Type:** paper-named-param
- **Role:** Diffusive permeability (length / time) of the porous transwell insert membrane that carries a cell monolayer, acting at the basal face between the monolayer and the basolateral medium: flux = `perminsert * sainsert * (C_basal / kp_monolayer - Cbasolateral)`. The device sibling of `permrbc`.
- **Source aliases:** `P0` -- Tarnoki-Zach 2023 Table 3 and Equation 21 (mm/h).
- **Example models:** `TarnokiZach_2023_tb501_invitro.R` (founding example; 5.33 mm/h, fixed from a cell-free insert run)
- **Notes:** Measured from a cell-free insert, so it is device- and drug-specific but not cell-specific. Carry it in the units the paper prints and convert to the model's flow units in `model()`, recording the conversion in a comment.

### sainsert (**canonical transwell insert-membrane area**)
- **Type:** paper-named-param
- **Role:** Growth (and exchange) area of a transwell insert membrane, i.e. the cross-sectional area of the cell monolayer and of the insert membrane beneath it. Multiplies every per-area flux of the barrier model (diffusive conductance, insert permeability, per-area metabolism). The device sibling of `safilter`.
- **Source aliases:** `A` -- Tarnoki-Zach 2023 Sections 2.2 and 3.3 (cm^2).
- **Example models:** `TarnokiZach_2023_tb501_invitro.R` (founding example; 0.6 cm^2)

### v_apical, v_basolateral (**canonical transwell media volumes**)
- **Type:** paper-named-param
- **Role:** Volumes of the well-mixed `apical` and `basolateral` media of a transwell assay, so that `Capical = apical / v_apical` and `Cbasolateral = basolateral / v_basolateral`. Usually device constants fixed from the protocol.
- **Source aliases:** `V_a`, `V_b` -- Tarnoki-Zach 2023 Equation 17 and the deposited `cell-sim-4` notebook (as heights `h_a`, `h_b` times the insert area).
- **Example models:** `TarnokiZach_2023_tb501_invitro.R` (founding example; 0.5 mL and 1.7 mL)
- **Notes:** The basolateral volume is the well-mixed medium of the transport model; a separate sampling sub-volume (Tarnoki-Zach 2023 Equation 17, 110 uL) belongs to a sampling model and is not this parameter.

### krbc (**canonical red-cell to plasma concentration ratio**)
- **Type:** paper-named-param
- **Role:** Equilibrium ratio of the drug concentration in red blood cells to that in plasma; the target of the permeability-limited plasma / red-cell exchange, `flux = PS * (C_plasma - C_rbc / krbc)`. Related to the blood-to-plasma ratio by `B:P = krbc * hct + 1 - hct`.
- **Source aliases:** `K_rbc`, `Partition coefficient (blood cells/plasma)`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example), `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R` (`krbc <- fixed(0.08)` for cefazolin, `krbc_van <- fixed(0.333)` for vancomycin)
- **Notes:** PK-Sim and similar platforms compute this internally from lipophilicity and the red-cell composition rather than exposing it as an input; when extracting from such a paper, evaluate the platform's own stored formula rather than substituting a literature blood-to-plasma ratio, and check the implied B:P against the published value.

### thalf_eq_rbc (**canonical red-cell partitioning equilibration half-time**)
- **Type:** paper-named-param
- **Role:** Equilibration half-time of drug partitioning between plasma water (non-cellular fluid) and erythrocytes, in time units (`keq_rbc = log(2) / thalf_eq_rbc`). Pairs with [[krbc]] (erythrocyte-to-plasma partition coefficient).
- **Source aliases:**
  - `TEQ_RBC_CEF` -- O'Hanlon 2024 Methods ('equilibration half-time of cefazolin/red blood cell partitioning was assumed to be 5 min') and Data S1 (`TEQ_RBC_CEF = 5/60 ; H`).
- **Example models:** `OHanlon_2024_cefazolin_vancomycin_cpbdevice.R` (`thalf_eq_rbc <- fixed(5)` min).
- **Notes:** Ratified by the maintainers 2026-12-19. Distinct from [[lthalf_off]] (dissociation from a saturable binding site) and [[lthalf_abs]] (depot absorption).

### permrbc (**canonical plasma to red-cell membrane permeability**)
- **Type:** paper-named-param
- **Role:** Membrane permeability (length / time) governing passive diffusion of drug between plasma and red blood cells. Multiplied by the exchange surface area and the fraction unbound to give the permeability-surface product.
- **Source aliases:** `P (plasma->blood cells)`, `P (blood cells->plasma)`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** For small molecules the resulting permeability-surface product is typically orders of magnitude larger than the blood flow, so the two phases stay at equilibrium; carrying the exchange explicitly rather than assuming instant equilibrium keeps the assumption visible and testable.

### satovrbc (**canonical red-cell exchange area per unit red-cell volume**)
- **Type:** paper-named-param
- **Role:** Effective plasma / red-cell exchange surface area per unit red-cell volume (inverse length). Multiplied by the haematocrit and the compartment volume it gives the exchange surface area for `permrbc`.
- **Source aliases:** `A_to_V_bc`, `Surface/Volume ratio (blood cells)`
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Platform implementations fold a fixed accessibility factor into this constant (Open Systems Pharmacology multiplies the geometric surface-to-volume ratio by 0.6); record whether the registered value is the geometric ratio or the effective one.

### vmaxcrrt (**canonical maximum circuit adsorption rate**)
- **Type:** paper-named-param
- **Role:** Maximum rate (amount / time) of the saturable drug-loss process in an extracorporeal circuit -- adsorption to the membrane and tubing plus any filter clearance and degradation not modelled separately -- in `vmaxcrrt * C / (C + kmcrrt)`.
- **Source aliases:** `V_max` (McKnite 2026 Results 3.3 and MoBi reaction `MidazolamDegradation`)
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Kept distinct from the registered `vmax` (metabolic Michaelis-Menten maximum rate) because it is a *device* property, drug- and circuit-specific rather than enzyme-specific, and because a circuit model may need both at once when the module is grafted onto a body model that metabolises the drug. Pairs with [[kmcrrt]].

### kmcrrt (**canonical circuit adsorption half-saturation concentration**)
- **Type:** paper-named-param
- **Role:** Concentration at which the saturable circuit drug-loss process runs at half its maximum rate, in `vmaxcrrt * C / (C + kmcrrt)`. The low-concentration limit `vmaxcrrt / kmcrrt` is the effective first-order circuit clearance and is the quantity to compare against the flow-limited filter clearance `fu * qeff`.
- **Source aliases:** `K_m` (McKnite 2026 Results 3.3 and MoBi reaction `MidazolamDegradation`)
- **Example models:** `McKnite_2026_midazolam_crrt.R` (founding example)
- **Notes:** Papers report this in molar units (pmol/mL, umol/L) even when the model is built in mass units; convert with the molecular weight and record the arithmetic in the parameter comment. Pairs with [[vmaxcrrt]].

### fcircuit (**canonical scaling factor on an extracorporeal circuit's volume and flow**)
- **Type:** paper-named-param
- **Role:** Unitless factor that multiplies both the volume and the exchange flow of a lumped extracorporeal-circuit compartment, scaling a nominal circuit (a priming volume and a blood flow) to the fraction that exchanges with the modelled plasma: `vcircuit <- CIRCUIT_PRIME_VOL * fcircuit`, `qcircuit <- qbfr * (WT / 70)^0.75 * fcircuit`.
- **Source aliases:** `THETA(8)`, `Scaling factor for the CPB compartment` (Gebreyesus 2024 Table 3 and Supplementary Material S3)
- **Example models:** `Gebreyesus_2024_cefazolin.R` (founding example; estimated at 0.679, which the authors read as the plasma proportion of whole blood)
- **Notes:** Ratified by the maintainers 2026-11-06 (PMC11881764). Carried bare, like `fdepot`, because it is estimated without between-subject variability on a bounded scale. Distinct from `hct` (a measured haematocrit; a value of 1 - `hct` would be a derived plasma fraction, not an estimate), from `krbc` (a red-cell partition ratio) from the `sf<n>` Kpu scaling factors, whose entry forbids reuse for a generic scaling factor, and from the `f<matrix>` concentration ratios (`circuit` is not a sampled matrix; nothing is measured in it). One factor scales both volume and flow, so the circuit's exchange rate constant out of the circuit (`qcircuit / vcircuit`) does not depend on it; a paper that scales the two separately needs two parameters.

## Neural-ODE (NODE) network parameters

### nn_w1_rc_1, nn_w1_rc_2, nn_w1_rc_3, nn_w1_rc_4, nn_w1_rc_5 (**canonical NODE input-to-hidden weights, response-compartment production network**)
- **Type:** paper-named-param
- **Role:** Input-to-hidden-layer weights of the five-neuron network that replaces the production term of an indirect-response (`rc` = response-compartment) model. Unitless. In the pmxNODE encoding the weight enters as `-(w^2)`, i.e. squared and negated to enforce a monotone-decreasing response, so only the magnitude is identifiable.
- **Source aliases:**
  - `Wrc_11` .. `Wrc_15` -- pmxNODE / Monolix names in the Braem 2026 Data S2 deposit.
- **Example models:** `Bram_2026_warfarin_node.R`.

### nn_b1_rc_1, nn_b1_rc_2, nn_b1_rc_3, nn_b1_rc_4, nn_b1_rc_5 (**canonical NODE hidden-layer biases, response-compartment production network**)
- **Type:** paper-named-param
- **Role:** Hidden-layer biases of the same five-neuron network. Unitless.
- **Source aliases:**
  - `brc_11` .. `brc_15` -- pmxNODE / Monolix names in the Braem 2026 Data S2 deposit.
- **Example models:** `Bram_2026_warfarin_node.R`.

### nn_w2_rc_1, nn_w2_rc_2, nn_w2_rc_3, nn_w2_rc_4, nn_w2_rc_5 (**canonical NODE hidden-to-output weights, response-compartment production network**)
- **Type:** paper-named-param
- **Role:** Hidden-to-output-layer weights of the same five-neuron network. These carry the units of the quantity the network returns -- here a production rate, so response units per time.
- **Source aliases:**
  - `Wrc_21` .. `Wrc_25` -- pmxNODE / Monolix names in the Braem 2026 Data S2 deposit.
- **Example models:** `Bram_2026_warfarin_node.R`.

### nn_beta_rc (**canonical NODE softplus sharpness, response-compartment production network**)
- **Type:** paper-named-param
- **Role:** Sharpness parameter of the softplus activation `softplus(x) = log(1 + exp(beta * x)) / beta`, which approaches a rectified linear unit as beta grows. Unitless, and normally fixed rather than estimated.
- **Source aliases:**
  - `beta` -- Braem 2026 Supporting Information Equation 2.
- **Example models:** `Bram_2026_warfarin_node.R` (`nn_beta_rc = fixed(20)`, the pmxNODE default).

### lcl_dosemin, lcl_dosespan, lcl_dose50, cl_dosemin, cl_dosespan, cl_dose50 (**canonical dose-dependent apparent-clearance family**)
- **Type:** paper-named-param
- **Role:** The three parameters of an apparent clearance that is a saturating DECREASING function of the administered dose, `cl <- cl_dosemin + cl_dosespan - cl_dosespan * doseAbove / ((cl_dose50 - <truncation>) + doseAbove)`. `cl_dosemin` is the high-dose asymptote and carries clearance units; `cl_dosespan` is the span removed as dose rises, from the low-dose maximum `cl_dosemin + cl_dosespan` down to the asymptote, and carries the same clearance units; `cl_dose50` is the dose removing half the span and carries dose units. Log-transformed in `ini()` as the `l`-prefixed forms, bare inside `model()`. The `cl_` prefix is load-bearing: it keeps a clearance-shape parameter distinct from the PD half-maximal names.
- **Source aliases:**
  - `TVCLmin/F`, `TVCLdelta/F`, `dose50` -- Bihorel 2017 Eq. 1 and Table 2 ("the typical difference between the typical minimum apparent elimination clearance and the typical maximum apparent elimination clearance", "the typical half-inhibitory dose").
- **Example models:** `Bihorel_2017_LY2510924.R` (founding example -- `cl_dosemin = 4.75 L/h`, `cl_dosespan = 12.9 L/h`, `cl_dose50 = 3.60 mg` fixed; apparent clearance falls from 17.65 L/h at doses of 1 mg/day and below to 5.40 L/h at 50 mg/day in an 80.1 kg patient).
- **Notes:** Ratified 2026-09-21 (PMC5613202). This is a nonlinearity on the DOSE axis, not the concentration axis, so it is not a Michaelis-Menten elimination and must not be expressed with `vmax` / `km`; the founding paper chose it precisely because its noncompartmental analysis showed clearance falling with dose while distribution volumes stayed flat, and it is an empirical description of a saturable plus a nonsaturable elimination pathway acting together. `span` follows the `cl_matspan` precedent so the middle parameter cannot be misread as a total clearance -- it is a difference between two clearances, and adding it to `cl_dosemin` rather than estimating the maximum independently is what guarantees the function decreases. Reusing the registered `led50` for the half-effect dose was declined because every prior use of `ed50` is a PD or bioavailability one and the axis-agnostic wording of that entry would have let a PK disposition parameter and a PD potency parameter share a name. Expressing the dose dependence through the `e_<cov>_<param>` covariate-effect grammar was also declined because `cl_dosespan` carries clearance units rather than being a dimensionless coefficient, which is not what that grammar means. The truncation dose (1 mg in the founding model, the lowest dose studied) belongs in `model()` as the rectifier on the dose excess, not in a fourth parameter.

### fdepot_dosespan, fdepot_dosehill (**canonical span and steepness of a saturable dose-dependent bioavailability**)
- **Type:** paper-named-param
- **Role:** With [[lfdepot_dose50]], the parameters of a bioavailability that falls from 1 as the dose rises above a reference dose, `f(depot) <- 1 - fdepot_dosespan * doseAbove^fdepot_dosehill / (doseAbove^fdepot_dosehill + fdepot_dose50^fdepot_dosehill)` with `doseAbove <- max(DOSE_<DRUG>_<UNITS> - <reference dose>, 0)`. `fdepot_dosespan` is the maximal reduction (unitless, between 0 and 1), `fdepot_dose50` the dose excess giving half of it (dose units) and `fdepot_dosehill` the steepness (1 gives the hyperbolic form). Founding use: Ernest 2023 supplement Eq. S12 for pyrazinamide and pretomanid in mice. The same names serve a bioavailability that RISES with dose from a zero-dose value `fdepot`, `f(depot) <- fdepot + fdepot_dosespan * DOSE_<DRUG>_<UNITS> / (fdepot_dose50 + DOSE_<DRUG>_<UNITS>)`, where `fdepot_dosespan` is then the maximal increase and is not bounded by 1 (Shearer 2024).
- **Source aliases:**
  - `FDIF`, `FD50`, `gamma` -- Ernest 2023 supplement Eq. S12 and Table 1 (`Fdif`, `FD50`, `gamma`).
  - `Fmax`, `D50` -- Shearer 2024 Supplementary Table S2 ('Fmax 2 fixed', 'D50, mg 150 fixed').
- **Example models:** the Ernest 2023 pyrazinamide and pretomanid mouse models (founding examples; pyrazinamide `fdepot_dosespan` = 0.574, `fdepot_dose50` = 18.2 mg/kg above a 7 mg/kg reference, hyperbolic; pretomanid `fdepot_dosespan` = 1 and `fdepot_dosehill` = 1, both fixed, `fdepot_dose50` = 363 mg/kg), `Shearer_2024_nirogacestat.R` (rising form; `fdepot` = 0.171, `fdepot_dosespan` = 2, `fdepot_dose50` = 150 mg, all fixed, no reference dose).
- **Notes:** Ratified by the maintainers 2026-12-10. `span` follows [[cl_dosespan]]: it is a difference between two bioavailabilities (1 and the high-dose asymptote), not a bioavailability. Deliberately not `fdepot_dosemax`, which is already the numerator constant of the Lanke form above and carries dose units. The reference dose is the truncation of the dose excess and is written as a literal in `model()`, as the dose-dependent clearance family does, not carried as a parameter.

### lfdepot_dose50, lfdepot_dosemax, fdepot_dose50, fdepot_dosemax (**canonical dose-dependent relative-bioavailability family**)
- **Type:** paper-named-param
- **Role:** The two dose-scale constants of a relative bioavailability that falls continuously with the amount administered, `f(<cmt>) <- fdepot_dosemax / (fdepot_dose50 + DOSE_<DRUG>_MG)`. Both carry dose units (mg). `fdepot_dose50` is the constant in the denominator and `fdepot_dosemax` the constant in the numerator; the relative bioavailability equals 1 at the dose `fdepot_dosemax - fdepot_dose50`, which the founding paper places at its lowest dose so that every other dose is scaled relative to it. Log-transformed in `ini()` as the `l`-prefixed forms, bare inside `model()`.
- **Source aliases:**
  - `Dose50`, `Dosemax` -- Lanke 2019 Equation 4 and Table 3. The paper's gloss ("the dose at which F1 is 50%", "the highest dose at which F1 is lowest") does not describe the fitted function: it decreases monotonically with no minimum, and with the published values it reaches 0.5 at 198 mg, not at `Dose50`.
- **Example models:** `Lanke_2019_tolvaptan.R` (founding example -- `fdepot_dose50 = 166 mg`, `fdepot_dosemax = 182 mg`, each with exponential IIV; relative bioavailability 1.006 at 15 mg, 0.636 at 120 mg), `Shearer_2024_nirogacestat.R` (`fdepot_dose50` = 150 mg fixed, the half-effect dose of the rising saturable form of [[fdepot_dosespan]]).
- **Notes:** The name follows the `<param>_dose50` grammar of the dose-dependent clearance family `lcl_dosemin` / `lcl_dosespan` / `lcl_dose50` above, on the `lfdepot` base, so the two dose-axis families read alike. The `fdepot` base keeps `dose50` from being read as a PD potency (`led50`) and binds both constants to bioavailability even when, as in the founding model, the dose enters `central` directly by zero-order input and there is no `depot` state. The dose is the amount of the current administration, carried in a `DOSE_<DRUG>_<UNITS>` covariate column, not `podo()`.

### lfdepot_max, fdepot_max (**canonical maximum oral bioavailability fraction in saturable dose-dependent absorption**)
- **Type:** paper-named-param
- **Role:** Dimensionless maximum (zero-dose asymptotic) oral bioavailability fraction in a saturable dose-dependent bioavailability relationship of the form `F = fdepot_max * (1 - DOSE / (DOSE + fdepot_dose50))`. Log-transformed in `ini()` as `lfdepot_max` (optionally stratified with registered population levels such as `lfdepot_max_patient` and `lfdepot_max_hv`), bare inside `model()` as `fdepot_max`. Pairs with `lfdepot_dose50` / `fdepot_dose50`.
- **Source aliases:**
  - `Fsus,max`, `FMAXHVFED`, `FMAXPAT` -- Chen 2023 Table 2 (`Fsus,max = 0.429` in patients) and mmc1.docx NONMEM control stream (`THETA(7) = 0.633 FIX` in fed HV, `THETA(11)` in patients).
  - `Bmax` -- Kim 2020 Table 2 (`Bmax = 1.6`, relative bioavailability extrapolated to zero dose).
- **Example models:** `Kim_2020_CKD_519.R` (`lfdepot_max = log(1.6)` for CKD-519 saturable relative bioavailability), `Chen_2023_posaconazole.R` (`lfdepot_max_patient = log(0.429)` and `lfdepot_max_hv = fixed(log(0.633))` paired with `lfdepot_dose50 = fixed(log(1390))` mg).
- **Notes:** Ratified 2026-12-19 alongside `Chen_2023_posaconazole.R`. Distinct from `lfdepot_dosemax`, which carries dose units (mg) in the Lanke 2019 `Dosemax / (Dose50 + DOSE)` formulation rather than being a dimensionless maximum bioavailability fraction.

### lkpc_cell, lkcp_cell, kpc_cell, kcp_cell (**canonical reversible precursor-pool to circulating-cell transfer rate constants**)
- **Type:** paper-named-param
- **Role:** The two first-order rate constants (1 / time) of a REVERSIBLE cell exchange between a precursor pool and the circulating compartment of a precursor-dependent indirect-response model. `kpc_cell` moves cells from the pool to blood (`precursor1` to `circ`) and is the limb that carries the drug effect in a mobilisation model; `kcp_cell` returns cells from blood to the pool, representing tissue recapture. Log-transformed in `ini()`, bare inside `model()`. Pairs with `lkout` (elimination of the circulating pool) and `lrbase` (the circulating baseline), and the drug-free initial conditions are `circ(0) <- rbase` and `precursor1(0) <- rbase * (kout + kcp_cell) / kpc_cell`.
- **Source aliases:**
  - `Kpc`, `Kcp` -- Bihorel 2017 Figure 1 and Eq. 5 ("first-order rate of transfer of CD34+ cells from the pool to the response compartment", "from the response back to the pool compartment").
- **Example models:** `Bihorel_2017_LY2510924.R` (founding example -- `kpc_cell = 42.4e-6 1/h`, `kcp_cell = 0.185 1/h` for CD34+ progenitor cells mobilised by the CXCR4 antagonist LY2510924).
- **Notes:** Ratified 2026-09-21 (PMC5613202). The `_cell` suffix is mandatory and is the whole point of the names: `kpc` and `kcp` are ALREADY canonical in this register for a drug's central-to-peripheral micro-rate constants, and the founding model carries a drug peripheral compartment in the same file, so the unsuffixed symbols would give one name two meanings a few lines apart. Naming the limbs after the biology instead (`lkmob` / `lkhome`) was declined in favour of preserving a one-to-one map onto the source table's row labels, which keeps the source trace checkable by eye; the direction is recorded in each `label()`. Reusing `lktr` for the forward limb was also declined because `ktr` everywhere else in this register is an UNSTIMULATED absorption or maturation transit rate, whereas here the forward limb carries the entire drug effect. Distinguish from the strictly one-way Friberg-style chains (`ktr` into `circ`), which have no return limb at all: the return limb is what gives this family its tolerance and rebound behaviour.

### lksig, ksig (**canonical first-order build-up rate of an empirical latent stimulatory signal**)
- **Type:** paper-named-param
- **Role:** First-order rate constant (1 / time) governing the build-up of a dimensionless latent `signal` state that saturates at 1, `d/dt(signal) <- ksig * <gate> * (1 - signal)` with `signal(0) <- 0`. The state stands in for a stimulatory influence whose true driver is unmeasured or unidentifiable, and its magnitude is carried separately by an `sstim_signal_<target>` factor. Log-transformed in `ini()`, bare inside `model()`.
- **Source aliases:**
  - `Kt` -- Bihorel 2017 Eq. 5 and Table 2 ("the first-order signal transit rate, which is null for patients which were not enrolled in Study CXAC").
- **Example models:** `Bihorel_2017_LY2510924.R` (founding example -- `ksig = 0.00804 1/h`, a 124 h time constant giving a signal that is essentially saturated about 20 days after the start of therapy, matching the paper's stated steady state).
- **Notes:** Ratified 2026-09-21 (PMC5613202). Deliberately NOT `lktr`, despite the founding paper calling `Kt` a "signal transit rate": `ktr` in this register is an absorption or maturation transit rate constant moving mass through a chain, whereas this moves no mass at all and the state it fills is a dimensionless switch. Use this only when the paper genuinely leaves the driver unidentified -- when the driver IS measured or dosed, model it (a co-medication K-PD compartment, a time-varying covariate) rather than hiding it behind an empirical signal. The founding authors are explicit that the construct is "largely empirical" and warn against extrapolating it outside the conditions it was fitted in; carry that warning into any model that reuses the family.

### lvr, vr (**canonical medium-to-initial-cell volume ratio of an in vitro drug-uptake model**)
- **Type:** paper-named-param
- **Role:** Dimensionless ratio of the culture-medium volume to the initial pooled intracellular (cell) volume, `vr = VM / VC(0)`, in an in vitro model where drug exchanges first-order between a `medium` and an `intracellular` concentration state. It scales the transfer terms so that the exchange between the two spaces conserves drug amount: the uptake term into cells is multiplied by `vr / vcRel` and the efflux term into the medium by `vcRel / vr`, where `vcRel = VC(t) / VC(0)`. Log-transformed in `ini()`, bare inside `model()`.
- **Source aliases:**
  - `VR` -- Wanika 2024 Eq 5 (`VM = VC(0) * VR`) and Table 2.
- **Example models:** `Wanika_2024_alectinib.R`, `Wanika_2024_crizotinib.R`, `Wanika_2024_erlotinib.R`, `Wanika_2024_gefitinib.R` (founding examples; `vr` 3.2-4.2 across the four TKIs, with the uptake and efflux constants named as `k_<from>_<to>` family members `k_medium_intracellular` / `k_intracellular_medium`).
- **Notes:** Expressing the medium volume as a ratio lets the absolute initial cell volume cancel out of the equations, so no cell-volume input is needed. Not a volume of distribution and not a partition coefficient: it is a fixed experimental geometry (estimated in the founding example because the per-well cell volume was unknown), so do not reuse `lvc`, `lvp` or a `kp_<tissue>` name for it. The states `medium` and `intracellular` are paper-specific compartments, as in `Mody_2023_doxorubicin_dexrazoxane_jimt1.R`.

### lcorr_urine_vol, corr_urine_vol (**canonical estimated correction factor on a measured urine collection volume**)
- **Type:** paper-named-param
- **Role:** Unitless multiplier applied to the *measured* urine volume of a collection interval in the urinary-concentration observation equation, `Curine <- urine / (URINE_VOL_INTERVAL / 1000 * corr_urine_vol)`. It absorbs a systematic under- or over-recovery of the collected volume (urine lost in or evaporated from a diaper, incomplete voiding) so that the modelled excreted amount and the measured concentration reconcile. Log-transformed in `ini()`, bare inside `model()`; a per-sample random effect takes the IIV name `etalcorr_urine_vol`.
- **Source aliases:**
  - `THETA(18)` / "urine volume correction factor" -- Wu 2023 Table II and supplementary control stream (`S5 = UVOL*THETA(18)*EXP(ETA(7))`, the same scale on `S6`..`S8`).
- **Example models:** `Wu_2023_paracetamol.R` (founding example -- `corr_urine_vol = 3.62` with 138.4% CV inter-sample variability, applied to the diaper urine volume of preterm neonates; the factor is shared by the urinary paracetamol, glucuronide, sulfate and oxidative-metabolite observables).
- **Notes:** Ratified 2026-11-06 (PMC10547636). Deliberately NOT a member of `cal_slope_<assay>`: that family maps one assay's prediction onto another assay's scale, whereas this factor corrects a measured covariate volume that divides the prediction, so expressing it as a calibration slope would need the reciprocal of the printed value and would misdescribe the quantity. Distinct from `URINE_VOL_INTERVAL` (the measured volume itself, a covariate column) and from `urprod` (an estimated urine-production RATE that integrates a modelled `urine_vol` state when no volume was measured).

### greco_alpha (**canonical signed Greco URSA drug-drug interaction parameter**)
- **Type:** paper-named-param
- **Role:** Signed dimensionless drug-drug interaction parameter (`alpha`) of the Greco Universal Response Surface Approach (URSA) two-drug interaction equation (Greco et al. 1995, Pharmacol Rev 47:331-385): `1 = D1/(EC50,1 * x^(1/m1)) + D2/(EC50,2 * x^(1/m2)) + greco_alpha * D1 * D2 / (EC50,1 * EC50,2 * x^(1/(2*m1) + 1/(2*m2)))`, where `x = (Econ - E)/E` for inhibitory surfaces. `greco_alpha > 0` denotes synergy (95% CI excluding 0), `greco_alpha = 0` denotes Loewe additivity (or 95% CI crossing 0), and `greco_alpha < 0` denotes antagonism. Kept on the natural (untransformed) scale because it is signed.
- **Source aliases:**
  - `alpha` -- Greco 1995 Eq. 14; Franco 2023 Section 2.4 Eq. 1 and Table 2.
- **Example models:** `Franco_2023_uv4b_eidd1931_beta.R` (`greco_alpha = 18.08`), `Franco_2023_uv4b_eidd1931_omicron.R` (`greco_alpha = 25.54`), `Franco_2023_uv4b_eidd1931_delta.R` (`greco_alpha = 2.576`).
- **Notes:** Ratified by the maintainers 2026-12-19 (PMC10224493). Uses the model-family prefix `greco_` following the `gomp_alpha_<bm>` precedent so that the parameter cannot collide with the log-transformed hybrid distribution rate constant `lalpha` (`alpha`).
