# Parameter naming for nlmixr2lib models

> **This file is the naming CONVENTIONS, not the list of registered names.** The list is
> `data-raw/registers/parameters/`, one YAML file per entry, which is what
> `checkModelConventions()` enforces. A name absent from this file may still be
> registered, so check the register before concluding a name is new:
> `grep -rl '^- <name>$' data-raw/registers/parameters/`. The names below appear only to
> illustrate a rule.

**Machine-readable source of truth:** `data-raw/registers/parameters/` in the `nlmixr2lib` package -- one YAML file per entry, validated against that directory's `_schema.yaml`. `buildYamlDb()` compiles it into the `parameterRegister` package data, which seeds the canonical `pkParams`, `pkBareParams`, and `paperNamedParams` lists used by `checkModelConventions()`. New canonical parameter names MUST be added there. This skill reference is the user-facing summary of them. Companion references: `vignettes/create-model-library.Rmd` (narrative). Covers structural PK parameters, transform prefixes, fixed parameters, IIV, covariate-effect parameters, endogenous / mechanistic parameters, residual error, and file-level metadata.

**Stop-and-ask gate (Phase 1 pre-flight + Phase 3 drafting).** A name this document does not carry takes one of three routes, chosen by how far the concept reaches -- not by how many names are involved:

- **A concept another paper would also need** -- file a sidecar BEFORE writing the model file. Propose: the canonical name (with `l` prefix if log-transformed), its role (one sentence), source paper's local name(s) it would replace, why it isn't an alias of an existing canonical (e.g., why this isn't just `cl_ss` / `cl_time` / `cl_renal` / `cl_nonrenal` under a different label), and any cross-precedent in existing registered model files. Wait for operator approval before committing.
- **This paper's own mechanism, which no other model will reuse** -- do NOT sidecar. Declare it in `paper_specific_parameters` in the model file; see § "Paper-specific parameters" below. A mechanistic QSP or PBPK paper contributes tens to hundreds of these, and sidecaring them one at a time is neither expected nor wanted.
- **A trivial notation difference** (case-only, NONMEM `V1`/`V2`/`V3` → `vc`/`vp`/`vp2`, paper's `Kel` → canonical `kel`) -- translate silently; no sidecar.

Whichever route applies, the name must end up registered, declared, or renamed before the model is committed: `checkModelConventions()` reports an `ini()` name that is none of the three as an **error** (category `unregistered_parameter`), and SKILL.md Phase 6 step 4 treats that error as a hard pre-push gate.

## Spelling rule: a short stem, then whole words

A name is a short registered stem followed by words written in full, lower case,
with `_` between them: `v_blood`, `q_brain`, `cl_hepatic`, `lka_depot2`.

1. **The stem stays short.** `v`, `q`, `cl`, `clint`, `k`, `kp`, `ps`, `vmax`,
   `km`, with the `l` / `logit` / `probit` transform prefix in front.
2. **Everything after the stem is spelled out**: organ, tissue, barrier, cell,
   drug and process. `kp_bone_marrow`, not `kp_bm`; `cl_nonrenal`, not
   `cl_nonren`; `lkfeces`, not `lkfec`.
3. **Three short forms are kept because they are the usual word:** `csf`, `bbb`
   and `rbc`.
4. **Name the place, never a number.** The second depot's absorption rate is
   `lka_depot2`, not `lka2`. The registered `vp2` / `q2` peripheral series is the
   one exception.
5. **Take the meaning from the source's definition of the parameter, not from its
   symbol.** The same symbol means different things in different papers: `VBC`
   is a blood volume in one and a brain volume in another. The label's unit
   settles the stem: a rate in 1/time is `k_`, not `q_`.

| Quantity | Name | Unit |
|---|---|---|
| Volume of a place | `v_<place>` | volume |
| Organ volume as a fraction of body weight | `fvol_<organ>` | unitless |
| Vascular volume as a fraction of an organ | `fvasc_<organ>` | unitless |
| Blood flow to a place | `q_<place>` | volume/time |
| Organ blood flow as a fraction of cardiac output | `fq_<organ>` | unitless |
| Clearance by a route or organ | `cl_<route>`, intrinsic `clint_<organ>` | volume/time |
| Ratio of one route's clearance to the parent's | `clrat_<metabolite>` | unitless |
| Tissue:plasma partition | `kp_<tissue>`, unbound `kpu_`, unbound:unbound `kpuu_` | unitless |
| Tissue:blood partition, or another reference phase | `pc_<tissue>` | unitless |
| Permeability-surface area product | `ps_<barrier>` | volume/time |
| Permeability as a fraction of tissue blood flow | `pa_<tissue>` | unitless |
| Rate constant between two places | `k_<from>_<to>` | 1/time |

| Source symbol | Name |
|---|---|
| `VBC`, defined as blood volume | `v_blood` |
| `VBC`, defined as brain volume, as a fraction of body weight | `fvol_brain` |
| `QBR`, brain blood flow | `q_brain` |
| `KA2`, absorption from the second depot | `lka_depot2` |
| `PLI`, liver:plasma ratio | `kp_liver` |
| `KFEC`, faecal excretion | `lkfeces` |
| `VLI/BW`, liver volume as a body-weight fraction | `fvol_liver`, never `fv_liver` |

The registers hold the canonical lists: `data-raw/registers/parameters/` for
stems and families, `data-raw/registers/compartments/` for the names of
places. Use the place name found there. A name that belongs to one model only
follows the same rule and is then declared in `paper_specific_parameters`.

`checkModelConventions()` reports an abbreviated place or a numbered depot as an
error (category `abbreviated_parameter`) and gives the spelled-out form. A
`paper_specific_parameters` declaration does not lift it: rename the parameter.

### Paper-specific parameters

A mechanistic paper names constants that belong to its own model and to no other:
Schirm 2014's `alpha_G` and `a_S_min` granulopoiesis rates, a QSP model's
per-species binding constants, an action-potential model's channel conductances.
Registering those would fill the register with names no other paper can match.
Declare them instead, in a `paper_specific_parameters` metadata field at the top
of the model function body -- the parameter-side counterpart of the
`paper_specific_compartments` field in `compartment-names.md`:

```r
my_model <- function() {
  description <- "..."
  reference <- "..."
  paper_specific_parameters <- c("alpha_G", "alpha_E", "a_S_min", "a_S_nor")
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  ...
}
```

A regex form is accepted for a family the paper indexes:

```r
  paper_specific_parameter_pattern <- "^a_S_"
```

The regex form is safe to use because a near-miss against a registered concept is
tested first and a declaration never lowers it: a loose pattern cannot quietly
admit a synonym of a canonical name.

`checkModelConventions()` reports a declared name at `info` severity and an
undeclared one as an **error**. Three resolutions exist, and which applies is
decided by the concept's reach:

| The name is | Resolution |
|---|---|
| this paper's own mechanism, used by no other paper | declare it in `paper_specific_parameters` |
| a concept another paper would also need | sidecar to register the stem in `data-raw/registers/parameters/` |
| an abbreviated place or a numbered depot | rename it; a declaration does not lift an `abbreviated_parameter` error |

Declaring is the ordinary outcome for QSP and PBPK extractions, and it is not an
exemption: it is the model stating, in its own file where a reviewer sees it,
which names are its own. A model with a hundred of its own constants declares a
hundred names. That is the expected shape, not a reason to leave them undeclared.

## Structural PK parameters

Log-transform any parameter that must be positive. Prefix `l` (lower-case L).

- `lka` — absorption rate
- `lcl` — clearance
- `lvc` — central volume of distribution
- `lvp`, `lvp2` — first / second peripheral volume
- `lq`, `lq2` — inter-compartmental clearance to `peripheral1` / `peripheral2`
- `lfdepot` — log bioavailability for the depot compartment
- `lfcentral` -- log bioavailability for doses into `central` (`f(central)`),
  usually `fixed(log(1))` carrying an eta or covariate effect
- `lr_<cmt>` -- log zero-order input RATE named for the compartment it feeds
  (`lr_depot`, `lr_central`; bare `r_depot` in `rate(depot) <- r_depot`).
  Never a positional `lr1`: name the compartment, not a number.
- `lka_depot2` -- rate constant out of a second, parallel depot (bare
  `ka_depot2`); never a positional `lka2`
- `lcl_tmdd` -- target-mediated clearance arm in `cl + cl_tmdd`
- `lfdepot_dose50`, `lfdepot_dosemax` — dose-scale constants (mg) of a
  bioavailability that falls with the administered amount,
  `f <- fdepot_dosemax / (fdepot_dose50 + DOSE_<DRUG>_MG)` (Lanke 2019)
  or, with `fdepot_dose50` alone, `f <- fdepot - D / (D + fdepot_dose50)`
  where `fdepot_dose50` is the dose giving half the reference F
  (Boonsathorn 2019, dose in mg/m^2)
- `lvmax` — Michaelis-Menten vmax (for nonlinear / saturable elimination)

Derived quantities inside `model()` are un-prefixed:
`ka`, `cl`, `vc`, `vp`, `vp2`, `q`, `q2`, `vmax`, and micro-constants
`kel` (= `cl/vc`), `k12`, `k21`, `k13`, `k31`.

**Volumes**: always `vc` / `vp` / `vp2`. Never `v`, `v1`, `v2`, `vc1`,
`vc2`, etc. The `v1`/`v2`/`v3` numbering used by NONMEM `linCmt()` macros
maps directly: `v1` → `vc`, `v2` → `vp`, `v3` → `vp2`.

**Michaelis-Menten vmax**: always `lvmax` / `vmax`. Never `lvm` / `vm`.

### PD structural parameters

For effect-compartment, indirect-response, and direct-effect PD models, use:

- `lec50` — log of EC50 (sigmoid Emax / Imax models). Bare form `ec50`.
- `lemax` / `limax` — log of Emax / Imax (maximum drug effect on production / loss).
- `hill` — Hill / sigmoidicity coefficient, bare unless the paper estimated it on the log scale (then `lhill`); see "Sigmoidal PD shape parameters" below.
- `lke0` — log of effect-compartment equilibration rate constant (when an effect compartment equilibrates with the central compartment).
- `lthalfrec` — log of an effect-compartment / indirect-response **recovery half-life** (units of time). Use when a paper parameterises a delay-and-recovery process by its half-life rather than by a rate constant. Inside `model()` the bare name is `thalfrec` and the corresponding first-order rate constant is `krec = log(2) / thalfrec`. Founding example: `deVriesSchultink_2018_trastuzumab_LVEF.R` (recovery half-life T1/2rec from de Vries Schultink 2018 Table 2, where dCeff/dt = Ctrastuzumab - log(2)/T1/2rec * Ceff). When the paper parameterises by rate constant instead, use `lkrec` directly and do not introduce a parallel `lthalfrec`.
- `lke_kpd` — DO NOT use; the canonical K-PD elimination rate is `lkel` (same name as the PK-elimination canonical, with the K-PD context conveyed by the surrounding `depot_kpd` compartment).

### Multi-component clearance

Some models report two CL terms (a steady-state component and a
time-varying decay, or a Michaelis-Menten arm plus a linear arm). Use
the registered CL component suffixes:

- `lcl_ss` — steady-state arm of CL.
- `lcl_time` — time-varying decay arm of CL.
- `lcl_renal` / `lcl_nonrenal` — renal vs non-renal arm (e.g., cefepime additive renal-plus-non-renal).
- `lk0_elimination` — log of a constant-rate (zero-order) elimination from central (amount / time), bare `k0_elimination`, entering as `- k0_elimination` in the central ODE (Grisic_2020_cetuximab_lcl_zo.R, paper `K0`). Not a zero-order input rate (`lr_<cmt>`) and not the PFOS `lk0`.

Inside `model()` the bare names are `cl_ss`, `cl_time`, `cl_renal`, `cl_nonrenal`. Source-paper terms like `clinf`, `clss`, `clt`, `clD` map onto these:

- `clinf` (terminal / asymptotic CL), `clss` (steady-state CL) → `cl_ss`.
- `clt` (time-varying CL component) → `cl_time`.
- `cld` (distributional clearance, i.e., inter-compartmental) → `lq`.

#### Piecewise-linear covariate relationships: `<cov>_hinge`

When a covariate-parameter relationship is a segmented ("reverse hockey
stick") line -- a rising linear arm that meets a flat arm at an estimated
knot -- name the knot `<cov>_hinge`, log form `l<cov>_hinge`. The founding
example is `crcl_hinge` / `lcrcl_hinge`:

```r
ini({ lcrcl_hinge <- log(37.7); label("Breakpoint above which the CL/F vs CrCl relationship is flat (mL/min)") })
model({
  cl_nonrenal <- exp(lcl_nonrenal + etalcl_nonrenal)
  crcl_hinge <- exp(lcrcl_hinge)
  cl         <- cl_nonrenal + cov_crcl_cl_renal * exp(etacov_crcl_cl_renal) * min(CRCL, crcl_hinge)
})
```

`min()` is exact in rxode2, so the clamp needs no smooth-step workaround.
The plateau is NOT a separate parameter -- by continuity it is
`cl_nonrenal + cov_crcl_cl_renal * crcl_hinge` -- so a source tabulating an
intercept, a slope and a breakpoint but no plateau is reporting this shape.

- NOT `<cov>50`: there is no half-maximal point in a hinge (`pna50`, `ec50`
  etc. all denote one).
- NOT `<cov>_cap`: a `_cap` is a preprocessing clamp imposed on the data
  (`Tong_2026_vancomycin_thomson.R` `crcl_cap <- fixed(150)`), with no second
  arm and nothing fitted at the breakpoint. A `_hinge` is an estimated
  structural parameter joining two arms.
- Distinct from `tclchange` / `tkacut`, which are breakpoints on the TIME
  axis joining piecewise-CONSTANT arms that need not meet.

Founding example: `Li_2017_pomalidomide_crcl.R` (operator-ratified 2026-09-21).

### Parent drug + metabolite parameters

Same rule as compartments: the **parent uses the canonical name**, and
the **metabolite has the lowercase paper-name suffix** at the end:

```
# Parent ADC
lcl, lvc, lq, lvp                 # canonical, unsuffixed
cov_wt_cl, cov_alb_cl, cov_wt_vc        # parent covariate effects

# MMAE metabolite
lcl_mmae, lvc_mmae, lq_mmae       # _mmae suffix
cov_wt_cl_mmae, cov_alb_cl_mmae       # metabolite covariate effects
```

Do **not** suffix the parent with `_adc`, `_dato`, `_t-dm1`, etc. — the
parent always wins canonical naming.

Multi-analyte models (e.g., `Sathe_2024_sacituzumab` with SG ADC, free
SN-38, and total antibody tAB) treat the ADC as the parent and each
non-parent analyte as a distinct metabolite suffix:

```
central, peripheral1                              # SG ADC parent
central_sn38, peripheral1_sn38                    # free SN-38 metabolite
central_tab,  peripheral1_tab                     # total antibody analyte
```

### Fraction metabolised (`fm`, `fm_<pathway>`)

One identified route: bare `fm` (or `logitfm` when the paper holds it on
the logit scale). When the paper splits the metabolic flux across two or
more **named** routes, use the `fm_<pathway>` family:

```
fm_cyp3a4, fm_cyp3a5, fm_other    # enzyme routes + the residual route
fm_m3g, fm_m6g                    # routes named by the metabolite formed
```

- `<pathway>` is **lowercase**, even when the paper capitalises it
  (`fm_h4`, never `fm_H4`), and reuses the canonical metabolite suffix
  from `compartment-names.md` where the route is named by its product.
- The residual / unspecified route is **singular `fm_other`** — never
  `fm_others` — matching the registered `lkp_other` / `kp_other`.
- A trailing `_frac` marks a **nested** share, i.e. a fraction *of* `fm`
  rather than of total clearance (`fm * fm_ko516_frac` is the share of
  parent clearance reaching that metabolite). Use it only for that case.
- Papers that parameterise a nested split **positionally** keep the
  paper's own `fm1` / `fm2` names; those are not `fm_<pathway>` members.
- When the same anabolite forms in several **tissues**, the tissue is the
  route: `fm_vagina`, `fm_cervix`, `fm_rectum` (`Leung_2023_tenofovir.R`).

Adding a new pathway that follows these rules needs **no sidecar** — add
it to the `### fm_...` heading in `data-raw/registers/parameters/`.
Anything else is a build error: `buildModelDb()` fails on an `fm_`-prefixed
name bound in `ini()` or `model()` that is not in that heading.

### Mucosal-tissue compartments (`vagina`, `cervix`, `rectum`)

Per-state volumes `lv_<tissue>` / `lv_<tissue>_<metab>`; clearance out of the
tissue `lcl_<tissue>` (parent, total) / `lcl_<tissue>_<metab>` (anabolite);
fraction of total plasma clearance routed into the tissue `lfcl_<tissue>`;
gut-lumen-to-rectal-tissue transfer `lka_rectum` and loss from the end of the
transit chain `lkel_gut`. Founding examples: `Leung_2023_tenofovir.R`,
`Leung_2023_emtricitabine.R`.

### DAR-explicit mechanistic ADCs

For models that carry every drug-antibody-ratio isoform as a separate
species (Bender_2014 T-DM1 mechanistic, Pouzin_2022 tusamitamab),
compartments are `dar<n>_<base>` and outputs are `Cc_dar<n>`:

```
dar0_central, dar0_peripheral1, dar0_peripheral2
dar1_central, dar1_peripheral1, dar1_peripheral2
...
dar7_central, dar7_peripheral1, dar7_peripheral2

Cc_dar0, Cc_dar1, ... Cc_dar7
```


### ADC deconjugation rate (`kdec`)

Canonical first-order rate constant (1/time) at which a single cytotoxic
payload molecule detaches from an antibody-drug conjugate in circulation:
**`lkdec`** in `ini()`, bare `kdec` inside `model()`, IIV partner `etalkdec`.

Deconjugation destroys conjugated drug without destroying antibody, so it is an
extra loss term on the *conjugate's* central compartment and is absent from the
total-antibody equations. Its contribution to the conjugate's effective
clearance is `kdec * vc`, not `kdec`.

- Per-DAR-species chain: numbered `lkdec1` ... `lkdec8`
  (`Pouzin_2022_tusamitamab.R`).
- One rate per molecule in a joint multi-drug fit: stratum suffix
  (`lkdec_pina` / `lkdec_pola`, `Lu_2016_pinatuzumab_polatuzumab.R`).

Source aliases translating without a sidecar: `KDEC`, `kdec`, "deconjugation
rate".

Distinct from `kdecay` (generic decay of a paper-mechanistic state) and from
`krel` (payload release in a model that carries the released species as its own
analyte, e.g. `KREL` generating free SN-38 in `Sathe_2024_sacituzumab.R`). A
model with both a conjugate and a released-payload compartment may need both.

### Assay cross-calibration (`cal_slope_<assay>`, `cal_int_<assay>`)

Unitless linear recalibration of one measurement modality onto another's scale,
`pred_reference = cal_slope_<assay> * pred_<assay> + cal_int_<assay>`. Use it
when one structural state (or one analyte pair) is observed by two assays with
different gain and the paper estimates the mapping as part of the model. Omit
`cal_int_<assay>` when the paper's mapping has no intercept. `<assay>` is a
short lowercase token naming the non-reference modality (`spect`, `dbs`,
`acmmae`, ...); a stratum suffix goes after it (`cal_slope_acmmae_pina`).
These describe the *measurement* process, so they belong with the residual-error
block, not with the structural PK. Founding examples:
`Siebinga_2023_lu177psma617.R` (`cal_slope_spect`, fixed) and
`Lu_2016_pinatuzumab_polatuzumab.R` (the paper's `CORR`, estimated).
### Urine collection-volume correction (`corr_urine_vol`)

Unitless estimated multiplier on the *measured* urine volume of a collection
interval, `Curine <- urine / (URINE_VOL_INTERVAL / 1000 * corr_urine_vol)`,
for under-recovered volumes (urine lost in a diaper, incomplete voiding).
Log form `lcorr_urine_vol`, per-sample IIV `etalcorr_urine_vol`. Not a
`cal_slope_<assay>`: it divides a covariate volume rather than rescaling an
assay. Founding example: `Wu_2023_paracetamol.R` (3.62, 138.4% CV).

## Absorption: transit and lag-time

### Transit-absorption chain (Savic parameterisation)

- `lmtt` — log mean transit time.
- `lktr` — log first-order transit rate constant (= n_transit / MTT for a chain of length n).
- `lmtt_bile` — log residence time of **one** sub-compartment of a
  `bile_transit<n>` bile-duct delay chain (bile volume / bile flow). Bare name
  `mtt_bile`. **Not** a total transit time: the chain's whole delay is
  `n * mtt_bile`, unlike the plain `lmtt` / `lmtt_rbc` / `lmtt_infant`, which
  name totals. Source alias `Rt`. Founding example:
  `Law_2017_egcg_rat_pbpk.R` (`Rt = 3.00 min`; the five Law 2017 siblings
  carry 0.30 / 2.00 min and 0.03 h). Ratified 2026-09-21.

Inside `model()` the bare names are `mtt` and `ktr`. Source-paper aliases
(`MAT`, `MTT`, `KTR`) translate silently.

### Lag-time

Canonical lag-time prefix: **`ltlag`** (log absorption-lag time).

Source-paper aliases that translate to `ltlag` without sidecar:
`ALAG1` (NONMEM), `tlag`, `Tlag`, `alag`, `LAG`. The legacy forms
`lalag`, `llag` are deprecated in favour of `ltlag`.

Inside `model()` the bare name is `tlag`. Apply via `alag(depot) <- tlag`
or `alag(<cmt>) <- tlag` (preferred over carrying a separate `lag` compartment).

### Sequential zero-order then first-order absorption

Canonical zero-order input duration: **`ld1`** (log duration of the zero-order
release into the depot), applied via `dur(depot) <- d1`. Dose records must carry
`rate = -2` for rxode2 to use the modelled duration.

Canonical zero-order time fraction: **`fzo`** (bare; logit-scale sibling
`logitfzo` when a paper estimates it on the logit scale). `fzo` is the fraction
of the TOTAL ABSORPTION TIME CONSTANT that is zero-order --

    fzo = d1 / (d1 + 1/ka)

-- and is **NOT** a split of the dose between a zero-order and a first-order
pathway. The two readings are different models: a dose split is a parallel
input, whereas `fzo` reparameterises a strictly sequential one. Papers
reporting this idiom frequently gloss it loosely as "the fraction of the dose
absorbed by a zero-order process"; the arithmetic, not the prose, settles it.

`fzo` exists so that `ka` need not be estimated independently of `d1`:

    ka = fzo / (d1 * (1 - fzo))

Because `ka` is then derived, any covariate applied to `d1` propagates into
`ka`. A source table may therefore label such an effect as acting "on ka" while
its own display equation applies it to the duration; encode it on `d1`, which
reproduces both.

Verify the reading before adopting it: substitute the paper's tabulated `fzo`
and `d1` into the relation and confirm it returns the paper's own reported
`ka`. Founding example: `Schlachter_2026_atogepant.R` (Fk0 0.693, Tk0 0.908 h;
`0.908 / (0.908 + 1/2.486) = 0.693` and `0.693 / (0.908 * 0.307) = 2.486`,
reproducing the reported derived ka of 2.48/h).

Source-paper aliases that translate to `fzo` without sidecar: `Fk0`, `FR`,
`FRAC0`, `F_ZERO`. Bare rather than log-transformed because it is bounded in
(0, 1); use `logitfzo` when the source estimates a logit.

### Parallel zero- and first-order absorption with an amount cap

Canonical first-order absorbed-amount cap: **`lamt_fo`** (bare `amt_fo`, dose
units). Up to `amt_fo` of each dose is absorbed first-order from `depot`; the
first-order fraction is `ffo = min(1, amt_fo / dose)` and the remaining
`1 - ffo` of the bioavailable dose enters `central` zero-order, usually at a
modelled rate `r_central` (`rate(central) <- r_central`, dose records `rate = -1`). Each
administration is then two dose records (depot and central) with the same
`amt`, and the per-administration dose must be a covariate column because the
split is evaluated at the dose. Distinct from `logitf_first_order` (a dose-independent
fraction), `ld1` / `ld2` (durations) and `lr1` (the zero-order rate). Source
alias `AK1`. Founding example: `Wojciechowski_2022_abrocitinib.R`
(`amt_fo = 121 mg`). When `ffo = 1` the central record carries no drug: drop
its lag (`alag(central) <- tlag * (ffo < 1)`), because a lagged zero-amount
`rate = -1` record makes rxode2 5.1.8 fail with 'Rate is zero/negative'.

### Blood-to-plasma concentration ratio

Canonical: **`bpr`** (blood:plasma concentration ratio, unitless). Used both as
a PBPK distribution input and, in popPK models pooling plasma with whole-blood
or dried-blood-sample (DBS) assays, as the factor relating the two matrices:
`Cb <- bpr * Cc`.

Source-paper aliases that translate to `bpr` without sidecar: `Rb`, `R_BP`,
`B:P`, `BP`, `blood-plasma ratio`. Suffix per analyte when a model carries
several (`bpr_<analyte>`), as in `Luo_2024_perindopril_pbpk.R`
(`bpr` / `bpr_perat`).

Examples: `Luo_2024_perindopril_pbpk.R` (both `fixed(1)`, assumed),
`Schlachter_2026_atogepant.R` (estimated 0.573, RSE 2%; relates the DBS arm of
the pooled dataset to the plasma prediction).

Concentration-dependent ratio: **`bpr0`**, **`imax_bpr`**, **`ic50_bpr`**, with
the derived `bpr <- bpr0 - imax_bpr * Cc / (ic50_bpr + Cc)` in `model()`
(ratio at zero concentration, maximal decrease, half-maximal concentration;
normally all `fixed()` from in-vitro fits). Keeps the source's printed
`B:P0 - Imax*C/(IC50 + C)` form rather than asymptotes. Founding example:
`Jiang_2024_daraxonrasib_mouse.R`.

## Gastrointestinal transit and enterohepatic rate constants

First-order rate constants for the gut-lumen mass balance in oral PBPK models
that resolve the gastric and intestinal lumen as explicit states (`stomach`,
`gut_lumen`). All three are log-transformed in `ini()`; bare names inside
`model()` drop the `l` prefix. Units 1/time.

- `lkst` -- **gastric emptying rate constant**, draining the `stomach` depot into
  the intestinal lumen. Source-paper aliases: `Kst`, `kst`, `k_st`, `KST`.
  Founding example: `Ai_2024_ractopamine_goat_pbpk.R` (`Kst = 0.0910 /h`); also
  `Yang_2025_matrine_pig_pbpk.R` (`kst = 0.8545 /h`).
- `lkfeces` -- **faecal excretion rate constant** for unabsorbed drug leaving
  `gut_lumen` as faeces. Names the *process* (excretion to faeces) rather than
  the compartment, so it cannot be misread as a general gut-transit rate.
  Source-paper aliases: `ke`, `k_e`, `Kgut`, `kgut`, `kint`, `kF`. Founding
  example: `Yang_2025_matrine_pig_pbpk.R` (`ke = 0.007358 /h`).
- `lkbile` -- **biliary excretion rate constant** for parent drug leaving the
  `liver` compartment, either into `gut_lumen` (enterohepatic recirculation) or
  as a terminal biliary elimination route. Source-paper aliases: `kbi`, `k_bi`,
  `Kbile`, `KbileC`. Founding example: `Zhang_2024_f53b_mouse_pbpk.R` (`KbileC`,
  terminal biliary elimination); also `Yang_2025_matrine_pig_pbpk.R`
  (`kbi = 0.05835 /h`, liver into gut lumen).
- `lkreab` -- **intestinal reabsorption rate constant**, the *return leg* of
  enterohepatic recycling: drug moving out of `gut_lumen` back into the
  perfused `gut` tissue after biliary delivery. Competes with `lkfeces` for the
  same pool, so a recycling model normally carries both. Source-paper aliases:
  `krac`, `k_ra`, `kr`. Founding example: `Law_2017_egcg_rat_pbpk.R`
  (`krac = 0.67 /min per kg^-0.3`). Ratified 2026-09-21. Where the source
  tabulates a body-weight scaling coefficient rather than a rate, `ini()` holds
  the coefficient and `model()` applies the exponent.

Three boundaries to respect:

- `lkbile` is parent drug leaving `liver`. A transfer from the central
  compartment into the gallbladder is named for its two ends,
  `lk_central_gallbladder`.
- The absorption rate constant out of `gut_lumen` remains the ordinary canonical
  `lka` -- do not mint a gut-specific absorption name.
- `lkreab` is **not** `lka`. `lka` is the first-pass absorption of the
  administered dose, normally reached from `depot`; `lkreab` is the colonic
  reabsorption of biliary-recycled drug out of `gut_lumen`. A paper that gives
  the two different values is distinguishing the initial absorption site from
  the reabsorption site, and collapsing them erases that.

## Time-varying protein binding

Canonical slope for linear time-varying unbound-fraction models:
**`lbfu`** (log slope of unbound fraction with respect to time, 1/time-unit).
Bare name inside `model()`: `bfu`.

Use this for popPK models that encode an evolving free fraction during the
study window, typically of the form

```
fu(t) = fu_ref + bfu * (t - t_ref)
```

where `fu_ref` is the unbound-fraction anchor at reference time `t_ref` (taken
from external literature, not estimated), and `bfu` is the time slope. The
slope is usually fixed at a literature value (`lbfu <- fixed(log(<value>))`)
because the unbound fraction itself is not measured directly in plasma-
concentration popPK studies; only the resulting time-trends in apparent CL
and V are observed. Inter-individual variability on `bfu` may be estimated
when the source paper reports it.

When the source paper imposes a window of validity for the linear-evolution
assumption (e.g. "fu evolves linearly from 0 to 72 h"), clamp `t` to the
declared window inside `model()`:

```
fu <- fu_ref + bfu * (min(t, t_max) - t_ref)
```

Founding example: `LeJouan_2005_quinine.R` (children with falciparum malaria;
fu = b*(t-36) + 0.15, b fixed at 0.001/h, evolution clamped at t = 72 h).

## Indirect-response (IDR) / turnover parameters

Canonical rate-constant prefixes for indirect-response and turnover-model
families (Dayneka 1993; Jusko & Friberg traditions). Use these as
primary `ini()` parameters when the paper reports the IDR / turnover
rate constants directly:

- `lkin` — log zero-order production rate constant (synthesis into a turnover pool).
- `lkout` — log first-order elimination rate constant of the turnover pool.
- `lkdeg` — log first-order degradation rate constant (synonym for elimination in some papers).
- `lksyn` — log zero-order synthesis rate constant (alternate name for `kin`).
- `lkprod_precursor` — log zero-order rate constant for production of a **precursor** pool (used in `indirect_prec_*` precursor-pool models).
- `lkpout` — log first-order rate constant for loss of a **precursor** pool (used in `indirect_prec_*` precursor-pool models).

Inside `model()` the bare names are `kin`, `kout`, `kdeg`, `ksyn`,
`kprod_precursor`, `kpout`. Suffix variants `lkin_<analyte>` etc. are permitted
for multi-analyte / combination-therapy IDR models.

The compartment-suffixed `kin_<compartment>` / `kout_<compartment>`
(`lkin_tumor` / `lkout_tumor`, ...) are also the tissue-exchange family:
central-to-tissue uptake and tissue-to-central return, 1/time (e.g.
`Siebinga_2023_lu177psma617.R`; `Jiang_2024_daraxonrasib_mouse.R`, where
`kin_tumor` acts on the unbound plasma concentration and fills
`tumor_tissue`, alongside a bare `kin` / `kout` DUSP6 IDR pair).

### Baseline values

Canonical baseline-value prefix: **`lrbase`** (log baseline value of a
turnover state, in the units of the state). Use this for the steady-state
"R0" value of IDR / turnover / endogenous-cycle models, regardless of
the paper's local terminology.

Source-paper aliases that translate to `lrbase` without sidecar:
`R0`, `Base`, `BASE`, `BL`, `S0`, `TS0`, `R_baseline`. The legacy forms
`lr0`, `lbl`, `lbase`, `lBase`, `ls0`, `lts0` are deprecated in favour
of `lrbase`.

Inside `model()` the bare name is `rbase`. The compartment initial
condition is set as `<state>(0) <- rbase`. For TGI models with an
estimated initial tumour size, use `lrbase` (per-output baseline can be
suffixed: `lrbase_tumor`, `lrbase_anc`).

**Target / ligand baselines are `lrbase_target`, not `lrbase`.** When the
baseline is the drug-free concentration of the molecule the drug BINDS --
its target, receptor or a neutralised ligand (R0 of a TMDD, binding or
receptor-occupancy model, free or total) -- use `lrbase_target` /
`rbase_target` (`etalrbase_target`, `cov_<cov>_rbase_target`). PD baselines
(biomarkers, cell counts, scores, tumour size, enzyme activity, a protein
an antisense drug lowers without binding, an endogenous copy of the drug)
keep `lrbase`.

TMDD target-species disposition: `lcl_target` / `lvc_target` (clearance and
central volume of a free soluble target), `lvp_target` / `lqp` (its
peripheral volume and inter-compartmental clearance), `lcl_ligand` (free
ligand clearance, issue 476). A SECOND-order irreversible drug x target
loss (1 / (concentration x time)) is `lkirrev`, not `lkdeg` or `lkint`
(those are first-order turnover and internalisation). Binding on / off
rates: `lk1` / `lk2`, with `lkd`.

ADC payload formation per elimination pathway: `fm_<payload>_<pathway>`
(`fm_mmae_ns`, `fm_mmae_mm`, log-scale `lfm_dxd_t`), pathways `ns`
(nonspecific), `t` (target-mediated), `mm` (Michaelis-Menten).

## Sigmoidal PD shape parameters

Canonical Hill-coefficient name: **`hill`** (Hill exponent in sigmoidal
Emax / Imax functions), regardless of whether the paper calls it "γ",
"gamma", "hill", or "n".

The canonical pattern is the sigmoidal Emax / Imax form

```
eff = emax * Cc^hill / (ec50^hill + Cc^hill)
```

(or the Imax / inhibitor analogue).

**Scale (maintainers' ruling, 2026-12-01).** Put the Hill coefficient in
`ini()` on the scale the paper ESTIMATED it on:

- **Bare `hill`** (the default) when the paper estimated it on its natural
  scale (`HILL = THETA(n)`, `THETA(n)*EXP(ETA(n))`, a MU-referenced
  `MU_n = LOG(THETA(n))`, a Monolix `gamma_pop`), fixed it, or does not
  say. Unstated means bare: a Hill coefficient can be negative, so the log
  transform is not a positivity requirement here. With exponential IIV,
  write `hill_i <- hill * exp(etahill)` in `model()`.
- **`lhill`** only when the paper estimated the logarithm: `HILL =
  EXP(THETA(n))`, `EXP(THETA(n) + ETA(n))`, nlmixr2 `lhill`, or a table row
  labelled log / ln of the coefficient. Then `hill <- exp(lhill + etalhill)`.
  Write the value the paper printed: `lhill <- 0.74` when it printed the log,
  `lhill <- log(2.1)` when it printed the back-transformed value.

Log-normal IIV alone does not make the fixed effect log-scale. Quote the
evidence (code line, table label or sentence) in the `ini()` comment.

**Role distinction — `lgamma` is NOT a synonym for `lhill`, and a paper's
`γ` is not automatically `lgamma`.** `lgamma` has one meaning: the shape
exponent of a generalised logistic / generalised Gompertz growth term,
`(tumor_size / tsmax)^gamma`. The register holds it as an exact name, so
`lgamma_<x>` and `gamma_<x>` are not covered by it: a per-output form such
as `lgamma_parasites` needs its own line in the entry. Every other quantity
a paper writes as `γ`, on the log or the natural scale, takes the name of
what it is (drop the `l` for a natural-scale parameter):

| The paper's `γ` is | Name |
|---|---|
| a Hill / sigmoidicity coefficient of a curve with an `ec50` | `lhill`, `lhill_<output>` |
| the Friberg feedback exponent in `(Circ0 / circ)^γ` | `lpow_feedback`, `lpow_feedback_<lineage>` |
| the exponent of a power-function drug effect, `slope * Cc^γ` | `lpow_drug_effect`, `lpow_drug_effect_<output>` |
| the exponent on tumour size in power-law growth, `kge * tumor_size^γ` | `lpow_tumor_growth` |
| another exponent, on a biomarker or precursor | `lpow_<driver or response>` (e.g. `lpow_glucose_hba1c`), declared in `paper_specific_parameters` unless registered |
| the shape of a log-logistic hazard | `lhaz_shape`, `lhaz_shape_<endpoint>` |
| the clearance rate of free virus | `lkel_virus` |
| a kill or death rate constant | `lkkill`, `lkkill_<target>` |
| inhibition per unit of an inhibitor, `1 / (1 + γ * x)` | `lslope_inhibition_<x>` |
| the gain of a linear feedback, `γ * (setpoint - x) / setpoint` | `lgain_feedback` |
| the terminal hybrid rate constant of a tri-exponential disposition | `lgamma_disp` |
| the fraction of a compartment volume available to a drug (`gamma_C`, `gamma_T` of the tumour-immunity platform models) | `f_volume_available_<place>_<drug>` |
| a passive-diffusion influx-to-efflux clearance ratio (`PSdif,inf / PSdif,eff`) | `ps_dif_ratio_<cell or organ>` |
| the interaction coefficient of a two-drug combination model | `interaction_<a>_<b>` |
| a growth, degradation, decay or binding rate constant | `kgrow_<x>`, `kdeg_<x>`, `kdecay_<x>`, `kon_<x>` |

**No parameter name leads with a Greek letter.** A paper's symbol is not a
name: `beta` is an infection rate in one paper, a hybrid rate constant in the
next and a regression coefficient in a third. The abbreviation of a letter is
the same symbol (`gam_x`, `lam_x`, `alfa_x`, and `del_x` where it is delta),
and so is a letter fused to `max`, `min` or `pop` (`phimax`, `alphapop`),
written against a capital (`betaAT`, `lamCD8`), capitalised (`Omega`), on a
`log10_` scale (`log10_beta`), or, when written in full, fused to the next word
(`llambdap`, `gammaent`). A random effect is read the same way unless a fixed
effect of the model owns its stem: beside `lkdeath_infected_agelt65` the shared
effect is `etalkdeath_infected`, not `etaldelta`.
`checkModelConventions()` reports an unregistered name of this kind as a
`greek_parameter` error, which a `paper_specific_parameters` declaration does
not lift. A name biology itself writes with a letter (`beta_cell_mass`,
`mu_opioid_occupancy`, `alpha1_acid_glycoprotein`) is not a symbol; the list is
`greekLedNames` in `R/conventions.R`. Name the quantity (drop the `l` for a
natural-scale parameter):

| The paper writes | and means | Name |
|---|---|---|
| `beta` | viral infection rate constant, `beta * T * V` | `lkinfect`, `lkinfect_<cell>` |
| `delta` | loss rate of infected cells | `lkdeath_infected` |
| `c` | clearance of free virus | `lkel_virus` |
| `p`, `pi` | virus produced per infected cell | `lprod_virus` |
| `lambda`, `s` | supply of target cells; another production rate | `lkprod_target`, `lkprod_<x>` |
| `epsilon`, `eta` | fraction of a viral step a drug blocks | `efficacy_<drug or step>`, `logitefficacy_<x>` |
| `psi` | Simeoni exponential-to-linear switch exponent | `pow_growth_switch` |
| `sigma` | reflection coefficient | `reflection_vascular`, `reflection_lymph`, `reflection_vascular_tight`, `reflection_<barrier>_<site>` |
| `tau` | a delay, a lag, a mean transit time, a first-order time constant | `tdelay_<x>`, `tlag_<x>`, `mtt_<x>`, `time_constant_<x>`; a `tau` that is a rate is named as the rate |
| `alpha`, `beta` (radiation) | linear-quadratic cell-kill coefficients | `radiosensitivity_linear`, `radiosensitivity_quadratic` |
| `alpha`, `beta` (Gompertz) | initial growth rate; decay rate of the growth rate | `lkgrow_gompertz`, `lkdecay_growth` |
| `chi` | cross-arm binding efficiency of a bivalent antibody | `crossarm_efficiency_<target>_<drug>` |
| `beta` (extended clearance) | fraction of intracellular drug eliminated | `f_elimination_<organ>` |
| `nu` | degrees of freedom of a Student-t residual | `dof_resid` |
| `mu`, `delta`, `lambda`, `rho` | a death, degradation, production or growth rate | `kdeath_<x>`, `kdeg_<x>`, `kprod_<x>`, `kgrow_<x>` |
| `theta`, `beta` | a regression coefficient, a slope, a scaling factor, a fraction | `coef_<x>`, `slope_<x>`, `sf_<x>`, `f_<x>`, `ratio_<a>_<b>` |

The letters stay only where they are the quantity's own name, and those names
are exact in the register (a suffixed form needs its own line in the entry):
`lalpha` / `lbeta` / `lgamma_disp` for the hybrid rate constants of a bi- or
tri-exponential disposition, `lgamma` for the generalized-logistic growth
exponent, `gamma_sd` / `lambda_sd` for the Pmetrics error terms, and an analyte
whose name contains the letter (`pi3k_total`). Every rename is recorded in
`data-raw/name-history/renames.tsv` and, for registered names, in the entry's
`former_names`.

**A registered name is not an abbreviation either.** A short name is kept where
every pharmacometrician reads it one way (`ka`, `cl`, `vc`, `q`, `kel`, `tlag`,
`mtt`, `emax`, `ec50`, `e0`, `c0`, `et50`, `hill`, `kin`, `kout`, `kon`, `koff`,
`kd`, `km`, `vmax`). A programming-style abbreviation is spelled out, and a
good short name is used only for the quantity it is registered as:

| Was | Name |
|---|---|
| `gam1`, `gam2`; `ra`, `ra2` | `shape_weibull`, `rate_weibull`, with the process as a suffix (`_depot2`) |
| `ffo` | `f_first_order` (and `f_zero_order` for the other arm) |
| `inoc`, `zmic` | `inoculum`, `mic_pharmacodynamic` |
| `p` | `kgrow`, `kgrow_linear`, `kgrow_<x>` for growth; `prod_virus` for viral production |
| `k1`, `k2` | `kon_<x>` / `koff_<x>`, or the rate constant's own process name |
| `k1e` | `kin_effect` |
| `relf`, `cmpr`, `ppc` | `ratio_elf_plasma`, `ratio_milk_plasma`, `ratio_<place>_<reference>` |
| `sfkp`, `rdif` | `sf_kp`, `ratio_ps_dif_active` |
| `sdl`, `sdh`, `sd50` | `sd_resid_low`, `sd_resid_high`, `conc_sd_resid_50` |
| `ovdp` | `overdispersion` |
| `sc` | `sieving`, `sieving_<x>` |
| `qdia`, `qpfr` | `q_dialysate`, `q_fluid_removal` |
| `kdar`, `kpin`, `kbm` | `kdecay_dar`, `kprod_precursor`, `k_central_gallbladder` |
| `clgi`, `velf`, `dge` | `cl_glucose_insulin_dependent`, `v_elf`, `dur_gallbladder_emptying` |
| `haz0` | `haz_base`, `haz_base_<event>` |
| `lam_haz`; `alfa_haz`, `gam_haz`, `shape_haz`; `time_haz`; `gomp_haz` | `haz_rate`; `haz_shape` (Weibull or log-logistic, the label says which); `haz_time`; `haz_gompertz` |
| `psimin`, `psimax` | `kgrow_net_min`, `kgrow_net_max` (Regoes net growth rates) |
| `ka` that is not absorption, `kel` that is an onset rate, `kin` / `kout` that are not turnover production and loss | the process name (`kdec`, `konset`, `kint_<x>`), except that a model solved with `linCmt()` keeps the names it reads |

**`ka` is absorption and nothing else.** `lka` is the first-order rate constant
from the dosing site into the central (sampled) compartment. Use it when the
dose is extravascular, including two cases that look like something else: a
metabolite-only model whose input lumps absorption of the parent with formation
of the metabolite, and first-order release from a long-acting depot or implant
straight into the central compartment. Otherwise name the process:

| The rate constant is | Name |
|---|---|
| conversion of an intravenous prodrug or parent to the modelled drug | `lkmet_<from>_<to>` (`lkmet_fosphenytoin_phenytoin`) |
| payload deconjugation from an antibody-drug conjugate | `lkdec` |
| release that lands somewhere other than the central compartment (tear film, tumour, a cumulative-release state), or release of an endogenous substance | `lkrel`, `lkrel_<x>` |
| gastric or crop emptying, dissolution | `lk_gastric_emptying`, `kdissolution_<drug>` |
| transfer from a dosing depot into a site that is not central | `lk_depot_<site>` (`lk_depot_csf`) |
| the additive term of `ka = value + CL/V` | `lka_minus_kel`; the model's `ka` stays the absorption rate |
| an activation or association constant in a QSP model | `kact_<x>` (a rate), `ec50_<x>` or `kactivation_<x>` (a concentration), `kon_<x>` |

The `lnn` / `nn_fix` form is reserved for Wang & co-authors'
sigmoidicity exponent in specific BDE / morphine-like models and is a
distinct canonical from `lhill`.

## Circadian / diurnal baseline oscillations

Most models fix the period at 24 h and write it straight into `model()` as
`2 * pi / 24`; only the amplitude and (usually) the acrophase are parameters.
The registered absolute-amplitude family is:

- `lamp` -- amplitude of the oscillation, in the state's own units
  (`GonzalezSales_2015_testosterone.R`).
- `ltacro` -- acrophase, i.e. the clock time at which the rhythm peaks.
- `lfcirc` -- **fitted** frequency in cycles per day, for the rarer case where
  the paper estimates the frequency (or the period) instead of fixing it at
  24 h: `baseline = e0 + amp * cos(2 * pi * fcirc / 24 * tday)`. Founding
  example `Mukherjee_2018_amlodipine.R` (`fcirc = 1.76` cycles/day). A model
  carries `lamp` plus *either* an acrophase or a frequency, not both.

Multi-harmonic FRACTIONAL rhythms on a rate take `<param>_circ_famp<n>` with
acrophases `tacro<n>`: `kin_circ_famp1/2` on a synthesis rate
(`Carreno_2025_linerixibat.R`), `k_release_circ_famp1/2` on a pool release rate
(`vanEsdonk_2020_bim23b065_prl.R`).

Do not confuse these with `cl_circ_famp_day` / `cl_circ_famp_night`, which are
dimensionless fractional amplitudes on a clearance whose phase is set by a
day / night window split.

## Body-weight evolution (perioperative / fluid-resuscitation models)

Some surgical / critical-care popPK papers fit a transient body-weight curve in
parallel with the drug PK and use the time-varying body weight `BW(t)` as the
allometric size descriptor on `V` (and, less commonly, on `CL`). The Oualha
2018 paediatric-LT enoxaparin paper parameterises BW(t) with a Hill-type
saturation curve:

```
BW(t) = (BWPREOP + PFA / 1000) * (1 - (1 - fbw) * t^hill_bw / (tbw50^hill_bw + t^hill_bw))
```

When the paper estimates this curve jointly with the drug PK and reports IIV on
its parameters, encode the BW(t)-evolution parameters as log-transformed
primary `ini()` entries:

- `lfbw` -- log asymptotic fractional body-weight retention after fluid loss.
  Bare name `fbw`, dimensionless, typically in (0, 1].
- `lhill_bw` -- log Hill steepness of the BW(t) decline curve. Bare name
  `hill_bw`. Suffixed `_bw` to disambiguate from the PD canonical `lhill`
  reserved for sigmoidal Emax / Imax (parameter-role distinction, not a
  notation difference).
- `ltbw50` -- log time to 50% of the BW loss. Bare name `tbw50`, time units
  matching the model time unit.

IIV follows the standard pattern (`etalfbw`, `etalhill_bw`, `etaltbw50`); use
`fixed()` if the source paper holds any of these parameters constant.

Founding example: `Oualha_2018_enoxaparin.R`.

## Lactation: milk-to-plasma transfer

Canonical milk-to-plasma **concentration** ratio: **`lratio_milk_plasma`** (log-transformed),
bare name `ratio_milk_plasma` inside `model()`. Dimensionless.

Use `ratio_milk_plasma` when a lactation popPK paper estimates a milk:plasma concentration
ratio as a model parameter and the milk data are too sparse to support a
separate milk compartment. Breast-milk concentration is then an algebraic
observable rather than an ODE state:

```
cmpr  <- exp(lcmpr + etalcmpr)
Cmilk <- cmpr * Cc
```

The ratio may carry IIV (`etalcmpr`) and covariate effects — a power function of
time postpartum is common during the colostrum period. Pair it with the
`Cmilk` observable and the `propSd_Cmilk` residual (the milk observable follows
the paper-named multi-output exemption in `compartment-names.md`, alongside the
registered `propSd_Ccsf` / `propSd_Cbrain` precedents).

Source-paper aliases that translate without a sidecar: `MPRcon`, `M/P`.

Do **not** encode an AUC-based milk:plasma ratio as a parameter unless the paper
actually parameterises the model on exposure ratio. Papers commonly report an
`MPRauc` as a *derived simulation output*; compute that in the vignette from the
simulated profiles instead.

Distinct from `kp_milk` below: `ratio_milk_plasma` is **fitted** to paired maternal plasma and
milk observations, whereas a `kp` is a predicted or literature-fixed partition
constant feeding a mechanistic milk compartment. The two coexist.

Founding example: `Li_2023_ornidazole.R` (ornidazole into colostrum;
`lcmpr = log(0.58)`, IIV variance 0.327, power effect of time postpartum).

## Tissue partition coefficients

Canonical per-tissue partition-coefficient family: **`lkp_<tissue>`**
(log-transformed), bare names `kp_<tissue>` inside `model()`. Unitless. Each is
the equilibrium ratio of concentration in one named anatomical tissue to
concentration in plasma or blood, driving that tissue's perfusion- or
permeability-limited distribution term:

```
d/dt(liver) <- q_liver * (Cc - liver / v_liver / kp_liver) - ...
```

`<tissue>` is the same lowercase anatomical token as the corresponding PBPK
compartment name in `compartment-names.md`, so `lkp_liver` belongs to the
`liver` compartment. Members in use include `adipose`, `bone`, `brain`, `csf`,
`gut`, `heart`, `intestine`, `kidney`, `liver`, `lung`, `milk`, `muscle`,
`other`, `rest`, `skin`, `spleen`, `trachea`, plus the regional-lung `bronchi` and
`alveolar` (with `lq_trachea` / `lq_bronchi` / `lq_alveolar` flows). A new anatomical tissue may be
added without a fresh naming sidecar so long as the token matches the canonical
compartment name. Usually fixed from the paper's physicochemical predictions
(Rodgers-Rowland, Poulin-Theil) or measured tissue:plasma ratios, but may be
estimated when the paper fits them.

`kp_milk` / `lkp_milk` is the lactation member — the milk:plasma partition
coefficient for **mechanistic milk-compartment** models. Use it only when the
paper supplies a partition coefficient as a mechanistic input; use `ratio_milk_plasma` above
when the paper estimates a concentration ratio as a popPK parameter.

Three boundaries to respect:

- `kpu<n>` is a *cluster*-indexed unbound partition coefficient shared by several
  tissues, not one named organ; `sf<n>` scales a predicted Kpu rather than
  replacing it. Neither is a member of this family.
- `lkp_f` and `lkp_hb` (`Li_2015_taspoglutide_mbma.R`) are placebo-response rate
  constants for fasting plasma glucose and HbA1c, and `lkprod_precursor` / `lkpout` are
  precursor-pool turnover constants. These share the prefix but are **not**
  partition coefficients.
- Bare `kp_*` names that qualify rather than name a tissue (`kp_free`,
  `kp_bound`, `kp_preg`) or index a loop (`kp_i`) are local `model()`
  intermediates, not canonicals.

## Linear drug-drug coupling slopes

`ddi_ka`, `ddi_k12`, `ddi_k21`, `ddi_kel` are signed slopes (1 / (amount *
time)) that shift one drug's micro rate constant linearly with a
co-administered drug's amount in the compartment the process leaves
(`kel_X = kel + ddi_kel * central_Y`; negative = inhibition). The bare name
modifies the unsuffixed drug; `ddi_<param>_<drug>` modifies the drug carrying
that registered suffix. Keep them untransformed. Founding examples:
`Huang_2026_metoprolol_captopril.R`, `Huang_2026_imeglimin_metformin.R`. Not
the same as `slope_drug` / `slope_placebo` (PD slopes) or `ka_slope` (time
ramp).

## Linear fractional disease-progression slope

`slope_dp` is the signed linear time slope of a disease-progression model
written as a fractional change of the baseline, `S(t) = rbase * (1 +
slope_dp * t)`, so its units are 1/time; use `lslope_dp` (IIV
`etalslope_dp`) when the slope is constrained positive, and `slope_dp *
exp(etaslope_dp)` for a signed slope with log-normal IIV. Covariates that
scale the whole trajectory are `cov_<cov>_rbase`. Examples:
`Aziz_2025_T2DM_egfr.R` (-0.0041 per year on eGFR), `Mori_2018_zoledronicAcid.R`.
Not the same as `slope_placebo` / `slope_drug` (absolute slopes, `S0 +
slope * t`).

## Transform prefixes

- `l` — natural log (`lka`, `lcl`, `lfdepot`)
- `logit` — logit (`logitf_first_order`, `logitemax`)
- `probit` — probit
- Any other transform: spell it out as a prefix

Always label every parameter inside `ini()` with a short interpretation and end the label
with its unit alone in parentheses: `label("Clearance at the 70 kg reference (L/h)")`.
Notes go before the unit slot (`label("Proportional residual error; not reported (fraction)")`),
never inside it. Use `unitless`, `fraction` or `%` for a dimensionless value and
`not stated` when the source gives no unit. A log- or logit-transformed parameter takes the
unit of the back-transformed quantity (`lcl` is `(L/h)`, not `(log L/h)`).
`checkModelConventions()` errors on a label whose unit slot is missing or unreadable; the
grammar and vocabulary are in `references/parameter-names.md` § "Parameter label units".

## Fixed parameters

<!-- Canonical home — referenced from SKILL.md Phase 3 and verification-checklist.md A. -->

Wrap a parameter value in `fixed()` whenever the source paper holds it constant rather than estimating it. This applies to **every** parameter type: structural THETAs, allometric exponents, IIV variances and covariances, residual-error magnitudes, covariate-effect coefficients, bioavailability anchors. The `fixed()` wrapper is load-bearing provenance — a downstream user must be able to tell which values are estimated point estimates vs structural assumptions.

Source signals that a parameter is fixed:

- Prose: "fixed during estimation", "fixed at <value>", "held fixed at the literature value", "not estimated", "set to 1 (fixed)".
- Allometric exponents without RSE / SE / CI (canonical 0.75 / 1, especially under "fixed exponents" wording).
- NONMEM `$THETA` / `$OMEGA` / `$SIGMA` with a `FIX` flag.
- Bioavailability `F1 = 1` set as structural anchor.
- Inherited parameters from an upstream publication that the current paper re-uses without re-fitting.

**Do not repeat `fixed()` in the label.** `fixed()` is the machine-readable
statement that the value was not estimated; writing "fixed" in the label as well
says nothing extra, and `checkModelConventions()` raises an **error** for it.
996 labels across 373 models were cleaned of this in 2026-08.

Keep whatever sits around the word, because that is the part `fixed()` cannot
express -- **where** the value came from, or that *you* assumed it rather than
the paper fixing it:

| Write this | Not this |
|---|---|
| `label("Allometric exponent on CL (unitless)")` | `label("Allometric exponent on CL (unitless; fixed)")` |
| `label("Maternal apparent clearance, from Rizk 2015 (L/h)")` | `label("Maternal apparent clearance, fixed from Rizk 2015 (L/h)")` |
| `label("Additive residual SD; placeholder (mg/L)")` | `label("Additive residual SD; FIXED placeholder (mg/L)")` |
| `label("Vascular reflection coefficient (unitless)")` | `label("Vascular reflection coefficient (unitless; fixed at 0.95)")` |

The last row is the general case: if the label only restates the number, drop the
clause -- `fixed(0.95)` already holds it.

Words that **must stay**, because they distinguish *the paper fixed this* from
*the encoder assumed this* and `fixed()` cannot tell them apart (issue #479):
`assumed`, `not published`, `not paper-derived`, `literature value`,
`taken from`, `transferred from`.

"fixed effect", "fixed dose" and "fixed-dose" are exempt -- there "fixed"
modifies something else and is not a claim about this parameter.

Examples:

```r
lcl       <- log(0.225)            ; label("Clearance (L/h)")        # estimated
lcl       <- fixed(log(2))         ; label("Clearance (L/h)")        # fixed log-transformed value: log() goes inside fixed()
cov_wt_cl   <- fixed(0.75)           ; label("Allometric exp on CL (unitless)") # fixed
lfdepot   <- fixed(log(1))         ; label("Bioavailability (fraction)") # fixed anchor (log of 1 = 0)
etalcl    ~ 0.32                                                     # estimated IIV
etalvc    ~ fixed(0.18)                                              # fixed IIV
CcaddSd   <- fixed(0.10)           ; label("Additive SD, LTBS (unitless)") # fixed residual
```

Note the `fixed(log(2))` form: when a log-transformed structural parameter is fixed (e.g. `lcl` for a paper that holds CL constant at 2 L/h from an upstream publication), the `log()` goes **inside** `fixed()`, not the other way around. `lcl <- log(fixed(2))` is wrong — it would fix the linear-scale `2` and then take its log, which is not what `fixed()` is meant to mark. Always: `<lparam> <- fixed(log(<linear_value>))`.

If a parameter is reported without uncertainty but the paper does not explicitly say "fixed", sidecar-ask the operator before guessing. Mis-encoding fixed-vs-estimated is a real downstream error.

## Inter-individual variability (IIV)

Prefix `eta` + the **transformed** parameter name. Example: IIV on `lcl` is `etalcl`.

- Single IIV: `etalcl ~ 0.09`
- Correlated IIV (block): `etalcl + etalvc ~ c(var_cl, cov, var_vc)`
- Fixed: wrap in `fixed()` when the source reports a known value (see "Fixed parameters" above for the broader guidance applying to all parameter types).

Do **not** use `iiv_`, `IIV_`, or `bsv_` prefixes for new models. The two most recent existing models (`Clegg_2024_nirsevimab`, `Hu_2026_clesrovimab`) write `etacl` without the `l`; this skill standardizes on `etalcl` going forward. Existing files are not migrated.

Document `omega²` = `log(CV² + 1)` in a comment when translating CV% to the internal variance scale.

Non-normal eta distributions are written out in `model()` with structural shape THETAs named after the transformed parameter (spelled as in `ini()`):

- `boxcox_<param>` -- Box-Cox lambda on `exp(eta<param>)` (Siebinga 2024).
- `logitskew_<param>` / `logitwidth_<param>` -- logit-transformed eta, `<param>_i = <param> + (expit(logitskew_<param> + eta<param>) - expit(logitskew_<param>)) * logitwidth_<param>` (paper `LGT1` / `LGT2`; founding example `Du_2026_cendakimab.R`).

A combined uniform-binomial (CUB) count likelihood's mixture weight is `logitpinform` (bare `pinform`, the probability a record is informative/binomial rather than uniform; founding example `Du_2026_cendakimab.R`). It mixes likelihoods per record, unlike the subject-level mixing weights `frac` / `alfm`.

## Covariate-effect parameters

Canonical form: `cov_<cov>_<param>` (`<cov>` first, `<param>` second). Examples:
`cov_wt_cl`, `cov_ada_cl`, `cov_black_cl`. Never reverse the order
(`cov_cl_wt` is wrong).

A derived multiplier in `model()` is `mult_<cov>_<param>`
(`mult_wt_cl <- (WT / 70)^cov_wt_cl`), so it cannot share the coefficient's name.

Power-style effect: keep the same naming and apply as `COV^cov_<cov>_<param>` if
the source parameterizes it that way; comment the form.

### Three-token covariate effects

When a covariate effect is tied to a specific metabolite, a paired
parameter (shared exponent), or a multi-component CL arm, append the
appropriate token at the end:

- **Metabolite-suffixed**: `cov_<cov>_<param>_<metab>`. Examples:
  `cov_wt_cl_mmae`, `cov_alb_cl_dxd`, `cov_creat_cl_sn38`. The `<metab>` token
  must be one of the registered metabolites in
  `R/conventions.R::registeredMetabolites`.
- **Shared exponent (single estimated value applied to two parameters)**:
  `cov_<cov>_<param1>_<param2>`. Examples: `cov_wt_cl_q` (shared WT exponent on
  CL and Q), `cov_wt_vc_vp` (shared WT exponent on Vc and Vp). The
  `<param2>` token must be a bare PK parameter
  (`pkBareParams`). Source-paper terms like `clq`, `vss`, `vcvp` translate
  to: `clq` → `cl_q`; `vss` → `vc_vp` (Vss = Vc + Vp); `vcvp` → `vc_vp`.
- **Multi-component CL**: `cov_<cov>_cl_ss` or `cov_<cov>_cl_time` or `cov_<cov>_cl_renal`. Examples: `cov_wt_cl_ss`, `cov_alb_cl_time`. Source-paper terms `clinf` / `clss` → `cl_ss`; `clt` → `cl_time`.

### Hyperbolic covariate half-points (`<cov>50_<param>`)

When a continuous covariate changes a parameter through a hill = 1 (or
sigmoid) Emax term, `param <- exp(lparam) * (1 +/- cov_<cov>_<param> * COV^hill / (<cov>50_<param>^hill + COV^hill))`,
name the maximal fractional change with the ordinary covariate-effect
grammar (`cov_<cov>_<param>`, log form `lcov_<cov>_<param>`, IIV
`etalcov_<cov>_<param>`) and the half-point `<cov>50_<param>` (log form
`l<cov>50_<param>`). Registered members: `age50_kel` (chronological age in
years; `Ogungbenro_2019_simvastatin.R`) and `vload50_cl` (plasma viral load
on the linear scale; `Smith_2026_VRC07523LS.R`, with `cov_vload_cl` and a
time-varying `HIV_VLOAD`). Do not name these as PD `ec50` / `emax`: the
driver is a covariate, not a drug concentration.

### Compound covariate names

Some canonical covariates contain underscores (e.g., `RACE_BLACK`,
`RACE_ASIAN`, `ADA_TITER`, `PRIOR_GAST`). The covariate-effect name
preserves the underscore: `cov_race_black_cl`, `cov_race_asian_vc`,
`cov_ada_titer_cl`. The `checkModelConventions()` covariate-effect regex
accepts these without complaint.

### Categorical / binary covariate effects

When the same parameter is modified by a set of binary indicators (e.g.,
race indicators), give each indicator its own covariate-effect parameter:

```r
cov_asian_cl       # CL effect for Asian (vs reference)
cov_black_cl       # CL effect for Black (vs reference)
cov_multiracial_cl # CL effect for Multiracial (vs reference)
```

Do not lump them under a single `cov_race_cl` (ambiguous); do not omit the
parameter token (`cov_asian` is wrong — it must end in `_cl` or `_vc` or
similar to identify what it modifies).

### Stratum-suffixed parameters

Some papers estimate the *same quantity twice* -- once in each of two or more
sub-populations -- inside a **single joint fit**. The canonical name supplies
exactly one slot for that quantity, so each stratum's estimate takes an explicit
suffix naming the stratum:

```r
lcl_agegt2     <- log(2.59) ; label("Typical clearance for age > 2 years ... (L/h)")
lcl_agele2     <- log(1.98) ; label("Typical clearance for age <= 2 years ... (L/h)")
cov_wt_cl_agegt2 <- 0.38      ; label("Power exponent on (WT/12) for CL, age > 2 years (unitless)")
cov_wt_cl_agele2 <- 0.739     ; label("Power exponent on (WT/12) for CL, age <= 2 years (unitless)")
```

Rules:

- **Symmetric.** Every stratum carries a suffix; none keeps the bare canonical.
  A bare `lcl` silently meaning "the age > 2 y value" is exactly the ambiguity
  the suffix exists to remove, and papers of this shape report parallel
  estimates rather than a reference plus an offset.
- **The suffix names the stratum, not the paper's symbol.** `_agele2` /
  `_agegt2` (age <= 2 / age > 2), `_center1` / `_center2`, `_ped` / `_adult`,
  `_diab` / `_nodiab` (with / without diabetes, `emax_diab` / `emax_nodiab` in
  `Park_2021_acute_ischemic_stroke_mrs.R`). The levels `checkModelConventions()`
  accepts are listed in `data-raw/registers/parameters/`.
  Keep it lower-case and readable; a reader must be able to tell which subgroup
  the number belongs to without opening the paper.
  A randomized-arm split with no exposure term uses the treatment-arm levels
  `_drug` / `_placebo`, selected by `PLACEBO` (`lkse_drug` / `lkse_placebo` in
  `Sheng_2024_sugemalimab_tgi_stein.R`).
- **Only suffix what is actually stratum-specific.** Anything the joint fit
  shares (in the founding example: the volume, the CLcr exponent, the IIV)
  keeps its bare canonical name. Suffixing a shared parameter falsely implies
  the paper estimated it more than once.
- **Applies on top of any canonical form**, including the covariate-effect
  grammar: `cov_<cov>_<param>_<stratum>`. This is *not* one of the three-token
  forms above -- the trailing token is a stratum label, not a metabolite, a
  second PK parameter, or a CL component. Disambiguate by what the token names:
  a registered metabolite (`R/conventions.R::registeredMetabolites`) -> the
  metabolite form; a bare PK parameter (`pkBareParams`) -> the shared-exponent
  form; `ss` / `time` / `renal` -> multi-component CL; anything else -> a
  stratum.
- **One model file, not N.** A stratified joint fit is a single model
  (`references/replicate-author-structure.md`); the suffixes are what let one
  file hold every stratum. Split into separate files only when the paper fit
  separate models.

Founding example: `Shen_2024_vancomycin.R` (Shen 2024 vancomycin popPK -- an
age-cutoff model estimating both a typical CL and a body-weight allometric
exponent in each of two age strata within one NONMEM run, OFV 2272.810).
Precedent predating this entry, in files that use the pattern without having
registered it: `Duong_2016_WHIG_T2DM.R` (`b0_s1` / `b0_s23`),
`Frohlich_2018_mRNA_translation.R` (`lkdeg_egfp` / `lkdeg_d2egfp`),
`Friberg_2012_voriconazole.R` (`expSd_study1` / `expSd_study2` / `expSd_study34`).

**Registered levels.** For the stratifiers sex, ADA status, regimen, route,
tumour type, study / phase, population, assay, sampling design, time window
and mixture class, the level must come from the vocabulary in the
"Stratum-suffixed parameters" section of `data-raw/registers/parameters/`
(`female` / `male`, `ada_pos` / `ada_neg`, `mono` / `combo`, `iv` / `sc` / `im`
/ `oral`, the lower-cased `TUMTP_<X>` / `ROUTE_<X>` / `STUDY_<X>` remainder,
`study<n>`, `phase<n>`, `hv` / `patient`, `elisa` / `eclia` / `lcms` /
`immuno` / ..., `intensive` / `sparse`, `early` / `late`, `mix<n>`), so
`.parseStratifiedName()` can split the name and `checkModelConventions()` can
accept it. A residual error takes the output between the canonical stem and
the level: `propSd_Cc_iv`, `expSd_m1_phase3`, `expSd_Cc_hv` (never
`CcpropSdIv` / `propSdPhase1` / `expSdHv`). A factor that scales one residual
SD in a subgroup is a covariate effect, not a level value (`cov_phase12_sd`). A
stratifier outside that list (age band, centre, formulation, sampling site,
feeding state) is a new family: sidecar-ask before minting its levels.

## Endogenous / mechanistic parameters

For endogenous turnover, steady-state, and enzyme-kinetic models (e.g., `igg_kim_2006`, `phenylalanine_charbonneau_2021`), parameters come from mechanism rather than from a CL/V parameterization. Keep the paper's concepts, and spell their names by the rule at the top of this file. Log-transform only positive-constrained parameters that are being *estimated* — not mechanistic constants that the source paper reports as point values.

Recommended patterns:

- `vmax`, `km` — Michaelis–Menten constants for each enzyme / transporter. Name-disambiguate when several coexist: `vmax_pah`, `km_pah`, `vmax_trans`, `km_trans`.
- `kint`, `kcat`, `kpro`, `krmr` — fractional rate constants (1/time). When a rate is recomputed at steady state vs. dynamically, suffix the steady-state value with `_0` (e.g., `kcat_0`) and leave the dynamic one unsuffixed.
- `rbase_<species>` — baseline concentration of an endogenous species (e.g., `rbase_phe`). Use this as the initial condition: `<species>(0) <- rbase_<species>`.
- `f_<fraction>` — unitless fractional-activity scalars (e.g., `f_pah` = fraction of healthy PAH activity).
- Response-state and aging-layer rate constants: `k<state>` fills a named state (`kbwloss`, `khba1cred`, `knausea`), `emax_<state>` is its logistic plateau, `kdam` / `krep_clear` / `krep_deg` / `krapa` drive `damage` / `repair`, `kprod_frailty` / `ksuppress_frailty_repair` / `kprod_bioagegap` drive `frailty` / `bioagegap`, and `drug_d` / `drug_r` are `fixed()` time-averaged combination-therapy scalars. Founding example: `Goryanin_2026_semaglutide_aging_qsp.R`.
- `vd` — body-weight-normalized volume of distribution (L/kg) when the paper uses it that way. Don't rename to `vc` if the paper's mechanism makes `vd` meaningful.

Pulsatile hormone secretion (`vanEsdonk_2020_bim23b065_gh.R`): Gaussian pulses
with `lpulse_width_<hormone>` (pulse SD) and `lamp_<hormone>` (peak secretion
rate), one amplitude eta per pulse slot `etalamp_<hormone>_t<k>`, pulse times as
covariates `<HORMONE>_PULSE_T<k>`. A cumulative-exposure inhibition of a
synthesis rate takes `slope_tol_<output>` (`slope_tol_prl`).

Constants spelled out in the `model()` block (molecular weights, stoichiometric conversion factors, reference weights) should sit at the **top** of `model()` before any derived quantity, with a unit comment.

Endogenous models typically have:

- **No `eta*` IIV parameters.** The model is a typical-value mechanism.
- **No residual error.** Deterministic simulation is the intended use.
- **No dosing events.** The state starts at biological baseline.

When the paper *does* report variability or residual error for an endogenous model, follow the standard IIV / residual conventions.

## Residual error

- Proportional: `propSd` (used with `~ prop(...)` or `~ prop(...) + add(...)`)
- Additive: `addSd` (used with `~ add(...)`)
- Log-normal / log-scale: `expSd` (used with `~ lnorm(...)`; a distinct error structure from proportional — the SD applies on the exponentiated scale)
- Combined: `Cc ~ add(addSd) + prop(propSd)`

For multi-output models, the per-output form is `<errorname>_<output>` (parameter name first, output suffix second): `propSd_Ccsf`, `addSd_tumorSize`, `expSd_TotalTau`. The parent observation `Cc` uses the bare suffix-free form (`propSd`, `addSd`, `expSd`).

When the source reports log-additive error (NONMEM `Y = LOG(F) + EPS(1)` on log-transformed observations) or an exponential error (`Y = F * EXP(EPS(1))`), the parameter is `expSd` with `~ lnorm(expSd)`, not `propSd`. A combined error on log-transformed data, `W = SQRT(a**2 + (b/F)**2)`, is `~ lnorm(expSd) + pow(addSd, powExp)` with `powExp <- fixed(-1)`; see "Log-transformed data" in `nonmem-translation.md`.

## Covariate column names

Not listed here. See `data-raw/registers/covariates/` — the authoritative register. Any covariate used in a model must exist in that register; if it doesn't, propose adding an entry (skill workflow step).

## File-level metadata

Every model function body begins with:

```r
description <- "<One-sentence summary used in model listings>"
reference   <- "<Full citation including DOI>"   # c("<paper>", "<FDA review>") when one analysis is reported in two places
units       <- list(time = "<unit>", dosing = "<unit>", concentration = "<unit>")
covariateData <- list(
  <NAME> = list(
    description       = "<what it is>",
    units             = "<unit or (binary)>",
    type              = "<continuous | binary | categorical | count>",
    reference_category = "<for categorical/binary; the 0 group>",
    notes             = "<derivation, time-varying vs fixed, etc.>",
    source_name       = "<the column name used in the source paper, if different>"
  )
)
population <- list(
  species      = "<required: 'human', 'rat (Sprague-Dawley)', 'mouse (HBCx-9 PDX)', 'beagle dog', 'in vitro (SKBR3 cell line)', etc.; for pooled cohorts list each (e.g., 'human + rat')>",
  n_subjects   = <integer>,
  n_studies    = <integer>,
  age_range    = "<e.g., 0-24 months>",
  weight_range = "<e.g., 2-12 kg>",
  sex_female_pct = <numeric>,
  race_ethnicity = c(White = <pct>, Black = <pct>, Asian = <pct>, Other = <pct>),
  disease_state = "<e.g., healthy infants at risk for RSV>",
  dose_range    = "<e.g., 50-200 mg IM>",
  regions       = "<e.g., North America, EU, Japan>",
  notes         = "<free text>"
  # Additional keys permitted — add any other important population details
)
```

After this metadata block come `ini()` and `model()`.

## File naming

- Path: `inst/modeldb/<category>/<FirstAuthor>_<Year>_<drug>.R`.
- Function name **must** equal the filename minus `.R`. Enforced by `buildModelDb()`.
- `<FirstAuthor>` is the paper's first-author surname, normalised to plain ASCII CamelCase per the rules below. `<Year>` is the four-digit publication year. `<drug>` is the drug INN in lowercase (with a species or mechanism-class suffix when applicable — see SKILL.md Phase 1 steps 3 and 3a).

### Author-surname normalization (hard default — no sidecar)

<!-- Canonical home — referenced from SKILL.md Phase 1 Step 3b and pre-flight-checklist.md. -->

CamelCase across separators is the **default behaviour**. Apply silently — do NOT raise a stop-and-ask sidecar to confirm the filename form.

| Source author surname | File basename stem | Notes |
|---|---|---|
| `Lohy Das`     | `LohyDas`       | Drop spaces, CamelCase across the drop |
| `Ait-Oudhia`   | `AitOudhia`     | Drop hyphens, CamelCase across the drop |
| `O'Brien`      | `OBrien`        | Drop apostrophes, CamelCase across the drop |
| `Câmara`       | `Camara`        | Transliterate accents |
| `Müller`       | `Muller`        | Transliterate accents |
| `Łukasz`       | `Lukasz`        | Transliterate accented Latin extensions |
| `van Rongen`   | `vanRongen`     | Lowercase particle preserved when author publishes that way |
| `de Winter`    | `deWinter`      | Lowercase particle preserved |
| `Von Bonin`    | `VonBonin`      | Capitalised particle preserved when author publishes that way |
| `Mac Donald`   | `MacDonald`     | Drop space, CamelCase |
| `Câmara De Souza` | `CamaraDeSouza` | Combination: transliterate accent AND drop space AND preserve published particle case |

Rules:

- **Hyphens, spaces, apostrophes**: drop, CamelCase across the drop.
- **Accents and other diacritics**: transliterate to plain ASCII. The filename must be ASCII-only so the function name (= filename minus `.R`) is a valid R identifier without quoting.
- **Lowercase particles** ("van", "de", "von", "ten", "le", "du", "la", "del", "el", etc.): preserve the lowercase first letter when the author publishes that way (`van Rongen` → `vanRongen`, `de Kock` → `deKock`).
- **Capitalised particles**: follow the published author form (`Von Bonin` → `VonBonin`, `De Kock` → `DeKock`).

Precedents in `inst/modeldb/specificDrugs/`: `AitOudhia_2012_canakinumab.R`. The same normalised stem is used for the vignette basename, the `vignette <- "..."` field, the worktree branch name in Phase 2, and the PR title.

### Year-letter collision suffix

When two extractions resolve to the same `<FirstAuthor>_<Year>_<drug>` name (e.g., two same-author/year/drug entries with different scenarios), append a lowercase letter to the year — `Author_2019a_drug.R`, `Author_2019b_drug.R`. Allocate letters in chronological model-development order when known. Never overwrite an existing file silently.

## Time-varying clearance (issue #481)

If clearance depends on time, use the stem that matches the functional form so
the structure can be found by name. `checkModelConventions()` warns when a
clearance expression references `t` / `time` without one of these.

| Form | Stem | Roles |
|---|---|---|
| Sigmoidal in time: `cl <- cl_base * exp(max * t^g / (t50^g + t^g))` | `cl_time_` | `cl_time_max`, `cl_t50`, `cl_time_hill` |
| Exponential decay to a constant: `cl <- cl_exp_inf + cl_exp_component * exp(-k * t)` | `cl_exp_` | `cl_exp_inf`, `cl_exp_component`, `cl_exp_kdes` |
| Exponential change by a fraction of the baseline: `cl <- cl * (1 + cl_exp_famp * (1 - exp(-cl_exp_kdes * t)))` | `cl_exp_` | `cl_exp_famp` (signed, linear; negative = decline), `cl_exp_kdes`. Founding example: `Yang_2021_unecritinib.R` |
| Exponential recovery of a fractional deficit below the asymptote: `cl <- cl * (1 - cl_exp_fdef * exp(-cl_exp_kdes * t))` | `cl_exp_` | `cl_exp_fdef` (linear; `cl` is the ASYMPTOTE, not the t = 0 value), `lcl_exp_kdes`. Founding example: `OHanlon_2024_milrinone.R` |
| Concentration-driven autoinduction: `cl <- cl_base * exp(max * C^g/(ec50^g + C^g) * t/(t50 + t))` | `cl_time_` + `cl_conc_` | `cl_time_max`, `cl_t50`, `cl_ec50`, `cl_conc_hill` |
| Linear in time: `cl <- cl_base * (1 + slope * t)` | `cl_time_` | `cl_time_slope` (1/time; a percent per unit time is divided by 100). Founding example: `Cloesmeijer_2020_clonidine.R` |
| Piecewise-constant step: `cl <- cl * (t < tclchange) + cl_late * (t >= tclchange)` | `tclchange` | `ltclchange`, `lcl_late` |
| Fractional exponential change: `cl <- cl_base * (1 + cl_exp_famp * (1 - exp(-cl_exp_kdes * t)))` | `cl_exp_` | `cl_exp_famp` (signed fraction, linear scale), `lcl_exp_kdes`. Founding example: `Wojciechowski_2022_abrocitinib.R` |
| Exponential relaxation to a multiplicative fraction of the baseline: `vmax <- vmax * (vmax_exp_finf + (1 - vmax_exp_finf) * exp(-vmax_exp_kdes * t))` | `<p>_exp_` | `l<p>_exp_finf` (log scale, asymptote / baseline ratio; `finf = 1 + famp`, used when the source estimates the ratio with multiplicative covariate effects), `l<p>_exp_kdes`. Founding example: `BravoPadros_2026_odronextamab.R` (on `vmax`) |

The third form carries two sigmoidicities and they sit on different axes:
`cl_conc_hill` is the Hill coefficient on CONCENTRATION (the `C^g/(ec50^g +
C^g)` factor), `cl_time_hill` is the one on TIME. A model with both must name
both; a model whose time factor is the plain hyperbola `t/(t50 + t)` has no
`cl_time_hill` at all. `cl_ec50` is the driver concentration giving
half-maximal induction and belongs to the concentration factor, not to
`cl_t50`. Founding example: `Du_2025_repotrectinib.R`, where the driver is the
pre-dose trough held constant across the dosing interval.

Prefix `l` for the log scale (`lcl_t50`), `eta` for the IIV partner
(`etacl_time_max`), `cov_<cov>_` for a covariate effect
(`cov_nhl_cl_exp_kdes`).

**The magnitude and the time Hill coefficient follow the source's scale**
(maintainers' ruling 2026-12-01). The magnitude is `cl_time_max`, bare and
signed, when the source estimated it directly (`EMAX = THETA(n)`, with an
additive or exponential eta, or a source that does not say) -- the usual case,
and the only one possible for a negative value. It is `lcl_time_emax`, the log
of the positive magnitude with the sign applied in `model()`
(`cl_time_max_i <- -exp(lcl_time_emax + etalcl_time_emax)`), only when the
source estimated that logarithm (`IMAX = -EXP(THETA(n))`, a table of
`exp(theta)`). The older log spelling of the magnitude is retired. The time
Hill coefficient is `cl_time_hill` unless the source estimated its log, when it
is `lcl_time_hill`. Exponential IIV on a bare parameter is
`cl_time_max_i <- cl_time_max * exp(etacl_time_max)`.

Do **not** use `emax`, `imax`, `gamma`, `hill` or `t50` BARE for clearance
time-dependence: all of them are also standard PD parameter names, and several
models carry both a PD `emax` and a clearance one. The `cl_` prefix is what
keeps `cl_t50` and `cl_time_hill` distinct from their PD namesakes.

The fractional exponential form also applies to a PD parameter. A maximal
drug effect that wanes with time after the first dose (tachyphylaxis) is
`emax <- emax * (1 + emax_exp_famp * (1 - exp(-emax_exp_kdes * t)))`, with
`emax_exp_famp` signed and linear (`-1` = the effect is eventually lost) and
`lemax_exp_kdes` on the log scale. A paper that prints the rate as a
half-life gives `lemax_exp_kdes = log(log(2) / thalf)`. Founding example:
`Wojciechowski_2022_abrocitinib_platelets.R` (paper `DELTATCPX`, `kTCPX`).

**The symbol the ODE consumes is the total clearance.** Name components so they
cannot be mistaken for it -- `cl_exp_component`, not `cl_time` or `cl_t_now`. A
decaying component can fall by dozens of orders of magnitude over a treatment
course, which is meaningless in isolation but looks like a clearance value.

Periodic (diurnal / circadian) variation is a different structure and keeps its
own names; do not fold it into `cl_time_` or `cl_exp_`.

## Time-varying absorption rate

If the absorption rate constant itself changes with the time since the dose,
both registered forms share the asymptote `kamax` (`lkamax`) and differ in the
shape of the rise:

| Form | Roles |
|---|---|
| Weibull: `ka <- kamax * (1 - exp(-(rate_weibull * tad(depot))^shape_weibull))` | `lkamax`, `lrate_weibull`, `lshape_weibull`. Founding example: `Desai_2016_isavuconazole.R` |
| Hill: `ka <- kamax * tad(depot)^ka_time_hill / (ka_t50^ka_time_hill + tad(depot)^ka_time_hill)` | `lkamax`, `lka_t50`, `ka_time_hill` (bare unless the source estimated its log, as for `cl_time_hill`); `tad` resets at each dose. Founding example: `Alhadab_2020_venetoclax_ritonavir.R` |

Guard `tad(depot)` with `if (tad(depot) >= 0)`: it is NA before the first dose
into that depot.

## Postnatal-age maturation (Anderson-Holford form)

Neonatal and paediatric papers routinely describe the maturation of an
elimination process as a sigmoid hyperbolic (Hill) function of **postnatal
age**, in the Anderson & Holford (Annu Rev Pharmacol Toxicol 2008;48:303-332)
form. The distinguishing feature is that the maturation term is **additive on
the absolute scale** and the driver is an *age* axis, not treatment time:

```
cl <- cl_pna0 + cl_matspan * PNA^hill / (pna50^hill + PNA^hill)
```

so the curve runs from `cl_pna0` at PNA 0 to the asymptote
`cl_pna0 + cl_matspan`, reaching the midpoint at `PNA = pna50`.

| Role | Name | Notes |
|---|---|---|
| Value of the maturing parameter at postnatal age 0 | `cl_pna0` | The intercept, not the asymptote. Prefix `l` for the log scale (`lcl_pna0`). |
| Absolute amount gained between birth and full maturation | `cl_matspan` | The *span*, not the plateau: the plateau is `cl_pna0 + cl_matspan`. Named so it cannot be mistaken for a total clearance. |
| Postnatal age at half of the maturation span | `pna50` | Carries the PNA anchor in the name, so it is distinct from the bare `t50` that `cl_time_` forbids and from a PD `ec50`. |
| Sigmoidicity of the maturation | `lhill` | Already canonical -- see "Sigmoidal PD shape parameters". No separate maturation-specific spelling. |

A different postnatal-age form describes the *decay of an excess present at
birth* rather than a rise toward maturity (O'Hanlon 2024 milrinone, where
neonatal volume is twice its size-standardised mature value at birth):

```
vc <- vc * (1 + vc_pna_famp * exp(-vc_pna_kdes * PNA))
```

`vc_pna_famp` is the linear fractional excess at PNA 0 and `lvc_pna_kdes` the
log-scale decay rate per unit of postnatal age (a half-time `TVOL` gives
`log(log(2) / TVOL)`). Swap the stem for another parameter
(`<param>_pna_famp`, `l<param>_pna_kdes`). Founding example:
`OHanlon_2024_milrinone.R`.

Substitute the maturing parameter's own stem for `cl_` when the model matures
something other than clearance (`gfr_pna0` / `gfr_matspan` for a glomerular
filtration rate, and so on).

**Boundary against `cl_time_`.** This family is *not* the `cl_time_` family of
the previous section, and the two must not be merged. `cl_time_max` is defined
as the magnitude of a **log**-clearance change consumed inside
`exp(cl_time_max * t^hill/(t50^hill + t^hill))`, and its driver `t` is time on
study or on treatment. Here the amplitude is an **absolute** increment in the
parameter's own units and the driver is the subject's postnatal age, which is a
property of the subject rather than of the analysis. A model that matures with
age *and* drifts with time on treatment can therefore carry both families at
once without a name collision.

Example models: `inst/modeldb/specificDrugs/Kata_2025_ganciclovir_maturation.R`
(founding example; GCV clearance in mL/min/1.73m^2 maturing over postnatal age
in a preterm neonate) and `inst/modeldb/endogenous/Wu_2024_gfr_maturation.R`
(the same structure applied to GFR, using the parameter-specific stems
`lgfrbirth` / `lgfrmax` for the birth value and the allometrically-scaled
plateau, together with `lpna50` and `lhill`).
