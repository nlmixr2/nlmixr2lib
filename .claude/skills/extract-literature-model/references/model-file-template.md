# Model file template

Copy this skeleton into `inst/modeldb/<category>/<FirstAuthor>_<Year>_<drug>.R` and fill in. Placeholders are wrapped in `<>`. Inline comments that start with `#!` are instructions for the person filling the template and must be deleted before committing.

Related references:
- `compartment-names.md`, `parameter-names.md` — naming rules.
- `nonmem-translation.md` — load only when the source is a NONMEM control stream.
- `covariate-columns.md` (in `inst/references/`) — required register of covariate column names.
- `verification-checklist.md` — run through after first pass.

```r
<FirstAuthor>_<Year>_<drug> <- function() {
  description <- "<One-sentence summary, e.g., 'Two-compartment population PK model for <drug> in <population>'>"
  #! Prepend a class / species prefix to description when applicable
  #! (preclinical, in vitro, PBPK, QSP, MBMA) and use the matching
  #! filename suffix. See SKILL.md Phase 1 step 3 for the preclinical /
  #! in-vitro species rules, and references/pbpk-qsp-mbma.md for the
  #! PBPK / QSP / MBMA discipline (including the strict on-disk-only
  #! parameter-sourcing rule).
  reference   <- "<Full citation with DOI>"
  vignette    <- "<FirstAuthor>_<Year>_<drug>"  #! basename of vignettes/articles/<FirstAuthor>_<Year>_<drug>.Rmd; used by list-of-models to link here
  units       <- list(time = "<h|day|min>", dosing = "<mg|ug|nmol>", concentration = "<ug/mL|ng/mL>")
  #! Use the CANONICAL spelling. checkModelConventions() errors on alternatives
  #! and buildModelDb() aborts: "h" not "hour"/"hr", "min" not "minute",
  #! "ug" not "microgram"/"mcg", "day" not "days".
  #! Spelling only -- never convert between units. If the paper reports in
  #! minutes, write "min" and keep the values in minutes; rewriting them as
  #! hours would misstate every number.
  #! Generic dimensionless models may use the placeholders "time_unit" /
  #! "dose_unit"; real extractions may not.
  #! The block may instead name the dosed compartments and the output variables
  #! directly -- `list(time = "h", depot = "mg", Cc = "ng/mL")` with a matching
  #! `dosing <- c("depot")` line -- which is what `addUnits()` writes; it also
  #! records every inferred parameter unit there ("unitless" for dimensionless
  #! ones) and any conversion constant it inserted in `unitConversions`. Run
  #! `checkUnits(<model>)` to see the inferred units and any inconsistency.

  covariateData <- list(
    #! One entry per covariate. Canonical names come from data-raw/registers/covariates/.
    #! If the source paper uses a different column name, set source_name and, if values must be
    #! transformed (e.g., SEXM -> SEXF), note the transformation in notes and confirm with user.
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-varying; used for allometric scaling with reference weight <ref_wt> kg.",
      source_name        = "WT"
    )
    #! Add further covariates here.
  )

  compartmentData <- list(
    #! REQUIRED whenever the model has d/dt() states. One entry per ODE state,
    #! keyed by the exact state name. Issue #482: there is otherwise no
    #! machine-readable way to ask what molecule a compartment holds or what
    #! biological matrix it represents, and inferring it from the state name
    #! works only while models happen to use `central` / `peripheral1`.
    #!
    #! analyte  -- the molecular species held in this state. The primary drug,
    #!             a named metabolite, a target protein, or a drug-target
    #!             complex. Use the generic drug name, not a trade name.
    #! units    -- units of the STATE (an amount: mg, umol, pmol, nmol), which
    #!             are usually NOT the `units$concentration` above.
    #! specimen -- the biological matrix, from conventions$specimenVocabulary
    #!             (R/conventions.R). Two entries are not matrices and exist
    #!             so you never have to invent one:
    #!               "administration site" -- depot and transit states
    #!               "not applicable"      -- latent / PD / bookkeeping states
    #!                 (effect, precursor*, cumhaz, circ, tumour size, ...)
    #! verified -- TRUE only if you confirmed analyte AND specimen against the
    #!             source paper. FALSE means derived from the state name and
    #!             still needs checking. Do not set TRUE to silence the check.
    central     = list(analyte = "<drug>", units = "<mg|umol>", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "<drug>", units = "<mg|umol>", specimen = "plasma", verified = TRUE),
    depot       = list(analyte = "<drug>", units = "<mg|umol>", specimen = "administration site", verified = TRUE)
    #! Add one entry per remaining d/dt() state.
  )

  population <- list(
    #! Common fields below; all optional except n_subjects and species.
    #! Units/wording match the source. Additional keys welcome
    #! (ga_range, renal_function, hepatic_function, co_medication, ...).
    species        = "<required: 'human', 'rat (Sprague-Dawley)', 'mouse (HBCx-9 PDX)', 'beagle dog', 'in vitro (SKBR3 cell line)', 'human + rat', etc.>",
    n_subjects     = <integer>,
    n_studies      = <integer>,
    age_range      = "<adult: '18-75 years' | pediatric: '0-24 months'>",
    age_median     = "<adult: '52 years' | pediatric: '3 months'>",
    weight_range   = "<adult: '50-120 kg' | pediatric: '2-12 kg'>",
    weight_median  = "<adult: '78 kg' | pediatric: '5 kg'>",
    sex_female_pct = <numeric>,
    race_ethnicity = c(White = <pct>, Black = <pct>, Asian = <pct>, Other = <pct>),
    disease_state  = "<e.g., 'moderate-to-severe atopic dermatitis' or 'healthy infants at risk for RSV'>",
    dose_range     = "<e.g., '150-300 mg SC Q2W' or '50-200 mg IM single dose'>",
    regions        = "<e.g., North America, EU>",
    notes          = "<free text; cite the Table in the source that lists baseline demographics>"
  )

  ini({
    #! Every parameter: log-transform prefix where applicable, label() ending in its unit
    #! alone in parentheses (notes before the slot; "unitless", "fraction", "%" or
    #! "not stated" where they apply; see parameter-names.md § "Parameter label units"),
    #! and a trailing in-file comment pointing to the source location. Wrap fixed values
    #! in fixed(). See parameter-names.md § "Fixed parameters" for source signals and
    #! encoding examples.

    # Structural parameters — reference values for <reference weight / age>
    lka     <- log(<value>); label("<description> (<unit>)")  # <source location>
    lcl     <- log(<value>); label("<description> (<unit>)")  # <source location>
    lvc     <- log(<value>); label("<description> (<unit>)")  # <source location>
    # Add lvp, lq, lfdepot, etc. as applicable
    # If F1 was fixed to 1: lfdepot <- fixed(log(1)); label("Bioavailability (fraction)") # <source location>

    # Allometric / maturation parameters (if applicable)
    # Estimated:           e_wt_cl <- <value>; label("Allometric exponent on CL (unitless)")
    # Fixed at canonical:  e_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)")
    e_wt_cl <- <value>; label("Allometric exponent on CL (unitless)")  # <source location>

    # Covariate effects — one per covariate/parameter combination
    # Wrap in fixed() if the paper held this coefficient constant.
    e_<cov>_<param> <- <value>; label("<Effect of <cov> on <param>> (<unit>)")  # <source location>

    # IIV — eta + transformed parameter name. Use a block for correlated IIV.
    # Use ~ fixed(<var>) for IIVs the paper held constant from a prior publication.
    # SINGLE-quote any source-table text in these comments: rxode2 promotes a
    # trailing comment on a line with no label() into label("<comment>"), and an
    # embedded double quote terminates that string early so the model will not
    # re-parse. Eta lines carry no label(), so this is where it bites.
    # Use fixed(0) inside a c(...) block for off-diagonals NONMEM fixed to zero.
    etalcl + etalvc ~ c(<var_cl>, <cov_cl_vc>, <var_vc>)  # <source location>
    etalka          ~ <var_ka>                              # <source location>

    # Residual error
    # Wrap in fixed() if NONMEM $SIGMA had FIX (LTBS pattern often does this).
    propSd <- <value>; label("Proportional residual error (fraction)")  # <source location>
    # addSd  <- <value>; label("Additive residual error (<units>)")     # uncomment if combined
  })

  model({
    #! Order inside model():
    #!   1. Derived covariate terms (maturation, race/season multipliers)
    #!   2. Individual PK parameters (exp(lX + etaX) * scaling)
    #!   3. Micro-constants (kel, k12, k21)
    #!   4. ODE system (d/dt(...))
    #!   5. Bioavailability / lag-time adjustments
    #!   6. Observation variable (Cc) and error model

    # 1. Derived terms
    # maturation_cl <- 1 - (1 - beta_cl) * exp(-age_term * log(2) / t50_cl)
    # race_cl       <- 1 + e_race_black_cl * RACE_BLACK

    # 2. Individual parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / <ref_wt>)^e_wt_cl  # * maturation_cl * race_cl ...
    vc <- exp(lvc + etalvc) * (WT / <ref_wt>)^e_wt_vc_vp

    # 3. Micro-constants (if using explicit ODEs)
    kel <- cl / vc
    # k12 <- q / vc
    # k21 <- q / vp

    # 4. ODE system
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central
    # d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Bioavailability
    # f(depot) <- exp(lfdepot)

    # 6. Observation and error
    Cc <- central / vc
    Cc ~ prop(propSd)
    # Cc ~ add(addSd) + prop(propSd)
  })
}
```

## Notes

- When the source paper uses `linCmt()`-compatible structure (simple 1/2/3-compartment with first-order or IV absorption), an equally valid body is:
  ```r
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / <ref_wt>)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / <ref_wt>)^e_wt_vc_vp
    vp <- exp(lvp) * (WT / <ref_wt>)^e_wt_vc_vp
    q  <- exp(lq)  * (WT / <ref_wt>)^e_wt_cl
    Cc <- linCmt()
    Cc ~ prop(propSd)
  })
  ```
  Prefer explicit ODEs if the source includes mechanism-specific structure (TMDD, transit chains, enterohepatic cycling).

- Helper functions (e.g., to derive one-hot race indicators from a raw race column) live in `R/` and are exported with roxygen. Name them `<modelname>_<action>()`, e.g., `Clegg_2024_nirsevimab_derive_race_indicators()`. Only add if the covariate encoding is non-trivial.

- Before committing: delete every `#!` instruction comment. Leave the source-location `# <source>` comments — they are the audit trail.

## Documenting non-paper-derived parameter values

When a parameter value did not come from the paper's text or tables — e.g. the
operator read it off a graphical figure, an author supplied it via email
correspondence, or it was carried from an upstream-task model file — record the
provenance inline on the parameter line so the source-trace is unambiguous:

```r
ini({
  # paper-derived (Table 4)
  lcl <- log(0.225) ; label("Clearance (L/day)")

  # author correspondence (J. Almquist email 2026-04-29);
  # see tracking/operator_followups.md F12
  lkdeg <- log(0.0231) ; label("Receptor degradation rate (1/day)")

  # operator-extracted from Figure 2 (digitised); ±10% uncertainty
  lvdxd <- log(0.038) ; label("DXd payload volume; figure-derived (L/kg)")
})
```

Mirror the call-out in the vignette's Assumptions and deviations section (see
`vignette-template.md`).

## `depends_on` lineage in the `reference` field

When a model's PK structure is fixed from another paper already in nlmixr2lib
(typically a `depends_on` task), record both citations so the dependency is
visible in `?modellib`, `checkModelConventions()` output, and `readModelDb()`
metadata — not only in the task YAML:

```r
reference <- paste(
  "Iwaki et al. (2021) J Clin Pharmacol 61(11):1488-1499.",
  "doi:10.1002/jcph.1953.",
  "PK structure adapted from Yao et al. (2018)",
  "J Clin Pharmacol 58(11):1488-1497; see",
  "modellib('Yao_2018_guselkumab').",
  sep = " "
)
```

Use this whenever the task YAML carries a `depends_on:` key referencing an
upstream nlmixr2lib model.
