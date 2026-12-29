Rappaport_2009_benzene_onepathway <- function() {
  description <- paste(
    "Environmental toxicokinetics (human). Static one-pathway",
    "Michaelis-Menten-like exposure-response model relating the sum of",
    "urinary benzene metabolites (phenol + hydroquinone + catechol +",
    "muconic acid + S-phenylmercapturic acid, uM) to the full-shift",
    "benzene air concentration (ppm) in 263 nonsmoking Chinese female",
    "workers. A single saturable metabolic pathway (Emax = Ymax, EC50 =",
    "X50) over a background level (rbase = Y0, from endogenous and dietary",
    "sources). CONC_BENZENE_PPM is the exposure x-axis; the model has no",
    "PK, no time dynamics, and no dosing events. This is the one-pathway",
    "comparator (Equation 1), the form previously assumed in regulatory",
    "risk assessment; Rappaport 2009's preferred model is the two-pathway",
    "companion (Rappaport_2009_benzene_twopathway). See the vignette",
    "Assumptions and deviations for the out-of-scope (non-popPK) caveats."
  )

  reference <- paste(
    "Rappaport SM, Kim S, Lan Q, Vermeulen R, Waidyanatha S, Zhang L,",
    "Li G, Yin S, Hayes RB, Rothman N, Smith MT.",
    "Evidence that humans metabolize benzene via two pathways.",
    "Environ Health Perspect. 2009;117(6):946-952.",
    "doi:10.1289/ehp.0800510."
  )

  vignette <- "Rappaport_2009_benzene"

  units <- list(
    time = "(none -- static exposure-response, no time evolution)",
    dosing = "(none -- no PK dose; CONC_BENZENE_PPM is an inhalation exposure covariate)",
    concentration = "uM (sum of urinary benzene metabolites)"
  )

  covariateData <- list(
    CONC_BENZENE_PPM = list(
      description = paste(
        "Full-shift personal benzene air concentration (ppm) matched to",
        "the post-shift urine sample, supplied as a per-record exogenous",
        "covariate. This is the exposure (x) axis of the static",
        "Michaelis-Menten-like exposure-response model; the response is the",
        "sum of urinary benzene metabolites (uM). The model has no PK and",
        "no time dynamics."
      ),
      units = "ppm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the saturable term",
        "emax * CONC_BENZENE_PPM / (ec50 + CONC_BENZENE_PPM);",
        "CONC_BENZENE_PPM = 0 yields totalMetabolites = rbase (background",
        "level only, no benzene-derived metabolites). Registered as the",
        "canonical CONC_BENZENE_PPM in inst/references/covariate-columns.md."
      ),
      source_name = "(Rappaport 2009 Methods, 'Study population and air and biological monitoring'; the variable X (ppm) in Equations 1 and 2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 263L,
    n_studies = 2L,
    age_range = "18-52 years (median 32; 10th-90th percentile 21-44)",
    weight_range = "39-96 kg (median 57; 10th-90th percentile 48-70)",
    sex_female_pct = 100,
    race_ethnicity = "Chinese",
    disease_state = "healthy benzene-exposed and control workers",
    dose_range = paste(
      "Estimated full-shift benzene air exposure 1.5e-4 to 299 ppm",
      "(median 0.644 ppm; 10th-90th percentile 0.002-8.97 ppm)."
    ),
    regions = "China (Shanghai 1992; Tianjin 2000-2001)",
    notes = paste(
      "Nonsmoking females only (159 benzene-exposed + 84 control with",
      "complete data; analysis restricted to 263 after removing one",
      "outlier), chosen because sex and smoking were highly correlated in",
      "the pooled cohort and confounded the kinetic parameters. 243",
      "subjects had repeated measurements (median 3 paired air/urine",
      "samples each); geometric means were used for those subjects, for a",
      "total of 391 matched air/urine samples. Body mass index 15.4-38.2",
      "kg/m^2 (median 21.8). The model was fit by pooled nonlinear",
      "regression (SAS NLIN) on natural-log-transformed Y and X, not as a",
      "mixed-effects model, so no IIV / between-subject variance is",
      "reported; see vignette Assumptions and deviations."
    )
  )

  ini({
    # ====================================================================
    # Background level of total metabolites Y0 (uM), from endogenous and
    # dietary sources (particularly phenol, hydroquinone and catechol),
    # i.e. the metabolite level at zero benzene exposure. A PD-style
    # biomarker baseline -> canonical lrbase.
    # Source: Rappaport 2009 Table 2, one-pathway (Equation 1), row 'Y0
    # (uM)', original model estimate 94.64 (SE 4.774).
    # ====================================================================
    lrbase <- log(94.64)
    label("Background total-metabolite level Y0 (uM)")

    # ====================================================================
    # Maximum (asymptotic) benzene-derived total-metabolite level Ymax
    # (uM), analogous to vmax; the Emax of the saturable exposure-response.
    # Source: Rappaport 2009 Table 2, one-pathway, row 'Ymax (uM)',
    # original model estimate 8,253 (SE 2,877).
    # ====================================================================
    lemax <- log(8253)
    label("Maximum benzene-derived total-metabolite level Ymax (uM)")

    # ====================================================================
    # Benzene air concentration at which Y = Ymax/2, X50 (ppm), analogous
    # to Km; the EC50 of the saturable exposure-response.
    # Source: Rappaport 2009 Table 2, one-pathway, row 'X50 (ppm)',
    # original model estimate 120.3 (SE 47.49).
    # ====================================================================
    lec50 <- log(120.3)
    label("Benzene air concentration at half-maximal metabolite level X50 (ppm)")

    # ====================================================================
    # Residual error. Rappaport 2009 fit log-transformed Y and X by pooled
    # nonlinear regression and reports parameter SEs / bootstrap CIs, NOT
    # an observation-level residual-error structure. The text notes a
    # 'roughly 5-fold range of metabolite levels among nonsmoking females
    # at a given air concentration' (Results, Figure 2). A placeholder
    # proportional residual SD of 0.3 (fixed) is carried so the model is
    # nlmixr2-fit-compatible; see vignette Assumptions and deviations.
    # ====================================================================
    propSd <- fixed(0.3)
    label("Placeholder proportional residual SD on total metabolites; unreported in source (fraction)")
  })

  model({
    # Back-transform from log scale.
    rbase <- exp(lrbase)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Static one-pathway Michaelis-Menten-like exposure-response
    # (Rappaport 2009 Equation 1):
    #   Y = Y0 + Ymax * X / (X50 + X)
    # with X = benzene air concentration (ppm). The modelled response
    # 'effect' is the sum of urinary benzene metabolites Y (uM); the
    # canonical PD output name 'effect' is used (cf. Grzesk_2016_m3M3FBS).
    # The low-exposure (nonsaturating) slope Ymax/X50 = 68.6 uM/ppm is the
    # exposure-specific metabolite level this model predicts at
    # parts-per-billion levels.
    effect <-
      rbase + emax * CONC_BENZENE_PPM / (ec50 + CONC_BENZENE_PPM)

    effect ~ prop(propSd)
  })
}
