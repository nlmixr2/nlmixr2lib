Rappaport_2009_benzene_twopathway <- function() {
  description <- paste(
    "Environmental toxicokinetics (human). Static two-pathway",
    "Michaelis-Menten-like exposure-response model relating the sum of",
    "urinary benzene metabolites (phenol + hydroquinone + catechol +",
    "muconic acid + S-phenylmercapturic acid, uM) to the full-shift",
    "benzene air concentration (ppm) in 263 nonsmoking Chinese female",
    "workers. Two competing saturable metabolic pathways over a background",
    "level (rbase = Y0): a low-affinity, high-capacity pathway",
    "(emax_lowaff = Ymax,1, ec50_lowaff = X50,1; probably CYP2E1-dominated)",
    "and a high-affinity, low-capacity pathway (emax_highaff = Ymax,2,",
    "ec50_highaff = X50,2; identity unknown, operating primarily < 1 ppm).",
    "CONC_BENZENE_PPM is the exposure x-axis; the model has no PK, no time",
    "dynamics, and no dosing events. This is Rappaport 2009's preferred",
    "model (Equation 2; Akaike weight 0.939 vs 0.061 for the one-pathway",
    "companion Rappaport_2009_benzene_onepathway). See the vignette",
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
        "Enters both saturable terms",
        "emax_lowaff * CONC_BENZENE_PPM / (ec50_lowaff + CONC_BENZENE_PPM)",
        "and emax_highaff * CONC_BENZENE_PPM / (ec50_highaff +",
        "CONC_BENZENE_PPM); CONC_BENZENE_PPM = 0 yields totalMetabolites =",
        "rbase (background level only). Registered as the canonical",
        "CONC_BENZENE_PPM in inst/references/covariate-columns.md."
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
    # Source: Rappaport 2009 Table 2, two-pathway (Equation 2), row 'Y0
    # (uM)', original model estimate 87.20 (SE 5.244).
    # ====================================================================
    lrbase <- log(87.20)
    label("Background total-metabolite level Y0 (uM)")

    # ====================================================================
    # Pathway 1 (low-affinity, high-capacity; probably CYP2E1).
    # Ymax,1 = maximum benzene-derived total-metabolite level (uM).
    # Source: Rappaport 2009 Table 2, two-pathway, row 'Ymax,1 (uM)',
    # original model estimate 14,637 (SE 10,321).
    # ====================================================================
    lemax_lowaff <- log(14637)
    label("Low-affinity pathway maximum metabolite level Ymax,1 (uM)")

    # X50,1 = benzene air concentration at half-maximal metabolite level
    # for pathway 1 (ppm). Larger X50 => lower affinity.
    # Source: Rappaport 2009 Table 2, two-pathway, row 'X50,1 (ppm)',
    # original model estimate 300.6 (SE 260.6).
    lec50_lowaff <- log(300.6)
    label("Low-affinity pathway half-maximal benzene concentration X50,1 (ppm)")

    # ====================================================================
    # Pathway 2 (high-affinity, low-capacity; identity unknown, operating
    # primarily < 1 ppm).
    # Ymax,2 = maximum benzene-derived total-metabolite level (uM).
    # Source: Rappaport 2009 Table 2, two-pathway, row 'Ymax,2 (uM)',
    # original model estimate 80.06 (SE 67.26).
    # ====================================================================
    lemax_highaff <- log(80.06)
    label("High-affinity pathway maximum metabolite level Ymax,2 (uM)")

    # X50,2 = benzene air concentration at half-maximal metabolite level
    # for pathway 2 (ppm). Smaller X50 => higher affinity (X50,2 < X50,1).
    # Source: Rappaport 2009 Table 2, two-pathway, row 'X50,2 (ppm)',
    # original model estimate 0.5938 (SE 0.9616).
    lec50_highaff <- log(0.5938)
    label("High-affinity pathway half-maximal benzene concentration X50,2 (ppm)")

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
    emax_lowaff <- exp(lemax_lowaff)
    ec50_lowaff <- exp(lec50_lowaff)
    emax_highaff <- exp(lemax_highaff)
    ec50_highaff <- exp(lec50_highaff)

    # Static two-pathway Michaelis-Menten-like exposure-response
    # (Rappaport 2009 Equation 2):
    #   Y = Y0 + Ymax,1 * X / (X50,1 + X) + Ymax,2 * X / (X50,2 + X)
    # with X = benzene air concentration (ppm). The two pathways compete
    # for access to benzene. The modelled response 'effect' is the sum of
    # urinary benzene metabolites Y (uM); the canonical PD output name
    # 'effect' is used (cf. Grzesk_2016_m3M3FBS). The low-exposure
    # (nonsaturating) slope is Ymax,1/X50,1 + Ymax,2/X50,2 =
    # 48.7 + 135 = 184 uM/ppm, the exposure-specific metabolite level
    # predicted at parts-per-billion levels (close to the independent
    # physiologic estimate of 194 uM/ppm).
    effect <-
      rbase +
      emax_lowaff * CONC_BENZENE_PPM / (ec50_lowaff + CONC_BENZENE_PPM) +
      emax_highaff * CONC_BENZENE_PPM / (ec50_highaff + CONC_BENZENE_PPM)

    effect ~ prop(propSd)
  })
}
