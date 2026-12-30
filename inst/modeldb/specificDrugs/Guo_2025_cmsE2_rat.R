Guo_2025_cmsE2_rat <- function() {
  description <- paste(
    "Preclinical (rat). Toxicokinetic PK-toxicodynamic (PK-TD) model of",
    "CMS-E2 (colistin B methanesulphonate, a single-component polymyxin",
    "prodrug developed for lower nephrotoxicity) and its formed active",
    "metabolite colistin B, linked to acute kidney injury biomarkers in male",
    "Sprague-Dawley rats (Guo 2025). Structure matches the companion",
    "colistimethate (CMS) model: a single intraperitoneal dose enters an",
    "absorption compartment (first-order ka) feeding a CMS-E2 central",
    "compartment that eliminates by a linear clearance (CL_CMS-E2) and",
    "converts to colistin B by a first-order rate constant (kmet); colistin B",
    "distributes in a central compartment (shared apparent volume) and",
    "eliminates by its own linear clearance (CL_colistin B). Colistin B plasma",
    "concentration drives two parallel indirect-link effect compartments (a",
    "fast one for creatinine, a slow one for blood urea nitrogen;",
    "equilibration rate Ke, lag time 1/Ke), and each biomarker is a linear",
    "direct effect E = E0 + S*Ce (Fig. 4A, Table 3). PK parameters are",
    "stratified by dose cohort through DOSE_HIGH (1 = 40 mg/kg, 0 = 20 mg/kg",
    "colistin base activity); the toxicodynamic parameters are pooled across",
    "both doses. The active-metabolite state and output carry the registered",
    "colistin suffix `col`, scoped in this file to colistin B. Individual",
    "WinNonlin fits (group means); no population IIV and no residual-error",
    "model were reported. Companion file Guo_2025_colistimethate_rat.R",
    "packages the CMS arm of the same study; at equal 20 mg/kg CBA doses",
    "CMS-E2 showed lower exposure and significantly lower nephrotoxicity."
  )
  reference <- paste(
    "Guo C, Xi L, Qu X, Huang Z, Li S, Li W, Liu X, Zhang J.",
    "The pharmacokinetic-nephrotoxicity relationships of CMS and CMS-E2",
    "from the perspective of plasma and kidney drug concentrations in rats.",
    "Sci Rep. 2025;15:16118. doi:10.1038/s41598-025-96407-7.",
    sep = " "
  )
  vignette <- "Guo_2025_cms_nephrotoxicity"
  units <- list(
    time = "h",
    dosing = "mg/kg CBA (colistin base activity; single intraperitoneal dose into the absorption compartment)",
    concentration = paste(
      "Cc (CMS-E2 plasma, mg/L), Cc_col (colistin B plasma, mg/L),",
      "cr (plasma creatinine, umol/L), bun (blood urea nitrogen, mmol/L)"
    )
  )

  covariateData <- list(
    DOSE_HIGH = list(
      description = "Indicator of the higher (maximal-tolerability) dose cohort.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (20 mg/kg CBA cohort)",
      notes = paste(
        "1 = the 40 mg/kg colistin base activity cohort (maximal tolerability",
        "dose); 0 = the 20 mg/kg CBA cohort (half-maximal). Guo 2025 fitted",
        "each dose group individually in WinNonlin and reported a separate",
        "typical-value PK parameter set per dose (Table 3 CMS-E2 rows), so",
        "this indicator gates the whole PK parameter vector (ka, CL_CMS-E2,",
        "kmet, CL_colistin B, V) rather than a single effect coefficient. It",
        "does not interpolate between the two studied doses. The toxicodynamic",
        "rows of Table 3 are reported per drug (pooled across both doses) and",
        "are not stratified."
      ),
      source_name = "dose group (20 vs 40 mg/kg CBA)"
    )
  )

  # Issue #482: what each ODE state holds. verified = TRUE against Guo 2025
  # Fig. 4A / Table 3. In this file the `col` suffix denotes colistin B (the
  # active form of CMS-E2), not colistin A. The two effect states hold an
  # effect-site colistin B concentration (indirect-link model), not a mass.
  compartmentData <- list(
    depot = list(analyte = "CMS-E2", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CMS-E2", units = "mg/kg", specimen = "plasma", verified = TRUE),
    central_col = list(analyte = "colistin B", units = "mg/kg", specimen = "plasma", verified = TRUE),
    effect1 = list(
      analyte = "colistin B (creatinine effect site)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "colistin B (BUN effect site)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = "3 rats per time point per dose group (Experiment I intensive plasma sampling; Experiment II destructive kidney sampling)",
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "300 +/- 15 g body weight",
    sex_female_pct = 0,
    disease_state = "Healthy rats; acute kidney injury induced by the study drug (functional CR/BUN elevation and reversible tubular damage).",
    dose_range = paste(
      "CMS-E2 reconstituted in saline, single intraperitoneal injection at 20",
      "or 40 mg/kg colistin base activity (half-maximal and maximal",
      "tolerability doses); the dose cohort is carried by the DOSE_HIGH",
      "covariate. The maximal tolerability dose of CMS-E2 (40 mg/kg CBA) was",
      "higher than that of CMS (20 mg/kg CBA)."
    ),
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "Toxicokinetic study. CMS-E2 and the formed colistin B were measured in",
      "plasma and renal cortex by LC-MS/MS; CMS-E2 was quantified indirectly",
      "as the difference between total and free colistin B after acid",
      "hydrolysis. Creatinine and blood urea nitrogen were measured on an",
      "automatic biochemical analyzer. The compartmental PK-TD model",
      "(one-compartment PK per analyte, indirect-link effect compartment,",
      "linear effect) was fitted in WinNonlin 8.1; parameters are reported as",
      "group mean +/- SD of individual fits."
    )
  )

  ini({
    # ================================================================
    # Pharmacokinetics -- Guo 2025 Table 3, CMS-E2 rows. The 20 mg/kg CBA
    # group is the reference (bare name); the 40 mg/kg CBA group is the
    # DOSE_HIGH = 1 cohort (`_highdose` suffix). Clearances in mL/min/kg,
    # volume in mL/kg; model() converts to an h / L / (mg/kg) system.
    #
    # The CMS-E2-to-colistin B conversion is a FIRST-ORDER RATE CONSTANT
    # kmet (1/h). Table 3 prints its column as "(mL/min/kg)" but the
    # footnote and Results prose define it as a rate constant, and the
    # printed numbers carry the same erroneous L/h/kg -> mL/min/kg factor
    # (x 1000/60) applied to the adjacent CL columns; reversing it
    # (x 0.06) recovers 1/h and reproduces Table 1, Fig. 1, the Fig. 3
    # CR/BUN peaks and Fig. S5 across all four arms, whereas the literal
    # clearance reading overpredicts by 3.5-4.4x. The x 0.06 conversion
    # is written inline so the printed Table 3 value stays visible. See
    # vignette Assumptions and deviations (Table 3 unit misprint).
    # ================================================================
    lka <- log(1.20)
    label("CMS-E2 first-order absorption rate constant Ka, 20 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS-E2 20 mg/kg: Ka = 1.20 +/- 0.253 1/h
    lka_highdose <- log(0.673)
    label("CMS-E2 absorption rate constant Ka, 40 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS-E2 40 mg/kg: Ka = 0.673 +/- 0.208 1/h

    lcl <- log(9.69)
    label("CMS-E2 linear clearance CL_CMS-E2, 20 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS-E2 20 mg/kg: CL_CMS-E2 = 9.69 +/- 3.95 mL/min/kg
    lcl_highdose <- log(3.20)
    label("CMS-E2 linear clearance CL_CMS-E2, 40 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS-E2 40 mg/kg: CL_CMS-E2 = 3.20 +/- 1.74 mL/min/kg

    lkmet <- log(1.40 * 0.06)
    label("CMS-E2-to-colistin B first-order conversion rate constant kmet, 20 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS-E2 20 mg/kg: K printed 1.40 (mL/min/kg header); x 0.06 -> 0.0840 1/h, see Errata
    lkmet_highdose <- log(1.46 * 0.06)
    label("CMS-E2-to-colistin B conversion rate constant kmet, 40 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS-E2 40 mg/kg: K printed 1.46; x 0.06 -> 0.0876 1/h, see Errata

    lcl_col <- log(3.31)
    label("Colistin B linear clearance CL_colistin B, 20 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS-E2 20 mg/kg: CL_colistin B = 3.31 +/- 1.03 mL/min/kg
    lcl_col_highdose <- log(1.89)
    label("Colistin B linear clearance CL_colistin B, 40 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS-E2 40 mg/kg: CL_colistin B = 1.89 +/- 0.809 mL/min/kg

    lvc <- log(263)
    label("Apparent central volume V shared by CMS-E2 and colistin B, 20 mg/kg cohort (mL/kg)") # Guo 2025 Table 3 CMS-E2 20 mg/kg: V = 263 +/- 58.3 mL/kg
    lvc_highdose <- log(291)
    label("Apparent central volume V, 40 mg/kg cohort (mL/kg)") # Guo 2025 Table 3 CMS-E2 40 mg/kg: V = 291 +/- 105 mL/kg

    # ================================================================
    # Toxicodynamics -- Guo 2025 Table 3, CMS-E2 rows (both doses pooled).
    # Indirect-link effect compartment per biomarker:
    #   dCe/dt = Ke * (Ccolistin B - Ce);  Tlag = 1/Ke
    # linear direct effect E = E0 + S * Ce. The slope S is significantly
    # lower for CMS-E2 than for CMS (CR P = 0.027, BUN P = 0.043),
    # the paper's quantitative evidence of lower nephrotoxicity.
    # ================================================================
    lke0_cr <- log(0.814)
    label("Creatinine effect-compartment equilibration rate Ke (1/h)") # Guo 2025 Table 3 CR/CMS-E2: Ke = 0.814 +/- 0.524 1/h; lag Tlag = 1/Ke = 1.83 h
    e0_cr <- 23.0
    label("Baseline plasma creatinine E0 before dosing (umol/L)") # Guo 2025 Table 3 CR/CMS-E2: E0 = 23.0 +/- 4.63 umol/L
    slope_cr <- 13.0
    label("Linear slope S between effect-site colistin B and creatinine (mmol/g)") # Guo 2025 Table 3 CR/CMS-E2: S = 13.0 +/- 3.52 mmol/g

    lke0_bun <- log(0.182)
    label("Blood-urea-nitrogen effect-compartment equilibration rate Ke (1/h)") # Guo 2025 Table 3 BUN/CMS-E2: Ke = 0.182 +/- 0.164 1/h; lag Tlag = 1/Ke = 11.9 h
    e0_bun <- 4.01
    label("Baseline blood urea nitrogen E0 before dosing (mmol/L)") # Guo 2025 Table 3 BUN/CMS-E2: E0 = 4.01 +/- 0.789 mmol/L
    slope_bun <- 7.78
    label("Linear slope S between effect-site colistin B and blood urea nitrogen (mol/g)") # Guo 2025 Table 3 BUN/CMS-E2: S = 7.78 +/- 4.56 mol/g

    # ================================================================
    # Residual error. Guo 2025 reports no residual-error model (individual
    # WinNonlin fits); each output takes a fixed(0) residual so no
    # unpublished error magnitude is invented. No IIV was reported, so no
    # etas are declared (see vignette Assumptions and deviations).
    # ================================================================
    propSd <- fixed(0)
    label("CMS-E2 plasma concentration residual SD; not reported by the source (fraction)") # Guo 2025 reports no residual-error model
    propSd_col <- fixed(0)
    label("Colistin B plasma concentration residual SD; not reported by the source (fraction)") # Guo 2025 reports no residual-error model
    addSd_cr <- fixed(0)
    label("Creatinine residual SD; not reported by the source (umol/L)") # Guo 2025 reports no residual-error model
    addSd_bun <- fixed(0)
    label("Blood urea nitrogen residual SD; not reported by the source (mmol/L)") # Guo 2025 reports no residual-error model
  })

  model({
    # Unit conversions to an h / L / (mg per kg) system.
    clConv <- 0.06 # mL/min/kg -> L/h/kg (x 60 min/h / 1000 mL/L)
    vConv <- 0.001 # mL/kg -> L/kg

    # DOSE_HIGH gates the whole PK vector (Viberg 2012 idiom).
    ka <- exp(lka + (lka_highdose - lka) * DOSE_HIGH)
    cl_cms <- exp(lcl + (lcl_highdose - lcl) * DOSE_HIGH) * clConv
    kmet <- exp(lkmet + (lkmet_highdose - lkmet) * DOSE_HIGH)
    cl_col <- exp(lcl_col + (lcl_col_highdose - lcl_col) * DOSE_HIGH) * clConv
    vc <- exp(lvc + (lvc_highdose - lvc) * DOSE_HIGH) * vConv

    Ccms <- central / vc
    Ccol <- central_col / vc

    ke0_cr <- exp(lke0_cr)
    ke0_bun <- exp(lke0_bun)

    # PK: parallel CMS-E2 elimination (CL_CMS-E2) and first-order
    # conversion (kmet); colistin B forms at the conversion rate
    # (1:1 mass, no molar yield reported).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl_cms * Ccms - kmet * central
    d/dt(central_col) <- kmet * central - cl_col * Ccol

    # Indirect-link effect compartments (hold effect-site colistin B conc).
    d/dt(effect1) <- ke0_cr * (Ccol - effect1)
    d/dt(effect2) <- ke0_bun * (Ccol - effect2)

    Cc <- Ccms
    Cc_col <- Ccol
    cr <- e0_cr + slope_cr * effect1
    bun <- e0_bun + slope_bun * effect2

    Cc ~ prop(propSd)
    Cc_col ~ prop(propSd_col)
    cr ~ add(addSd_cr)
    bun ~ add(addSd_bun)
  })
}
