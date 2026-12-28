Guo_2025_colistimethate_rat <- function() {
  description <- paste(
    "Preclinical (rat). Toxicokinetic PK-toxicodynamic (PK-TD) model of",
    "colistimethate sodium (colistin methanesulphonate, CMS) and its formed",
    "active metabolite colistin, linked to acute kidney injury biomarkers in",
    "male Sprague-Dawley rats (Guo 2025). A single intraperitoneal dose enters",
    "an absorption compartment (first-order ka) feeding a CMS central",
    "compartment that eliminates by a linear clearance (CL_CMS) and converts",
    "to colistin by a first-order rate constant (kmet); colistin distributes",
    "in a central compartment (shared apparent volume) and eliminates by its",
    "own linear clearance (CL_colistin). Colistin plasma concentration drives",
    "two parallel indirect-link effect compartments (a fast one for",
    "creatinine, a slow one for blood urea nitrogen; equilibration rate Ke,",
    "lag time 1/Ke), and each biomarker is a linear direct effect",
    "E = E0 + S*Ce (Fig. 4A, Table 3). PK parameters are stratified by dose",
    "cohort through DOSE_HIGH (1 = 20 mg/kg, 0 = 10 mg/kg colistin base",
    "activity); the toxicodynamic parameters are pooled across both doses.",
    "Individual WinNonlin fits (group means); no population IIV and no",
    "residual-error model were reported. Companion file Guo_2025_cmsE2_rat.R",
    "packages the colistin B methanesulphonate (CMS-E2) arm of the same study."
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
      "Cc (CMS plasma, mg/L), Cc_col (colistin plasma, mg/L),",
      "cr (plasma creatinine, umol/L), bun (blood urea nitrogen, mmol/L)"
    )
  )

  covariateData <- list(
    DOSE_HIGH = list(
      description = "Indicator of the higher (maximal-tolerability) dose cohort.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (10 mg/kg CBA cohort)",
      notes = paste(
        "1 = the 20 mg/kg colistin base activity cohort (maximal tolerability",
        "dose); 0 = the 10 mg/kg CBA cohort (half-maximal). Guo 2025 fitted",
        "each dose group individually in WinNonlin and reported a separate",
        "typical-value PK parameter set per dose (Table 3 CMS rows), so this",
        "indicator gates the whole PK parameter vector (ka, CL_CMS, kmet,",
        "CL_colistin, V) rather than a single effect coefficient. It does not",
        "interpolate between the two studied doses. The toxicodynamic rows of",
        "Table 3 are reported per drug (pooled across both doses) and are not",
        "stratified."
      ),
      source_name = "dose group (10 vs 20 mg/kg CBA)"
    )
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. verified = TRUE: checked against Guo 2025 Fig. 4A /
  # Table 3. The two effect states hold an effect-site COLISTIN concentration
  # (indirect-link model), not a mass.
  compartmentData <- list(
    depot = list(analyte = "CMS", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "CMS", units = "mg/kg", specimen = "plasma", verified = TRUE),
    central_col = list(analyte = "colistin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    effect1 = list(
      analyte = "colistin (creatinine effect site)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(analyte = "colistin (BUN effect site)", units = "mg/L", specimen = "not applicable", verified = TRUE)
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
      "CMS reconstituted in saline, single intraperitoneal injection at 10 or",
      "20 mg/kg colistin base activity (half-maximal and maximal tolerability",
      "doses); the dose cohort is carried by the DOSE_HIGH covariate."
    ),
    regions = "China (Fudan University, Shanghai)",
    notes = paste(
      "Toxicokinetic study. CMS and the formed colistin were measured in",
      "plasma and renal cortex by LC-MS/MS; CMS was quantified indirectly as",
      "the difference between total and free colistin after acid hydrolysis.",
      "Creatinine and blood urea nitrogen were measured on an automatic",
      "biochemical analyzer. The compartmental PK-TD model (one-compartment",
      "PK per analyte, indirect-link effect compartment, linear effect) was",
      "fitted in WinNonlin 8.1; parameters are reported as group mean +/- SD",
      "of individual fits."
    )
  )

  ini({
    # ================================================================
    # Pharmacokinetics -- Guo 2025 Table 3, CMS rows. The 10 mg/kg CBA
    # group is the reference (bare name); the 20 mg/kg CBA group is the
    # DOSE_HIGH = 1 cohort (`_highdose` suffix). Clearances are reported
    # in mL/min/kg and the apparent volume in mL/kg; model() converts
    # them to an h / L / (mg/kg) system.
    #
    # The CMS-to-colistin conversion is encoded as a FIRST-ORDER RATE
    # CONSTANT kmet (1/h), not a clearance: Table 3 prints its column
    # header as "(mL/min/kg)" but the table footnote and the Results
    # prose both define it as a rate constant, and the printed numbers
    # are the WinNonlin 1/h rate constants carried through the same
    # erroneous L/h/kg -> mL/min/kg factor (x 1000/60) that was applied
    # to the adjacent CL columns. Reversing that factor (x 60/1000 =
    # x 0.06) recovers kmet in 1/h and reproduces Table 1 NCA, Fig. 1,
    # the Fig. 3 CR/BUN peaks and Fig. S5 across all four arms, whereas
    # the literal-clearance reading overpredicts active-drug exposure and
    # nephrotoxicity by 3.5-4.4x. The x 0.06 conversion is written inline
    # so the printed Table 3 value stays visible. See vignette
    # Assumptions and deviations (Table 3 unit misprint; author query).
    # ================================================================
    lka <- log(2.02)
    label("CMS first-order absorption rate constant Ka, 10 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS 10 mg/kg: Ka = 2.02 +/- 0.260 1/h
    lka_highdose <- log(0.878)
    label("CMS absorption rate constant Ka, 20 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS 20 mg/kg: Ka = 0.878 +/- 0.342 1/h

    lcl <- log(5.14)
    label("CMS linear clearance CL_CMS, 10 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS 10 mg/kg: CL_CMS = 5.14 +/- 0.196 mL/min/kg
    lcl_highdose <- log(2.52)
    label("CMS linear clearance CL_CMS, 20 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS 20 mg/kg: CL_CMS = 2.52 +/- 1.64 mL/min/kg

    lkmet <- log(0.756 * 0.06)
    label("CMS-to-colistin first-order conversion rate constant kmet, 10 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS 10 mg/kg: K_CMS,colistin printed 0.756 (mL/min/kg header); x 0.06 -> 0.04536 1/h, see Errata
    lkmet_highdose <- log(1.21 * 0.06)
    label("CMS-to-colistin conversion rate constant kmet, 20 mg/kg cohort (1/h)") # Guo 2025 Table 3 CMS 20 mg/kg: K_CMS,colistin printed 1.21; x 0.06 -> 0.0726 1/h, see Errata

    lcl_col <- log(2.57)
    label("Colistin linear clearance CL_colistin, 10 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS 10 mg/kg: CL_colistin = 2.57 +/- 0.420 mL/min/kg
    lcl_col_highdose <- log(1.75)
    label("Colistin linear clearance CL_colistin, 20 mg/kg cohort (mL/min/kg)") # Guo 2025 Table 3 CMS 20 mg/kg: CL_colistin = 1.75 +/- 1.21 mL/min/kg

    lvc <- log(194)
    label("Apparent central volume V shared by CMS and colistin, 10 mg/kg cohort (mL/kg)") # Guo 2025 Table 3 CMS 10 mg/kg: V = 194 +/- 12.8 mL/kg
    lvc_highdose <- log(199)
    label("Apparent central volume V, 20 mg/kg cohort (mL/kg)") # Guo 2025 Table 3 CMS 20 mg/kg: V = 199 +/- 84.6 mL/kg

    # ================================================================
    # Toxicodynamics -- Guo 2025 Table 3, CMS rows (both dose groups
    # pooled). Indirect-link effect compartment per biomarker:
    #   dCe/dt = Ke * (Ccolistin - Ce);  Tlag = 1/Ke
    # linear direct effect E = E0 + S * Ce. Creatinine (CR) equilibrates
    # fast; blood urea nitrogen (BUN) slowly.
    # ================================================================
    lke0_cr <- log(0.833)
    label("Creatinine effect-compartment equilibration rate Ke (1/h)") # Guo 2025 Table 3 CR/CMS: Ke = 0.833 +/- 0.555 1/h; lag Tlag = 1/Ke = 1.73 h
    e0_cr <- 24.2
    label("Baseline plasma creatinine E0 before dosing (umol/L)") # Guo 2025 Table 3 CR/CMS: E0 = 24.2 +/- 3.65 umol/L
    slope_cr <- 20.9
    label("Linear slope S between effect-site colistin and creatinine (mmol/g)") # Guo 2025 Table 3 CR/CMS: S = 20.9 +/- 9.13 mmol/g

    lke0_bun <- log(0.157)
    label("Blood-urea-nitrogen effect-compartment equilibration rate Ke (1/h)") # Guo 2025 Table 3 BUN/CMS: Ke = 0.157 +/- 0.100 1/h; lag Tlag = 1/Ke = 8.45 h
    e0_bun <- 4.54
    label("Baseline blood urea nitrogen E0 before dosing (mmol/L)") # Guo 2025 Table 3 BUN/CMS: E0 = 4.54 +/- 0.841 mmol/L
    slope_bun <- 11.7
    label("Linear slope S between effect-site colistin and blood urea nitrogen (mol/g)") # Guo 2025 Table 3 BUN/CMS: S = 11.7 +/- 7.27 mol/g

    # ================================================================
    # Residual error. Guo 2025 fitted each animal individually in
    # WinNonlin and reports no residual-error model; each output takes a
    # fixed(0) residual so no unpublished error magnitude is invented
    # (see vignette Assumptions and deviations). No IIV was reported, so
    # no etas are declared (the reported SDs are between-animal summary
    # statistics of a two-stage fit, not a modelled random effect).
    # ================================================================
    propSd <- fixed(0)
    label("CMS plasma concentration residual SD; not reported by the source (fraction)") # Guo 2025 reports no residual-error model
    propSd_col <- fixed(0)
    label("Colistin plasma concentration residual SD; not reported by the source (fraction)") # Guo 2025 reports no residual-error model
    addSd_cr <- fixed(0)
    label("Creatinine residual SD; not reported by the source (umol/L)") # Guo 2025 reports no residual-error model
    addSd_bun <- fixed(0)
    label("Blood urea nitrogen residual SD; not reported by the source (mmol/L)") # Guo 2025 reports no residual-error model
  })

  model({
    # Unit conversions to an h / L / (mg per kg) system.
    clConv <- 0.06 # mL/min/kg -> L/h/kg (x 60 min/h / 1000 mL/L)
    vConv <- 0.001 # mL/kg -> L/kg

    # DOSE_HIGH gates the whole PK vector (Viberg 2012 idiom
    # exp(lp + (lp_highdose - lp) * DOSE_HIGH)).
    ka <- exp(lka + (lka_highdose - lka) * DOSE_HIGH)
    cl_cms <- exp(lcl + (lcl_highdose - lcl) * DOSE_HIGH) * clConv
    kmet <- exp(lkmet + (lkmet_highdose - lkmet) * DOSE_HIGH)
    cl_col <- exp(lcl_col + (lcl_col_highdose - lcl_col) * DOSE_HIGH) * clConv
    vc <- exp(lvc + (lvc_highdose - lvc) * DOSE_HIGH) * vConv

    Ccms <- central / vc
    Ccol <- central_col / vc

    ke0_cr <- exp(lke0_cr)
    ke0_bun <- exp(lke0_bun)

    # PK: parallel CMS elimination (CL_CMS) and first-order conversion
    # (kmet) out of the CMS central compartment; colistin forms at the
    # conversion rate (1:1 mass, no molar yield reported).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl_cms * Ccms - kmet * central
    d/dt(central_col) <- kmet * central - cl_col * Ccol

    # Indirect-link effect compartments (hold effect-site colistin conc).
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
