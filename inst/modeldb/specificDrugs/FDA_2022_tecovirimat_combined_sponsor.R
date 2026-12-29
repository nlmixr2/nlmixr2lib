FDA_2022_tecovirimat_combined_sponsor <- function() {
  description <- "Two-compartment population PK model for combined oral and intravenous tecovirimat (TPOXX) in healthy adult subjects, fitted by the sponsor (SIGA Technologies) in FDA NDA 208627 SUPPL-7 (Table 17), with first-order oral absorption, absorption lag time, relative oral bioavailability, fixed body-weight allometry about 82.9 kg, route- and dose-category effects on CL and CL2, and log-additive residual error."
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER).",
    "TPOXX (tecovirimat), NDA 208627 SUPPL-7 (208627Orig1s007),",
    "Combined Cross-Discipline Team Leader, Clinical, Clinical Pharmacology, and Division Director Review",
    "(Multi-Discipline Review, Appendix 2 Section 3.3.1, Table 17),",
    "Approval Date May 18, 2022.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/208627Orig1s007.pdf.",
    "Related prior oral-only model: modellib('Leeds_2013_tecovirimat_human').",
    sep = " "
  )
  vignette <- "FDA_2022_tecovirimat"
  dosing <- c("depot", "central")
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tecovirimat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling about the pooled cohort median body weight of 82.9 kg with fixed theory-based exponents (0.75 on CL and CL2, 1.0 on Vc and V2) per FDA NDA 208627 SUPPL-7 Section 3.3.1 (review p. 51) and Table 17 (review p. 53).",
      source_name = "Weight"
    ),
    DOSE = list(
      description = "Administered tecovirimat dose per administration",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Combined with ROUTE_IV to define Table 16/17 Dose Category 1 on CL (< 200 mg reference vs IV >= 200 mg and Oral >= 200 mg) and Dose Category 2 on CL2 (IV > 200 mg reference vs IV <= 200 mg, Oral > 200 mg, and Oral <= 200 mg).",
        "Reference: < 200 mg (CL); IV > 200 mg (CL2).",
        sep = " "
      ),
      source_name = "Dose Category 1 / Dose Category 2"
    ),
    ROUTE_IV = list(
      description = "Administration route indicator (1 = intravenous infusion, 0 = oral capsule)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral)",
      notes = "Per-record route indicator distinguishing IV infusion (1) from oral capsule administration (0), combined with DOSE to select route- and dose-category multipliers on CL and CL2 in FDA NDA 208627 SUPPL-7 Table 17 (review p. 53). Note that the comparator route (0) is oral rather than SC.",
      source_name = "Intravenous vs Oral Administration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 286L,
    n_studies = 6L,
    age_range = "18.0-73.0 years",
    age_median = "36.0 years",
    weight_range = "42.3-220 kg",
    weight_median = "82.9 kg",
    sex_female_pct = 52.8,
    disease_state = "Healthy adult subjects",
    dose_range = "37.5-240 mg IV 6-h infusion and 100-600 mg oral (fed)",
    notes = "Sponsor-fitted (SIGA Technologies, IR response Sep 22, 2021) combined oral and IV popPK model based on 286 healthy adult subjects with 6,646 PK observations across 6 studies: oral studies 246-004 (N = 87), 246-008 (N = 48), 246-018 (N = 48), and SIGA-246-022 (N = 34), plus IV/crossover studies SIGA-246-IV-201 (N = 24) and SIGA-246-IV-202 (N = 45). All oral doses were administered under fed conditions. Baseline demographics from FDA NDA 208627 SUPPL-7 Table 16 (review p. 51). Model fitted in Phoenix NLME."
  )

  ini({
    # Structural PK parameters at WT = 82.9 kg -- FDA NDA 208627 SUPPL-7 Table 17 (review p. 53)
    lfdepot <- log(0.310) ; label("Oral bioavailability F relative to IV (fraction)")                                   # Table 17 row 'Bioavailability' = 0.310 (RSE 9.59%)
    ltlag   <- log(0.612) ; label("Oral absorption lag time (h)")                                                       # Table 17 row 'Lag (h)' = 0.612 (RSE 37%)
    lka     <- log(0.319) ; label("Oral first-order absorption rate constant Ka (1/h)")                                 # Table 17 row 'Ka (1/h)' = 0.319 (RSE 12.3%)
    lcl     <- log(12.8)  ; label("Clearance for IV or oral dose < 200 mg at WT = 82.9 kg (L/h)")                       # Table 17 row 'CL (L/h) IV and Oral dose < 200 mg' = 12.8 (RSE 12.0%)
    lvc     <- log(55.6)  ; label("Central volume of distribution Vc at WT = 82.9 kg (L)")                              # Table 17 row 'Vc (L)' = 55.6 (RSE 7.02%)
    lq      <- log(14.9)  ; label("Inter-compartmental clearance CL2 for IV dose > 200 mg at WT = 82.9 kg (L/h)")       # Table 17 row 'CL2 (L/h) IV dose > 200 mg' = 14.9 (RSE 20.8%)
    lvp     <- log(145)   ; label("Peripheral volume of distribution V2 at WT = 82.9 kg (L)")                           # Table 17 row 'V2 (L)' = 145 (RSE 10.5%)

    # Fixed theory-based allometric exponents -- Section 3.3.1 (review p. 51) and Table 17 (review p. 53)
    cov_wt_cl_q  <- fixed(0.75) ; label("Allometric exponent of body weight on CL and CL2 (unitless)") # Section 3.3.1 p. 51 and Table 17
    cov_wt_vc_vp <- fixed(1.0)  ; label("Allometric exponent of body weight on Vc and V2 (unitless)")  # Section 3.3.1 p. 51 and Table 17

    # Route- and dose-category effects on CL (Dose Category 1; reference: IV or Oral dose < 200 mg) -- Table 17
    cov_dose_iv_cl   <- log(1.08)  ; label("Log-additive effect of IV dose >= 200 mg on CL (unitless)")   # Table 17 row 'IV dose >= 200 mg' = x 1.08 (13.9 L/h, RSE 14.8%)
    cov_dose_oral_cl <- log(0.864) ; label("Log-additive effect of oral dose >= 200 mg on CL (unitless)") # Table 17 row 'Oral dose >= 200 mg' = x 0.864 (11.1 L/h, RSE 11%)

    # Route- and dose-category effects on CL2 (Dose Category 2; reference: IV dose > 200 mg) -- Table 17
    cov_dose_iv_le200_q   <- log(0.742) ; label("Log-additive effect of IV dose <= 200 mg on CL2 (unitless)")   # Table 17 row 'IV dose <= 200 mg' = x 0.742 (11.1 L/h, RSE 18.6%)
    cov_dose_oral_gt200_q <- log(0.614) ; label("Log-additive effect of oral dose > 200 mg on CL2 (unitless)")  # Table 17 row 'Oral dose > 200 mg' = x 0.614 (9.15 L/h, RSE 23.8%)
    cov_dose_oral_le200_q <- log(0.561) ; label("Log-additive effect of oral dose <= 200 mg on CL2 (unitless)") # Table 17 row 'Oral dose <= 200 mg' = x 0.561 (8.36 L/h, RSE 22.9%)

    # Inter-individual variability -- Table 17 column 'BSV Estimate (%)'
    # Converted from %CV to log-normal variance via omega^2 = log((CV/100)^2 + 1)
    etalfdepot ~ 0.132894 # Table 17 BSV Bioavailability = 37.7% (RSE 10.2%, shrinkage 32.3%); log(0.377^2 + 1)
    etaltlag   ~ 0.341491 # Table 17 BSV Lag = 63.8% (RSE 64.1%, shrinkage 27.1%); log(0.638^2 + 1)
    etalka     ~ 0.236065 # Table 17 BSV Ka = 51.6% (RSE 9.6%, shrinkage 20.6%); log(0.516^2 + 1)
    etalcl     ~ 0.060155 # Table 17 BSV CL = 24.9% (RSE 25.3%, shrinkage 25.8%); log(0.249^2 + 1)
    etalvc     ~ 0.088949 # Table 17 BSV Vc = 30.5% (RSE 11.9%, shrinkage 35.2%); log(0.305^2 + 1)
    etalq      ~ 0.352416 # Table 17 BSV CL2 = 65.0% (RSE 12.7%, shrinkage 16.8%); log(0.650^2 + 1)
    etalvp     ~ 0.271919 # Table 17 BSV V2 = 55.9% (RSE 13.3%, shrinkage 22.0%); log(0.559^2 + 1)

    # Residual error -- Table 17 row 'Multiplicative (log)' (review p. 53)
    expSd <- 0.343 ; label("Log-additive residual error SD (unitless)") # Table 17 Multiplicative (log) = 0.343 (RSE 8.73%)
  })

  model({
    # 1. Derived route- and dose-category indicators
    dose_ge200 <- ifelse(DOSE >= 200, 1, 0)
    dose_gt200 <- ifelse(DOSE > 200, 1, 0)
    iv_ge200   <- ROUTE_IV * dose_ge200
    oral_ge200 <- (1 - ROUTE_IV) * dose_ge200
    iv_le200   <- ROUTE_IV * (1 - dose_gt200)
    oral_gt200 <- (1 - ROUTE_IV) * dose_gt200
    oral_le200 <- (1 - ROUTE_IV) * (1 - dose_gt200)

    # 2. Individual PK parameters
    fdepot <- exp(lfdepot + etalfdepot)
    tlag   <- exp(ltlag + etaltlag)
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + cov_dose_iv_cl * iv_ge200 + cov_dose_oral_cl * oral_ge200 + etalcl) * (WT / 82.9)^cov_wt_cl_q
    vc     <- exp(lvc + etalvc) * (WT / 82.9)^cov_wt_vc_vp
    q      <- exp(lq + cov_dose_iv_le200_q * iv_le200 + cov_dose_oral_gt200_q * oral_gt200 + cov_dose_oral_le200_q * oral_le200 + etalq) * (WT / 82.9)^cov_wt_cl_q
    vp     <- exp(lvp + etalvp) * (WT / 82.9)^cov_wt_vc_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment oral/IV ODE system
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Absorption lag time and relative oral bioavailability on depot
    alag(depot) <- tlag
    f(depot)    <- fdepot

    # 6. Observation (mg / L * 1000 = ng/mL) and log-additive residual error
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
