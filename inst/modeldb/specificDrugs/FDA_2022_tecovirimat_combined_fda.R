FDA_2022_tecovirimat_combined_fda <- function() {
  description <- "Two-compartment population PK model for combined oral and intravenous tecovirimat (TPOXX) in healthy adult subjects, modified and fitted by the FDA review team in NDA 208627 SUPPL-7 (Table 19), with first-order oral absorption, absorption lag time, dose-dependent oral bioavailability, fixed body-weight allometry about 82.9 kg, IV dose-level effects on CL and Vp, and log-additive residual error."
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER).",
    "TPOXX (tecovirimat), NDA 208627 SUPPL-7 (208627Orig1s007),",
    "Combined Cross-Discipline Team Leader, Clinical, Clinical Pharmacology, and Division Director Review",
    "(Multi-Discipline Review, Appendix 2 Section 3.3.4.2, Table 19),",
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
      notes = "Allometric scaling about the pooled cohort median body weight of 82.9 kg with fixed theory-based exponents (0.75 on CL and CL2, 1.0 on V and V2) per FDA NDA 208627 SUPPL-7 Table 19 (review p. 61).",
      source_name = "Weight"
    ),
    DOSE = list(
      description = "Administered tecovirimat dose per administration",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Combined with ROUTE_IV to apply binary >= 200 mg dose effects on CL (13.3 vs 14.2 L/h) and V2 (120 vs 173 L) for IV doses, and on oral bioavailability F (0.373 vs 0.438) for oral doses, per FDA NDA 208627 SUPPL-7 Section 3.3.4.2 (review pp. 60-61) and Table 19.",
        "Reference: < 200 mg.",
        sep = " "
      ),
      source_name = "<200 mg / >=200 mg IV or oral dose"
    ),
    ROUTE_IV = list(
      description = "Administration route indicator (1 = intravenous infusion, 0 = oral capsule)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral)",
      notes = "Per-record route indicator distinguishing IV infusion (1) from oral capsule administration (0). In the FDA modified combined model (Table 19, review pp. 60-61), the >= 200 mg dose effects on CL and V2 apply to IV doses (ROUTE_IV = 1) while the >= 200 mg dose effect for oral dosing (ROUTE_IV = 0) is placed on bioavailability F. Note that the comparator route (0) is oral rather than SC.",
      source_name = "IV vs oral formulation"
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
    notes = "FDA review team independent analysis (Section 3.3.4.2, Table 19, review pp. 60-61) refining the sponsor's combined oral and IV popPK model on the same 286 healthy adult subjects (6,646 PK observations across Studies 246-004, 246-008, 246-018, SIGA-246-022, SIGA-246-IV-201, and SIGA-246-IV-202; Table 16). Modifications relative to the sponsor's Table 17 model: removed dose effects on CL2, moved oral dose effect from CL to F, added IV dose effect on V2, and removed IIV on F and TLAG. Used by FDA to simulate IV-to-oral and oral-to-IV switching scenarios (Section 3.3.4.3, Table 20, Figures 23-26)."
  )

  ini({
    # Structural PK parameters at WT = 82.9 kg -- FDA NDA 208627 SUPPL-7 Table 19 (review p. 61)
    lka     <- log(0.231) ; label("Oral first-order absorption rate constant Ka (1/h)")                              # Table 19 row 'Ka (h-1)' = 0.231
    ltlag   <- log(0.467) ; label("Oral absorption lag time TLAG (h)")                                               # Table 19 row 'TLAG (h)' = 0.467
    lcl     <- log(14.2)  ; label("Clearance for IV dose < 200 mg or oral dosing at WT = 82.9 kg (L/h)")             # Table 19 row 'CL (L/h), <200 mg IV dose' = 14.2
    lvc     <- log(66.6)  ; label("Central volume of distribution V at WT = 82.9 kg (L)")                            # Table 19 row 'V (L)' = 66.6
    lq      <- log(9.59)  ; label("Inter-compartmental clearance CL2 at WT = 82.9 kg (L/h)")                         # Table 19 row 'CL2 (L/h)' = 9.59
    lvp     <- log(173)   ; label("Peripheral volume of distribution V2 for IV dose < 200 mg or oral dosing at WT = 82.9 kg (L)") # Table 19 row 'V2 (L), <200 mg IV dose' = 173
    lfdepot <- log(0.438) ; label("Oral bioavailability F for oral dose < 200 mg (fraction)")                        # Table 19 row 'F, <200 mg oral dose' = 0.438

    # Fixed theory-based allometric exponents -- Table 19 (review p. 61)
    cov_wt_cl_q  <- fixed(0.75) ; label("Allometric exponent of body weight on CL and CL2 (unitless)") # Table 19 CL and CL2 formulae: (Weight/82.9)^0.75
    cov_wt_vc_vp <- fixed(1.0)  ; label("Allometric exponent of body weight on V and V2 (unitless)")   # Table 19 V and V2 formulae: (Weight/82.9)

    # Route-specific >= 200 mg dose effects -- Table 19 (review p. 61)
    cov_dose_iv_cl       <- log(13.3 / 14.2)   ; label("Log-additive effect of IV dose >= 200 mg on CL (unitless)")  # Table 19 row 'CL (L/h), >=200 mg IV dose' = 13.3 vs 14.2 L/h
    cov_dose_iv_vp       <- log(120 / 173)     ; label("Log-additive effect of IV dose >= 200 mg on V2 (unitless)")  # Table 19 row 'V2 (L), >=200 mg IV dose' = 120 vs 173 L
    cov_dose_oral_fdepot <- log(0.373 / 0.438) ; label("Log-additive effect of oral dose >= 200 mg on F (unitless)") # Table 19 row 'F, >=200 mg oral dose' = 0.373 vs 0.438

    # Inter-individual variability -- Table 19 column 'Inter-individual variability % (eta-shrinkage)'
    # Converted from %CV to log-normal variance via omega^2 = log((CV/100)^2 + 1); IIV on F and TLAG removed
    etalka ~ 0.332453 # Table 19 IIV Ka = 62.8% (eta-shrinkage 14.9%); log(0.628^2 + 1)
    etalcl ~ 0.082903 # Table 19 IIV CL = 29.4% (eta-shrinkage 7.0%); log(0.294^2 + 1)
    etalvc ~ 0.185152 # Table 19 IIV V = 45.1% (eta-shrinkage 16.1%); log(0.451^2 + 1)
    etalq  ~ 0.428114 # Table 19 IIV CL2 = 73.1% (eta-shrinkage 15.6%); log(0.731^2 + 1)
    etalvp ~ 0.257556 # Table 19 IIV V2 = 54.2% (eta-shrinkage 22.3%); log(0.542^2 + 1)

    # Residual error -- Table 19 row 'Multiplicative (log)' (review p. 61)
    expSd <- 0.412 ; label("Log-additive residual error SD (unitless)") # Table 19 Multiplicative (log) = 0.412
  })

  model({
    # 1. Derived route- and dose-level indicators
    dose_ge200 <- ifelse(DOSE >= 200, 1, 0)
    iv_ge200   <- ROUTE_IV * dose_ge200
    oral_ge200 <- (1 - ROUTE_IV) * dose_ge200

    # 2. Individual PK parameters
    ka     <- exp(lka + etalka)
    tlag   <- exp(ltlag)
    cl     <- exp(lcl + cov_dose_iv_cl * iv_ge200 + etalcl) * (WT / 82.9)^cov_wt_cl_q
    vc     <- exp(lvc + etalvc) * (WT / 82.9)^cov_wt_vc_vp
    q      <- exp(lq + etalq) * (WT / 82.9)^cov_wt_cl_q
    vp     <- exp(lvp + cov_dose_iv_vp * iv_ge200 + etalvp) * (WT / 82.9)^cov_wt_vc_vp
    fdepot <- exp(lfdepot + cov_dose_oral_fdepot * oral_ge200)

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
