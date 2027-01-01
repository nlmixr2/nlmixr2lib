Dosne_2022_daratumumab <- function() {
  description <- "Two-compartment population PK model for subcutaneous (1800 mg flat dose) and intravenous (16 mg/kg) daratumumab in combination with pomalidomide and dexamethasone (D-Pd) in adults with relapsed or refractory multiple myeloma, with first-order SC absorption and fixed bioavailability, and parallel nonspecific linear and Michaelis-Menten eliminations from the central compartment whose maximum velocity decays mono-exponentially over time (CD38 target depletion). Fit to pooled APOLLO and EQUULEUS D-Pd cohorts (Dosne 2022, PAGE 30 Abstr 9969)."
  reference <- "Dosne AG, Li X, Luo MM, Nnane I, Kampfenkel T, Carson R, Amin H, Zhou H, Sun YN, Xu Y. Population Pharmacokinetics and Exposure-Response Analyses of Daratumumab in Combination With Pomalidomide and Dexamethasone in Patients With Relapsed or Refractory Multiple Myeloma. PAGE 30 (2022) Abstr 9969 [www.page-meeting.org/?abstract=9969]."
  vignette <- "Dosne_2022_daratumumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "daratumumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "daratumumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "daratumumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on linear CL (exponent 0.832) and on V1 (exponent 0.562), normalised to 76 kg (Poster Table 2 footnotes a and b; kg unit confirmed in Poster Figure 4).",
      source_name = "WT"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on linear CL (exponent -0.665), normalised to 38 g/L (Poster Table 2 footnote a; g/L unit confirmed in Poster Figure 4).",
      source_name = "ALB"
    ),
    MM_NIGG = list(
      description = "Multiple-myeloma immunoglobulin type indicator: 1 = non-IgG MM, 0 = IgG MM",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (non-IgG MM) -- typical-value CL is anchored to non-IgG MM; an IgG-MM patient receives the additive shift TPMCCL = 1 + 0.833 (Poster Table 2 footnote a). Same model-level orientation as Xu_2018_daratumumab, Xu_2020_daratumumab, and Luo_2021_daratumumab.",
      notes = "Additive fractional shift on linear CL: TPMCCL = 1 + cov_igg_cl * (1 - MM_NIGG), cov_igg_cl = 0.833 (Poster Table 2 'TPMC on CL'). IgG MM patients have 1.833-fold the linear CL of non-IgG MM patients.",
      source_name = "TPMC (type of myeloma, IgG vs non-IgG)"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male) -- Poster Table 2 footnote b: SEXV1 is a shift factor of 1 for male and 1 - 0.168 for female.",
      notes = "Additive fractional shift on V1: SEXV1 = 1 + cov_sexf_vc * SEXF, cov_sexf_vc = -0.168 (Poster Table 2 'SEX on V1', RSE 33.9%). Females have 16.8% lower V1 than males at equal body weight.",
      source_name = "SEX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 239L,
    n_studies = 2L,
    n_observations = 1146L,
    age_range = "not reported (subgroups in Poster Figure 4: <65 years n = 109, 65 to <75 years n = 98, >=75 years n = 32)",
    weight_range = "not reported (subgroups in Poster Figure 4: <65 kg n = 38, 65 to <85 kg n = 127, >=85 kg n = 74; reference 76 kg in Table 2)",
    sex_female_pct = 45.2,
    race_ethnicity = "Non-white n = 38 (15.9%) vs White (Poster Figure 4)",
    disease_state = "Relapsed or refractory multiple myeloma (RRMM) in APOLLO (phase 3, n = 140 PK evaluable: 133 SC only, 4 IV-to-SC switch, 3 IV only) and EQUULEUS D-Pd cohort (phase 1b, n = 99 PK evaluable IV). IgG myeloma n = 132 (55.2%) vs non-IgG n = 107 (44.8%); ECOG PS 0/1/2: 113/109/17 (Poster Figure 4).",
    dose_range = "Daratumumab 1800 mg SC or 16 mg/kg IV administered once weekly (QW) for cycles 1-2 (8 weeks), every 2 weeks (Q2W) for cycles 3-6 (16 weeks), and every 4 weeks (Q4W) thereafter (28-day cycles).",
    co_medication = "Pomalidomide 4 mg PO once daily on days 1-21 and dexamethasone 40 mg (20 mg for patients aged >=75 years) PO/IV on days 1, 8, 15, and 22 of each 28-day cycle (D-Pd).",
    albumin_subgroups = ">=38 g/L n = 128 (53.6%) vs <38 g/L n = 111 (46.4%) (Poster Figure 4; reference 38 g/L in Table 2)",
    notes = "Pooled APOLLO (n = 140) and EQUULEUS D-Pd cohort (n = 99), 1146 serum daratumumab concentrations (Poster Table 1 and Results). Reference covariates in Poster Table 2 footnotes: WT 76 kg, ALB 38 g/L, non-IgG MM, male. Fitted in NONMEM 7.4.1."
  )

  ini({
    # Structural typical-value PK parameters for the reference patient
    # (Poster Table 2 footnotes a and b: WT 76 kg, ALB 38 g/L, non-IgG MM, male).
    lcl <- log(0.00432); label("Linear (nonspecific) clearance CL at reference covariates (L/h)") # Poster Table 2 and Abstract Results: CL 0.00432 L/h, RSE 9.51%, 95% CI (0.00351, 0.00513)
    lvc <- log(4.36); label("Central volume of distribution V1 at reference covariates (L)") # Poster Table 2 and Abstract Results: V1 4.36 L, RSE 5.87%, 95% CI (3.86, 4.86)
    lvp <- log(2.80); label("Peripheral volume of distribution V2 (L)") # Poster Table 2: V2 2.80 L, RSE 14.6%, 95% CI (2.00, 3.60) (Abstract prints unit typo L/h)
    lq <- log(0.00814); label("Intercompartmental clearance Q (L/h)") # Poster Table 2 and Abstract Results: Q 0.00814 L/h, RSE 20.8%, 95% CI (0.00483, 0.0115)

    # Saturable (target-mediated) elimination from the central compartment;
    # Vmax decays mono-exponentially from baseline Vmax0 at first-order rate KDES.
    lvmax <- log(1.47); label("Baseline maximum velocity of saturable clearance Vmax (mg/h)") # Poster Table 2 and Abstract Results: Vmax 1.47 mg/h, RSE 13.1%, 95% CI (1.09, 1.85)
    lkdes <- log(0.000282); label("First-order rate constant for decrease of Vmax, KDES (1/h)") # Poster Table 2 and Abstract Results: KDES 0.000282 1/h, RSE 23.2%, 95% CI (0.000154, 0.000410)
    lkm <- log(3.81); label("Michaelis-Menten constant Km (ug/mL)") # Poster Table 2 and Abstract Results: Km 3.81 ug/mL, RSE 34.9%, 95% CI (1.20, 6.42)

    # Subcutaneous absorption
    lka <- log(0.0120); label("First-order SC absorption rate constant Ka (1/h)") # Poster Table 2 and Abstract Results: Ka 0.0120 1/h, RSE 9.9%, 95% CI (0.00967, 0.0143)
    lfdepot <- fixed(log(0.689)); label("SC bioavailability F1 from prior monotherapy analysis (fraction)") # Poster Table 2: F1 0.689 (FIX); Abstract Results: fixed to 0.689 based on previous PPK monotherapy analysis

    # Covariate effects (Poster Table 2 and footnotes a and b)
    cov_wt_cl <- 0.832; label("Power exponent of WT/76 on linear CL (unitless)") # Poster Table 2 and footnote a: WT on CL 0.832, RSE 21.4%, 95% CI (0.483, 1.18)
    cov_alb_cl <- -0.665; label("Power exponent of ALB/38 on linear CL (unitless)") # Poster Table 2 and footnote a: ALB on CL -0.665, RSE 35.8%, 95% CI (-1.13, -0.199)
    cov_igg_cl <- 0.833; label("Additive fractional shift on linear CL for IgG MM vs non-IgG MM reference (fraction)") # Poster Table 2 and footnote a: TPMC on CL 0.833, RSE 19.3%, 95% CI (0.517, 1.15)
    cov_wt_vc <- 0.562; label("Power exponent of WT/76 on V1 (unitless)") # Poster Table 2 and footnote b: WT on V1 0.562, RSE 28.3%, 95% CI (0.25, 0.874)
    cov_sexf_vc <- -0.168; label("Additive fractional shift on V1 for female sex vs male reference (fraction)") # Poster Table 2 and footnote b: SEX on V1 -0.168, RSE 33.9%, 95% CI (-0.28, -0.0563)

    # Inter-individual variability. Poster Table 2 reports IIV as %CV; converted
    # to log-normal variance via omega^2 = log(CV^2 + 1). No IIV on V2, Q, Km or F1.
    etalcl ~ log(0.435^2 + 1) # Poster Table 2: IIV CL 43.5 %CV, RSE 8.65% -> log(0.435^2 + 1) = 0.17330
    etalvc ~ log(0.280^2 + 1) # Poster Table 2: IIV V1 28.0 %CV, RSE 10.8% -> log(0.280^2 + 1) = 0.07548
    etalvmax ~ log(0.596^2 + 1) # Poster Table 2: IIV Vmax 59.6 %CV, RSE 13.4% -> log(0.596^2 + 1) = 0.30396
    etalkdes ~ log(0.753^2 + 1) # Poster Table 2: IIV KDES 75.3 %CV, RSE 20.2% -> log(0.753^2 + 1) = 0.44917
    etalka ~ log(0.554^2 + 1) # Poster Table 2: IIV Ka 55.4 %CV, RSE 12.2% -> log(0.554^2 + 1) = 0.26767

    # Residual error: additive error term on the log scale (Poster Table 2
    # 'ADD ERR (%CV)' 27.7, RSE 1.8%) -> log-normal error in nlmixr2.
    expSd <- 0.277; label("Additive residual error on the log scale; SD (unitless)") # Poster Table 2: ADD ERR 27.7 %CV on the log-scale, RSE 1.8%, 95% CI (26.7, 28.7)
  })
  model({
    # Individual PK parameters (Poster Table 2 footnotes a and b):
    #   TVCL = 0.00432 * (WT/76)^0.832 * (ALB/38)^-0.665 * TPMCCL
    #     TPMCCL = 1 for non-IgG MM (MM_NIGG = 1), 1 + 0.833 for IgG MM (MM_NIGG = 0)
    #   TVV1 = 4.36 * (WT/76)^0.562 * SEXV1
    #     SEXV1 = 1 for male (SEXF = 0), 1 - 0.168 for female (SEXF = 1)
    cl <- exp(lcl + etalcl) *
      (WT / 76)^cov_wt_cl *
      (ALB / 38)^cov_alb_cl *
      (1 + cov_igg_cl * (1 - MM_NIGG))
    vc <- exp(lvc + etalvc) *
      (WT / 76)^cov_wt_vc *
      (1 + cov_sexf_vc * SEXF)
    vp <- exp(lvp)
    q <- exp(lq)
    vmax <- exp(lvmax + etalvmax)
    kdes <- exp(lkdes + etalkdes)
    km <- exp(lkm)
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot)

    # Time-varying Vmax: first-order decay from baseline Vmax0 at rate KDES
    # (Poster Figure 1: Vmax = Vmax0 * exp(-KDES * t), t in h since first dose).
    vmax_t <- vmax * exp(-kdes * t)

    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl / vc) * central -
      vmax_t * Cc / (km + Cc) -
      (q / vc) * central +
      (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # SC doses enter depot with bioavailability F1; IV doses enter central.
    f(depot) <- fdepot

    Cc ~ lnorm(expSd)
  })
}
