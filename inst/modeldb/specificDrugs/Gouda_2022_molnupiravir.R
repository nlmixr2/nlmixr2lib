Gouda_2022_molnupiravir <- function() {
  description <- "One-compartment population PK model with Savic transit-compartment absorption (Monolix Ktr/MTT/Ka parameterisation) and linear elimination for plasma beta-D-N4-hydroxycytidine (NHC), the circulating active nucleoside metabolite of the oral prodrug molnupiravir, in 12 healthy adult Egyptian male volunteers given a single fasted 800 mg oral tablet (Gouda 2022). Body weight enters via canonical allometric scaling referenced to 70 kg on apparent clearance CL/F (75.2 L/h, exponent 0.75) and apparent volume of distribution Vd/F (118.1 L, exponent 1). Absorption passes through an analytic transit chain (Ktr = 14.4 1/h, MTT = 0.5 h, corresponding to n = MTT * Ktr - 1 = 6.2 transit compartments) into an absorption compartment emptying first-order at Ka = 2.3 1/h. Doses are entered directly as mg of molnupiravir and plasma NHC concentrations are returned in ng/mL, so the apparent (/F) clearance and volume absorb both oral bioavailability and the NHC-to-molnupiravir molar mass ratio. Inter-individual variability is log-normal on all five PK parameters (Ktr 65% RSD, MTT 35% RSD, Ka 65% RSD, CL/F 14% RSD, Vd/F 15% RSD) with proportional residual error (19%)."
  reference <- "Gouda AS, Marzouk HM, Rezk MR, Salem AM, Morsi MI, Nouman EG, Abdallah YM, Hassan AY, Abdel-Megied AM. A validated LC-MS/MS method for determination of antiviral prodrug molnupiravir in human plasma and its application for a pharmacokinetic modeling study in healthy Egyptian volunteers. J Chromatogr B Analyt Technol Biomed Life Sci. 2022;1206:123363. doi:10.1016/j.jchromb.2022.123363. PMID: 35810537. PMCID: PMC9254459."
  vignette <- "Gouda_2022_molnupiravir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Canonical allometric scaling referenced to 70 kg on both apparent clearance CL/F (exponent fixed at 0.75) and apparent distribution volume Vd/F (exponent fixed at 1): Equations (1) and (2), Table 4. Inclusion of WT reduced OFV by 13.4 points and lowered IIV on CL/F by 39% (from 23% to 14% RSD) and on Vd/F by 25% (from 20% to 15% RSD) (Results Section 3.3, Table S3).",
      source_name = "WT"
    )
  )

  # Covariates screened in Table S3 / Section 2.9.2 or discussed in Section
  # 3.3.2 but NOT retained in the final fitted model. Documentation only --
  # deliberately absent from model().
  covariatesDataExcluded <- list(
    TPRO = list(
      description = "Total plasma protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL/F and Vd/F in Table S3 (delta OFV = -3; did not meet the delta OFV >= 3.84 threshold) and not retained. Cohort baseline mean (SD): 6.8 (0.21) (Table S2 prints 'mg/dL', an apparent typo for g/dL = 68 g/L)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened on CL/F in Table S3 (delta OFV = -3; did not meet the delta OFV >= 3.84 threshold) and not retained. Cohort baseline mean (SD): 0.77 (0.07) mg/dL (Table S2)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL/F in Table S3 (delta OFV = -1; not statistically significant) and not retained. Cohort baseline mean (SD): 28.2 (7.7) IU/L (Table S2)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on CL/F and Vd/F in Table S3 (delta OFV = -2; not statistically significant) and not retained. Cohort baseline mean (SD): 33 (6.1) years (Table S2)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Could not be evaluated in the fitted model because all 12 enrolled volunteers were male (Section 3.3.2, Table S2). In their separate 800 mg q12h virtual simulation (Section 2.9.4), the authors imported an external -33% female shift on Vd/F from the EMA assessment report (Ref. 4); that external shift is not part of the fitted model in Table 4."
    )
  )

  # Molnupiravir is rapidly hydrolyzed during absorption/first-pass to its
  # active nucleoside metabolite NHC, which is the assayed plasma species.
  # Gouda 2022 fits apparent CL/F and Vd/F directly on a molnupiravir-mg-dose
  # to NHC-ng/mL-concentration basis (no molar conversion), so depot holds
  # unabsorbed molnupiravir (transit chain + absorption compartment) in mg and
  # central holds plasma NHC in molnupiravir-equivalent mg.
  compartmentData <- list(
    depot = list(analyte = "molnupiravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "beta-D-N4-hydroxycytidine (NHC)", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = 132L,
    age_range = "18-50 years (inclusion criterion); mean (SD) 33 (6.1) years",
    weight_range = "mean (SD) 81.5 (11.60) kg (range not reported)",
    bmi_range = "18.5-30.0 kg/m^2 (inclusion criterion); mean (SD) 27.5 (3.0) kg/m^2",
    height_mean_sd = "172 (5.4) cm",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    smoking_pct = 41.7,
    disease_state = "Healthy Egyptian adult male volunteers",
    dose_range = "Single fasted 800 mg oral molnupiravir tablet (Eva Pharma, Egypt, Batch 2107414) with 240 mL water",
    regions = "Egypt (Zi-Diligence Biocenter)",
    notes = "Demographics and baseline laboratory values from Supplementary Table S2 (all 12 subjects were White Egyptian males with normal laboratory values). Blood samples were drawn at 0, 0.25, 0.50, 1.00, 1.50, 2.00, 2.50, 3.00, 4.00, 6.00, 9.00 and 12.00 h post-dose (132 post-dose observations; 15 [11.4%] below LLOQ of 20 ng/mL, handled via Beal M3 censoring). Estimated with SAEM in MonolixSuite 2020R1."
  )

  ini({
    # ---- Absorption (Table 4) --------------------------------------------
    lktr <- log(14.4)
    label("Transit absorption rate constant Ktr (1/h)")
    # Table 4 row 'Ktr' = 14.4 h^-1 (RSE 29.2%; bootstrap median 15.4, 95% CI 7.9-32.9)

    lmtt <- log(0.5)
    label("Mean absorption transit time MTT (h)")
    # Table 4 row 'MTT' = 0.5 h (RSE 12.3%; bootstrap median 0.5, 95% CI 0.4-0.7)

    lka <- log(2.3)
    label("First-order absorption rate constant from absorption compartment to central Ka (1/h)")
    # Table 4 row 'Ka' = 2.3 h^-1 (RSE 24.4%; bootstrap median 2.1, 95% CI 1.3-4.7)

    # ---- Disposition (Table 4; Equations 1 and 2) ------------------------
    lcl <- log(75.2)
    label("Apparent clearance CL/F for a 70 kg adult (L/h)")
    # Table 4 row 'CL/F' = 75.2 L/h*70 kg (RSE 4.3%; bootstrap median 83.5, 95% CI 71.3-95.3; rounded to 75 in Eq. 1)

    lvc <- log(118.1)
    label("Apparent volume of distribution Vd/F for a 70 kg adult (L)")
    # Table 4 row 'Vd/F' = 118.1 L/70 kg (RSE 5.3%; bootstrap median 128.8, 95% CI 97.2-154.9; rounded to 118 in Eq. 2)

    # ---- Allometric exponents (Table 4; marked '* Parameters fixed') -----
    cov_wt_cl <- fixed(0.75)
    label("Allometric power exponent of body weight on CL/F (unitless)")
    # Table 4 row 'WT power exponent on CL/F' = 0.75* (NA RSE; footnote '* Parameters fixed'); Eq. 1

    cov_wt_vc <- fixed(1)
    label("Allometric power exponent of body weight on Vd/F (unitless)")
    # Table 4 row 'WT power exponent on Vd/F' = 1* (NA RSE; footnote '* Parameters fixed'); Eq. 2

    # ---- Inter-individual variability (Table 4) --------------------------
    # Log-normal IIV (Section 2.9.1) reported in Table 4 as RSD%, converted
    # to log-scale variance via omega^2 = log(1 + RSD^2). No off-diagonal
    # correlations were estimated.
    etalktr ~ log(1 + 0.65^2) # Table 4 row 'BSV on Ktr' = 65 RSD% (RSE 37.2%, shrinkage 43.5%)
    etalmtt ~ log(1 + 0.35^2) # Table 4 row 'BSV on MTT' = 35 RSD% (RSE 27%, shrinkage 9.19%)
    etalka ~ log(1 + 0.65^2) # Table 4 row 'BSV on Ka' = 65 RSD% (RSE 29.1%, shrinkage 34.7%)
    etalcl ~ log(1 + 0.14^2) # Table 4 row 'BSV on CL/F' = 14 RSD% (RSE 25.3%, shrinkage 8.6%)
    etalvc ~ log(1 + 0.15^2) # Table 4 row 'BSV on Vd/F' = 15 RSD% (RSE 33.3%, shrinkage 35.3%)

    # ---- Residual error (Table 4) ----------------------------------------
    propSd <- 0.19
    label("Proportional residual error for plasma NHC (fraction)")
    # Table 4 row 'Proportional error' = 19% (RSE 8.7%; bootstrap median 19.5%, 95% CI 15.8-23.8%)
  })

  model({
    # 1. Individual parameters (Equations 1 and 2; Table 4)
    ktr <- exp(lktr + etalktr)
    mtt <- exp(lmtt + etalmtt)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system: Monolix Savic transit-compartment absorption (Ktr, MTT,
    #    Ka; Figure 5) into one-compartment linear disposition. Monolix
    #    defines MTT = (n + 1) / Ktr, so the continuous transit-compartment
    #    count is nn = MTT * Ktr - 1 (typical value 6.2; Figure 5 depicts 6
    #    transit boxes). Written in the integrated cumulative-gamma form:
    #    depot holds all drug not yet absorbed (transit chain plus absorption
    #    compartment); the amount still in the transit chain is
    #    podo(depot) * (1 - gammap(nn + 1, ktr * tad_depot)), where gammap()
    #    is the regularised lower incomplete gamma function, and the remainder
    #    abs_cmt = depot - chain enters central at first-order rate ka. Because
    #    nn + 1 = mtt * ktr > 0 always, this form stays smooth and bounded even
    #    when high IIV on Ktr (65% RSD) and MTT (35% RSD) drives nn below 0.
    nn <- mtt * ktr - 1
    tad_depot <- tad(depot)
    chain <- depot
    if (tad_depot > 0) {
      chain <- podo(depot) * (1 - gammap(nn + 1, ktr * tad_depot))
    }
    abs_cmt <- depot - chain

    d/dt(depot) <- -ka * abs_cmt
    d/dt(central) <- ka * abs_cmt - kel * central

    # 4. Observation and residual error
    # Dose in mg divided by vc in L gives mg/L (= ug/mL); multiplying by 1000
    # yields ng/mL, matching the plasma NHC assay and published profiles.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
