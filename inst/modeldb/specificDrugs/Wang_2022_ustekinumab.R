Wang_2022_ustekinumab <- function() {
  description <- paste(
    "Sequential two-compartment population PK model (IV induction and SC",
    "maintenance with first-order absorption and linear elimination) coupled to",
    "an inhibitory-Emax indirect-response PD model for fecal calprotectin in",
    "adults with moderate-to-severe Crohn's disease treated with ustekinumab",
    "(Wang 2022)."
  )
  reference <- paste(
    "Wang Z, Verstockt B, Sabino J, Vermeire S, Ferrante M, Declerck P,",
    "Dreesen E. Population pharmacokinetic-pharmacodynamic model-based",
    "exploration of alternative ustekinumab dosage regimens for patients with",
    "Crohn's disease. Br J Clin Pharmacol. 2022;88(1):323-335.",
    "doi:10.1111/bcp.14971.",
    "Absorption rate constant ka fixed from Xu Y et al., J Clin Pharmacol.",
    "2020;60(7):889-902."
  )
  vignette <- "Wang_2022_ustekinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  # Fecal calprotectin (fCal, ug/g stool) is the indirect-response biomarker
  # turnover state in Equation 3 (page 328).
  paper_specific_compartments <- c("fcal")

  compartmentData <- list(
    depot = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    fcal = list(
      analyte = "fecal calprotectin",
      units = "ug/g",
      specimen = "faeces",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight (time-varying)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying body weight normalized to 65.27 kg (Equation 1, p. 326).",
        "Fixed allometric scaling applied to CL and Q with exponent 0.75 and",
        "to Vc and Vp with exponent 1 (Section 3.2.1 and Table 2, p. 329).",
        "Baseline cohort median 64.5 kg, IQR 55.9-80.7 kg (Table 1)."
      ),
      source_name = "bodyweight"
    ),
    ALB = list(
      description = "Serum albumin concentration (time-varying)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying serum albumin normalized to 42.65 g/L with power",
        "exponent -1.21 on CL (Equation 1, p. 326; Table 2, p. 329). Baseline",
        "cohort median 40.1 g/L, IQR 37.9-42.5 g/L (Table 1)."
      ),
      source_name = "albumin"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "year",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained in the final PK or PD model. Baseline median 37.5 years (IQR 28.3-49.1; Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. Baseline median 23.4 kg/m^2 (IQR 19.7-26.6; Table 1)."
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. Baseline median 12.4 mg/L (IQR 4.5-20.0; Table 1)."
    ),
    HGB = list(
      description = "Haemoglobin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. Baseline median 12.6 g/dL (IQR 11.9-13.3; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. 67.5% women (56/83; Table 1)."
    ),
    SCORE_SESCD = list(
      description = "Simple Endoscopic Score for Crohn's Disease (SES-CD)",
      units = "(score)",
      type = "continuous",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained as a PK or fCal covariate. Baseline median 12 (IQR 8-18; Table 1)."
    ),
    PRIOR_TNF = list(
      description = "Previous exposure to anti-TNF agents",
      units = "(binary)",
      type = "binary",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. 94.0% (78/83) had prior anti-TNF exposure (Table 1)."
    ),
    CONMED_STEROID = list(
      description = "Concomitant corticosteroids",
      units = "(binary)",
      type = "binary",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. Topical steroids 20.5% (17/83), systemic steroids 14.5% (12/83) (Table 1)."
    ),
    CONMED_IMMUNOSUPP = list(
      description = "Concomitant immunomodulators (thiopurines or methotrexate)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in stepwise covariate modelling (Section 2.3.4); not retained. 2.4% (2/83; Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    age_median = "37.5 years (IQR 28.3-49.1)",
    weight_median = "64.5 kg (IQR 55.9-80.7)",
    sex_female_pct = 67.5,
    disease_state = "Moderate-to-severe Crohn's disease (94.0% anti-TNF experienced, 67.5% vedolizumab experienced, 66.3% both; baseline median SES-CD 12 [IQR 8-18], baseline median fCal 1398.0 ug/g [IQR 624.2-1800.0])",
    dose_range = "Weight-tiered IV induction (~6 mg/kg: 260 mg for <=65 kg, 390 mg for 65-85 kg, 520 mg for >85 kg) at week 0 followed by 90 mg SC q8w maintenance",
    regions = "Belgium (University Hospitals Leuven)",
    n_pk_samples = 311L,
    n_pd_samples = 310L,
    notes = paste(
      "Prospective real-world cohort of 86 patients with CD; 3 excluded from",
      "PK analysis (1 immunogenicity, 2 missing serum samples) leaving 83",
      "patients contributing 311 serum ustekinumab samples (5 BLQ <0.25 ug/mL",
      "handled via M3). Three additional patients were excluded from PD",
      "modelling (2 lacking week-24 endoscopy, 1 reinduction at week 20),",
      "leaving 80 patients contributing 310 fecal calprotectin samples (11 BLQ",
      "<30 ug/g and 68 >ULOQ 1800 ug/g handled via M3). Baseline demographics",
      "from Wang 2022 Table 1 (p. 327) and Sections 3.1-3.3."
    )
  )

  ini({
    # ---- PopPK structural parameters (Table 2, Final model, p. 329) ----
    lka <- fixed(log(0.142)); label("First-order SC absorption rate constant, from Xu 2020 (1/day)")  # Table 2 'First-order absorption rate constant (day-1)' = 0.142 FIX (footnote a: Xu et al. 2020)
    lfdepot <- log(0.624); label("Absolute SC bioavailability (fraction)")  # Table 2 'Absolute bioavailability (%)' = 62.4% (RSE 7.7%)
    lvc <- log(5.05); label("Central volume of distribution at 65.27 kg (L)")  # Table 2 'V in the central compartment (L)' = 5.05 (RSE 10.6%)
    lvp <- log(0.748); label("Peripheral volume of distribution at 65.27 kg (L)")  # Table 2 'V in the peripheral compartment (L)' = 0.748 (RSE 23.7%)
    lq <- log(0.0426); label("Intercompartmental clearance at 65.27 kg (L/day)")  # Table 2 'Inter-compartmental clearance (L/day)' = 0.0426 (RSE 45.3%)
    lcl <- log(0.235); label("Clearance at 65.27 kg and 42.65 g/L serum albumin (L/day)")  # Table 2 'Clearance (L/day)' = 0.235 (RSE 5.4%)

    # ---- PopPK covariate effects (Equation 1, p. 326; Table 2, p. 329) ----
    cov_wt_cl_q <- fixed(0.75); label("Allometric bodyweight exponent on CL and Q (unitless)")  # Table 2 'Bodyweight on clearance' = 0.75 FIX; 'Bodyweight on inter-compartmental clearance' = 0.75 FIX
    cov_wt_vc_vp <- fixed(1); label("Allometric bodyweight exponent on Vc and Vp (unitless)")  # Table 2 'Bodyweight on V central' = 1 FIX; 'Bodyweight on V peripheral' = 1 FIX
    cov_alb_cl <- -1.21; label("Power exponent of serum albumin on CL (unitless)")  # Table 2 'Albumin on clearance' = -1.21 (RSE 17.4%); Equation 1 (albumin/42.65)^(-1.21)

    # ---- PopPK-PD (fecal calprotectin indirect response) parameters (Table 2, p. 329; Equations 2-4) ----
    lrbase <- log(1550); label("Typical baseline fecal calprotectin concentration (ug/g)")  # Table 2 'BASE (ug/g)' = 1550 (RSE 15.9%)
    boxcox_lrbase <- 0.133; label("Box-Cox shape parameter for IIV on baseline fecal calprotectin (unitless)")  # Table 2 'Box-Cox transformed shape parameter on BASE' = 0.133 (RSE 136.8%); Equation 2 SHP
    lkout <- log(0.0416); label("First-order degradation rate constant of fecal calprotectin (1/day)")  # Table 2 'kOUT (day-1)' = 0.0416 (RSE 12.7%)
    imax <- fixed(1); label("Maximal inhibitory effect of ustekinumab on fecal calprotectin production (fraction)")  # Table 2 'Imax (%)' = 1 FIX; Section 3.3 p. 330 'fixed to 1'
    lec50 <- log(2.71); label("Ustekinumab serum concentration achieving half-maximal inhibition of fecal calprotectin production (ug/mL)")  # Table 2 'IC50 (ug/mL)' = 2.71 (RSE 11.5%)

    # ---- Inter-individual variability (Table 2; omega^2 = log(CV^2 + 1) per Table 2 footnote) ----
    etalfdepot ~ 0.130267  # Table 2 'IIV of F (%)' = 37.3% (RSE 14.7%, shrinkage 23%); log(0.373^2 + 1) = 0.130267
    etalcl ~ 0.092894  # Table 2 'IIV of CL (%)' = 31.2% (RSE 8.0%, shrinkage 2%); log(0.312^2 + 1) = 0.092894
    etalrbase ~ 1.274252  # Table 2 'IIV of BASE (%)' = 160.5% (RSE 12.5%, shrinkage 12%); log(1.605^2 + 1) = 1.274252
    etalec50 ~ 0.772074  # Table 2 'IIV of IC50 (%)' = 107.9% (RSE 28.0%, shrinkage 41%); log(1.079^2 + 1) = 0.772074
    etalkout ~ 0.093463  # Table 2 'IIV of kOUT (%)' = 31.3% (RSE 56.8%, shrinkage 56%); log(0.313^2 + 1) = 0.093463

    # ---- Residual error (Table 2, Final model, p. 329) ----
    addSd <- 0.272; label("Additive residual error on serum ustekinumab concentration (ug/mL)")  # Table 2 'Additive residual error (mg/L)' = 0.272 (RSE 23.6%, shrinkage 22.6%); 1 mg/L = 1 ug/mL
    propSd <- 0.136; label("Proportional residual error on serum ustekinumab concentration (fraction)")  # Table 2 'Proportional residual error (%)' = 13.6% (RSE 8.2%, shrinkage 40.1%)
    propSd_fcal <- 0.551; label("Proportional residual error on fecal calprotectin concentration (fraction)")  # Table 2 PK/PD 'Proportional residual error (%)' = 55.1% (RSE 7.0%)
  })

  model({
    # 1. Covariate terms (Equation 1, p. 326; Table 2, p. 329)
    wt_cl_q <- (WT / 65.27)^cov_wt_cl_q
    wt_vc_vp <- (WT / 65.27)^cov_wt_vc_vp
    alb_cl <- (ALB / 42.65)^cov_alb_cl

    # 2. Individual PK parameters
    ka <- exp(lka)
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl + etalcl) * wt_cl_q * alb_cl
    vc <- exp(lvc) * wt_vc_vp
    vp <- exp(lvp) * wt_vc_vp
    q <- exp(lq) * wt_cl_q

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Individual PD parameters (Equations 2 and 4, pp. 328 & 330)
    etabox_rbase <- (exp(etalrbase)^boxcox_lrbase - 1) / boxcox_lrbase
    rbase <- exp(lrbase + etabox_rbase)
    kout <- exp(lkout + etalkout)
    kin <- rbase * kout
    ec50 <- exp(lec50 + etalec50)

    # 5. ODE system: 2-compartment PK + indirect response fCal (Equation 3)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Serum ustekinumab concentration (mg / L = ug / mL)
    Cc <- central / vc

    # Indirect response: inhibition of fCal production rate kIN (Equation 3)
    fcal(0) <- rbase
    d/dt(fcal) <- kin * (1 - imax * Cc / (ec50 + Cc)) - kout * fcal

    # 6. Subcutaneous bioavailability on depot compartment (IV doses enter central directly)
    f(depot) <- fdepot

    # 7. Observations and residual error
    Cc ~ add(addSd) + prop(propSd)
    fcal ~ prop(propSd_fcal)
  })
}
