Jadhav_2022_bempedoicAcid_atorvastatin <- function() {
  description <- paste(
    "Indirect-response dose-response PD model for serum low-density lipoprotein",
    "cholesterol (LDL-C) lowering by bempedoic acid combined with atorvastatin",
    "in adults with hypercholesterolemia (Jadhav 2022, Table 2). Type 1",
    "indirect-response turnover model inhibiting LDL-C production Kin via",
    "E_total = E_BA + E_statin + gamma * E_BA * E_statin, with bempedoic acid",
    "daily dose supplied in DOSE and atorvastatin daily dose supplied in",
    "CONMED_ATORVASTATIN_DOSE. Bempedoic acid parameters are taken from the",
    "monotherapy fit (Table 1; Jadhav_2022_bempedoicAcid), atorvastatin",
    "parameters from Mandema 2005 (Mandema_2005_gemcabene_mbma; ED50 = 13.1 mg),",
    "and interaction coefficient gamma = -1.35 from sensitivity analysis;",
    "pre-statin baseline LDL-C (177.9 mg/dL), its IIV (27.1% CV), and combined",
    "residual errors were estimated on the atorvastatin combination dataset",
    "(n = 2,717)."
  )
  reference <- paste(
    "Jadhav SB, Crass RL, Chapel S, Kerschnitzki M, Sasiela WJ, Emery MG,",
    "Amore BM, Barrett PHR, Watts GF, Catapano AL.",
    "Pharmacodynamic effect of bempedoic acid and statin combinations:",
    "predictions from a dose-response model.",
    "Eur Heart J Cardiovasc Pharmacother. 2022;8(6):578-586.",
    "doi:10.1093/ehjcvp/pvab064.",
    "Statin dose-response parameters adapted from Mandema et al. (2005)",
    "AAPS J 7(3):E513-E522; see modellib('Mandema_2005_gemcabene_mbma').",
    sep = " "
  )
  vignette <- "Jadhav_2022_bempedoicAcid_statins"
  paper_specific_parameters <- c(
    "gamma_statin_ba"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/dL"
  )

  compartmentData <- list(
    ldl = list(
      analyte = "low-density lipoprotein cholesterol",
      units = "mg/dL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE = list(
      description = paste(
        "Current daily oral dose of bempedoic acid (mg/day) carried as a",
        "data column. Set to 0 for atorvastatin monotherapy or placebo."
      ),
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the bempedoic acid fractional inhibition term",
        "E_BA = imax * DOSE^hill / (ed50^hill + DOSE^hill). Combination",
        "trial data were predominantly at 180 mg once daily (Discussion)."
      ),
      source_name = "Dose (bempedoic acid)"
    ),
    CONMED_ATORVASTATIN_DOSE = list(
      description = paste(
        "Current daily oral dose of atorvastatin (mg/day) carried as a",
        "data column. Set to 0 for bempedoic acid monotherapy or placebo."
      ),
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the atorvastatin fractional inhibition term",
        "E_statin = imax_statin * CONMED_ATORVASTATIN_DOSE^hill_statin /",
        "(ed50_statin^hill_statin + CONMED_ATORVASTATIN_DOSE^hill_statin).",
        "Clinical simulations in Jadhav 2022 Tables 3-4 and Figures 3-4",
        "evaluate atorvastatin doses of 0, 10, 20, 40, and 80 mg/day."
      ),
      source_name = "Dose (atorvastatin)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2717L,
    n_studies = 14L,
    age_over_65_pct = "27.9-43.0% across the 5 modeling datasets (Supplement 1, Subjects)",
    obese_bmi_ge_30_pct = "44.6-45.5% across the 5 modeling datasets (Supplement 1, Subjects)",
    hefh_pct = "4.3-7.6% across the 5 modeling datasets (Supplement 1, Subjects)",
    disease_state = paste(
      "Adults with hypercholesterolemia / dyslipidemia (including HeFH and",
      "T2DM) receiving stable atorvastatin therapy plus bempedoic acid or",
      "placebo, pooled with the bempedoic acid monotherapy dataset (n = 1,105,",
      "including 24 healthy volunteers). Patients receiving concomitant",
      "ezetimibe were excluded."
    ),
    dose_range = "Bempedoic acid 0-260 mg/day (primarily 180 mg/day in combinations) plus atorvastatin 0-80 mg/day.",
    notes = paste(
      "Atorvastatin combination dataset (n = 2,717, includes the 1,105",
      "monotherapy subjects) from Jadhav 2022 Table 2 and Supplement 1",
      "(Subjects). Study-entry LDL-C on stable background atorvastatin was",
      "back-extrapolated to pre-statin baseline by shifting the time scale",
      "by 5 weeks using the Mandema 2005 statin parameters. Estimated",
      "typical pre-statin baseline LDL-C was 177.9 mg/dL (highest across",
      "the four statin cohorts and reused for all Table 4 / Figure 4 target",
      "attainment simulations)."
    )
  )

  ini({
    # Estimated baseline LDL-C -- Jadhav 2022 Table 2 (Atorvastatin column)
    lrbase <- log(177.9)
    label("Pre-statin baseline serum LDL-C concentration (mg/dL)")  # Table 2, Atorvastatin: Baseline LDL-C = 177.9 mg/dL (95% CI 176.0, 179.7)

    # Literature turnover rate -- Jadhav 2022 Table 2
    lkout <- fixed(log(0.01))
    label("First-order LDL-C elimination rate constant kout; literature value (1/h)")  # Table 2, Atorvastatin: kout = 0.01 h^-1 (FIX)

    # Atorvastatin dose-response parameters -- taken from Mandema 2005 (Jadhav 2022 Table 2)
    # Table 2 prints Emax-statin = -0.787 (signed proportional change); encoded as
    # positive fractional inhibition magnitude 0.787 per Supplement 1 (1 - E_total).
    limax_statin <- fixed(log(0.787))
    label("Maximum fractional inhibition of LDL-C production by statin; taken from Mandema 2005 (fraction)")  # Table 2, Atorvastatin: Emax-statin = -0.787 (FIX); magnitude 0.787

    led50_statin <- fixed(log(13.1))
    label("Atorvastatin daily dose achieving 50% of maximal effect; taken from Mandema 2005 (mg)")  # Table 2, Atorvastatin: ED50-statin = 13.1 mg (FIX)

    hill_statin <- fixed(0.451)
    label("Hill coefficient for statin dose-response; taken from Mandema 2005 (unitless)")  # Table 2, Atorvastatin: Hillstatin = 0.451 (FIX)

    # Bempedoic acid dose-response parameters -- taken from Table 1 monotherapy model (Jadhav 2022 Table 2)
    limax <- fixed(log(0.34))
    label("Maximum fractional inhibition of LDL-C production by bempedoic acid; from monotherapy model (fraction)")  # Table 2, Atorvastatin: Emax-BA = -0.34 (FIX); magnitude 0.34

    led50 <- fixed(log(43.96))
    label("Bempedoic acid daily dose achieving 50% of maximal effect; from monotherapy model (mg)")  # Table 2, Atorvastatin: ED50-BA = 43.96 mg (FIX)

    hill <- fixed(1)
    label("Hill coefficient for bempedoic acid dose-response (unitless)")  # Table 2, Atorvastatin: HillBA = 1 (FIX)

    # Interaction coefficient -- Jadhav 2022 Table 2 and Supplement 1 (sensitivity analysis)
    gamma_statin_ba <- fixed(-1.35)
    label("Statin-bempedoic acid interaction coefficient gamma in E_total (unitless)")  # Table 2, Atorvastatin: gamma_statin-BA = -1.35 (FIX)

    # Inter-individual variability -- Jadhav 2022 Table 2 and Supplement 1: omega^2 = (CV / 100)^2
    etalrbase ~ 0.073441  # Table 2, Atorvastatin: IIV Baseline LDL-C = 27.1% (95% CI 26.3, 27.8); 0.271^2 = 0.073441

    # Residual error -- Jadhav 2022 Table 2 (Atorvastatin column)
    propSd <- 0.161
    label("Proportional residual error on serum LDL-C (fraction)")  # Table 2, Atorvastatin: Proportional = 16.1% (95% CI 15.7, 16.5)

    addSd <- 8.8
    label("Additive residual error on serum LDL-C (mg/dL)")  # Table 2, Atorvastatin: Additive = 8.8 mg/dL (95% CI 8.1, 9.5; printed reversed as 9.5, 8.1)
  })

  model({
    # 1. Individual parameters (Supplement 1, Random effects model)
    rbase       <- exp(lrbase + etalrbase)
    kout        <- exp(lkout)
    imax        <- exp(limax)
    ed50        <- exp(led50)
    imax_statin <- exp(limax_statin)
    ed50_statin <- exp(led50_statin)

    # Steady-state baseline relation: Kin = Kout * R0
    kin <- kout * rbase

    # 2. Drug fractional inhibitions and sub-additive combination (Supplement 1)
    e_ba     <- imax * (DOSE^hill) / (ed50^hill + DOSE^hill)
    e_statin <- imax_statin * (CONMED_ATORVASTATIN_DOSE^hill_statin) /
      (ed50_statin^hill_statin + CONMED_ATORVASTATIN_DOSE^hill_statin)
    e_total  <- e_ba + e_statin + gamma_statin_ba * e_ba * e_statin

    # 3. Type 1 indirect-response ODE for LDL-C (Supplement 1, Structural model)
    ldl(0)   <- rbase
    d/dt(ldl) <- kin * (1 - e_total) - kout * ldl

    # 4. Observation and combined additive + proportional residual error
    ldl ~ add(addSd) + prop(propSd)
  })
}
