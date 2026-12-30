Wang_2021_kukoamineB <- function() {
  description <- paste(
    "Exposure-response model for the Sequential Organ Failure Assessment",
    "(SOFA) score under intravenous kukoamine B (a dual LPS / CpG DNA",
    "inhibitor) plus standard care in adults with sepsis (Wang 2021, phase",
    "IIa trial NCT03237728). The SOFA score falls from the observed baseline",
    "through an exponential standard-care (placebo) effect that removes at",
    "most a fraction Fplacebo of baseline, and through a drug effect on the",
    "remaining fraction delivered by a type I indirect-response latent",
    "variable R(t) whose production is inhibited by the individual",
    "steady-state dosing-interval AUC of kukoamine B. Additive normal",
    "between-subject variability on the standard-care rate constant and an",
    "additive residual error."
  )
  reference <- paste(
    "Wang H, Hu X, Wang T, Cui C, Jiang J, Dong K, Chen S, Jin C, Zhao Q,",
    "Du B, Hu P. Exposure-Response Modeling to Support Dosing Selection for",
    "Phase IIb Development of Kukoamine B in Sepsis Patients. Front",
    "Pharmacol. 2021;12:645130. doi:10.3389/fphar.2021.645130."
  )
  vignette <- "Wang_2021_kukoamineB"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the covariate AUC_KUKOAMINEB)",
    concentration = "sofa (SOFA score, points on its 0-24 scale; AUC_KUKOAMINEB and EAUC50 are in ng*h/mL)"
  )

  covariateData <- list(
    SOFA_BL = list(
      description = "Observed baseline (pre-dose) SOFA score of the subject.",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wang 2021 Data Analysis: 'The baseline SOFA as a variable was",
        "directly included in the model'; Discussion: the baseline was first",
        "estimated as a parameter, but its variability was 487.1%, so the",
        "observed baseline was used instead. It scales every term of Eq. 3.",
        "Arm means (Results, Patients and Samples): placebo 12.10 (SD 4.36),",
        "0.06 mg/kg 9.25 (2.22), 0.12 mg/kg 9.56 (3.09), 0.24 mg/kg 10.09",
        "(3.86). Time-fixed per subject."
      ),
      source_name = "Base"
    ),
    AUC_KUKOAMINEB = list(
      description = paste(
        "Individual steady-state kukoamine B plasma AUC over the 8 h dosing",
        "interval (AUC0-8h) of the q8h 1-h intravenous infusion regimen."
      ),
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wang 2021 Data Analysis and Results: non-compartmental AUC0-8h",
        "(Phoenix WinNonlin) of the first and of the last dose, averaged",
        "per subject; the first-dose AUC0-8h alone for the five subjects",
        "without day-7 PK samples. Constant per subject over the 7-day",
        "dosing period ('AUC is steady state AUC', Eq. 4). Set to 0 for",
        "placebo, which gives R(t) = 1 and no drug effect. Arm means",
        "(Results): 0.06 mg/kg 295.21 (SD 47.16), 0.12 mg/kg 827.85",
        "(334.10), 0.24 mg/kg 1482.51 (378.34) ng*h/mL."
      ),
      source_name = "AUC"
    )
  )

  compartmentData <- list(
    latent_sofa = list(
      analyte = "latent drug-effect variable R(t)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("latent_sofa", "sofa")

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    n_observations = 245L,
    disease_state = "Adults with sepsis receiving standard care under the sepsis bundle (antibiotics, vasopressors, etc.) in a Chinese ICU setting.",
    baseline_sofa = "Arm means 12.10 (placebo, SD 4.36), 9.25 (0.06 mg/kg, SD 2.22), 9.56 (0.12 mg/kg, SD 3.09), 10.09 (0.24 mg/kg, SD 3.86)",
    dose_range = "Kukoamine B 0.06, 0.12 or 0.24 mg/kg as a 1-h intravenous infusion every 8 h for 7 days, or placebo; all arms received standard care.",
    arms = "Placebo n = 10 (71 SOFA observations), 0.06 mg/kg n = 4 (32), 0.12 mg/kg n = 9 (61), 0.24 mg/kg n = 11 (81) (Supplementary Table S1)",
    regions = "China (Peking Union Medical College Hospital and other sites)",
    notes = "Wang 2021 Data Source and Results: phase IIa NCT03237728, a pre-trial of 8 patients randomized 3:1 to 0.06 mg/kg or placebo, then a formal trial of 36 patients randomized 1:1:1 to 0.12 mg/kg, 0.24 mg/kg or placebo; 10 patients excluded or withdrawn. SOFA scored pre-dose and daily for 8 days. Age, weight and sex are not reported in the paper; no covariates were tested."
  )

  paper_specific_parameters <- c("kpbo")

  ini({
    # Wang 2021 Table 1 (final exposure-response model, NONMEM 7.3 FOCEI;
    # OFV 526.34). Table 1's footnote letters b and c are swapped relative to
    # the rows (EAUC50 carries 'c', k carries 'b'); the row names and the
    # Abstract settle which value is which.

    # Drug effect on the latent variable R(t), Eq. 4.
    lkin <- log(0.0569); label("Zero-order production rate constant of the latent variable R, kin = kout (1/day)") # Table 1 Kin = 0.0569 1/day (RSE 53%); Eq. 4 text 'R(0) = 1, yielding kin = kout'
    lauc50 <- log(1320); label("Steady-state kukoamine B AUC0-8h giving half-maximal inhibition of the production of R, EAUC50 (ng*h/mL)") # Table 1 EAUC50 = 1,320 ng/mL*h (RSE 37%)

    # Standard-care (placebo) effect, Eq. 3.
    kpbo <- 0.263; label("First-order rate constant of the standard-care (placebo) improvement in SOFA, k (1/day)") # Table 1 k = 0.263 /day (RSE 29%)
    logitpmax <- logit(0.792); label("Logit of the maximum fraction of baseline SOFA removed by standard care, Fplacebo; Fplacebo = 0.792 (unitless)") # Table 1 Fplacebo = 0.792 (RSE 3%); Eq. 3 bounds 0 <= Fplacebo <= 1

    # IIV on Kin and EAUC50 is '0 FIXED' (Table 1) and is omitted. IIV on k
    # is additive ('normally distributed ... described by an addition
    # model', Eq. 3 text): k_i = k + eta. Table 1 prints its IIV as 30.2,
    # read as SD 0.302 (variance 0.0912), the only reading consistent with
    # the Figure 3 and Figure 4B prediction bands (see the vignette).
    etakpbo ~ 0.0912 # Table 1 k IIV 30.2 (RSE 22%), shrinkage 8%; SD 0.302 on the additive scale

    # Residual error: additive (Table 1 footnote e). The printed 1.96 is read
    # as the NONMEM SIGMA variance, so the SD is sqrt(1.96) = 1.4.
    addSd <- 1.4; label("Additive residual error SD of the SOFA score (unitless)") # Table 1 epsilon = 1.96 (RSE 9%), shrinkage 6%; variance, SD = sqrt(1.96)
  })
  model({
    kin <- exp(lkin)
    kout <- kin
    auc50 <- exp(lauc50)
    kpbo_i <- kpbo + etakpbo
    pmax <- expit(logitpmax)

    # Type I indirect response on the latent variable R (Eq. 4), R(0) = 1
    # and kin = kout. AUC_KUKOAMINEB = 0 for placebo keeps R at 1.
    latent_sofa(0) <- 1
    d/dt(latent_sofa) <- kin * (1 - AUC_KUKOAMINEB / (AUC_KUKOAMINEB + auc50)) - kout * latent_sofa

    # Eq. 3: SOFA(t) = Base - Fplacebo * Base * (1 - exp(-k t))
    #                       - (1 - Fplacebo) * Base * (1 - R(t)) + eps,
    # with t in days since the first dose.
    placebo_eff <- pmax * SOFA_BL * (1 - exp(-kpbo_i * t))
    drug_eff <- (1 - pmax) * SOFA_BL * (1 - latent_sofa)
    sofa <- SOFA_BL - placebo_eff - drug_eff
    sofa ~ add(addSd)
  })
}
