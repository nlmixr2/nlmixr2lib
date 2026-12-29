Higashiyama_2026_pembrolizumab <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous pembrolizumab in",
    "Japanese adults with advanced non-small cell lung cancer who switched",
    "from 200 mg every 3 weeks to 400 mg every 6 weeks (Higashiyama 2026).",
    "Clearance and volume of distribution are power functions of serum",
    "albumin (centred on 37 g/L) and body surface area (centred on 1.58",
    "m^2); the typical volume was held fixed. IIV on CL and a",
    "regimen-specific (occasion) random effect on V are carried as",
    "fixed(0) placeholders because the paper reports no variance",
    "estimates, so the model gives typical-value predictions only.",
    "Proportional residual error."
  )
  reference <- paste(
    "Higashiyama RI, Yoshida T, Yagishita S, Ohuchi M, Masui Y, Masuda K,",
    "Shinno Y, Matsumoto Y, Mizutani T, Okuma Y, Goto Y, Horinouchi H,",
    "Koyama S, Yamamoto N, Hamada A, Ohe Y.",
    "Pharmacokinetic variability with pembrolizumab dosage switching and",
    "its impact on immune-related adverse events in patients with",
    "non-small cell lung cancer. J Immunother Cancer. 2026;14(6):e015204.",
    "doi:10.1136/jitc-2026-015204",
    sep = " "
  )
  vignette <- "Higashiyama_2026_pembrolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL (exponent -1.31) and on V (exponent -1.04),",
        "centred on 37 g/L. The paper reports albumin in g/dL and writes the",
        "centring value only as 'median Alb'; 3.7 g/dL (37 g/L) is the Table 1",
        "median of the pop-PK cohort (n = 66) at the start of 200 mg Q3W,",
        "the regimen in which every subject's PK records begin. The Table 1",
        "median at the start of 400 mg Q6W is 3.9 g/dL (39 g/L). Multiply a",
        "g/dL value by 10 before passing it. Albumin may be time-varying;",
        "the paper does not say whether the fit used baseline or",
        "time-varying values."
      ),
      source_name = "Alb (g/dL)"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL (exponent 1.88) and on V (exponent 1.66),",
        "centred on 1.58 m^2, the Table 1 median of the pop-PK cohort at the",
        "start of 200 mg Q3W (1.59 m^2 at the start of 400 mg Q6W). The paper",
        "does not name the BSA formula."
      ),
      source_name = "BSA"
    ),
    OCC = list(
      description = "Dosing-regimen occasion",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- selects the regimen-specific random effect on V only",
      notes = paste(
        "1 = records in the 200 mg every-3-weeks period (the paper's",
        "Regimen = 1); 2 = records in the 400 mg every-6-weeks period after",
        "the switch (Regimen = 2). The final model carries a separate",
        "random effect on V for each regimen period",
        "(exp(etaVx0 * (Regimen = 1) + etaVx1 * (Regimen = 2))), i.e.",
        "between-occasion variability with the regimen period as the",
        "occasion. Both variances are unreported and fixed to 0 here, so OCC",
        "has no effect on a simulation until the variances are supplied."
      ),
      source_name = "Regimen"
    )
  )

  compartmentData <- list(
    central = list(analyte = "pembrolizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    n_observations = 497L,
    age_range = "32-84 years",
    age_median = "70 years",
    sex_female_pct = 24.2,
    race_ethnicity = c(Asian = 100),
    bsa_range = "median 1.58 m^2 (range 1.25-1.90) at the start of 200 mg Q3W",
    albumin_range = "median 3.7 g/dL (range 2.1-4.5) at the start of 200 mg Q3W",
    disease_state = paste(
      "Advanced non-small cell lung cancer (71.2% non-squamous, 28.8%",
      "squamous; 69.7% PD-L1 TPS high) treated with pembrolizumab alone or",
      "in combination."
    ),
    dose_range = paste(
      "Pembrolizumab 200 mg IV every 3 weeks (median 6 cycles, range 1-37),",
      "then 400 mg IV every 6 weeks."
    ),
    regions = "Japan (National Cancer Center Hospital, Tokyo; single centre, retrospective).",
    assay = "LC-MS/MS (Shimadzu Nexera X2 / LCMS-8050) on residual clinical serum stored in the institutional biobank.",
    sampling_window = paste(
      "Pre-dose (trough) samples before 200 mg Q3W cycles 1, 2 and 3 (or 4),",
      "before the first 400 mg Q6W cycle and before every later cycle."
    ),
    notes = paste(
      "Table 1 of Higashiyama 2026 (pop-PK cohort, n = 66 of 79 patients",
      "who switched regimen). 50 men (75.8%); 62 current or former smokers.",
      "Estimation: Phoenix NLME, FOCE-ELS."
    )
  )

  ini({
    # Typical values: Higashiyama 2026 Supplementary Table 1 ('Results for
    # Fixed-Effect Parameters and Bootstrap Validation'). The Methods
    # equations print slightly different values (V 5339 mL, Cl 110 mL/day,
    # exponents -1.02 / -1.29 / 1.64 / 1.86); the table is used here.
    # tvV is fixed: its 1000-replicate bootstrap interval is the single point
    # 5340-5340 with CV% = NC, while every estimated row carries a spread.
    lcl <- log(0.111)
    label("Clearance at ALB 37 g/L and BSA 1.58 m^2 (L/day)") # Supp Table 1: tvCl = 111 mL/day (bootstrap 102-124)
    lvc <- fixed(log(5.34))
    label("Volume of distribution at ALB 37 g/L and BSA 1.58 m^2 (L)") # Supp Table 1: tvV = 5340 mL (bootstrap 5340-5340, CV% NC)

    cov_alb_cl <- -1.31
    label("Power exponent of albumin on CL (unitless)") # Supp Table 1: dCldAlb = -1.31 (bootstrap -1.72 to -0.92)
    cov_alb_vc <- -1.04
    label("Power exponent of albumin on V (unitless)") # Supp Table 1: dVdAlb = -1.04 (bootstrap -1.38 to -0.68)
    cov_bsa_cl <- 1.88
    label("Power exponent of BSA on CL (unitless)") # Supp Table 1: dCldBSA = 1.88 (bootstrap 1.25 to 2.57)
    cov_bsa_vc <- 1.66
    label("Power exponent of BSA on V (unitless)") # Supp Table 1: dVdBSA = 1.66 (bootstrap 1.08 to 2.28)

    # Random effects: the final model has etaCl on CL and two regimen-specific
    # etas on V (etaVx0 for 200 mg Q3W, etaVx1 for 400 mg Q6W); Supp Table 2
    # counts 9 parameters for the final model. No variance is reported
    # anywhere in the paper or its supplements, so all three are placeholders.
    etalcl ~ fixed(0) # Methods final-model equation exp(etaCl); variance not reported
    etaiov_vc_1 ~ fixed(0) # Methods final-model equation etaVx0 x (Regimen = 1); variance not reported
    etaiov_vc_2 ~ fixed(0) # Methods final-model equation etaVx1 x (Regimen = 2); variance not reported

    propSd <- 0.159
    label("Proportional residual error (fraction)") # Supp Table 1: stdev0 = 0.159 (bootstrap 0.14 to 0.18)
  })

  model({
    # Regimen-period indicators for the occasion-specific random effect on V.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2

    # Higashiyama 2026 Methods final model:
    #   V  = tvV  x (Alb/median Alb)^dVdAlb  x (BSA/median BSA)^dVdBSA  x exp(eta_V)
    #   Cl = tvCl x (Alb/median Alb)^dCldAlb x (BSA/median BSA)^dCldBSA x exp(etaCl)
    cl <- exp(lcl + etalcl) * (ALB / 37)^cov_alb_cl * (BSA / 1.58)^cov_bsa_cl
    vc <- exp(lvc + iov_vc) * (ALB / 37)^cov_alb_vc * (BSA / 1.58)^cov_bsa_vc

    kel <- cl / vc
    d / dt(central) <- -kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
