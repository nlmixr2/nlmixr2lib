Ye_2021_koumine_rat <- function() {
  description <- "Preclinical (rat). Two-compartment, first-order-absorption population PK model for the Gelsemium elegans alkaloid koumine (KM) after single oral doses, linked to an effect-compartment linear pharmacodynamic model for the mechanical withdrawal threshold (anti-allodynic effect), in a streptozotocin-induced rat model of diabetic neuropathic pain (DNP). Baseline fasting blood glucose is a covariate on apparent clearance and on the MWT baseline; the categorical oral dose level is a covariate on apparent central volume and on the effect slope (Ye 2021). Apparent volumes and clearances are oral (/F); the dose amount is in mg/kg and concentration in ng/mL."
  reference <- paste(
    "Ye LX, Huang HH, Zhang SH, Lu JS, Cao DX, Wu DD, Chi PW, Hong LH, Wu MX, Xu Y, Yu CX.",
    "Streptozotocin-Induced Hyperglycemia Affects the Pharmacokinetics of Koumine and its",
    "Anti-Allodynic Action in a Rat Model of Diabetic Neuropathic Pain.",
    "Front Pharmacol. 2021;12:640318. doi:10.3389/fphar.2021.640318.",
    sep = " "
  )
  vignette <- "Ye_2021_koumine"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    FPG = list(
      description = "Baseline fasting blood glucose prior to koumine dosing (Glu)",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ye 2021 covariate 'Glu' (blood glucose level prior to KM treatment), a power",
        "effect median-normalised as (FPG/median)^theta on CL1 and on the MWT baseline E0.",
        "The centering median is not reported; model() uses 16.6 mmol/L, the instrument",
        "ceiling that is also the diabetes inclusion threshold (300 mg/dL). Rats were",
        "fasted overnight. Naive rats approximately 7 mmol/L (Figure 1A); DNP rats were",
        "capped at 16.6 mmol/L in the covariate analysis (actual values reached ~30 mmol/L",
        "in Figure 1A). See the vignette Errata."
      ),
      source_name = "Glu"
    ),
    DOSE_KOUMINE_MGKG = list(
      description = "Koumine oral dose per administration of the treatment group",
      units = "mg/kg",
      type = "continuous",
      reference_category = "0.28 mg/kg",
      notes = paste(
        "Per-subject (per-group) dose level, used as a 3-level categorical covariate",
        "(0.28, 1.4, 7.0 mg/kg; reference 0.28). model() forms indicators and applies",
        "exp(theta) fold-changes on V1 and on the effect slope Keff (Ye 2021 Eq. 5,",
        "Table 2). Carried as its own column because the categorical level cannot be",
        "recovered robustly from the mg/kg dose records inside model()."
      ),
      source_name = "dosage"
    )
  )

  # Body weight and baseline MWT were screened as candidate covariates (Ye 2021
  # 'Population PK Structure' and 'Population PK and PD Modeling') but not retained
  # in the final model; documented here so the screen is not lost.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (dosage, body weight, blood glucose, and baseline MWT) but not retained in the final PK or PD model."
    ),
    MWT_BL = list(
      description = "Baseline mechanical withdrawal threshold prior to koumine dosing",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a candidate covariate but not retained; the authors concluded hyperglycaemia, not the hyperglycaemia-induced low threshold, drives the PK-PD changes."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "koumine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "koumine", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "koumine", units = "mg/kg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "koumine", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 66L,
    n_studies = 1L,
    age_range = "6-8 weeks at study start",
    weight_range = "180-235 g",
    sex_female_pct = 0,
    disease_state = "streptozotocin-induced diabetic neuropathic pain (DNP) and age/weight-matched naive male rats",
    dose_range = "single oral gavage of 0.28, 1.4, or 7.0 mg/kg koumine",
    regions = "China",
    notes = paste(
      "Separate PK and PD experiments pooled in one population analysis (PK and PD",
      "parameters estimated sequentially, PK fixed when fitting PD). PK: 18 DNP + 18",
      "naive rats (n = 6 per dose). PD: 24 DNP (6 vehicle + 6 per dose) + 6 naive rats.",
      "STZ 70 mg/kg i.p.; diabetes defined as fasting glucose > 16.6 mmol/L; DNP defined",
      "as > 20% decline in MWT at day 21. Single oral dose on day 22."
    )
  )

  ini({
    # ---- PK: two-compartment, first-order absorption; Ye 2021 Table 2 final estimates ----
    # Apparent (oral, /F) parameterisation: amount is in mg/kg and Cc in ng/mL, so
    # V has units (mg/kg)/(ng/mL) = mg*mL/(kg*ng) and CL those per hour (Ye 2021 Table 2).
    lka <- log(11.4)
    label("Absorption rate constant Ka (1/h)") # Table 2, Ka = 11.4 (RSE 15.7%)
    lvc <- log(0.075)
    label("Apparent central volume V1/F (mg*mL/(kg*ng))") # Table 2, V1 = 0.075 (RSE 15.8%)
    lvp <- log(0.11)
    label("Apparent peripheral volume V2/F (mg*mL/(kg*ng))") # Table 2, V2 = 0.11 (RSE 24.1%)
    lcl <- log(0.068)
    label("Apparent systemic clearance CL1/F (mg*mL/(kg*ng*h))") # Table 2, CL1 = 0.068 (RSE 12.7%)
    lq <- log(0.052)
    label("Apparent intercompartmental clearance CL2/F (mg*mL/(kg*ng*h))") # Table 2, CL2 = 0.052 (RSE 27.6%)

    cov_fpg_cl <- -0.20
    label("Power exponent of FPG on CL1 (unitless)") # Table 2, 'Glu Effect on CL1' = -0.20 (RSE -15.1%)
    cov_dose1p4_vc <- 1.31
    label("Log fold-change in V1 for the 1.4 mg/kg dose vs 0.28 mg/kg (unitless)") # Table 2, 'Effect of 1.4 mg kg-1 on V1' = 1.31 (RSE 16.8%)
    cov_dose7_vc <- 1.42
    label("Log fold-change in V1 for the 7.0 mg/kg dose vs 0.28 mg/kg (unitless)") # Table 2, 'Effect of 7.0 mg kg-1 on V1' = 1.42 (RSE 20.2%)

    # ---- PD: effect compartment + linear effect on MWT; Ye 2021 Table 2, Eqs. 9-10, Figure 5 ----
    lrbase <- log(25.1)
    label("Baseline mechanical withdrawal threshold E0 (g)") # Table 2, E0 = 25.1 (RSE 1.6%)
    cov_fpg_rbase <- -0.33
    label("Power exponent of FPG on the MWT baseline E0 (unitless)") # Table 2, 'Glu Effect on E0' = -0.33 (RSE -3.5%)
    lslope <- log(6.2)
    label("Linear drug-effect slope Keff of effect-site conc on MWT (g/(ng/mL))") # Table 2, Keff = 6.2 (RSE 10.0%)
    cov_dose1p4_slope <- -0.76
    label("Log fold-change in Keff for the 1.4 mg/kg dose vs 0.28 mg/kg (unitless)") # Table 2, 'Effect of 1.4 mg kg-1 on Keff' = -0.76 (RSE -12.0%)
    cov_dose7_slope <- -2.1
    label("Log fold-change in Keff for the 7.0 mg/kg dose vs 0.28 mg/kg (unitless)") # Table 2, 'Effect of 7.0 mg kg-1 on Keff' = -2.1 (RSE -9.6%)
    lke0 <- log(10.5)
    label("Effect-compartment equilibration rate constant Ke (1/h)") # Table 2, Ke = 10.5 (RSE 28.5%)

    # ---- IIV: PK only (reported diagonal %BSV); omega^2 = log(1 + CV^2) ----
    # Ye 2021 used a full (non-diagonal) covariance matrix but reports only the
    # diagonal %BSV; the off-diagonal correlations cannot be reconstructed, so
    # this is a diagonal approximation (see vignette Errata).
    etalka ~ 3.0288 # Table 2, %BSV Ka = 443.5% -> log(1 + 4.435^2)
    etalvc ~ 0.6621 # Table 2, %BSV V1 = 96.9% -> log(1 + 0.969^2)
    etalvp ~ 2.0410 # Table 2, %BSV V2 = 258.8% -> log(1 + 2.588^2)
    etalcl ~ 0.5448 # Table 2, %BSV CL1 = 85.1% -> log(1 + 0.851^2)
    etalq ~ 2.0856 # Table 2, %BSV CL2 = 265.5% -> log(1 + 2.655^2)

    # ---- Residual: log-additive error, ln(obs) = ln(pred) + eps (Ye 2021 Eq. 2) ----
    expSd <- 0.50
    label("Log-additive residual error on KM plasma concentration; log-scale SD (unitless)") # Table 2, 'Log-additive residual error (C)' = 0.50 (RSE 6.7%)
    expSd_mwt <- 0.11
    label("Log-additive residual error on MWT; log-scale SD (unitless)") # Table 2, 'Log-additive residual error (E)' = 0.11 (RSE 5.1%)
  })

  model({
    # Centering median for the fasting-glucose covariate. Not reported by Ye 2021;
    # set to the 16.6 mmol/L instrument ceiling (also the diabetes inclusion
    # threshold) to which the covariate was capped. See the vignette Errata.
    medfpg <- 16.6 # mmol/L

    # Categorical dose-level indicators from the per-administration dose (mg/kg).
    # Reference level is 0.28 mg/kg (both indicators 0).
    dose1p4 <- (DOSE_KOUMINE_MGKG > 1.0) * (DOSE_KOUMINE_MGKG < 3.0) # 1.4 mg/kg
    dose7 <- (DOSE_KOUMINE_MGKG > 3.0) # 7.0 mg/kg

    # ---- PK individual parameters (Ye 2021 Eqs. 4-5) ----
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc) * exp(cov_dose1p4_vc * dose1p4 + cov_dose7_vc * dose7)
    vp <- exp(lvp + etalvp)
    cl <- exp(lcl + etalcl) * (FPG / medfpg)^cov_fpg_cl
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    # Ye 2021 Eqs. 6-8 (central written with CL1/CL2 on concentrations).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ---- PD: effect compartment holds effect-site concentration; linear effect on MWT ----
    rbase <- exp(lrbase) * (FPG / medfpg)^cov_fpg_rbase
    slope <- exp(lslope) * exp(cov_dose1p4_slope * dose1p4 + cov_dose7_slope * dose7)
    ke0 <- exp(lke0)

    d/dt(effect) <- ke0 * (Cc - effect) # Ye 2021 Eq. 9: dCe/dt = Ke*(C1 - Ce)

    mwt <- rbase + slope * effect # Ye 2021 Figure 5: E = E0 + Keff*Ce

    Cc ~ lnorm(expSd)
    mwt ~ lnorm(expSd_mwt)
  })
}
