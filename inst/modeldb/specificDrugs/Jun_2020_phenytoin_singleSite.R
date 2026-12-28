Jun_2020_phenytoin_singleSite <- function() {
  description <- paste(
    "One-compartment population PK model for unbound phenytoin in hospitalised adults",
    "(Jun 2020), with first-order oral absorption (F and ka fixed) and Michaelis-Menten",
    "elimination of the unbound drug, combined with a NON-LINEAR SINGLE-SITE saturable",
    "protein-binding model: total phenytoin Ctot = Cc + Bmax x Cc / (KD + Cc). Body",
    "weight (power) acts on Vmax and serum albumin (power) on Bmax. One of the four",
    "binding models the paper compared; the authors suggest it for patients with high",
    "unbound concentrations. The preferred model is Jun_2020_phenytoin (linear binding)."
  )
  reference <- paste(
    "Jun H, Rong Y, Yih C, Ho J, Cheng W, Kiang TKL. Comparisons of Four",
    "Protein-Binding Models Characterizing the Pharmacokinetics of Unbound",
    "Phenytoin in Adult Patients Using Non-Linear Mixed-Effects Modeling. Drugs R D.",
    "2020;20(4):343-358. doi:10.1007/s40268-020-00323-2. Parameter values are the",
    "single-binding-site final-model column of Table 4; the covariate equations are",
    "supplement Eqs. S5 and S6; the binding equation is Eq. 3.",
    sep = " "
  )
  vignette <- "Jun_2020_phenytoin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplement Eq. S5: log(Vmax_j) = 2.58 + 1.21 x log(weight_j / 70) + eta_j, i.e.",
        "(WT / 70)^1.21 on Vmax; 70 kg is the Table 1 cohort median. Cohort mean 68.5",
        "(SD 15.6), range 30-102 kg (Table 1)."
      ),
      source_name = "weight"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplement Eq. S6: log(Bmax_j) = 4.54 + 0.823 x log(albumin_j / 2.7) + eta_j with",
        "albumin in g/dL; converted inline from the canonical g/L column",
        "(alb_gdL <- ALB * 0.1). Cohort mean 2.64 (SD 0.52), median 2.7, range",
        "1.7-3.6 g/dL (Table 1)."
      ),
      source_name = "albumin"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods, Covariate Model Selection) but not retained. Cohort 10 female / 27 male (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "year",
      type = "continuous",
      notes = "Screened but not retained. Cohort mean 61.1 (SD 17.9), range 20-93 years (Table 1)."
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not retained for this binding model (it is retained on Vmax in the linear-binding model, Jun_2020_phenytoin). Cohort median 6, range 2-249 umol/L (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (also as CKD-EPI eGFR) but not retained. Cohort median 78, range 29-570 umol/L (Table 1)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "phenytoin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "phenytoin, total (bound + unbound) body amount",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    n_observations = "37 paired unbound and total phenytoin concentrations (one pair per patient)",
    age_range = "20-93 years",
    age_median = "62 years (mean 61.1, SD 17.9)",
    weight_range = "30-102 kg",
    weight_median = "70 kg (mean 68.5, SD 15.6)",
    sex_female_pct = 27.0,
    race_ethnicity = "Not reported (retrospective chart review; ethnicity not collected).",
    disease_state = "Hospitalised adults (> 18 years) on a stable phenytoin regimen for at least 5 days; 43.2% in intensive care; 94.6% with albumin < 3.5 g/dL.",
    dose_range = "378.5 +/- 148.3 mg/day (median 300, range 120-850); 16 intravenous, 21 oral. Samples 3-24 h post-dose.",
    regions = "Vancouver General Hospital, British Columbia, Canada (2014-2018).",
    notes = "Same 37-patient cohort as Jun_2020_phenytoin; see that model's population notes and Table 1 of the paper."
  )

  ini({
    # Structural parameters -- Table 4, non-linear single-binding-site model,
    # 'Final model' column. Disposition on UNBOUND phenytoin.
    lfdepot <- fixed(log(0.859)); label("Oral bioavailability F (fraction)")                          # Table 4: F = 0.859 fix
    lka     <- fixed(log(0.225)); label("First-order oral absorption rate constant ka (1/h)")         # Table 4: ka = 0.225 fix (h^-1)
    lvc     <- log(1440);         label("Volume of distribution Vd referred to unbound phenytoin (L)") # Table 4: Vd = 1440 L (RSE 16.9%)
    lvmax   <- log(13.2);         label("Maximum elimination rate Vmax at 70 kg (mg/h)")              # Table 4: Vmax = 13.2 mg/h (RSE 37.0%); Eq. S5 intercept 2.58 = log(13.2)
    lkm     <- log(0.560);        label("Michaelis-Menten constant Km, unbound concentration (mg/L)")  # Table 4: Km = 0.560 mg/L (RSE 105%)
    lbmax   <- log(94.1);         label("Maximum protein-binding capacity Bmax at albumin 2.7 g/dL (mg/L)") # Table 4: Bmax = 94.1 mg/L (RSE 8.23%); Eq. S6 intercept 4.54 = log(94.1)
    lkd     <- log(11.1);         label("Equilibrium dissociation constant KD of the binding site (mg/L)")  # Table 4: KD = 11.1 mg/L (RSE 10.5%)

    cov_wt_vmax <- 1.21;  label("Power exponent of (WT/70) on Vmax (unitless)")               # Table 4: beta_weight_Vmax = 1.21 (RSE 33.8%); supplement Eq. S5
    cov_alb_bmax <- 0.823; label("Power exponent of (albumin/2.7 g/dL) on Bmax (unitless)")   # Table 4: beta_albumin_Bmax = 0.823 (RSE 20.0%); supplement Eq. S6

    # IIV -- Monolix omega is the SD of the log-normal random effect; squared.
    etalvc   ~ 0.366025  # Table 4: omega_Vd = 0.605 (RSE 17.7%); 0.605^2
    etalvmax ~ 0.031329  # Table 4: omega_Vmax = 0.177 (RSE 43.8%); 0.177^2
    etalkm   ~ 0.565504  # Table 4: omega_Km = 0.752 (RSE 46.7%); 0.752^2
    etalbmax ~ 0.011449  # Table 4: omega_Bmax = 0.107 (RSE 155%); 0.107^2
    etalkd   ~ 0.014884  # Table 4: omega_KD = 0.122 (RSE 79.3%); 0.122^2

    propSd      <- 0.124;  label("Proportional residual SD for unbound phenytoin, the Cc output (fraction)") # Table 4: b2 = 0.124 (RSE 31.4%)
    propSd_Ctot <- 0.0551; label("Proportional residual SD for total phenytoin (fraction)")                  # Table 4: b1 = 0.0551 (RSE 174%)
  })

  model({
    alb_gdL <- ALB * 0.1

    ka   <- exp(lka)
    vc   <- exp(lvc + etalvc)
    vmax <- exp(lvmax + etalvmax) * (WT / 70)^cov_wt_vmax
    km   <- exp(lkm + etalkm)
    bmax <- exp(lbmax + etalbmax) * (alb_gdL / 2.7)^cov_alb_bmax
    kd   <- exp(lkd + etalkd)

    # Unbound concentration (central / Vd; see Jun_2020_phenytoin).
    Cc <- central / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - vmax * Cc / (km + Cc)

    f(depot) <- exp(lfdepot)

    # Total concentration, single saturable site (Eq. 3).
    Ctot <- Cc + bmax * Cc / (kd + Cc)

    Cc   ~ prop(propSd)
    Ctot ~ prop(propSd_Ctot)
  })
}
