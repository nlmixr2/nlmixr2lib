Jun_2020_phenytoin_winterTozer <- function() {
  description <- paste(
    "One-compartment population PK model for unbound phenytoin in hospitalised adults",
    "(Jun 2020), with first-order oral absorption (F and ka fixed) and Michaelis-Menten",
    "elimination of the unbound drug, combined with the empirical WINTER-TOZER",
    "protein-binding equation with an estimated albumin coefficient CF: total",
    "phenytoin Ctot = Cc x (CF x albumin + 0.1) x 10, albumin in g/dL. Body weight",
    "(power) acts on Vmax. One of the four binding models the paper compared; the",
    "authors' preferred model is Jun_2020_phenytoin (linear binding)."
  )
  reference <- paste(
    "Jun H, Rong Y, Yih C, Ho J, Cheng W, Kiang TKL. Comparisons of Four",
    "Protein-Binding Models Characterizing the Pharmacokinetics of Unbound",
    "Phenytoin in Adult Patients Using Non-Linear Mixed-Effects Modeling. Drugs R D.",
    "2020;20(4):343-358. doi:10.1007/s40268-020-00323-2. Parameter values are the",
    "Winter-Tozer final-model column of Table 3; the covariate equation is",
    "supplement Eq. S4; the binding equation is Eq. 1.",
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
        "Supplement Eq. S4: log(Vmax_j) = 2.46 + 2.11 x log(weight_j / 70) + eta_j, i.e.",
        "(WT / 70)^2.11 on Vmax; 70 kg is the Table 1 cohort median. Cohort mean 68.5",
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
        "Structural input of the Winter-Tozer equation (Eq. 1), which takes albumin in",
        "g/dL; the model converts the canonical g/L column inline (alb_gdL <- ALB * 0.1).",
        "Cohort mean 2.64 (SD 0.52), median 2.7, range 1.7-3.6 g/dL (Table 1)."
      ),
      source_name = "albumin"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine",
      units = "(binary)",
      type = "binary",
      notes = "Identified as a potential covariate on Vmax in the initial screen for this binding model but removed by backward elimination (supplement Section 3.3). 1 of 24 patients with records (Table 1)."
    ),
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
    # Structural parameters -- Table 3, Winter-Tozer model, 'Final model'
    # column. Disposition on UNBOUND phenytoin, as in the linear-binding model.
    lfdepot <- fixed(log(0.859)); label("Oral bioavailability F (fraction)")                          # Table 3: F = 0.859 fix
    lka     <- fixed(log(0.225)); label("First-order oral absorption rate constant ka (1/h)")         # Table 3: ka = 0.225 fix (h^-1)
    lvc     <- log(1650);         label("Volume of distribution Vd referred to unbound phenytoin (L)") # Table 3: Vd = 1650 L (RSE 16.6%)
    lvmax   <- log(11.7);         label("Maximum elimination rate Vmax at 70 kg (mg/h)")              # Table 3: Vmax = 11.7 mg/h (RSE 22.0%); Eq. S4 intercept 2.46 = log(11.7)
    lkm     <- log(0.589);        label("Michaelis-Menten constant Km, unbound concentration (mg/L)")  # Table 3: Km = 0.589 mg/L (RSE 91.3%)

    # Winter-Tozer binding (Eq. 1): Ctotal = Cfree x (CF x albumin + 0.1) x 10
    # = Cfree x (1 + 10 x CF x albumin_gdL). It is therefore the linear
    # binding model Ctot = Cc + kns x Cc with kns = 10 x CF x albumin_gdL,
    # i.e. kns proportional to albumin (exponent exactly 1). It is written in
    # that form, referenced to the 2.7 g/dL cohort median as in the linear
    # model's Eq. 6, so the four binding models of the paper share one
    # parameterisation. CF = 0.276 is kept literally in the expression below.
    lkns      <- log(10 * 0.276 * 2.7); label("Binding proportionality constant Cbound/Cfree at albumin 2.7 g/dL, = 10 x CF x 2.7 (unitless)") # Table 3: CF = 0.276 (RSE 4.69%)
    cov_alb_kns <- fixed(1);              label("Power exponent of (albumin/2.7 g/dL) on Cbound/Cfree, exactly 1 in the Winter-Tozer form (unitless)") # Eq. 1: binding proportional to albumin

    cov_wt_vmax <- 2.11; label("Power exponent of (WT/70) on Vmax (unitless)") # Table 3: beta_weight_Vmax = 2.11 (RSE 37.4%); supplement Eq. S4

    # IIV -- Monolix omega is the SD of the log-normal random effect; squared.
    # Because kns = 10 x CF x albumin, the log-normal IIV on CF is the same
    # log-normal IIV on kns.
    etalvc   ~ 0.263169  # Table 3: omega_Vd = 0.513 (RSE 33.0%); 0.513^2
    etalvmax ~ 0.069169  # Table 3: omega_Vmax = 0.263 (RSE 61.1%); 0.263^2
    etalkm   ~ 0.717409  # Table 3: omega_Km = 0.847 (RSE 152%); 0.847^2
    etalkns  ~ 0.017956  # Table 3: omega_CF = 0.134 (RSE 85.7%); 0.134^2

    propSd      <- 0.146;  label("Proportional residual SD for unbound phenytoin, the Cc output (fraction)") # Table 3: b2 = 0.146 (RSE 65.5%)
    propSd_Ctot <- 0.0883; label("Proportional residual SD for total phenytoin (fraction)")                  # Table 3: b1 = 0.0883 (RSE 70.1%)
  })

  model({
    alb_gdL <- ALB * 0.1

    ka   <- exp(lka)
    vc   <- exp(lvc + etalvc)
    vmax <- exp(lvmax + etalvmax) * (WT / 70)^cov_wt_vmax
    km   <- exp(lkm + etalkm)
    kns  <- exp(lkns + etalkns) * (alb_gdL / 2.7)^cov_alb_kns

    # Unbound concentration (central / Vd; see Jun_2020_phenytoin).
    Cc <- central / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - vmax * Cc / (km + Cc)

    f(depot) <- exp(lfdepot)

    # Total concentration, Winter-Tozer (Eq. 1) in its linear-binding form.
    Ctot <- Cc + kns * Cc

    Cc   ~ prop(propSd)
    Ctot ~ prop(propSd_Ctot)
  })
}
