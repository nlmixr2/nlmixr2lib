Jun_2020_phenytoin <- function() {
  description <- paste(
    "One-compartment population PK model for unbound phenytoin in hospitalised adults",
    "(Jun 2020), with first-order oral absorption (F and ka fixed), Michaelis-Menten",
    "elimination of the unbound drug, and the LINEAR protein-binding model that the",
    "authors selected as best of the four binding models they compared: total",
    "phenytoin Ctot = Cc + Kb * Cc, where Cc is the unbound concentration and the",
    "binding proportionality constant Kb rises with serum albumin. Body weight",
    "(power) and total bilirubin (exponential) act on Vmax. The other three binding",
    "models of the paper are Jun_2020_phenytoin_winterTozer,",
    "Jun_2020_phenytoin_singleSite and Jun_2020_phenytoin_multipleSite."
  )
  reference <- paste(
    "Jun H, Rong Y, Yih C, Ho J, Cheng W, Kiang TKL. Comparisons of Four",
    "Protein-Binding Models Characterizing the Pharmacokinetics of Unbound",
    "Phenytoin in Adult Patients Using Non-Linear Mixed-Effects Modeling. Drugs R D.",
    "2020;20(4):343-358. doi:10.1007/s40268-020-00323-2. Parameter values are the",
    "linear-binding final-model column of Table 3; the covariate equations are",
    "Eqs. 5 and 6; the binding equation is Eq. 2; the structure is Figure 2.",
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
        "Eq. 5: log(Vmax_j) = 2.73 + 2.04 x log(weight_j / 70) - 0.0355 x bilirubin_j + eta_j,",
        "i.e. a power effect (WT / 70)^2.04 on Vmax. The 70 kg reference is the Table 1 cohort",
        "median (supplement Eq. S2: covariates normalised by the study median). Cohort",
        "mean 68.5 (SD 15.6), median 70, range 30-102 kg (Table 1)."
      ),
      source_name = "weight"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Eq. 5: untransformed, uncentred exponential effect exp(-0.0355 x TBILI) on Vmax",
        "(supplement Eq. S1 form). The Table 3 typical Vmax of 15.3 mg/h (exp(2.73)) is",
        "therefore the value at TBILI = 0; at the cohort median of 6 umol/L the typical",
        "Vmax is 15.3 x exp(-0.213) = 12.4 mg/h. Cohort mean 14.6 (SD 39.9), median 6,",
        "range 2-249 umol/L (Table 1)."
      ),
      source_name = "bilirubin"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Eq. 6: log(Kb_j) = 2.04 + 0.799 x log(albumin_j / 2.7) + eta_j with albumin in",
        "g/dL; the model converts the canonical g/L column inline (alb_gdL <- ALB * 0.1)",
        "so the 2.7 g/dL reference (the Table 1 median) is kept as printed. Cohort mean",
        "2.64 (SD 0.52), median 2.7, range 1.7-3.6 g/dL (Table 1)."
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
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained. Cohort median 36, range 13-693 IU/L (Table 1)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened but not retained. Cohort median 28, range 13-161 IU/L (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (also as CKD-EPI eGFR) but not retained; only 5.4% of patients had GFR < 30 mL/min/1.73 m^2. Cohort median 78, range 29-570 umol/L (Table 1)."
    ),
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 1 of 24 patients with records (Table 1)."
    ),
    CONMED_PB = list(
      description = "Concomitant phenobarbital",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 1 of 35 patients with records (Table 1)."
    ),
    CONMED_VPA = list(
      description = "Concomitant valproic acid",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 2 of 35 patients with records (Table 1)."
    ),
    CONMED_WARFARIN = list(
      description = "Concomitant warfarin",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained; 1 of 35 patients with records (Table 1)."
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
    disease_state = paste(
      "Hospitalised adults (> 18 years) on a stable phenytoin regimen for at least 5 days;",
      "43.2% in the general or neurosurgical intensive care unit. 94.6% had mild",
      "hypoalbuminaemia (albumin < 3.5 g/dL); 32.4% had ALT > 53 IU/L; one patient on",
      "haemodialysis."
    ),
    dose_range = paste(
      "378.5 +/- 148.3 mg/day (median 300, range 120-850) in one to three divided doses;",
      "16 intravenous, 21 oral (extended-release capsule or suspension). Samples drawn",
      "3-24 h post-dose (median 10.5 h)."
    ),
    regions = "Vancouver General Hospital, British Columbia, Canada (31 August 2014 to 31 August 2018).",
    notes = paste(
      "Table 1. Observed unbound phenytoin 1.4 +/- 0.7 mg/L (median 1.1, range 0.5-3.5);",
      "total 11.4 +/- 5.3 mg/L (median 9.8, range 5.3-23.5); unbound fraction",
      "12.4 +/- 3.1% (median 11.8, range 7.1-19.4). Free and total concentrations by",
      "immunoassay in the hospital clinical laboratory. Fitted by SAEM in",
      "MonolixSuite-2019R2."
    )
  )

  ini({
    # Structural parameters -- Table 3, linear-binding model, 'Final model'
    # column. Monolix log-normal parameters; the disposition is on UNBOUND
    # phenytoin (Figure 2: the dose enters the free-phenytoin box of volume
    # Vd, and Vmax / Km act on Cfree).
    lfdepot <- fixed(log(0.859)); label("Oral bioavailability F (fraction)")                          # Table 3: F = 0.859 fix (Results: fixed from the literature, refs 24 and 45)
    lka     <- fixed(log(0.225)); label("First-order oral absorption rate constant ka (1/h)")         # Table 3: ka = 0.225 fix (h^-1)
    lvc     <- log(1650);         label("Volume of distribution Vd referred to unbound phenytoin (L)") # Table 3: Vd = 1650 L (RSE 15.0%)
    lvmax   <- log(15.3);         label("Maximum elimination rate Vmax at 70 kg and bilirubin 0 (mg/h)") # Table 3: Vmax = 15.3 mg/h (RSE 33.3%); Eq. 5 intercept 2.73 = log(15.3)
    lkm     <- log(0.532);        label("Michaelis-Menten constant Km, unbound concentration (mg/L)")  # Table 3: Km = 0.532 mg/L (RSE 78.6%)
    lkns    <- log(7.66);         label("Binding proportionality constant Kb = Cbound/Cfree at albumin 2.7 g/dL (unitless)") # Table 3: Kb = 7.66 (RSE 4.82%); Eq. 6 intercept 2.04 = log(7.66)

    # Covariate effects (Eqs. 5 and 6; natural log)
    cov_wt_vmax    <- 2.04;    label("Power exponent of (WT/70) on Vmax (unitless)")                 # Table 3: beta_weight_Vmax = 2.04 (RSE 29.0%); Eq. 5
    cov_tbili_vmax <- -0.0355; label("Exponential coefficient of total bilirubin on Vmax (1/(umol/L))") # Table 3: beta_bilirubin_Vmax = -0.0355 (RSE 11.3%); Eq. 5
    cov_alb_kns    <- 0.799;   label("Power exponent of (albumin/2.7 g/dL) on Kb (unitless)")        # Table 3: beta_albumin_Kb = 0.799 (RSE 19.0%); Eq. 6

    # IIV -- Monolix reports omega as the SD of the log-normal random
    # effect; nlmixr2 takes the variance, so each omega is squared.
    etalvc   ~ 0.173889  # Table 3: omega_Vd = 0.417 (RSE 35.5%); 0.417^2
    etalvmax ~ 0.142129  # Table 3: omega_Vmax = 0.377 (RSE 64.3%); 0.377^2
    etalkm   ~ 0.970225  # Table 3: omega_Km = 0.985 (RSE 57.4%); 0.985^2
    etalkns  ~ 0.00450241 # Table 3: omega_Kb = 0.0671 (RSE 67.8%); 0.0671^2

    # Residual error -- proportional on each output (Table 3 footnote: b1
    # total, b2 free).
    propSd      <- 0.122; label("Proportional residual SD for unbound phenytoin, the Cc output (fraction)") # Table 3: b2 = 0.122 (RSE 42.4%)
    propSd_Ctot <- 0.147; label("Proportional residual SD for total phenytoin (fraction)")                  # Table 3: b1 = 0.147 (RSE 30.5%)
  })

  model({
    # Covariates. Albumin is supplied in g/L (canonical) and converted to the
    # g/dL the paper's coefficients were estimated on.
    alb_gdL <- ALB * 0.1

    # Individual parameters (Eqs. 5 and 6)
    ka   <- exp(lka)
    vc   <- exp(lvc + etalvc)
    vmax <- exp(lvmax + etalvmax) * (WT / 70)^cov_wt_vmax * exp(cov_tbili_vmax * TBILI)
    km   <- exp(lkm + etalkm)
    kns  <- exp(lkns + etalkns) * (alb_gdL / 2.7)^cov_alb_kns

    # Unbound concentration. `central` holds the administered amount, and Vd
    # relates it to the UNBOUND concentration, so central / vc is unbound;
    # by the library convention that quantity is `Cc` whatever the pool
    # holds, and the label records that it is unbound.
    Cc <- central / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - vmax * Cc / (km + Cc)

    f(depot) <- exp(lfdepot)

    # Total concentration from the linear binding model (Eq. 2):
    # Ctotal = Cfree + Kb * Cfree. Binding is an output transformation; no
    # mass moves into a bound pool.
    Ctot <- Cc + kns * Cc

    Cc   ~ prop(propSd)
    Ctot ~ prop(propSd_Ctot)
  })
}
