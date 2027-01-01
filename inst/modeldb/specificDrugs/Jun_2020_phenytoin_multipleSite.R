Jun_2020_phenytoin_multipleSite <- function() {
  description <- paste(
    "One-compartment population PK model for unbound phenytoin in hospitalised adults",
    "(Jun 2020), with first-order oral absorption (F and ka fixed) and Michaelis-Menten",
    "elimination of the unbound drug, combined with a NON-LINEAR MULTIPLE-SITE",
    "(two-site) saturable protein-binding model: total phenytoin",
    "Ctot = Cc + Bmax1 x Cc / (KD1 + Cc) + Bmax2 x Cc / (KD2 + Cc), with both KD fixed",
    "from an in-vitro study. No covariates (the covariate search failed to run). The",
    "worst-performing of the four binding models the paper compared; the preferred",
    "model is Jun_2020_phenytoin (linear binding)."
  )
  reference <- paste(
    "Jun H, Rong Y, Yih C, Ho J, Cheng W, Kiang TKL. Comparisons of Four",
    "Protein-Binding Models Characterizing the Pharmacokinetics of Unbound",
    "Phenytoin in Adult Patients Using Non-Linear Mixed-Effects Modeling. Drugs R D.",
    "2020;20(4):343-358. doi:10.1007/s40268-020-00323-2. Parameter values are the",
    "multiple-binding-site 'Base and final model' column of Table 4; the binding",
    "equation is Eq. 4.",
    sep = " "
  )
  vignette <- "Jun_2020_phenytoin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      notes = "Flagged as a potential covariate on Vd and Km in the initial screen, but the model failed to run with it included, so the final model is the base model (supplement Section 3.3)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Flagged as a potential covariate on Bmax and KD in the initial screen, but the model failed to run with it included (supplement Section 3.3). Cohort median 2.7 g/dL (Table 1)."
    ),
    INR = list(
      description = "International normalised ratio",
      units = "(ratio)",
      type = "continuous",
      notes = "Flagged as a potential covariate on Bmax in the initial screen, not retained (supplement Section 3.3). Cohort median 1.0, range 0.8-1.5 (Table 1)."
    ),
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine",
      units = "(binary)",
      type = "binary",
      notes = "Flagged as a potential covariate on Km in the initial screen, not retained (supplement Section 3.3)."
    )
  )

  paper_specific_parameters <- c("lbmax2")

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
    # Structural parameters -- Table 4, non-linear multiple-binding-site
    # model, 'Base and final model' column (footnote c: the final model is
    # the base model). Disposition on UNBOUND phenytoin.
    lfdepot <- fixed(log(0.859)); label("Oral bioavailability F (fraction)")                          # Table 4: F = 0.859 fix
    lka     <- fixed(log(0.225)); label("First-order oral absorption rate constant ka (1/h)")         # Table 4: ka = 0.225 fix (h^-1)
    lvc     <- log(1490);         label("Volume of distribution Vd referred to unbound phenytoin (L)") # Table 4: Vd = 1490 L (RSE 23.4%)
    lvmax   <- log(13.0);         label("Maximum elimination rate Vmax (mg/h)")                       # Table 4: Vmax = 13.0 mg/h (RSE 42.3%)
    lkm     <- log(0.603);        label("Michaelis-Menten constant Km, unbound concentration (mg/L)")  # Table 4: Km = 0.603 mg/L (RSE 113%)

    # Two binding sites. Table 4 prints the two Bmax values and the two KD
    # values as stacked pairs in one cell ('191 (20.5) / 61.5 (38.6)' and
    # '38.8 fix / 24.3 fix'); site 1 takes the first entry of each pair.
    # Both KD were fixed from Chen et al. (ref 30; Results, Base Model
    # Selection).
    lbmax  <- log(191);          label("Maximum binding capacity of binding site 1, Bmax1 (mg/L)")   # Table 4: Bmax = 191 (RSE 20.5%), first entry
    lkd    <- fixed(log(38.8));  label("Equilibrium dissociation constant of binding site 1, KD1 (mg/L)") # Table 4: KD = 38.8 fix, first entry; Results: fixed to 38.8 and 24.3 mg/L (ref 30)
    lbmax2 <- log(61.5);         label("Maximum binding capacity of binding site 2, Bmax2 (mg/L)")   # Table 4: Bmax = 61.5 (RSE 38.6%), second entry
    lkd_binding_site2   <- fixed(log(24.3));  label("Equilibrium dissociation constant of binding site 2, KD2 (mg/L)") # Table 4: KD = 24.3 fix, second entry

    # IIV -- Monolix omega is the SD of the log-normal random effect; squared.
    etalvc    ~ 0.383161  # Table 4: omega_Vd = 0.619 (RSE 19.2%); 0.619^2
    etalvmax  ~ 0.065025  # Table 4: omega_Vmax = 0.255 (RSE 45.9%); 0.255^2
    etalkm    ~ 0.822649  # Table 4: omega_Km = 0.907 (RSE 55.8%); 0.907^2
    etalbmax  ~ 0.032041  # Table 4: omega_Bmax = 0.179 (RSE 39.3%), first entry; 0.179^2
    etalbmax2 ~ 0.112896  # Table 4: omega_Bmax = 0.336 (RSE 210%), second entry; 0.336^2

    propSd      <- 0.163;  label("Proportional residual SD for unbound phenytoin, the Cc output (fraction)") # Table 4: b2 = 0.163 (RSE 61.6%)
    propSd_Ctot <- 0.0909; label("Proportional residual SD for total phenytoin (fraction)")                  # Table 4: b1 = 0.0909 (RSE 44.6%)
  })

  model({
    ka    <- exp(lka)
    vc    <- exp(lvc + etalvc)
    vmax  <- exp(lvmax + etalvmax)
    km    <- exp(lkm + etalkm)
    bmax  <- exp(lbmax + etalbmax)
    kd    <- exp(lkd)
    bmax2 <- exp(lbmax2 + etalbmax2)
    kd_binding_site2   <- exp(lkd_binding_site2)

    # Unbound concentration (central / Vd; see Jun_2020_phenytoin).
    Cc <- central / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - vmax * Cc / (km + Cc)

    f(depot) <- exp(lfdepot)

    # Total concentration, sum over two saturable sites (Eq. 4).
    Ctot <- Cc + bmax * Cc / (kd + Cc) + bmax2 * Cc / (kd_binding_site2 + Cc)

    Cc   ~ prop(propSd)
    Ctot ~ prop(propSd_Ctot)
  })
}
