CarcelesRodriguez_2026_cefquinome_goat <- function() {
  description <- paste(
    "Preclinical (goat, lactating Murciano-Granadina does). Two-compartment population PK",
    "model for unbound plasma cefquinome after a 2 mg/kg intravenous bolus, a 2 mg/kg",
    "conventional subcutaneous injection and a 6 mg/kg long-acting subcutaneous injection",
    "(poloxamer P407 gel with 2% carboxymethylcellulose), fitted jointly in Monolix.",
    "Subcutaneous absorption empties the depot with a Weibull hazard",
    "gam1 * ra * (ra * t)^(gam1 - 1); the long-acting formulation lowers the Weibull rate ra",
    "(no formulation effect on the shape was retained in goats). The ODEs follow the",
    "authors' published MLXTRAN code, in which the central amount is the total drug, the",
    "fitted (unbound) concentration is Cc = fu * central / vc with fu = 0.8560, and clearance",
    "and intercompartmental clearance act on the unbound concentration. Logit-normal IIV on",
    "subcutaneous bioavailability, log-normal IIV on ra, gam1, CL and V1 (none on Q or V2),",
    "inter-occasion variability (three crossover periods) on bioavailability, ra and gam1,",
    "and proportional residual error. Doses and volumes are per kg body weight. The sibling",
    "model CarcelesRodriguez_2026_cefquinome_sheep holds the separately fitted sheep model."
  )
  reference <- paste(
    "Carceles-Rodriguez CM, Fernandez-Varon E, Bernal Alcaraz C, Carceles C,",
    "Moron-Romero R, Diaz-Villamarin X, Munoz-Rascon P, Serrano-Rodriguez JM.",
    "Pharmacokinetic/Pharmacodynamic Modelling of Cefquinome in Lactating Sheep and",
    "Lactating Goats After Intravenous, Subcutaneous and Long-Acting Administrations.",
    "Veterinary Sciences. 2026;13(6):580. doi:10.3390/vetsci13060580"
  )
  vignette <- "CarcelesRodriguez_2026_cefquinome"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("central", "depot")

  covariateData <- list(
    FORM_CEFQUINOME_LA = list(
      description = "Long-acting subcutaneous cefquinome formulation indicator (1 = P407-CMC long-acting gel, 0 = conventional subcutaneous solution)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (conventional subcutaneous solution, Monolix category FORMULATION_G_A_B, which pooled the IV and conventional SC periods)",
      notes = "Carceles-Rodriguez 2026 Methods 2.4 Equation 6 and Table S2 'beta_ka_tFORMULATION_G_C': exponential effect on the Weibull rate ra (-1.93) for the long-acting formulation. Set it on the long-acting dose record and its observations; it has no effect on intravenous doses.",
      source_name = "FORMULATION (category C = SC-LA)"
    ),
    OCC = list(
      description = "Crossover period (occasion) index, 1-3",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Three-period Latin-square crossover (Methods 2.1), one formulation per period with a washout of at least 15 days. Selects the occasion-specific IOV etas on bioavailability, ra and gam1 (Table S2 'gamma_F', 'gamma_ka', 'gamma_gamma'); occasions 2 and 3 repeat occasion 1's variance. Records with OCC outside 1-3 receive no IOV.",
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as a continuous covariate (Methods 2.4) and not retained; doses and volumes are expressed per kg instead."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "cefquinome", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefquinome", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefquinome", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "goat (lactating Murciano-Granadina does)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "2.5-3.5 years",
    weight_range = "48.5 +/- 10.9 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "Clinically healthy lactating does",
    dose_range = "Single 2 mg/kg IV bolus, single 2 mg/kg conventional SC injection, and single 6 mg/kg long-acting SC injection (P407 25% + CMC 2% gel), each animal receiving all three",
    regions = "Spain (Caprine Farm of the University of Murcia)",
    design = "Three-period 3 x 3 Latin-square crossover with a washout of at least 15 days",
    sampling = "Plasma at 0, 0.083, 0.167, 0.25, 0.5, 0.75, 1, 1.5, 2, 4, 6, 8, 10, 12, 24, 32, 48 and 72 h; HPLC-UV, LOQ 0.05 ug/mL; concentrations corrected to unbound with fu = 0.8560 before modelling",
    notes = "Milk concentrations were below the LOQ and were not modelled."
  )

  ini({
    # Monolix final estimates, Table 1 ('Lactating goats') with the
    # standard deviations of the random effects from Table S2.
    logitfdepot <- log(0.46 / (1 - 0.46)); label("Logit of subcutaneous bioavailability (unitless)") # Table 1 F = 0.46; Table S2 F_pop = 0.46
    lrate_weibull <- log(0.53); label("Weibull absorption rate scaler ra, conventional SC (1/h)") # Table 1 ka = 0.53 1/h; Table S2 ka_pop = 0.53
    cov_form_la_rate_weibull <- -1.93; label("Long-acting formulation effect on log(ra) (unitless)") # Table 1 beta_ka = -1.93; Table S2 beta_ka_tFORMULATION_G_C = -1.93
    lshape_weibull <- log(1.05); label("Weibull absorption shape gam1, both SC formulations (unitless)") # Table 1 gamma = 1.05; Table S2 gamma_pop = 1.05
    lcl <- log(0.12); label("Clearance of unbound drug (L/h/kg)") # Table 1 Cl = 0.12 L/h/kg
    lvc <- log(0.12); label("Central volume V1, referenced to total concentration (L/kg)") # Table 1 V1 = 0.12 L/kg
    lq <- log(0.067); label("Intercompartmental clearance of unbound drug (L/h/kg)") # Table 1 Q = 0.067 L/h/kg
    lvp <- log(0.069); label("Peripheral volume V2 (L/kg)") # Table 1 V2 = 0.069 L/kg
    fu <- fixed(0.8560); label("Unbound fraction in plasma (fraction)") # Methods 2.4 and MLXTRAN code fu = 0.8560

    # IIV: Table S2 'Standard Deviation of the Random Effects' omega_*
    # (SD on the logit scale for F, log scale otherwise); variance = SD^2.
    # No IIV was estimated on Q or V2 (Table 1 and Table S2).
    etalogitfdepot ~ 0.0144 # Table S2 omega_F = 0.12
    etalrate_weibull ~ 0.008649 # Table S2 omega_ka = 0.093
    etalshape_weibull ~ 0.007225 # Table S2 omega_gamma = 0.085
    etalcl ~ 0.000169 # Table S2 omega_Cl = 0.013
    etalvc ~ 0.003969 # Table S2 omega_V1 = 0.063

    # IOV: Table S2 'gamma_*' SDs, one slot per crossover period; slots
    # 2 and 3 repeat slot 1's variance.
    etaiov_fdepot_1 ~ 0.0121 # Table S2 gamma_F = 0.11
    etaiov_fdepot_2 ~ fixed(0.0121)
    etaiov_fdepot_3 ~ fixed(0.0121)
    etaiov_rate_weibull_1 ~ 0.0064 # Table S2 gamma_ka = 0.08
    etaiov_rate_weibull_2 ~ fixed(0.0064)
    etaiov_rate_weibull_3 ~ fixed(0.0064)
    etaiov_shape_weibull_1 ~ 0.0036 # Table S2 gamma_gamma = 0.06
    etaiov_shape_weibull_2 ~ fixed(0.0036)
    etaiov_shape_weibull_3 ~ fixed(0.0036)

    propSd <- 0.10; label("Proportional residual error (fraction)") # Table 1 b = 0.10; Table S2 b = 0.1
  })
  model({
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)
    iov_fdepot <- occ1 * etaiov_fdepot_1 + occ2 * etaiov_fdepot_2 + occ3 * etaiov_fdepot_3
    iov_rate_weibull <- occ1 * etaiov_rate_weibull_1 + occ2 * etaiov_rate_weibull_2 + occ3 * etaiov_rate_weibull_3
    iov_shape_weibull <- occ1 * etaiov_shape_weibull_1 + occ2 * etaiov_shape_weibull_2 + occ3 * etaiov_shape_weibull_3

    # Monolix logit-normal bioavailability and Equation 6 covariate form
    logitf_ind <- logitfdepot + etalogitfdepot + iov_fdepot
    fdepot <- expit(logitf_ind)
    rate_weibull <- exp(lrate_weibull + etalrate_weibull + iov_rate_weibull + cov_form_la_rate_weibull * FORM_CEFQUINOME_LA)
    shape_weibull <- exp(lshape_weibull + etalshape_weibull + iov_shape_weibull)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Weibull hazard of the MLXTRAN code, ka * gamma * (ka * t)^(gamma - 1),
    # on time since the depot dose. tad(depot) is undefined for an animal
    # never dosed into depot (NaN > 0 is FALSE, so the hazard stays 0), and
    # the 1e-6 h floor keeps (ra * t)^(gam1 - 1) finite at t = 0 when an
    # individual gam1 falls below 1, which with a typical shape of 1.05 is
    # common in goats.
    hazard <- 0
    if (tad(depot) > 0) {
      hazard <- shape_weibull * rate_weibull * (rate_weibull * max(tad(depot), 1e-6))^(shape_weibull - 1)
    }

    # MLXTRAN code: C1 = fu * A1 / V1 is the unbound concentration and
    # Cl, Q act on it; A2 / V2 returns drug to the central compartment.
    d/dt(depot) <- -hazard * depot
    d/dt(central) <- hazard * depot - cl * fu * central / vc - q * fu * central / vc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * fu * central / vc - q * peripheral1 / vp
    f(depot) <- fdepot

    Ctot <- central / vc
    Cc <- fu * central / vc
    Cc ~ prop(propSd)
  })
}
