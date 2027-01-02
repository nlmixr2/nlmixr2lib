CarcelesRodriguez_2026_cefquinome_sheep <- function() {
  description <- paste(
    "Preclinical (sheep, lactating Lacaune ewes). Two-compartment population PK model for",
    "unbound plasma cefquinome after a 2 mg/kg intravenous bolus, a 2 mg/kg conventional",
    "subcutaneous injection and a 6 mg/kg long-acting subcutaneous injection (poloxamer P407",
    "gel with 2% carboxymethylcellulose), fitted jointly in Monolix. Subcutaneous absorption",
    "empties the depot with a Weibull hazard gam1 * ra * (ra * t)^(gam1 - 1); the long-acting",
    "formulation lowers both the Weibull rate ra and the shape gam1. The ODEs follow the",
    "authors' published MLXTRAN code, in which the central amount is the total drug, the",
    "fitted (unbound) concentration is Cc = fu * central / vc with fu = 0.8435, and clearance",
    "and intercompartmental clearance act on the unbound concentration. Logit-normal IIV on",
    "subcutaneous bioavailability, log-normal IIV on ra, gam1, CL, V1, Q and V2, and",
    "inter-occasion variability (three crossover periods) on bioavailability, ra and gam1.",
    "Doses and volumes are per kg body weight. The sibling model",
    "CarcelesRodriguez_2026_cefquinome_goat holds the separately fitted goat model."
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
      notes = "Carceles-Rodriguez 2026 Methods 2.4 Equation 6 and Table S1 'beta_ka_tFORMULATION_G_C' / 'beta_gamma_tFORMULATION_G_C': exponential effects on the Weibull rate ra (-1.26) and shape gam1 (-0.28) for the long-acting formulation. Set it on the long-acting dose record and its observations; it has no effect on intravenous doses.",
      source_name = "FORMULATION (category C = SC-LA)"
    ),
    OCC = list(
      description = "Crossover period (occasion) index, 1-3",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Three-period Latin-square crossover (Methods 2.1), one formulation per period with a washout of at least 15 days. Selects the occasion-specific IOV etas on bioavailability, ra and gam1 (Table S1 'gamma_F', 'gamma_ka', 'gamma_gamma'); occasions 2 and 3 repeat occasion 1's variance. Records with OCC outside 1-3 receive no IOV.",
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
    species = "sheep (lactating Lacaune ewes)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "2.5-3.5 years",
    weight_range = "83.5 +/- 7.9 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "Clinically healthy lactating ewes",
    dose_range = "Single 2 mg/kg IV bolus, single 2 mg/kg conventional SC injection, and single 6 mg/kg long-acting SC injection (P407 25% + CMC 2% gel), each animal receiving all three",
    regions = "Spain (private farm, Albacete)",
    design = "Three-period 3 x 3 Latin-square crossover with a washout of at least 15 days",
    sampling = "Plasma at 0, 0.083, 0.167, 0.25, 0.5, 0.75, 1, 1.5, 2, 4, 6, 8, 10, 12, 24, 32, 48 and 72 h; HPLC-UV, LOQ 0.05 ug/mL; concentrations corrected to unbound with fu = 0.8435 before modelling",
    notes = "Milk concentrations (up to 3 ug/mL in a few samples 2-12 h after dosing) were too sparse to model."
  )

  ini({
    # Monolix final estimates, Table 1 ('Lactating sheep') with the
    # standard deviations of the random effects from Table S1.
    logitfdepot <- log(0.64 / (1 - 0.64)); label("Logit of subcutaneous bioavailability (unitless)") # Table 1 F = 0.64; Table S1 F_pop = 0.64
    lrate_weibull <- log(0.25); label("Weibull absorption rate scaler ra, conventional SC (1/h)") # Table 1 ka = 0.25 1/h; Table S1 ka_pop = 0.25
    cov_form_la_rate_weibull <- -1.26; label("Long-acting formulation effect on log(ra) (unitless)") # Table 1 beta_ka = -1.26; Table S1 beta_ka_tFORMULATION_G_C = -1.26
    lshape_weibull <- log(1.53); label("Weibull absorption shape gam1, conventional SC (unitless)") # Table 1 gamma = 1.53; Table S1 gamma_pop = 1.53
    cov_form_la_shape_weibull <- -0.28; label("Long-acting formulation effect on log(gam1) (unitless)") # Table 1 beta_gamma = -0.28 (Table S1 prints -0.29)
    lcl <- log(0.18); label("Clearance of unbound drug (L/h/kg)") # Table 1 Cl = 0.18 L/h/kg
    lvc <- log(0.16); label("Central volume V1, referenced to total concentration (L/kg)") # Table 1 V1 = 0.16 L/kg
    lq <- log(0.17); label("Intercompartmental clearance of unbound drug (L/h/kg)") # Table 1 Q = 0.17 L/h/kg
    lvp <- log(0.12); label("Peripheral volume V2 (L/kg)") # Table 1 V2 = 0.12 L/kg
    fu <- fixed(0.8435); label("Unbound fraction in plasma (fraction)") # Methods 2.4 and MLXTRAN code fu = 0.8435

    # IIV: Table S1 'Standard Deviation of the Random Effects' omega_*
    # (SD on the logit scale for F, log scale otherwise); variance = SD^2.
    etalogitfdepot ~ 0.2209 # Table S1 omega_F = 0.47
    etalrate_weibull ~ 0.0081 # Table S1 omega_ka = 0.09
    etalshape_weibull ~ 0.007056 # Table S1 omega_gamma = 0.084
    etalcl ~ 0.0289 # Table S1 omega_Cl = 0.17
    etalvc ~ 0.0144 # Table S1 omega_V1 = 0.12
    etalq ~ 0.2209 # Table S1 omega_Q2 = 0.47
    etalvp ~ 0.0625 # Table S1 omega_V2 = 0.25

    # IOV: Table S1 'gamma_*' SDs, one slot per crossover period; slots
    # 2 and 3 repeat slot 1's variance.
    etaiov_fdepot_1 ~ 0.0324 # Table S1 gamma_F = 0.18
    etaiov_fdepot_2 ~ fixed(0.0324)
    etaiov_fdepot_3 ~ fixed(0.0324)
    etaiov_rate_weibull_1 ~ 0.009025 # Table S1 gamma_ka = 0.095
    etaiov_rate_weibull_2 ~ fixed(0.009025)
    etaiov_rate_weibull_3 ~ fixed(0.009025)
    etaiov_shape_weibull_1 ~ 0.005329 # Table S1 gamma_gamma = 0.073
    etaiov_shape_weibull_2 ~ fixed(0.005329)
    etaiov_shape_weibull_3 ~ fixed(0.005329)

    addSd <- 0.037; label("Additive residual error (ug/mL)") # Table 1 a = 0.037; Table S1 a = 0.037
    propSd <- 0.047; label("Proportional residual error (fraction)") # Table 1 b = 0.047 (Table S1 prints 0.048)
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
    shape_weibull <- exp(lshape_weibull + etalshape_weibull + iov_shape_weibull + cov_form_la_shape_weibull * FORM_CEFQUINOME_LA)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # Weibull hazard of the MLXTRAN code, ka * gamma * (ka * t)^(gamma - 1),
    # on time since the depot dose. tad(depot) is undefined for an animal
    # never dosed into depot (NaN > 0 is FALSE, so the hazard stays 0), and
    # the 1e-6 h floor keeps (ra * t)^(gam1 - 1) finite at t = 0 when an
    # individual gam1 falls below 1.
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
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
