Dubbelboer_2025_amoxicillin_cat <- function() {
  description <- paste(
    "Veterinary (cat). Three-compartment population PK model for amoxicillin in",
    "six healthy neutered domestic cats after intravenous (10 mg/kg), oral",
    "(10 mg/kg tablet in the fed state), and slow-release subcutaneous",
    "(15 mg/kg) administration, fitted sequentially in Monolix. All disposition",
    "parameters are body-weight-normalised (L/kg, L/h/kg), so doses are supplied",
    "in mg/kg and Cc is in mg/L (numerically equal to ug/mL). Oral and",
    "subcutaneous routes enter via separate first-order absorption depots",
    "(depot_oral and depot_sc) with route-specific lag times and logit-normal",
    "bioavailabilities. Male sex reduces the oral absorption rate constant",
    "by exp(-1.7), producing oral flip-flop kinetics in the two male cats;",
    "slow-release subcutaneous administration produces flip-flop kinetics in",
    "all cats. Residual error is proportional (11%)."
  )
  reference <- paste(
    "Dubbelboer IR, Olsen L, Pelander L, Lacroix MZ, Claustre L, Roques B,",
    "Ekstrand C. Pharmacokinetics of Amoxicillin in the Cat.",
    "J Vet Pharmacol Ther. 2025;48(5):380-388.",
    "doi:10.1111/jvp.70003.",
    sep = " "
  )
  vignette <- "Dubbelboer_2025_amoxicillin_cat"

  # Disposition parameters are body-weight-normalised (L/kg and L/h/kg), so
  # doses are given in mg/kg and compartment amounts are carried in mg/kg.
  # central / vc gives mg/L, which is numerically equal to the ug/mL reported
  # in the bioanalytical method, Figures 1-4, and Table 3 (Table 1 reports
  # mg/L and mg*h/L).
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  dosing <- c("central", "depot_oral", "depot_sc")

  compartmentData <- list(
    depot_oral = list(
      analyte = "amoxicillin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_sc = list(
      analyte = "amoxicillin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "amoxicillin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "amoxicillin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "amoxicillin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) in this paper - see notes",
      notes = paste(
        "The canonical SEXF orientation is kept (1 = female, 0 = male), while",
        "Dubbelboer 2025 reports the covariate effect for MALES relative to a",
        "FEMALE reference (Table 2: kapo = 0.6 1/h; Kapo_covariate sex 'male'",
        "= -1.7, RSE 22.3%). The coefficient is applied as",
        "exp(cov_sexf_ka_oral * (1 - SEXF)) so the verbatim values (0.6 1/h for",
        "females, 0.6 * exp(-1.7) = 0.110 1/h for males) are preserved without",
        "a sign flip, following Bajaj_2017_nivolumab.R and",
        "Wada_2023_sparsentan.R. Four female and two male neutered cats were",
        "studied (Methods 'Animals'; Figure 1 legend). The authors note in the",
        "Discussion that the male cats also received 1.25 tablets (vs 1 tablet",
        "for females) and that sex may be a proxy for gastric emptying or",
        "dissolution variability in the fed state."
      ),
      source_name = "sex"
    )
  )

  # Methods 'Pharmacokinetic Analysis': both sex (categorical) and bodyweight
  # (continuous) were screened one by one on every model parameter; only sex
  # on oral ka met the inclusion criteria (decrease in IIV and OFV, Pearson
  # p < 0.05, Wald p < 0.05). Disposition parameters are already per kg WT.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on all model parameters (Methods 'Pharmacokinetic Analysis');",
        "not retained in the final model. Disposition parameters in Table 2 are",
        "already normalised per kg body weight. Cohort median 4.30 kg (range",
        "3.96-5.70 kg, Methods 'Animals')."
      ),
      source_name = "bodyweight"
    )
  )

  population <- list(
    species = "cat (domestic, neutered; Felis catus)",
    n_subjects = 6L,
    n_studies = 1L,
    n_administrations = 17L,
    age_range = "2 years (all cats)",
    weight_range = "3.96-5.70 kg",
    weight_median = "4.30 kg",
    sex_female_pct = 66.7,
    disease_state = "healthy adult neutered domestic cats",
    dose_range = paste(
      "Single-group sequential design (PO -> 2 wk washout -> SC -> 4 wk",
      "washout -> IV): PO 10 mg/kg amoxicillin base (50 mg amoxicillin",
      "trihydrate tablets, Amoxibactin, fed state; 1 tablet for 4 females,",
      "1.25 tablets for 2 males); SC 15 mg/kg amoxicillin base (17.2 mg/kg",
      "amoxicillin trihydrate slow-release suspension, Trymox LA 150 mg/mL);",
      "IV 10 mg/kg amoxicillin base (actual 9.48-10.27 mg/kg sodium",
      "amoxicillin diluted to 50 mg/mL, Amoxicilline Panpharma)."
    ),
    regions = "France (National Veterinary School of Toulouse)",
    notes = paste(
      "Demographics from Methods 'Animals' and 'Experimental Protocol': six",
      "neutered university-owned domestic cats (2 males, 4 females), all 2",
      "years old. IV data from Cat 6 were excluded owing to perivascular",
      "injection (5 IV, 6 PO, and 6 SC profiles analysed; 17 administrations).",
      "Sampling: IV pre-dose and 5, 10, 40 min, 1.5, 3, 5, 7, 9, 11 h; PO",
      "pre-dose and 15, 30 min, 1, 2, 3, 5.5, 7, 9, 12, 24 h; SC pre-dose",
      "and 15, 30 min, 1, 2, 3, 5.5, 7, 10, 24, 34, 48 h. LC-MS/MS assay",
      "LLOQ = 0.01 ug/mL; BLQ samples were left-censored in Monolix. Plasma",
      "protein binding by rapid equilibrium dialysis was low: median 10.5%",
      "(range 0%-24%; Table 3)."
    )
  )

  ini({
    # --- Three-compartment systemic disposition, per kg body weight ----------
    # Estimated on IV data in stage 1 of Monolix sequential fitting, then held
    # constant while fitting PO and SC absorption parameters (Methods
    # 'Pharmacokinetic Analysis'; Table 2). Note: the Abstract prints V2 as
    # 0.009 L/kg and V3 as 0.002 L/kg, a 10-fold decimal error relative to
    # Table 2 (0.092 and 0.021 L/kg); Table 2 reproduces Figure 1, Figure 4,
    # and the Table 1 IV NCA half-life (1.4 h) and Vd (0.36 L/kg).
    lvc <- log(0.12)
    label("Central compartment volume of distribution V1 (L/kg)") # Table 2 V1 = 0.12 L/kg (RSE 12.7%)
    lvp <- log(0.092)
    label("Highly perfused peripheral compartment volume V2 (L/kg)") # Table 2 V2 = 0.092 L/kg (RSE 0.0003%)
    lvp2 <- log(0.021)
    label("Poorly perfused peripheral compartment volume V3 (L/kg)") # Table 2 V3 = 0.021 L/kg (RSE 0.0002%)
    lcl <- log(0.18)
    label("Total body clearance Cl (L/h/kg)") # Table 2 Cl = 0.18 L/kg*h (RSE 4.97%)
    lq <- log(0.39)
    label("Intercompartmental clearance between V1 and V2, Q1 (L/h/kg)") # Table 2 Q1 = 0.39 L/kg*h (RSE 15.8%)
    lq2 <- log(0.009)
    label("Intercompartmental clearance between V1 and V3, Q2 (L/h/kg)") # Table 2 Q2 = 0.009 L/kg*h (RSE 7.47%)

    # --- Oral (PO) absorption parameters (Table 2) ---------------------------
    ltlag_oral <- log(0.25)
    label("Oral absorption lag time Tlagpo (h)") # Table 2 Tlagpo = 0.25 h (RSE 3.9%)
    lka_oral <- log(0.6)
    label("Oral absorption rate constant in female cats kapo (1/h)") # Table 2 kapo = 0.6 1/h (RSE 20.5%), female reference
    cov_sexf_ka_oral <- -1.7
    label("Log-scale effect of male sex on oral absorption rate constant, female reference (unitless)") # Table 2 Kapo_covariate sex 'male' = -1.7 (RSE 22.3%)
    logitfdepot_oral <- log(0.33 / (1 - 0.33))
    label("Logit of oral bioavailability Foral (fraction)") # Table 2 Foral = 33% (RSE 8.2%); Methods: F assumed logitnormally distributed

    # --- Subcutaneous (SC) slow-release absorption parameters (Table 2) ------
    ltlag_sc <- log(0.06)
    label("Subcutaneous absorption lag time Tlagsc (h)") # Table 2 Tlagsc = 0.06 h (RSE 81.4%)
    lka_sc <- log(0.31)
    label("Subcutaneous absorption rate constant Kasc (1/h)") # Table 2 Kasc = 0.31 1/h (RSE 2.8%)
    logitfdepot_sc <- log(0.69 / (1 - 0.69))
    label("Logit of subcutaneous bioavailability Fsc (fraction)") # Table 2 Fsc = 69% (RSE 8.5%); Methods: F assumed logitnormally distributed

    # --- Inter-individual variability (Table 2) ------------------------------
    # Methods Eq. (2) converts Monolix omega (SD) to CV% via
    # CV% = sqrt(exp(omega^2) - 1) * 100, so omega^2 = log(1 + (CV%/100)^2).
    # Random effects were excluded for Q1 and Q2 (Methods). V2 and V3 carried
    # random effects with >30% shrinkage (Results) and tiny estimated CVs.
    etalvc ~ 0.0175605 # Table 2 V1 IIV = 13.31%; log(1 + 0.1331^2)
    etalvp ~ 1e-12 # Table 2 V2 IIV = 0.0001%; log(1 + 1e-6^2)
    etalvp2 ~ 1.6e-13 # Table 2 V3 IIV = 0.00004%; log(1 + 4e-7^2)
    etalcl ~ 0.0064274 # Table 2 Cl IIV = 8.03%; log(1 + 0.0803^2)
    etaltlag_oral ~ 0.779045 # Table 2 Tlagpo IIV = 108.6%; log(1 + 1.086^2)
    etaltlag_sc ~ 0.756108 # Table 2 Tlagsc IIV = 106.3%; log(1 + 1.063^2)
    etalka_oral ~ 0.154676 # Table 2 kapo IIV = 40.9%; log(1 + 0.409^2)
    etalka_sc ~ 0.0032437 # Table 2 Kasc IIV = 5.7%; log(1 + 0.057^2)
    etalogitfdepot_oral ~ 0.0162512 # Table 2 Foral IIV = 12.8%; log(1 + 0.128^2)
    etalogitfdepot_sc ~ 0.00052886 # Table 2 Fsc IIV = 2.3%; log(1 + 0.023^2)

    # --- Residual error (Methods & Table 2) ----------------------------------
    propSd <- 0.11
    label("Proportional residual error SD (fraction)") # Table 2 Residual error parameter = 0.11 (RSE 12.2%); Methods: multiplicative (proportional)
  })

  model({
    # 1. Individual disposition parameters (Eq. 1: log-normal; no IIV on Q1/Q2)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    vp2 <- exp(lvp2 + etalvp2)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)
    q2 <- exp(lq2)

    # 2. Individual oral and subcutaneous absorption parameters
    # Male sex (SEXF == 0) lowers oral ka by exp(-1.7) relative to females.
    tlag_oral <- exp(ltlag_oral + etaltlag_oral)
    ka_oral <- exp(lka_oral + cov_sexf_ka_oral * (1 - SEXF) + etalka_oral)
    fdepot_oral <- expit(logitfdepot_oral + etalogitfdepot_oral)

    tlag_sc <- exp(ltlag_sc + etaltlag_sc)
    ka_sc <- exp(lka_sc + etalka_sc)
    fdepot_sc <- expit(logitfdepot_sc + etalogitfdepot_sc)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment ODE system with oral and subcutaneous depots
    d/dt(depot_oral) <- -ka_oral * depot_oral
    d/dt(depot_sc) <- -ka_sc * depot_sc
    d/dt(central) <- ka_oral * depot_oral + ka_sc * depot_sc -
      kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 5. Bioavailability and absorption lag time for extravascular depots
    f(depot_oral) <- fdepot_oral
    alag(depot_oral) <- tlag_oral
    f(depot_sc) <- fdepot_sc
    alag(depot_sc) <- tlag_sc

    # 6. Observation (mg/L == ug/mL) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
