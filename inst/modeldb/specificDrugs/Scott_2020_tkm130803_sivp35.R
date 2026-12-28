Scott_2020_tkm130803_sivp35 <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for the siVP35-2 (siVP35) small interfering",
    "RNA (siRNA) component of TKM-130803 in Sierra Leonean adults with Ebola virus disease (Makona",
    "variant) receiving 0.3 mg/kg/day total TKM-130803 (0.15 mg/kg/day siLpol-2 + 0.15 mg/kg/day",
    "siVP35-2 in a 1:1 mixture by weight and molarity) as a daily 2-h intravenous infusion for up",
    "to 7 days (Scott 2020). Fitted non-parametrically in Pmetrics (R 3.1.0) in micro-constant",
    "form (Ke, Vc, Kcp, Kpc) with weight-normalised volume (mL/kg) and weight-normalised dosing",
    "(mg/kg), so central/vc * 1e6 yields plasma siVP35-2 concentration in ng/mL. Clearance and",
    "central volume are roughly 3.5-fold lower than for siLpol-2, producing greater multi-day",
    "accumulation. Separate independent models were fitted for the two siRNA components; see",
    "modellib('Scott_2020_tkm130803_silpol2') for the companion siLpol-2 model. Residual",
    "unexplained variability is carried as fixed(0) because the Pmetrics assay-error polynomial",
    "and weighting term were not published.",
    sep = " "
  )
  reference <- paste(
    "Scott JT, Sharma R, Meredith LW, Dunning J, Moore CE, Sahr F, Ward S, Goodfellow I, Horby P.",
    "Pharmacokinetics of TKM-130803 in Sierra Leonean patients with Ebola virus disease: plasma",
    "concentrations exceed target levels, with drug accumulation in the most severe patients.",
    "EBioMedicine. 2020;52:102601. doi:10.1016/j.ebiom.2019.102601. PMID: 31953031.",
    "PMCID: PMC7033524.",
    sep = " "
  )
  vignette <- "Scott_2020_tkm130803"

  # Every structural volume and clearance term in Supplementary Material Table 2
  # is reported per kg body weight (Vc in mL/kg, CL in mL/h/kg), and every clinical
  # and simulated regimen in the source is dosed in mg/kg/day (0.3 mg/kg/day total
  # TKM-130803 = 0.15 mg/kg/day siVP35-2; half-dose continuous infusion = 0.075
  # mg/kg/day siVP35-2). Doses and ODE states are therefore carried in mg/kg, so
  # (central / vc) * 1e6 yields plasma concentration directly in ng/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "siVP35-2",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "siVP35-2",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_enrolled = 14L,
    n_sampled = 8L,
    n_studies = 1L,
    age_range = "23-59 years (n = 7 modelled); 23-85 years (n = 8 sampled)",
    age_median = "40 years (n = 7 modelled); 42 years (n = 8 sampled)",
    weight_range = "41-63 kg",
    weight_median = "54 kg (n = 7 modelled); 53.65 kg (n = 8 sampled)",
    sex_female_pct = 28.6,
    race_ethnicity = "Not reported (Sierra Leonean Ebola Treatment Centre cohort)",
    disease_state = paste(
      "Laboratory-confirmed acute Ebola virus disease (EBOV-Zaire, Makona variant) in the",
      "RAPIDE-TKM single-arm Phase 2 clinical trial (PACTR201501000997429). Pre-treatment plasma",
      "viral loads ranged 8.04-9.49 log10 genomes/mL (median 8.79, IQR 8.42-9.36); 3 of 8",
      "sampled patients survived to day 14 and 5 died.",
      sep = " "
    ),
    dose_range = paste(
      "0.3 mg/kg/day total TKM-130803 (0.15 mg/kg/day siLpol-2 + 0.15 mg/kg/day siVP35-2 in a",
      "1:1 mixture by weight and molarity, encapsulated in lipid nanoparticle LNP1) given by",
      "intravenous infusion over 2 h once daily for up to 7 days.",
      sep = " "
    ),
    regions = "Sierra Leone (GOAL Ebola Treatment Unit, Port Loko)",
    notes = paste(
      "Individual patient demographics are printed in the panel subtitles of Scott 2020 Figure 5",
      "(no standalone baseline demographics table is published): Patient 1 (survived, M, 40 y, 61 kg),",
      "Patient 2 (deceased, M, 35 y, 41 kg), Patient 3 (survived, F, 23 y, 49 kg), Patient 4",
      "(deceased, M, 85 y, 53.3 kg; single post-dose PK sample), Patient 5 (survived, F, 38 y, 48 kg),",
      "Patient 6 (deceased, M, 59 y, 63 kg), Patient 7 (deceased, M, 44 y, 54 kg), and Patient 8",
      "(deceased, M, 59 y, 59 kg). Fourteen patients were enrolled; plasma drug concentrations were",
      "assayed in 8 patients (25.0% female), and 7 patients (28.6% female, excluding Patient 4)",
      "had sufficient post-dose samples for population PK modelling (Methods 'Trial design';",
      "Supplementary Material Figure 1 nevertheless plots individual fit panels for all 8 patients).",
      "Blood was collected pre- and post-dose on days 1, 3, 5 and 7; siVP35-2 was quantified in",
      "plasma by hybridization-fluorescence assay (calibration range 0.5-100 ng/mL, LLOQ 1 ng/mL,",
      "diluted as needed, QC within 20%; 1 ng siVP35-2 = 4.20e10 molecules).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural parameters -- Scott 2020 Supplementary Material Table 2,
    # 'siVP35' column. Pmetrics fitted the two-compartment model in primary
    # micro-constant form (Ke, Vc, kcp, kpc; Figure 2 and Supplementary Table 2,
    # where Monte Carlo 95% CIs are reported for Ke, Vc, kcp and kpc and not for
    # the derived clearance CL = Ke * Vc). Values are the nonparametric support-
    # point means (mean CL reported alongside is 3.39 mL/h/kg, SD 4.92).
    # ------------------------------------------------------------------------
    lkel <- log(0.21)
    label("First-order elimination rate constant from central compartment Ke (1/h)")
    # Supplementary Material Table 2, row 'Ke', column 'siVP35': mean = 0.21 /h (SD 0.29, 95% CI 0.017-0.684)

    lvc <- log(16.69)
    label("Central volume of distribution Vc (mL/kg)")
    # Supplementary Material Table 2, row 'Vc (mL/Kg)', column 'siVP35': mean = 16.69 mL/kg (SD 1.55, 95% CI 15.65-16.62); Results text misprints '16.69 mL/h'

    lk12 <- log(1.29)
    label("First-order transfer rate constant central to peripheral1 kcp (1/h)")
    # Supplementary Material Table 2, row 'kcp', column 'siVP35': mean = 1.29 /h (SD 0.42, 95% CI 0.82-1.90)

    lk21 <- log(0.39)
    label("First-order transfer rate constant peripheral1 to central kpc (1/h)")
    # Supplementary Material Table 2, row 'kpc', column 'siVP35': mean = 0.39 /h (SD 0.40, 95% CI 0.04-1.00)

    # ------------------------------------------------------------------------
    # Inter-individual variability. Pmetrics estimates a discrete joint
    # nonparametric distribution over support points; only marginal means and
    # SDs are published (no support-point table or off-diagonal covariances).
    # Each marginal is approximated here as an independent log-normal random
    # effect with variance omega^2 = log(1 + (SD / mean)^2), keeping the
    # published mean as the typical value exp(lparam).
    # ------------------------------------------------------------------------
    etalkel ~ 1.067132 # Supplementary Table 2, 'Ke' siVP35 SD 0.29 on mean 0.21 (CV 138.10%) -> log(1 + (0.29/0.21)^2)
    etalvc  ~ 0.008588 # Supplementary Table 2, 'Vc' siVP35 SD 1.55 on mean 16.69 (CV 9.29%) -> log(1 + (1.55/16.69)^2)
    etalk12 ~ 0.100753 # Supplementary Table 2, 'kcp' siVP35 SD 0.42 on mean 1.29 (CV 32.56%) -> log(1 + (0.42/1.29)^2)
    etalk21 ~ 0.718785 # Supplementary Table 2, 'kpc' siVP35 SD 0.40 on mean 0.39 (CV 102.56%) -> log(1 + (0.40/0.39)^2)

    # ------------------------------------------------------------------------
    # Residual unexplained variability. Neither the Pmetrics assay-error
    # polynomial (C0-C3) nor the selected lambda/gamma weighting term is
    # published in Scott 2020 or its supplement (Methods notes only that assay
    # QCs and standards were within 20%). Carried as fixed(0) rather than
    # invented; see vignette Assumptions and deviations.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; 0 -- not reported in the source (fraction)")
    # Methods 'Quantification of siRNA concentrations' / 'Pharmacokinetic model': assay-error polynomial not published
    addSd <- fixed(0)
    label("Additive residual SD; 0 -- not reported in the source (ng/mL)")
    # Methods 'Quantification of siRNA concentrations' / 'Pharmacokinetic model': assay-error polynomial not published
  })

  model({
    # 1. Individual parameters (weight-normalised vc in mL/kg; rate constants in 1/h)
    kel <- exp(lkel + etalkel)
    vc  <- exp(lvc  + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    cl  <- kel * vc

    # 2. Two-compartment ODE system -- Scott 2020 Equations (1a)-(1b) and Figure 2.
    #    Dosing is intravenous infusion into central (mg/kg of siVP35-2; half of
    #    total TKM-130803 dose).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # 3. Observation: central (mg/kg) / vc (mL/kg) = mg/mL; * 1e6 -> ng/mL.
    Cc <- (central / vc) * 1e6
    Cc ~ add(addSd) + prop(propSd)
  })
}
