Lammers_2018_midazolam <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for intravenous midazolam,",
    "1-OH-midazolam, and 1-OH-midazolam-O-glucuronide in nine healthy adult",
    "male subjects comparing overnight fasting (control), 36-h short-term",
    "fasting, and a 3-day hypercaloric high-fat diet followed by an overnight",
    "fast (Lammers 2018). Midazolam follows three-compartment disposition",
    "with equalized peripheral volumes (V3 = V2); 1-OH-midazolam (1ohm) and",
    "1-OH-midazolam-O-glucuronide (hmg) each follow one-compartment apparent",
    "disposition in sequential molar-equivalent mass balance (umol). Short-term",
    "fasting (36 h) increased midazolam clearance by 12% and decreased apparent",
    "clearances of 1-OH-midazolam by 13% and 1-OH-midazolam-O-glucuronide by",
    "20%; the non-significant 3-day high-fat diet clearance multipliers were",
    "retained in the final model. Independent log-normal IIV on clearance of",
    "each analyte and log-scale additive residual error (lnorm)."
  )
  reference <- paste(
    "Lammers LA, Achterbergh R, Romijn JA, Mathot RAA.",
    "Nutritional Status Differentially Alters Cytochrome P450 3A4 (CYP3A4)",
    "and Uridine 5'-Diphospho-Glucuronosyltransferase (UGT) Mediated Drug",
    "Metabolism: Effect of Short-Term Fasting and High Fat Diet on Midazolam",
    "Metabolism. Eur J Drug Metab Pharmacokinet. 2018;43(6):751-767.",
    "doi:10.1007/s13318-018-0487-5.",
    sep = " "
  )
  vignette <- "Lammers_2018_midazolam"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "midazolam",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "midazolam",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "midazolam",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_1ohm = list(
      analyte = "1-OH-midazolam",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_hmg = list(
      analyte = "1-OH-midazolam-O-glucuronide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FASTED_36H = list(
      description = "36-hour short-term fasting intervention indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (overnight fast control, 10:00 PM preceding evening to 08:00 AM IV dose)",
      notes = paste(
        "1 = 36-h fast from 08:00 PM two evenings prior to 08:00 AM IV midazolam",
        "administration; 0 = overnight fast control or 3-day high-fat diet",
        "occasion. All occasions received a standardized fluid meal (Nutridrink",
        "Compact) at noon. Applied multiplicatively on CL of midazolam,",
        "1-OH-midazolam, and 1-OH-midazolam-O-glucuronide (Eq. 4, Table 2)."
      ),
      source_name = "36 h fasting"
    ),
    FED_HIGHFAT_3D = list(
      description = "3-day hypercaloric high-fat dietary regimen indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (habitual diet control followed by overnight fast, or 36-h fast occasion)",
      notes = paste(
        "1 = habitual diet supplemented with 500 mL cream (1715 kcal, 35% fat)",
        "after dinner for 3 days, followed by an overnight fast (from 10:00 PM)",
        "before 08:00 AM IV midazolam administration; 0 = habitual diet control",
        "or 36-h fast occasion. Distinct from FED_HIGHFAT (single high-fat test",
        "meal at oral dosing). Applied multiplicatively on CL of all three",
        "analytes and retained in the authors' final Table 2 model despite p > 0.05."
      ),
      source_name = "high fat diet"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "19-33 years",
    age_median = "24 years",
    height_range = "175-194 cm",
    height_median = "185 cm",
    weight_range = "68-103 kg",
    weight_median = "80 kg",
    sex_female_pct = 0,
    disease_state = "Healthy male volunteers with normal renal and hepatic function",
    dose_range = "0.015 mg/kg single IV bolus midazolam (~3.13-4.74 umol, median 3.68 umol at 80 kg; MW 325.8 g/mol) on 3 crossover occasions with 4-week washouts",
    regions = "The Netherlands (Academic Medical Center, University of Amsterdam)",
    cyp3a4_genotype = "7 of 9 subjects genotyped for 11 CYP3A4 SNPs; all 7 were *1A/*1A extensive metabolizers",
    notes = paste(
      "Baseline demographics and fasting/HFD biomarkers reported in Table 1",
      "(Lammers 2018). Open-label, randomized three-way crossover trial:",
      "overnight fast (control), 36-h fast, and 3-day hypercaloric high-fat",
      "diet followed by overnight fast. Plasma sampled pre-dose through 9 h",
      "post-dose; M3 method used for BLOQ observations in NONMEM 7.2."
    )
  )

  ini({
    # Structural PK parameters -- Midazolam (parent, 3-compartment; Table 2)
    lcl <- log(27.3)
    label("Midazolam systemic clearance (L/h)") # Table 2: Midazolam CL = 27.3 L/h (95% CI 24.4-29.2)
    lvc <- log(18.1)
    label("Midazolam central volume of distribution (L)") # Table 2: Midazolam V1 = 18.1 L (95% CI 15.0-21.2)
    lq <- log(68.5)
    label("Midazolam inter-compartmental clearance between central and peripheral1 (L/h)") # Table 2: Midazolam Q = 68.5 L/h (95% CI 26.4-110)
    lvp <- log(24.3)
    label("Midazolam peripheral volume of distribution; shared by peripheral1 and peripheral2 (L)") # Table 2: Midazolam V2 = V3 = 24.3 L (95% CI 20.4-28.2); equalized per Results
    lq2 <- log(9.55)
    label("Midazolam inter-compartmental clearance between central and peripheral2 (L/h)") # Table 2: Midazolam Q2 = 9.55 L/h (95% CI 3.30-15.8)

    # Structural PK parameters -- 1-OH-Midazolam (1-compartment; Table 2)
    lcl_1ohm <- log(112)
    label("1-OH-midazolam apparent clearance CL/fm (L/h)") # Table 2: 1-OH-MDZ CL = 112 L/h (95% CI 90.6-133)
    lvc_1ohm <- log(87.1)
    label("1-OH-midazolam apparent central volume of distribution V/fm (L)") # Table 2: 1-OH-MDZ V1 = 87.1 L (95% CI 69.9-104)

    # Structural PK parameters -- 1-OH-Midazolam-O-Glucuronide (1-compartment; Table 2)
    lcl_hmg <- log(38.9)
    label("1-OH-midazolam-O-glucuronide apparent clearance CL/(f_1ohm*f_hmg) (L/h)") # Table 2: 1-OH-MDZ-Glc CL = 38.9 L/h (95% CI 31.8-46.0)
    lvc_hmg <- log(5.60)
    label("1-OH-midazolam-O-glucuronide apparent central volume of distribution V/(f_1ohm*f_hmg) (L)") # Table 2: 1-OH-MDZ-Glc V1 = 5.60 L (95% CI 4.84-6.36)

    # Covariate effects -- 36-h short-term fasting (Eq. 4, Table 2)
    cov_fasted_36h_cl <- 1.12
    label("Multiplicative effect of 36-h fasting on midazolam CL (unitless)") # Table 2: Midazolam 'theta_Cl 36 h fasting' = 1.12 (95% CI 1.05-1.19, p < 0.01)
    cov_fasted_36h_cl_1ohm <- 0.87
    label("Multiplicative effect of 36-h fasting on 1-OH-midazolam apparent CL (unitless)") # Table 2: 1-OH-MDZ 'theta_Cl 36 h fasting' = 0.87 (95% CI 0.80-0.95, p < 0.01)
    cov_fasted_36h_cl_hmg <- 0.80
    label("Multiplicative effect of 36-h fasting on 1-OH-midazolam-O-glucuronide apparent CL (unitless)") # Table 2: 1-OH-MDZ-Glc 'theta_Cl 36 h fasting' = 0.80 (95% CI 0.68-0.93, p < 0.01)

    # Covariate effects -- 3-day hypercaloric high-fat diet (Eq. 4, Table 2; retained in final model despite p > 0.05)
    cov_fed_highfat_3d_cl <- 1.05
    label("Multiplicative effect of 3-day high-fat diet on midazolam CL (unitless)") # Table 2: Midazolam 'theta_Cl high fat diet' = 1.05 (95% CI 0.93-1.17, p > 0.05)
    cov_fed_highfat_3d_cl_1ohm <- 1.04
    label("Multiplicative effect of 3-day high-fat diet on 1-OH-midazolam apparent CL (unitless)") # Table 2: 1-OH-MDZ 'theta_Cl high fat diet' = 1.04 (95% CI 0.92-1.16, p > 0.05)
    cov_fed_highfat_3d_cl_hmg <- 0.97
    label("Multiplicative effect of 3-day high-fat diet on 1-OH-midazolam-O-glucuronide apparent CL (unitless)") # Table 2: 1-OH-MDZ-Glc 'theta_Cl high fat diet' = 0.97 (95% CI 0.85-1.10, p > 0.05)

    # Inter-individual variability -- independent log-normal IIV on CL (omega^2 = log(1 + CV^2); Table 2)
    etalcl ~ 0.021958 # Table 2: Midazolam IIV 'CL (%)' = 14.9% (95% CI 11.9-17.9%); log(1 + 0.149^2)
    etalcl_1ohm ~ 0.032587 # Table 2: 1-OH-MDZ IIV 'CL (%)' = 18.2% (95% CI 16.0-20.4%); log(1 + 0.182^2)
    etalcl_hmg ~ 0.053309 # Table 2: 1-OH-MDZ-Glc IIV 'CL (%)' = 23.4% (95% CI 20.6-26.2%); log(1 + 0.234^2)

    # Residual variability -- additive error on log-transformed concentrations (LTBS; Methods, Table 2)
    expSd <- 0.24
    label("Midazolam log-scale additive residual error SD (unitless)") # Table 2: Midazolam 'Additional error' = 0.24 (95% CI 0.21-0.27)
    expSd_1ohm <- 0.21
    label("1-OH-midazolam log-scale additive residual error SD (unitless)") # Table 2: 1-OH-MDZ 'Additional error' = 0.21 (95% CI 0.13-0.29)
    expSd_hmg <- 0.18
    label("1-OH-midazolam-O-glucuronide log-scale additive residual error SD (unitless)") # Table 2: 1-OH-MDZ-Glc 'Additional error' = 0.18 (95% CI 0.15-0.21)
  })

  model({
    # 1. Individual PK parameters (Eq. 4, Table 2)
    cl <- exp(lcl + etalcl) *
      cov_fasted_36h_cl^FASTED_36H *
      cov_fed_highfat_3d_cl^FED_HIGHFAT_3D
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- vp # Results: first and second peripheral volumes equalized (V3 = V2)

    cl_1ohm <- exp(lcl_1ohm + etalcl_1ohm) *
      cov_fasted_36h_cl_1ohm^FASTED_36H *
      cov_fed_highfat_3d_cl_1ohm^FED_HIGHFAT_3D
    vc_1ohm <- exp(lvc_1ohm)

    cl_hmg <- exp(lcl_hmg + etalcl_hmg) *
      cov_fasted_36h_cl_hmg^FASTED_36H *
      cov_fed_highfat_3d_cl_hmg^FED_HIGHFAT_3D
    vc_hmg <- exp(lvc_hmg)

    # 2. Micro-rate constants (Fig. 1)
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    k14 <- cl / vc
    k45 <- cl_1ohm / vc_1ohm
    k50 <- cl_hmg / vc_hmg

    # 3. ODE system (Fig. 1; molar equivalents in umol)
    d/dt(central) <- -k12 * central +
      k21 * peripheral1 -
      k13 * central +
      k31 * peripheral2 -
      k14 * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(central_1ohm) <- k14 * central - k45 * central_1ohm
    d/dt(central_hmg) <- k45 * central_1ohm - k50 * central_hmg

    # 4. Observations and log-scale additive residual error (Methods, Table 2)
    Cc <- central / vc
    Cc_1ohm <- central_1ohm / vc_1ohm
    Cc_hmg <- central_hmg / vc_hmg

    Cc ~ lnorm(expSd)
    Cc_1ohm ~ lnorm(expSd_1ohm)
    Cc_hmg ~ lnorm(expSd_hmg)
  })
}
