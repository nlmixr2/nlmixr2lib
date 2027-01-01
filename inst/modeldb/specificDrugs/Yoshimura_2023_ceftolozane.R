Yoshimura_2023_ceftolozane <- function() {
  description <- paste(
    "Hypothetical two-compartment pharmacokinetic model with correction",
    "factors for ceftolozane (given as ceftolozane-tazobactam 1 g/0.5 g by",
    "1-h intravenous infusion) in plasma, peritoneal fluid, peritoneum and",
    "subcutaneous adipose tissue of nine Japanese adults undergoing elective",
    "lower gastrointestinal surgery (Yoshimura 2023). Plasma is the central",
    "compartment; the three abdominal sites are read from the single",
    "peripheral compartment, which they share because their elimination",
    "slopes were parallel. The authors fitted each patient separately by",
    "nonlinear least squares (MULTI) and published only the mean and SD of",
    "the nine individual estimates (Table 3); the packaged typical values",
    "are those means. The tissue read-outs follow the form that reproduces",
    "the paper's own simulated curves (Figure 3a), T>MIC curves (Figure 4)",
    "and site-specific breakpoints (Table 4): peritoneal fluid is the",
    "peripheral-compartment concentration and the peritoneum and adipose",
    "concentrations are that value scaled by CF_peritoneal_fluid / CF_site.",
    "Printed Eqs. 4-6 used with the Table 3 correction factors give tissue",
    "concentrations about 12 times plasma and reproduce none of those",
    "outputs. No between-subject variability or residual error was",
    "estimated, so none is carried.",
    sep = " "
  )
  reference <- paste(
    "Yoshimura K, Ohge H, Ikawa K, Uegami S, Watadani Y, Shigemoto N,",
    "Hirano T, Kitagawa H, Kaiki Y, Morikawa N, Takahashi S.",
    "Ceftolozane-Tazobactam Pharmacokinetics in the Abdominal Tissue of",
    "Patients Undergoing Lower Gastrointestinal Surgery: Dosing",
    "Considerations Based on Site-Specific Pharmacodynamic Target",
    "Attainment. Infect Dis Ther. 2023;12(1):193-207.",
    "doi:10.1007/s40121-022-00720-x.",
    sep = " "
  )
  vignette <- "Yoshimura_2023_ceftolozane_tazobactam"
  paper_specific_parameters <- c(
    "cf_peritoneal_fluid",
    "cf_peritoneum",
    "cf_adipose"
  )

  # Doses in mg; V1 in L; tissue concentrations in mg/kg are treated as mg/L
  # (Methods 'Noncompartmental Pharmacokinetic Analysis': specific gravity of
  # tissue taken as 1, kg = L).
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "ceftolozane",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ceftolozane",
      units = "mg",
      # Hypothetical compartment read out as peritoneal fluid, peritoneum
      # and subcutaneous adipose tissue (total concentrations, Eqs. 4-6).
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_mean = "51.7 +/- 17.2 years (mean +/- SD)",
    weight_mean = "57.8 +/- 3.4 kg (mean +/- SD)",
    bmi_mean = "21.1 +/- 3.4 kg/m^2 (mean +/- SD)",
    sex_female_pct = 33,
    race_ethnicity = c(Japanese = 100),
    disease_state = paste(
      "Adults undergoing elective lower gastrointestinal surgery (colectomy",
      "6, abdominoperineal resection 2, ileal resection 1) for inflammatory",
      "bowel disease (5; 4 Crohn's disease, 1 ulcerative-colitis-associated",
      "colorectal cancer), colorectal cancer (2) or other ileal disease (2);",
      "no established intra-abdominal infection"
    ),
    renal_function = paste(
      "Cockcroft-Gault creatinine clearance 93.8 +/- 27.2 mL/min; patients",
      "with CLcr < 50 mL/min were excluded"
    ),
    dose_range = paste(
      "Ceftolozane-tazobactam 1 g/0.5 g as a 1-h intravenous infusion",
      "started 1 h 20 min before surgery (after metronidazole 0.5 g over",
      "20 min); a second identical infusion 3 h after the end of the first",
      "for operations longer than 4 h (5 patients one dose, 4 two doses)"
    ),
    regions = "Japan (Hiroshima University Hospital)",
    notes = paste(
      "Table 1 baseline characteristics. Samples of plasma (54), peritoneal",
      "fluid (39), peritoneum (45) and subcutaneous adipose tissue (52) were",
      "taken at the end of infusion, 0.5 h later and hourly thereafter during",
      "surgery; total concentrations by HPLC-UV. The same patients provide",
      "the tazobactam model (Yoshimura_2023_tazobactam)."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 3, 'Pharmacokinetic parameters of ceftolozane and tazobactam in
    # the hypothetical two-compartment model (Fig. 1)', Ceftolozane column.
    # Each entry is the arithmetic mean (+/- SD) of nine individual MULTI fits
    # of Eqs. 1-6 (Methods 'Compartmental Pharmacokinetic Analysis'), not a
    # population estimate; held fixed as in the other two-stage MULTI models.
    # The Figure 3 caption repeats the same seven values.
    # ------------------------------------------------------------------------
    lk12 <- fixed(log(0.478))
    label("Central-to-peripheral transfer rate constant K12 (1/h)")
    # Table 3, row 'K12 (1/h)' = 0.478 +/- 0.102

    lk21 <- fixed(log(1.48))
    label("Peripheral-to-central transfer rate constant K21 (1/h)")
    # Table 3, row 'K21 (1/h)' = 1.48 +/- 0.51

    lkel <- fixed(log(0.508))
    label("Elimination rate constant from central K10 (1/h)")
    # Table 3, row 'K10 (1/h)' = 0.508 +/- 0.066

    lvc <- fixed(log(10.2))
    label("Central volume of distribution V1 (L)")
    # Table 3, row 'V1 (L)' = 10.2 +/- 2.7

    cf_peritoneal_fluid <- fixed(0.0865)
    label("Correction factor, peritoneal fluid (unitless)")
    # Table 3, row 'CFperitoneal fluid' = 0.0865 +/- 0.0615

    cf_peritoneum <- fixed(0.187)
    label("Correction factor, peritoneum (unitless)")
    # Table 3, row 'CFperitoneum' = 0.187 +/- 0.174

    cf_adipose <- fixed(0.366)
    label("Correction factor, subcutaneous adipose tissue (unitless)")
    # Table 3, row 'CFsubcutaneous adipose tissue' = 0.366 +/- 0.305

    # ------------------------------------------------------------------------
    # Residual error. MULTI nonlinear least squares per patient; no weighting
    # scheme or residual variance is reported, so each SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD, plasma; not reported (fraction)")
    propSd_Cperitoneum <- fixed(0)
    label("Proportional residual SD, peritoneal fluid; not reported (fraction)")
    propSd_Cperitoneal_tissue <- fixed(0)
    label("Proportional residual SD, peritoneum; not reported (fraction)")
    propSd_Cadipose <- fixed(0)
    label("Proportional residual SD, adipose tissue; not reported (fraction)")
  })

  model({
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    vc <- exp(lvc)
    # Methods: V2 = K12 x V1 / K21.
    vp <- k12 * vc / k21

    # Eqs. 1 and 2; the infusion rate Rin enters central as a rate dose.
    d/dt(central) <- -(k12 + kel) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Eq. 3: plasma.
    Cc <- central / vc

    # Abdominal sites. Printed Eq. 4 is A(2) / (V2 x CF); with the Table 3
    # factors it puts peritoneal fluid at ~15 times plasma in the terminal
    # phase, against ~1 observed (Table 2) and drawn (Figure 3a). The
    # authors' simulated curves (Figure 3a), T>MIC curves (Figure 4) and
    # breakpoints (Table 4) are reproduced instead by peritoneal fluid =
    # A(2) / V2 and each other site = that x CF_peritoneal_fluid / CF_site,
    # the as-run form encoded here. The site:fluid ratios keep the printed
    # Eqs. 4-6 relation (inverse to CF).
    Cperitoneum <- peripheral1 / vp
    Cperitoneal_tissue <- Cperitoneum * cf_peritoneal_fluid / cf_peritoneum
    Cadipose <- Cperitoneum * cf_peritoneal_fluid / cf_adipose

    Cc ~ prop(propSd)
    Cperitoneum ~ prop(propSd_Cperitoneum)
    Cperitoneal_tissue ~ prop(propSd_Cperitoneal_tissue)
    Cadipose ~ prop(propSd_Cadipose)
  })
}
