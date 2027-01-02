Yoshimura_2023_tazobactam <- function() {
  description <- paste(
    "Hypothetical two-compartment pharmacokinetic model with correction",
    "factors for tazobactam (given as ceftolozane-tazobactam 1 g/0.5 g by",
    "1-h intravenous infusion) in plasma, peritoneal fluid, peritoneum and",
    "subcutaneous adipose tissue of nine Japanese adults undergoing elective",
    "lower gastrointestinal surgery (Yoshimura 2023). Plasma is the central",
    "compartment; the three abdominal sites are read from the single",
    "peripheral compartment, which they share because their elimination",
    "slopes were parallel. The authors fitted each patient separately by",
    "nonlinear least squares (MULTI) and published only the mean and SD of",
    "the nine individual estimates (Table 3); the packaged typical values",
    "are those means. The tissue read-outs follow the as-run form",
    "established on the ceftolozane arm (Figures 3a and 4, Table 4) and",
    "matching the tazobactam peritoneal-fluid and adipose curves of Figure",
    "3b: peritoneal fluid is the peripheral-compartment concentration and",
    "the peritoneum and adipose concentrations are that value scaled by",
    "CF_peritoneal_fluid / CF_site. Printed Eqs. 4-6 used with the Table 3",
    "correction factors give tissue concentrations about 12 times plasma.",
    "The Figure 3b peritoneum curve lies about 25% above what the printed",
    "CFperitoneum 0.194 gives. No between-subject variability or residual",
    "error was estimated, so none is carried.",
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
      analyte = "tazobactam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tazobactam",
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
      "the ceftolozane model (Yoshimura_2023_ceftolozane)."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 3, 'Pharmacokinetic parameters of ceftolozane and tazobactam in
    # the hypothetical two-compartment model (Fig. 1)', Tazobactam column.
    # Each entry is the arithmetic mean (+/- SD) of nine individual MULTI fits
    # of Eqs. 1-6 (Methods 'Compartmental Pharmacokinetic Analysis'), not a
    # population estimate; held fixed as in the other two-stage MULTI models.
    # The Figure 3 caption repeats the same seven values.
    # ------------------------------------------------------------------------
    lk12 <- fixed(log(3.29))
    label("Central-to-peripheral transfer rate constant K12 (1/h)")
    # Table 3, row 'K12 (1/h)' = 3.29 +/- 0.88

    lk21 <- fixed(log(2.86))
    label("Peripheral-to-central transfer rate constant K21 (1/h)")
    # Table 3, row 'K21 (1/h)' = 2.86 +/- 1.08

    lkel <- fixed(log(1.56))
    label("Elimination rate constant from central K10 (1/h)")
    # Table 3, row 'K10 (1/h)' = 1.56 +/- 0.23

    lvc <- fixed(log(8.05))
    label("Central volume of distribution V1 (L)")
    # Table 3, row 'V1 (L)' = 8.05 +/- 2.31

    cf_peritoneal_fluid <- fixed(0.107)
    label("Correction factor, peritoneal fluid (unitless)")
    # Table 3, row 'CFperitoneal fluid' = 0.107 +/- 0.079

    cf_peritoneum <- fixed(0.194)
    label("Correction factor, peritoneum (unitless)")
    # Table 3, row 'CFperitoneum' = 0.194 +/- 0.181

    cf_adipose <- fixed(0.398)
    label("Correction factor, subcutaneous adipose tissue (unitless)")
    # Table 3, row 'CFsubcutaneous adipose tissue' = 0.398 +/- 0.326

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
    # factors it puts peritoneal fluid at ~12 times plasma in the terminal
    # phase, against ~1 observed (Table 2) and drawn (Figure 3b). The
    # Figure 3b peritoneal-fluid and adipose curves are reproduced instead
    # by peritoneal fluid = A(2) / V2 and each other site = that x
    # CF_peritoneal_fluid / CF_site, the as-run form that also reproduces
    # the ceftolozane Figures 3a and 4 and Table 4. The site:fluid ratios
    # keep the printed Eqs. 4-6 relation (inverse to CF). The drawn
    # peritoneum curve is ~0.69 x peritoneal fluid, not the 0.107 / 0.194
    # = 0.55 the printed factors give; the printed value is kept.
    Cperitoneum <- peripheral1 / vp
    Cperitoneal_tissue <- Cperitoneum * cf_peritoneal_fluid / cf_peritoneum
    Cadipose <- Cperitoneum * cf_peritoneal_fluid / cf_adipose

    Cc ~ prop(propSd)
    Cperitoneum ~ prop(propSd_Cperitoneum)
    Cperitoneal_tissue ~ prop(propSd_Cperitoneal_tissue)
    Cadipose ~ prop(propSd_Cadipose)
  })
}
