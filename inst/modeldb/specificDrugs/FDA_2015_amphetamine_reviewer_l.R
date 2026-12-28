FDA_2015_amphetamine_reviewer_l <- function() {
  description <- paste(
    "One-compartment population PK model with delayed first-order absorption",
    "(ka and tlag) and body-weight allometric scaling on CL/F and V/F (70 kg",
    "reference) for l-amphetamine after amphetamine extended-release oral",
    "suspension (Dyanavel XR) in healthy adults and children aged 6-12 years",
    "with ADHD, fitted independently by the FDA Office of Clinical",
    "Pharmacology pharmacometrics reviewer in Phoenix 6.4 (NDA 208147",
    "Appendix 3.1 Section 4.3, Table 4). Doses enter depot as l-amphetamine",
    "amount in ug (23.81% of total amphetamine base dose, Table 1); plasma",
    "l-amphetamine concentration is Cc = central / vc (ug/L) with additive",
    "residual error. Between-subject variability estimates were not printed in",
    "Table 4 and are encoded as fixed(0) to preserve the declared one-compartment",
    "population PK structure without fabricating unreported variances. Paired",
    "with FDA_2015_amphetamine_reviewer_d for d-amphetamine.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology (OCP). Clinical",
    "Pharmacology and Biopharmaceutics Review (Pediatric Clinical Pharmacology",
    "Review), NDA 208147 ORIG-1 (208147Orig1s000), Dyanavel XR (amphetamine",
    "extended-release oral suspension, 2.5 mg amphetamine base/mL; Tris Pharma,",
    "Inc.), review team K. A. Kumi, L. Zhang, K. Krudys, and H. Zhu; review",
    "signed 2015-09-21 (Reference ID 3822557), decision date 2015-10-19.",
    "Appendix 3.1 Pharmacometric Review, Section 4 'Reviewer's Analysis',",
    "Table 4 'l-amphetamine' column (PDF p. 41). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/208147%20amphetamine%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2015_amphetamine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte  = "l-amphetamine",
      units    = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "l-amphetamine",
      units    = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power-law allometric scaling on CL/F and V/F normalized to 70 kg: CL/F = tvCL * (WT / 70)^cov_wt_cl and V/F = tvV * (WT / 70)^cov_wt_vc (Appendix 3.1 Sections 3.2 and 4.2.3, PDF pp. 34 and 41).",
      source_name        = "wt"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 41L,
    n_studies      = 2L,
    n_observations = 1178L,
    age_range      = "6-54 years (children 6-12 years, n = 12; adults 18-54 years, n = 29)",
    age_median     = "adults 40 years (Study 2014-3401); children 10 years safety / 9 years PK (Study TRI102-PPK-200)",
    weight_range   = "children 19.5-71.7 kg (43.0-158.0 lb, Study TRI102-PPK-200); adult weights not tabulated in review",
    weight_median  = "children 30.2 kg safety / 29.9 kg l-amp PK (66.5 / 66.0 lb); adult median not tabulated",
    sex_female_pct = 48.8,
    race_ethnicity = paste(
      "Study 2014-3401 (Treatment A fasted, N = 30 treated / 29 PK): White 9",
      "(30.0%), Black 20 (66.7%), Other 1 (3.3%). Study TRI102-PPK-200 (N = 12",
      "safety): White 8 (66.7%), Black 1 (8.3%), Other 3 (25.0%); Hispanic/Latino",
      "3 (25.0%), Non-Hispanic/Latino 9 (75.0%).",
      sep = " "
    ),
    disease_state  = "Healthy adults (Study 2014-3401, n = 29) and children aged 6-12 years with ADHD (Study TRI102-PPK-200, n = 12)",
    dose_range     = paste(
      "Single fasted oral dose of amphetamine ER oral suspension: 4,476.190 ug",
      "l-amphetamine (from 18.8 mg total amphetamine base) in adults (Study",
      "2014-3401) and 2,380.952 ug l-amphetamine (from 10 mg total amphetamine",
      "base) in children (Study TRI102-PPK-200; Table 1, PDF p. 34).",
      sep = " "
    ),
    regions        = "United States (Study 2014-3401 conducted in St. Charles, MO)",
    notes          = paste(
      "FDA reviewer's independent Phoenix 6.4 analysis on the pooled fasted",
      "single-dose dataset PPK.xls from Study 2014-3401 (29 adults) and Study",
      "TRI102-PPK-200 (12 children), Table 3 (PDF p. 41). Total pooled dataset",
      "contained 1,178 d- and l-amphetamine concentration-time points combined;",
      "the l-amphetamine subset count alone is not printed separately in Section",
      "4. BSV estimates were not tabulated in Table 4.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Appendix 3.1 Table 4 'l-amphetamine' column (PDF p. 41)
    lvc   <- log(198.37); label("Apparent volume of distribution V/F at 70 kg (L)")       # Appendix 3.1 Table 4 (PDF p. 41): 'Mean Volume, L/70 kg' = 198.37 (95% CI 190.55, 206.17)
    lcl   <- log(11.05);  label("Apparent clearance CL/F at 70 kg (L/h)")                 # Appendix 3.1 Table 4 (PDF p. 41): 'Mean Clearance, L/hr/70 kg' = 11.05 (95% CI 10.26, 11.83)
    lka   <- log(0.598);  label("First-order absorption rate constant ka (1/h)")          # Appendix 3.1 Table 4 (PDF p. 41): 'Mean absorption rate constant, 1/hr' = 0.598 (95% CI 0.527, 0.668)
    ltlag <- log(0.620);  label("Absorption lag time tlag (h)")                           # Appendix 3.1 Table 4 (PDF p. 41): 'Mean absorption delay, hr' = 0.620 (95% CI 0.488, 0.751)

    # Allometric body-weight scaling exponents -- Appendix 3.1 Table 4 (PDF p. 41)
    cov_wt_vc <- 0.686; label("Allometric body-weight exponent on V/F (unitless)")          # Appendix 3.1 Table 4 (PDF p. 41): 'Allometric exponent for Volume (beta_V)' = 0.686 (95% CI 0.605, 0.766)
    cov_wt_cl <- 0.630; label("Allometric body-weight exponent on CL/F (unitless)")         # Appendix 3.1 Table 4 (PDF p. 41): 'Allometric exponent for Clearance (beta_CL)' = 0.630 (95% CI 0.510, 0.750)

    # Between-subject variability -- not printed in Appendix 3.1 Table 4 (PDF p. 41).
    # Encoded as fixed(0) so typical-value simulations match Figures 6-7 without
    # fabricating unreported variances; see vignette Assumptions and deviations.
    etalvc   ~ fixed(0)  # Appendix 3.1 Table 4 (PDF p. 41): BSV on V/F not printed in reviewer Table 4; held at 0
    etalcl   ~ fixed(0)  # Appendix 3.1 Table 4 (PDF p. 41): BSV on CL/F not printed in reviewer Table 4; held at 0
    etalka   ~ fixed(0)  # Appendix 3.1 Table 4 (PDF p. 41): BSV on ka not printed in reviewer Table 4; held at 0
    etaltlag ~ fixed(0)  # Appendix 3.1 Table 4 (PDF p. 41): BSV on tlag not printed in reviewer Table 4; held at 0

    # Additive residual error SD -- Appendix 3.1 Table 4 (PDF p. 41)
    addSd <- 0.763; label("Additive residual error SD for l-amphetamine (ug/L)")          # Appendix 3.1 Table 4 (PDF p. 41): 'Residual error, ug/L' = 0.763 (95% CI 0.673, 0.853)
  })

  model({
    # 1. Derived covariate scaling (70 kg reference)
    wt70 <- WT / 70

    # 2. Individual PK parameters
    vc   <- exp(lvc + etalvc) * wt70 ^ cov_wt_vc
    cl   <- exp(lcl + etalcl) * wt70 ^ cov_wt_cl
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment oral model with absorption lag time.
    # Dose records supply the l-amphetamine dose in ug (Table 1: 2,380.952 ug
    # for 10 mg total amphetamine base; 4,476.190 ug for 18.8 mg total base).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation and additive residual error (ug / L = ug/L = ng/mL)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
