FDA_2015_amphetamine_sponsor <- function() {
  description <- paste(
    "One-compartment population PK model with delayed first-order absorption",
    "(ka and tlag) and body-weight allometric scaling on CL/F and V/F (70 kg",
    "reference) for amphetamine extended-release oral suspension (Dyanavel XR)",
    "in healthy adults and children aged 6-12 years with ADHD, fitted by the",
    "sponsor (Tris Pharma) in Phoenix 6.4 and reported in the FDA Office of",
    "Clinical Pharmacology Pharmacometric Review of NDA 208147 (Table 2).",
    "Doses enter depot as d-amphetamine amount in ug (76.19% of total",
    "amphetamine base dose, reflecting the 3.2:1 d-:l-amphetamine ratio in",
    "Table 1); d-amphetamine plasma concentration is Cc = central / vc",
    "(ug/L) and l-amphetamine plasma concentration is modeled algebraically",
    "as Cc_l = Cc / 3.2 with separate additive residual errors and",
    "independent log-normal BSV on V/F, CL/F, ka, and tlag. The FDA reviewer",
    "critiqued the fixed 3.2:1 ratio assumption and fitted separate",
    "enantiomer models (FDA_2015_amphetamine_reviewer_d and",
    "FDA_2015_amphetamine_reviewer_l).",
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
    "Appendix 3.1 Pharmacometric Review, Section 3 'Results of Sponsor's",
    "Analysis', Tables 1-2 (PDF pp. 34-35), citing sponsor's",
    "population-pk-report.pdf Tables 1 and 3. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/208147%20amphetamine%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2015_amphetamine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte  = "d-amphetamine",
      units    = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "d-amphetamine",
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
      notes              = "Power-law allometric scaling on CL/F and V/F normalized to 70 kg: CL/F = tvCL * (WT / 70)^cov_wt_cl and V/F = tvV * (WT / 70)^cov_wt_vc (Appendix 3.1 Section 3.2, PDF p. 34).",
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
    weight_median  = "children 30.2 kg safety / 28.6 kg d-amp PK / 29.9 kg l-amp PK; adult median not tabulated",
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
      "Single fasted oral dose of amphetamine ER oral suspension (3.2:1",
      "d-:l-amphetamine ratio): 18.8 mg total amphetamine base (14,323.810 ug",
      "d-amphetamine + 4,476.190 ug l-amphetamine) in adults (Study 2014-3401)",
      "and 10 mg total amphetamine base (7,619.048 ug d-amphetamine + 2,380.952",
      "ug l-amphetamine) in children (Study TRI102-PPK-200).",
      sep = " "
    ),
    regions        = "United States (Study 2014-3401 conducted in St. Charles, MO)",
    notes          = paste(
      "Pooled fasted single-dose data from Study 2014-3401 (29 adults, samples",
      "pre-dose and 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 24, 36, 48, 60 h)",
      "and Study TRI102-PPK-200 (12 children, samples pre-dose and 1, 3, 4, 6, 8,",
      "10, 12, 26-30 h); 1,178 total d- and l-amphetamine plasma concentration",
      "observations (Appendix 3.1 Section 3.1, PDF pp. 33-34). Demographics from",
      "Individual Studies Review Study Population table (Study 2014-3401, PDF",
      "p. 48) and Summary of Demographic Data table (Study TRI102-PPK-200, PDF",
      "pp. 55-56). Fitted in Phoenix 6.4 by sponsor (Tris Pharma).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Appendix 3.1 Table 2 (PDF p. 35; sponsor's
    # population-pk-report.pdf Table 3). Reference weight: 70 kg.
    lvc   <- log(196.70); label("Apparent volume of distribution V/F at 70 kg (L)")       # Appendix 3.1 Table 2 (PDF p. 35): 'Mean Volume, L/70 kg' = 196.70 (95% CI 188.95, 204.45)
    lcl   <- log(12.29);  label("Apparent clearance CL/F at 70 kg (L/h)")                 # Appendix 3.1 Table 2 (PDF p. 35): 'Mean Clearance, L/hr/70 kg' = 12.29 (95% CI 11.46, 13.13)
    lka   <- log(0.597);  label("First-order absorption rate constant ka (1/h)")          # Appendix 3.1 Table 2 (PDF p. 35): 'Mean absorption rate constant, 1/hr' = 0.597 (95% CI 0.526, 0.669)
    ltlag <- log(0.604);  label("Absorption lag time tlag (h)")                           # Appendix 3.1 Table 2 (PDF p. 35): 'Mean absorption delay, hr' = 0.604 (95% CI 0.469, 0.739)

    # Allometric body-weight scaling exponents -- Appendix 3.1 Table 2 (PDF p. 35)
    cov_wt_vc <- 0.674; label("Allometric body-weight exponent on V/F (unitless)")          # Appendix 3.1 Table 2 (PDF p. 35): 'Allometric exponent for Volume (beta_V)' = 0.674 (95% CI 0.592, 0.756)
    cov_wt_cl <- 0.646; label("Allometric body-weight exponent on CL/F (unitless)")         # Appendix 3.1 Table 2 (PDF p. 35): 'Allometric exponent for Clearance (beta_CL)' = 0.646 (95% CI 0.530, 0.762)

    # Between-subject variability -- Appendix 3.1 Table 2 (PDF p. 35).
    # Converted from CV% to log-normal variance via omega^2 = log(1 + CV^2).
    etalvc   ~ log(1 + 0.112^2)  # Appendix 3.1 Table 2 (PDF p. 35): 'BSV Volume' = 11.2% (%RSE 23.5%); omega^2 = 0.012466
    etalcl   ~ log(1 + 0.189^2)  # Appendix 3.1 Table 2 (PDF p. 35): 'BSV Clearance' = 18.9% (%RSE 21.3%); omega^2 = 0.035098
    etalka   ~ log(1 + 0.348^2)  # Appendix 3.1 Table 2 (PDF p. 35): 'BSV absorption rate constant' = 34.8% (%RSE 26.5%); omega^2 = 0.114315
    etaltlag ~ log(1 + 0.654^2)  # Appendix 3.1 Table 2 (PDF p. 35): 'BSV absorption delay' = 65.4% (%RSE 28.0%); omega^2 = 0.356074

    # Additive residual error SDs -- Appendix 3.1 Section 3.2 and Table 2 (PDF pp. 34-35)
    addSd   <- 2.44;  label("Additive residual error SD for d-amphetamine (ug/L)")        # Appendix 3.1 Table 2 (PDF p. 35): 'Residual error (d-), ug/L' = 2.44 (95% CI 2.21, 2.68)
    addSd_l <- 0.904; label("Additive residual error SD for l-amphetamine (ug/L)")        # Appendix 3.1 Table 2 (PDF p. 35): 'Residual error (l-), ug/L' = 0.904 (95% CI 0.809, 0.993)
  })

  model({
    # 1. Derived covariate scaling (70 kg reference; Appendix 3.1 Section 3.2, PDF p. 34)
    wt70 <- WT / 70

    # 2. Individual PK parameters
    vc   <- exp(lvc + etalvc) * wt70 ^ cov_wt_vc
    cl   <- exp(lcl + etalcl) * wt70 ^ cov_wt_cl
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment oral model with absorption lag time.
    # Dose records supply the d-amphetamine dose in ug (Table 1: 14,323.810 ug
    # for 18.8 mg total amphetamine base; 7,619.048 ug for 10 mg total base).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observations and additive residual errors (ug / L = ug/L = ng/mL).
    # Sponsor equation (Appendix 3.1 Section 3.2, PDF p. 34): C_l = C_d / 3.2 + eps_l.
    Cc   <- central / vc
    Cc_l <- Cc / 3.2
    Cc   ~ add(addSd)
    Cc_l ~ add(addSd_l)
  })
}
