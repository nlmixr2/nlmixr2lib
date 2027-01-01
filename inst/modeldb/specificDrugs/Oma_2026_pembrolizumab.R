Oma_2026_pembrolizumab <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous pembrolizumab in",
    "Norwegian adults with advanced non-small cell lung cancer treated in",
    "routine care with 200 mg every 3 weeks or 400 mg every 6 weeks",
    "(Oma 2026). Clearance declines over time since the first dose as a",
    "sigmoid function of time on the log scale (CL0 x exp(IMAX x",
    "t^Hill / (TI50^Hill + t^Hill))), with the Hill coefficient fixed from",
    "Li et al. 2017. Clearance and volume are allometrically scaled on body",
    "weight (fixed exponents 0.75 and 1, reference 70 kg). IIV on V",
    "(log-normal) and an additive IIV on IMAX; proportional residual error."
  )
  reference <- paste(
    "Oma AK, Dreesen E, Hallin EI, Roblitz S, Serkland TT, Tilseth RH,",
    "Aanerud M, Skrede S.",
    "Population Pharmacokinetics Supports Pembrolizumab De-Escalation While",
    "Meeting Target Exposure in Advanced Non-Small Cell Lung Cancer.",
    "Pharmacol Res Perspect. 2026;14(6):e70358. doi:10.1002/prp2.70358.",
    "First reported as PAGE 34 (2026) Abstr 12135",
    "[www.page-meeting.org/?abstract=12135]; the journal paper's values are used."
  )
  vignette <- "Oma_2026_pembrolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power on CL (fixed exponent 0.75) and on V (fixed",
        "exponent 1), reference 70 kg (Supporting Information 2 NONMEM code:",
        "(WT/70)**THETA(3) and (WT/70)**THETA(4)). The dataset carries WT",
        "per record; missing values were imputed by within-patient last/next",
        "observation carried forward/backward or the cohort median."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(analyte = "pembrolizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    n_observations = 91L,
    age_range = "54-87 years (Table 1 labels this 'IQR'; the bounds are the observed range)",
    age_median = "74.5 years",
    weight_range = "51.0-110 kg (Table 1 labels this 'IQR')",
    weight_median = "73.9 kg",
    sex_female_pct = 42.9,
    disease_state = paste(
      "Advanced non-small cell lung cancer; 13 (46.4%) on pembrolizumab",
      "monotherapy, 15 (53.6%) in combination with chemotherapy (mostly",
      "pemetrexed with or without carboplatin). PD-L1 TPS high (>50%) in",
      "35.7%, low (1-49%) in 35.7%, negative in 25.0%."
    ),
    dose_range = paste(
      "Pembrolizumab 200 mg IV every 3 weeks (n = 20) or 400 mg IV every 6",
      "weeks (n = 8), 30-minute infusions; two participants switched regimen",
      "during the study. Median 5 infusions (range 1-9) before inclusion."
    ),
    regions = "Norway (Haukeland University Hospital, Bergen; Forde Hospital, Forde).",
    assay = "LC-MS/MS in serum, LLOQ 2 ug/mL (validated range 2-256 ug/mL).",
    sampling_window = paste(
      "Peak (shortly after the infusion) and trough (immediately before the",
      "next infusion) samples over two consecutive dosing intervals: 46",
      "trough and 45 peak samples, median 4 per participant (range 1-6);",
      "70 samples taken > 10 weeks after the first dose."
    ),
    notes = paste(
      "Table 1 of Oma 2026 (prospective observational cohort, N = 28).",
      "Estimation: NONMEM 7.5, FOCE-I; 2000-run nonparametric bootstrap."
    )
  )

  ini({
    # Typical values: Oma 2026 Table 3 (final model, estimate (%RSE)). The
    # Supporting Information 2 NONMEM code carries the initial estimates
    # (CL 0.171, V 2.84, IMAX -0.522, TI50 65.9); the Table 3 finals are used.
    lcl <- log(0.187)
    label("Baseline clearance at the start of therapy for a 70 kg patient (L/day)") # Table 3: CL = 0.187 L/day (4% RSE)
    lvc <- log(2.86)
    label("Volume of distribution for a 70 kg patient (L)") # Table 3: V = 2.86 L (5% RSE)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Table 3: 'Body weight on CL' = 0.75 (Fixed)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)") # Table 3: 'Body weight on V' = 1 (Fixed)

    # Sigmoid time-dependent clearance (Eq. 1; Supporting Information 2
    # TDCL = EXP((IMAX*TIME**HILL)/(TI50**HILL+TIME**HILL))). IMAX is the log
    # of CLss/CL0, so CLss = 0.187 x exp(-0.614) = 0.101 L/day.
    cl_time_max <- -0.614
    label("Log-scale maximal change in clearance, log(CLss/CL0) (unitless)") # Table 3: IMAX = -0.614 (12% RSE)
    lcl_t50 <- log(61.7)
    label("Time since first dose to 50% of IMAX (day)") # Table 3: TI50 = 61.7 days (12% RSE)
    cl_time_hill <- fixed(3.07)
    label("Hill coefficient of time on clearance (unitless)") # Table 3: Hill coefficient = 3.07 (Fixed, from Li et al. 2017)

    # Between-subject variability (Table 3, variances). V is log-normal
    # (V = TVV*EXP(ETA(1))); IMAX carries an additive eta
    # (IMAX = THETA(5) + ETA(2)). No IIV on CL0; no correlation.
    etalvc ~ 0.0417 # Table 3: BSV 'On V' = 0.0417 (38% RSE) [21% shrinkage]
    etacl_time_max ~ 0.0856 # Table 3: BSV 'On IMAX' = 0.0856 (27% RSE) [10% shrinkage]

    propSd <- 0.106
    label("Proportional residual error (fraction)") # Table 3: proportional error = 10.6% (19% RSE)
  })

  model({
    # t is time since the first pembrolizumab dose (NONMEM TIME); CL0 is the
    # clearance at the start of therapy (Oma 2026 Eq. 1).
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_t50 <- exp(lcl_t50)
    cl_time_frac <- exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    cl <- exp(lcl) * (WT / 70)^cov_wt_cl * cl_time_frac
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    d / dt(central) <- -kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
