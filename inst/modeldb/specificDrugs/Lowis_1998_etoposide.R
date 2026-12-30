Lowis_1998_etoposide <- function() {
  description <- paste(
    "Two-compartment intravenous pharmacokinetic model for etoposide in",
    "paediatric oncology patients undergoing pharmacokinetically guided",
    "adaptive dosing (Lowis 1998). The authors fitted a two-compartment open",
    "model simultaneously to day-1 and day-2 plasma etoposide concentrations",
    "for each of nine children individually in ADAPT II (maximum likelihood",
    "estimation) and published the individual micro-rate parameters (Vc, Ke,",
    "Kcp, Kpc) together with cohort mean, SD, median and range (Table 2).",
    "Packaged typical values are the Table 2 medians, which match the",
    "Abstract's median-and-range summary and reproduce median clearance,",
    "Vdss, alpha and beta half-lives and dose-normalised AUC within 10%.",
    "Central volume scales linearly with body surface area (BSA in m^2).",
    "No between-subject variability or residual-error magnitude was",
    "estimated in this two-stage analysis, so no etas are carried and the",
    "proportional residual SD is held at zero.",
    sep = " "
  )
  reference <- paste(
    "Lowis SP, Price L, Pearson ADJ, Newell DR, Cole M.",
    "A study of the feasibility and accuracy of pharmacokinetically guided",
    "etoposide dosing in children.",
    "Br J Cancer. 1998;77(12):2318-2323.",
    "doi:10.1038/bjc.1998.385.",
    sep = " "
  )
  vignette <- "Lowis_1998_etoposide"

  # Table 2 reports Ke, Kcp, Kpc in 1/min, half-lives in min, clearance in
  # mL/min/m^2 and Vc in L/m^2; Table 3 and Methods p. 2319 report plasma
  # etoposide concentrations in ug/mL (assay range 0.2-20 ug/mL) and doses in
  # mg (and mg/m^2). With central in mg and vc = vc_per_m2 * BSA in L,
  # central / vc is mg/L, which equals ug/mL numerically.
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "etoposide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "etoposide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed patient body surface area at study entry (Table 1,",
        "column 'SA (m2)': range 0.52-1.82 m^2, median 1.44 m^2, mean",
        "1.22 +/- 0.46 m^2 across the nine children). Table 2 reports Vc",
        "in L/m^2 and clearance in mL/min/m^2, while Ke, Kcp and Kpc are",
        "first-order rate constants (1/min) independent of BSA. Multiplying",
        "Vc by BSA^1 converts central volume to L, so total clearance",
        "(kel * vc, L/min) and Vdss (L) scale linearly with BSA; setting",
        "BSA = 1 recovers per-m^2 dosing directly.",
        sep = " "
      ),
      source_name = "SA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "2 years 2 months to 18 years 9 months",
    age_median = "11 years 2 months (mean 11 years 6 months, SD 6 years)",
    bsa_range = "0.52-1.82 m^2",
    bsa_median = "1.44 m^2 (mean 1.22, SD 0.46 m^2)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Paediatric oncology patients receiving first- or second-line",
      "etoposide-containing chemotherapy: soft-tissue sarcoma (n = 4),",
      "Ewing's tumour (n = 1), Wilms' tumour (n = 1), non-Hodgkin's",
      "lymphoma (n = 1), primitive neuro-ectodermal tumour (n = 1), and",
      "refractory neuroblastoma (n = 1). None had elevated plasma creatinine",
      "or abnormal liver function; two had [51Cr]EDTA clearance < 60",
      "mL/min/m^2 (median 70, range 58-97 mL/min/m^2); one patient",
      "(Patient 1) had prior cisplatin exposure (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "IV etoposide (0.25 mg/mL in 0.9% saline) infused over 1-4 h daily",
      "for 2-3 consecutive days (protocol day-1 doses 113-236 mg/m^2,",
      "100-380 mg; adaptively adjusted day-2 doses 123-256 mg/m^2,",
      "100-420 mg; Tables 2-3).",
      sep = " "
    ),
    co_medication = paste(
      "Etoposide was infused before concomitant cytotoxic chemotherapy:",
      "ifosfamide (soft-tissue sarcoma, Wilms' tumour); vincristine and",
      "carboplatin (neuroblastoma, PNET); vincristine, cyclophosphamide and",
      "doxorubicin (Ewing's tumour); cytarabine (NHL) (Methods p. 2319;",
      "Table 1).",
      sep = " "
    ),
    regions = "United Kingdom (single centre: Royal Victoria Infirmary, Newcastle upon Tyne)",
    notes = paste(
      "Demographics and renal/hepatic labs in Table 1 (six male, three",
      "female). Blood sampling: day 1 pre-infusion and end-of-infusion;",
      "day 2 pre-infusion, twice during infusion, end-of-infusion, and",
      "10, 20, 40 min and 1, 2, 4, 6, 8, 10 and 20 h post-infusion (Methods",
      "p. 2319). Plasma etoposide assayed over 0.2-20 ug/mL (r^2 > 0.99;",
      "intra-assay CV 4%, inter-assay CV 8% at 5 ug/mL QA samples). Day-1",
      "and day-2 concentrations were fitted simultaneously to a",
      "two-compartment open model per patient using ADAPT II with maximum",
      "likelihood estimation (Methods p. 2319; Results p. 2321; Table 2).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural PK parameters -- Lowis 1998 Table 2 ('Median' row).
    # ADAPT II fitted a two-compartment open model (Vc, Ke, Kcp, Kpc) to each
    # of the nine patients separately. The cohort medians are packaged rather
    # than arithmetic means because Kcp and Kpc are strongly right-skewed
    # (SD > mean) and Vc is strongly negatively correlated with Ke across the
    # nine individuals (r = -0.94): the medians align with the Abstract's
    # median-and-range summary and reproduce median CL (22.2 vs 23.1
    # mL/min/m^2), Vdss (6.03 vs 6.0 L/m^2), t1/2 alpha (41.6 vs 41 min),
    # t1/2 beta (229 vs 254 min) and AUC/100 mg/m^2 (4.50 vs 4.3 mg/mL*min)
    # all within 10%. Values are wrapped in fixed() because they are cohort
    # summary statistics of two-stage individual fits, not population
    # fixed-effect estimates.
    # ------------------------------------------------------------------------
    lvc <- fixed(log(3.7))
    label("Central volume of distribution per unit BSA (L/m^2)")
    # Table 2, row 'Median', col 'Vc (l m-2)' = 3.7 (mean 3.8, SD 1.2, range 2.0-6.1)

    lkel <- fixed(log(0.0060))
    label("Central elimination rate constant Ke (1/min)")
    # Table 2, row 'Median', col 'Ke (min-1)' = 0.0060 (mean 0.0066, SD 0.0025, range 0.0038-0.0116)

    lk12 <- fixed(log(0.0053))
    label("Central-to-peripheral distribution rate constant Kcp (1/min)")
    # Table 2, row 'Median', col 'Kcp (min-1)' = 0.0053 (mean 0.0106, SD 0.0130, range 0.0007-0.0385)

    lk21 <- fixed(log(0.0084))
    label("Peripheral-to-central distribution rate constant Kpc (1/min)")
    # Table 2, row 'Median', col 'Kpc (min-1)' = 0.0084 (mean 0.0116, SD 0.0121, range 0.0015-0.0394)

    # Structural BSA scaling anchor: Table 2 reports Vc directly in L/m^2,
    # corresponding to linear proportionality (exponent = 1) to BSA.
    cov_bsa_vc <- fixed(1)
    label("Power exponent of body surface area on central volume (unitless)")
    # Table 2, col 'Vc (l m-2)': linear scaling of Vc with BSA (m^2)

    # ------------------------------------------------------------------------
    # Residual error -- Methods p. 2319 states maximum likelihood estimation in
    # ADAPT II, but does not report the residual variance or error model
    # parameters. Held at zero so no unverified noise magnitude is fabricated;
    # the HPLC assay imprecision (4% intra-assay, 8% inter-assay CV at 5 ug/mL)
    # provides an assay-level reference floor.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported by source (fraction)")
    # Methods p. 2319: ADAPT II MLE residual error magnitude not reported
  })

  model({
    # Typical PK parameters scaled by BSA (m^2)
    vc <- exp(lvc) * BSA^cov_bsa_vc
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Two-compartment open intravenous infusion model (Methods p. 2319;
    # Results p. 2321; Table 2). Zero-order IV infusion over 1-4 h is supplied
    # via the dosing event table into central.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma concentration: central (mg) / vc (L) = mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
