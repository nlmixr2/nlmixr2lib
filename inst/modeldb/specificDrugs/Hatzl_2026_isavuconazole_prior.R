Hatzl_2026_isavuconazole_prior <- function() {
  description <- paste(
    "Literature-informed two-compartment population PK prior for intravenous",
    "isavuconazole that Hatzl 2026 used for maximum a posteriori Bayesian",
    "estimation in critically ill adults on ECMO and for their literature-reference",
    "Monte Carlo scenario (Table S2A, Figure S3A): 1-h infusions into the central",
    "compartment, linear elimination, allometric body-weight scaling (exponent",
    "0.75 on CL and Q, 1 on V1 and V2, reference 70 kg) and lognormal",
    "between-subject variability on CL, V1 and V2. The authors chose these values",
    "to span published critically ill and pooled isavuconazole models; they were",
    "not fitted to the ECMO data. Residual error is not reported (fixed zero).",
    sep = " "
  )
  reference <- paste(
    "Hatzl S, Kriegl L, Geiger C, Eller P, Krause R. Population pharmacokinetics,",
    "target attainment and individualized dosing of isavuconazole in critically ill",
    "adults receiving extracorporeal membrane oxygenation. JAC Antimicrob Resist.",
    "2026;8(4):dlag184. doi:10.1093/jacamr/dlag184. PMCID PMC13504286.",
    sep = " "
  )
  vignette <- "Hatzl_2026_isavuconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total (bound + unbound) plasma isavuconazole drawn from an indwelling arterial line and quantified by LC-MS/MS (Methods, 'Dosing, ECMO circuits and sampling'). Intravenous doses enter here as 60-min infusions (Supplementary Methods, 'Data preparation')."
    ),
    peripheral1 = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Kinetic peripheral compartment of the two-compartment model; amounts expressed in the same total-plasma reference as central."
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on all four disposition parameters, reference 70 kg. The Supplementary Methods state the exponents (0.75 for clearances, 1.0 for volumes) for the literature-informed prior; these are the values used here. Cohort median 84.2 kg (IQR 62.1-100.1), Table 1.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Not tested in the PK model. Reported only as a univariable Cox predictor of mortality (Table S3). Cohort median 62 years (IQR 47-64), Table 1."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Not tested in the PK model. 7 of 15 patients female, Table 1."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 148L,
    age_range = "median 62 years (IQR 47-64)",
    weight_range = "median 84.2 kg (IQR 62.1-100.1); individual range 57.2-111.4 kg (Table S1)",
    sex_female_pct = 47,
    race_ethnicity = "not reported in the source paper",
    disease_state = paste(
      "Critically ill adults on ECMO (12 veno-venous, 2 veno-arterial, 1",
      "veno-arterio-venous) for severe respiratory failure, receiving intravenous",
      "isavuconazole as mould-active prophylaxis (12) or treatment of probable",
      "invasive pulmonary aspergillosis (3). Median SOFA 8.5 (IQR 8-12),",
      "PaO2/FiO2 76 mmHg (IQR 65-87); 2 on continuous renal replacement therapy.",
      sep = " "
    ),
    ecmo = "Medos Deltastream DP3 centrifugal pump with a Novalung XLUNG Kit 230 polymethylpentene oxygenator; no circuit or oxygenator exchanges during sampling",
    dose_range = paste(
      "First loading dose 200 mg (n = 7), 300 mg (n = 3) or 400 mg (n = 5), then",
      "200 mg every 8 h for 5 doses and 200 mg every 24 h from 52 h, each as a",
      "60-min intravenous infusion.",
      sep = " "
    ),
    regions = "Austria (Medical University of Graz)",
    notes = paste(
      "Single-centre prospective non-interventional study, January 2021 to March",
      "2023. 148 total plasma concentrations at 2, 4, 8, 12, 16, 24, 48, 72, 96,",
      "120, 144 and 168 h after the first dose. No moderate or strong CYP3A4",
      "modulator co-medication. Baseline characteristics from Table 1.",
      "The prior itself was not fitted to this cohort: its values were chosen to",
      "span published critically ill, pooled ICU and healthy-volunteer isavuconazole",
      "models (Desai 2016; Jansen 2023). The population fields describe the ECMO",
      "cohort to which the authors applied it.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Literature-informed prior. Supplementary Methods 'Prior parameter values
    # and non-compartmental details': 'a population clearance of 4.4 L/h with
    # between-subject coefficient of variation 38%, a central volume of 95 L
    # with coefficient of variation 32%, an intercompartmental clearance of
    # 6.4 L/h and a peripheral volume of 220 L with coefficient of variation
    # 25%, with allometric scaling on body weight (exponents 0.75 for
    # clearances and 1.0 for volumes; reference weight 70 kg)'. Repeated in
    # the Table S2 and Figure S3 legends. Not estimated from the ECMO data, so
    # every value is fixed.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(4.4)); label("Clearance for a 70 kg adult (L/h)")
    # Supplementary Methods 'Prior parameter values': CL 4.4 L/h
    lvc <- fixed(log(95)); label("Central volume of distribution for a 70 kg adult (L)")
    # Supplementary Methods 'Prior parameter values': central volume 95 L
    lq <- fixed(log(6.4)); label("Intercompartmental clearance for a 70 kg adult (L/h)")
    # Supplementary Methods 'Prior parameter values': Q 6.4 L/h
    lvp <- fixed(log(220)); label("Peripheral volume of distribution for a 70 kg adult (L)")
    # Supplementary Methods 'Prior parameter values': peripheral volume 220 L
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)")
    # Supplementary Methods 'Prior parameter values': 0.75 for clearances
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)")
    # Supplementary Methods 'Prior parameter values': 1.0 for volumes

    # Lognormal between-subject CVs ('between-subject log-normal coefficients
    # of variation', Figure S3 legend) converted as omega^2 = log(CV^2 + 1).
    # No IIV on Q is listed. No covariances are reported.
    etalcl ~ fixed(0.1348805) # Supplementary Methods: CL CV 38 pct -> log(0.38^2 + 1)
    etalvc ~ fixed(0.0974896) # Supplementary Methods: V1 CV 32 pct -> log(0.32^2 + 1)
    etalvp ~ fixed(0.0606246) # Supplementary Methods: V2 CV 25 pct -> log(0.25^2 + 1)

    # The Bayesian estimation needs a residual error model, but none is
    # reported; carried at zero.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)")
    # not reported in the main text or the Supplementary Material
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
