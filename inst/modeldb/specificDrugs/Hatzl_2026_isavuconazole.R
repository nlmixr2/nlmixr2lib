Hatzl_2026_isavuconazole <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous isavuconazole in",
    "critically ill adults receiving extracorporeal membrane oxygenation (ECMO),",
    "with 1-h infusions into the central compartment, linear elimination and",
    "allometric body-weight scaling (exponent 0.75 on CL and Q, 1 on V1 and V2,",
    "reference 70 kg) (Hatzl 2026). This is the de novo nlmixr2 SAEM fit that the",
    "authors report as a supportive sensitivity analysis to their Bayesian",
    "forecasting; between-subject variability is carried on CL only (CV about",
    "150 percent) because the variances on V1, Q and V2 and the residual error",
    "are not reported (encoded as fixed zero).",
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
      notes = "Allometric scaling on all four disposition parameters, reference 70 kg. The Supplementary Methods state the exponents (0.75 for clearances, 1.0 for volumes) for the literature-informed prior; the SAEM sensitivity fit is described only as 'a two-compartment model with allometric scaling', and the same exponents are assumed (see the vignette Assumptions). Cohort median 84.2 kg (IQR 62.1-100.1), Table 1.",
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
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Typical values of the de novo SAEM fit (nlmixr2, 200 burn-in and 300 EM
    # iterations), reported in Supplementary Methods 'Sensitivity analysis:
    # de novo population PK fit' and repeated in the Table S1 footnote. The
    # authors call this fit 'supportive only' (85 percent shrinkage on V1).
    # These are typical values for a 70 kg adult.
    # ------------------------------------------------------------------------
    lcl <- log(2.4); label("Clearance for a 70 kg adult (L/h)")
    # Supplementary Methods: 'tvCL = 2.4 L/h (95% CI 1.0-5.6)'
    lvc <- log(125); label("Central volume of distribution for a 70 kg adult (L)")
    # Supplementary Methods: 'tvV1 = 125 L (43.4-360)'
    lq <- log(6.0); label("Intercompartmental clearance for a 70 kg adult (L/h)")
    # Supplementary Methods: 'tvQ = 6.0 L/h' (no CI printed)
    lvp <- log(357); label("Peripheral volume of distribution for a 70 kg adult (L)")
    # Supplementary Methods: 'tvV2 = 357 L (247-514)'

    # Allometric exponents. Printed for the literature-informed prior
    # (Supplementary Methods 'Prior parameter values': 'exponents 0.75 for
    # clearances and 1.0 for volumes; reference weight 70 kg'); the SAEM fit
    # is described as 'a two-compartment model with allometric scaling' with
    # no separate exponents, so the same fixed values are used.
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)")
    # Supplementary Methods 'Prior parameter values': 0.75 for clearances
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)")
    # Supplementary Methods 'Prior parameter values': 1.0 for volumes

    # ------------------------------------------------------------------------
    # Between-subject variability. Only the CL variance is reported, as a
    # coefficient of variation: 'Between-subject variability was very high
    # (CV ~150% on CL)'. nlmixr2 reports a lognormal CV as
    # sqrt(exp(omega^2) - 1), so omega^2 = log(1.5^2 + 1). The V1 eta was
    # estimated (Table S1 footnote: 'shrinkage was 17% on CL and 85% on V1')
    # but its variance is not printed; IIV on Q and V2 is not mentioned.
    # Those three are carried at zero variance (no variance is invented).
    # ------------------------------------------------------------------------
    etalcl ~ 1.178655 # Supplementary Methods 'CV ~150% on CL' -> log(1.5^2 + 1)
    etalvc ~ fixed(0) # Table S1 footnote: V1 eta estimated (shrinkage 85 pct) but variance not reported
    etalq ~ fixed(0) # IIV on Q not reported
    etalvp ~ fixed(0) # IIV on V2 not reported

    # Residual error is not reported for the SAEM fit (or anywhere in the
    # paper); carried at zero.
    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)")
    # not reported in the main text or the Supplementary Material
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_cl_q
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
