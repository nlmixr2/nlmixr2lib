Hatzl_2026_isavuconazole_cohort <- function() {
  description <- paste(
    "Observed-cohort two-compartment simulation model for intravenous isavuconazole",
    "in critically ill adults on ECMO (Hatzl 2026, Figure S3B): clearance and",
    "central volume drawn from lognormal distributions fitted to the 15 individual",
    "Bayesian post hoc estimates (median CL 4.06 L/h, CV 116 percent; median V1",
    "218 L, CV 54 percent), with intercompartmental clearance and peripheral volume",
    "(and its 25 percent CV) taken from the authors' literature-informed prior and",
    "allometrically scaled on body weight. CL and V1 carry no weight term because",
    "they summarise individual estimates that already include it. 1-h infusions",
    "into the central compartment, linear elimination; residual error not reported",
    "(fixed zero).",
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
      notes = "Allometric scaling on Q (exponent 0.75) and V2 (exponent 1), reference 70 kg, as in the literature-informed prior. Not applied to CL and V1, whose distributions were fitted to individual post hoc estimates that already include the weight effect (see the vignette Assumptions). Figure S3: 'identical body-weight resampling from the cohort distribution' in both scenarios. Cohort median 84.2 kg (IQR 62.1-100.1), Table 1.",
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
    # Observed-cohort scenario (Figure S3B; Table S2B; main text 'PTA was
    # evaluated ... in two parallel scenarios: the literature-informed prior
    # and log-normal distributions fitted to the cohort's observed post hoc
    # CL and V1'). Figure S3 legend (B): 'log-normal clearance and central
    # volume fitted to the 15 individual Bayesian posthoc estimates from this
    # study (median clearance 4.06 L/h, between-subject coefficient of
    # variation 116%; median central volume 218 L, coefficient of variation
    # 54%)'. 'Both panels use ... identical peripheral volume and
    # intercompartmental clearance values.' A simulation distribution, not a
    # fit, so every value is fixed.
    # ------------------------------------------------------------------------
    lcl <- fixed(log(4.06)); label("Clearance, cohort median of individual estimates (L/h)")
    # Figure S3 legend (B) and Table S1 footnote: median CL 4.06 L/h
    lvc <- fixed(log(218)); label("Central volume, cohort median of individual estimates (L)")
    # Figure S3 legend (B) and Table S1 footnote: median V1 218 L
    lq <- fixed(log(6.4)); label("Intercompartmental clearance for a 70 kg adult (L/h)")
    # Supplementary Methods 'Prior parameter values': Q 6.4 L/h (Figure S3: identical in both panels)
    lvp <- fixed(log(220)); label("Peripheral volume of distribution for a 70 kg adult (L)")
    # Supplementary Methods 'Prior parameter values': V2 220 L (Figure S3: identical in both panels)
    cov_wt_q <- fixed(0.75); label("Allometric exponent on Q (unitless)")
    # Supplementary Methods 'Prior parameter values': 0.75 for clearances
    cov_wt_vp <- fixed(1); label("Allometric exponent on V2 (unitless)")
    # Supplementary Methods 'Prior parameter values': 1.0 for volumes

    # Lognormal CVs converted as omega^2 = log(CV^2 + 1). No covariances.
    etalcl ~ fixed(0.8525412) # Figure S3 legend (B), main text: CL CV 116 pct -> log(1.16^2 + 1)
    etalvc ~ fixed(0.2558818) # Figure S3 legend (B): V1 CV 54 pct -> log(0.54^2 + 1)
    etalvp ~ fixed(0.0606246) # Supplementary Methods prior: V2 CV 25 pct -> log(0.25^2 + 1) (identical in both panels)

    propSd <- fixed(0); label("Proportional residual error; not reported in source (fraction)")
    # not reported in the main text or the Supplementary Material
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
