Rodier_2022_osimertinib <- function() {
  description <- paste(
    "One-compartment population PK model for oral osimertinib in unselected",
    "real-world adults with advanced EGFR-mutant non-small cell lung cancer",
    "(Rodier 2022, n = 87, routine steady-state therapeutic drug monitoring",
    "at three Paris hospitals). First-order absorption with ka fixed to",
    "0.24 1/h from Brown 2017, first-order elimination, log-normal IIV on",
    "CL/F and V/F and a proportional residual error. No covariate was",
    "retained in the final model. The individual steady-state trough and",
    "dosing-interval AUC predicted from this model are the exposure",
    "metrics of the companion relative-hazard models",
    "Rodier_2022_osimertinib_os_cmin, Rodier_2022_osimertinib_os_auc,",
    "Rodier_2022_osimertinib_pfs_cmin and Rodier_2022_osimertinib_pfs_auc."
  )
  reference <- paste(
    "Rodier T, Puszkiel A, Cardoso E, Balakirouchenane D, Narjoz C,",
    "Arrondeau J, Fallet V, Khoudour N, Guidi M, Vidal M, Decleves X,",
    "Csajka C, Alexandre J, Cadranel J, Fabre E, Wislez M, Goldwasser F,",
    "Blanchet B. Exposure-Response Analysis of Osimertinib in Patients with",
    "Advanced Non-Small-Cell Lung Cancer. Pharmaceutics. 2022;14(9):1844.",
    "doi:10.3390/pharmaceutics14091844.",
    "The fixed ka is taken from Brown 2017 (doi:10.1111/bcp.13223; see",
    "modellib('Brown_2017_osimertinib'))."
  )
  vignette <- "Rodier_2022_egfr_tki_exposure_response"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "osimertinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "osimertinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    n_observations = "420 steady-state plasma osimertinib concentrations; median 3 samples per patient (range 1-28), 0.33-27 h after the last dose (median 18 h)",
    age_range = "line-specific medians 63.0 (1st line), 68.0 (2nd line) and 69.5 years (3rd line or later) (Table 1)",
    sex_female_pct = 69.0,
    race_ethnicity = c(Caucasian = 73.6, African = 14.9, Asian = 11.5),
    disease_state = "Advanced EGFR-mutant non-small cell lung cancer (96.6% adenocarcinoma); 28 first-line, 47 second-line and 12 third-line or later patients",
    dose_range = "Osimertinib 40-160 mg orally once daily (starting dose 80 mg in 92%)",
    regions = "France (Cochin, Georges Pompidou European and Tenon hospitals, Paris)",
    notes = paste(
      "Baseline characteristics from Table 1 (percentages pooled here",
      "across the three treatment-line columns). Patients were included",
      "consecutively between October 2017 and April 2022. Covariates",
      "screened but not retained: age, BMI, sex, smoking status, AST, ALT,",
      "total bilirubin, CRP, LDH, ALP, ethnicity, co-medications acting",
      "on CYP3A4/5, CYP1A2, ABCB1 and ABCG2, proton pump inhibitors, and",
      "CYP3A5*3, CYP3A4*22, CYP1A2*1F, ABCB1 c.3435C>T, ABCB1 c.2677G>T/A",
      "and ABCG2 c.421C>A genotypes. ABCB1 c.3435C>T survived the",
      "multivariable step but was dropped because it reduced the IIV of",
      "CL/F only from 40% to 37%; no estimate for it is printed."
    )
  )

  ini({
    # Rodier 2022 Table 4, 'Parameter estimates of the final osimertinib
    # pharmacokinetic model', fitted with SAEM in Monolix 2020R1.
    lka <- fixed(log(0.24)); label("First-order absorption rate constant (1/h)") # Table 4: ka = 0.24 1/h (fixed), from Brown 2017 (Results 3.3)
    lcl <- log(13.7); label("Apparent clearance CL/F (L/h)") # Table 4: CL/F = 13.7 L/h (RSE 7.2%)
    lvc <- log(974); label("Apparent volume of distribution V/F (L)") # Table 4: V/F = 974 L (RSE 17.5%)

    # Monolix reports omega as the standard deviation of the normally
    # distributed eta; the Discussion restates them as 'IIV ... 40% and 64%'.
    # Variances are the squares: 0.40^2 = 0.16 and 0.64^2 = 0.4096.
    etalcl ~ 0.16 # Table 4: IIV CL/F = 0.40 (RSE 11.7%), omega SD squared
    etalvc ~ 0.4096 # Table 4: IIV V/F = 0.64 (RSE 30.4%), omega SD squared

    propSd <- 0.35; label("Proportional residual error (fraction)") # Table 4: proportional residual variability = 0.35 (RSE 4.2%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the unit of the assay and of the
    # exposure metrics reported in the paper.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
