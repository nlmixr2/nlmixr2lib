Rodier_2021_osimertinib <- function() {
  description <- paste(
    "One-compartment population PK base model for oral osimertinib in",
    "unselected real-world adults with non-small cell lung cancer (Rodier",
    "2021 PAGE abstract, n = 87, routine steady-state therapeutic drug",
    "monitoring at three Paris hospitals). First-order absorption with ka",
    "fixed to 0.24 1/h from Brown 2017, first-order elimination, log-normal",
    "IIV on CL/F and V/F and a proportional residual error. No covariate",
    "effect is encoded: the abstract reports univariate screening only",
    "(multivariate analysis ongoing). The full-paper final model from the",
    "same group is Rodier_2022_osimertinib."
  )
  reference <- paste(
    "Rodier T, Balakirouchenane D, Narjoz C, Arrondeau J, Khoudour N,",
    "Vidal M, Fabre E, Wislez M, Goldwasser F, Blanchet B, Puszkiel A.",
    "Population Pharmacokinetic-Pharmacogenetic Analysis of Osimertinib in",
    "patients with Non-Small Cell Lung Cancer. PAGE 29 (2021) Abstr 9784",
    "[www.page-meeting.org/?abstract=9784]."
  )
  vignette <- "Rodier_2021_osimertinib"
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
    n_observations = "433 steady-state plasma osimertinib concentrations; median 3 samples per patient (range 1-21), median 14.25 h (range 0.5-28.3 h) after the last dose",
    disease_state = "Non-small cell lung cancer harbouring an EGFR mutation, unselected real-world patients",
    dose_range = "Osimertinib 40-160 mg orally once daily",
    race_ethnicity = c(Caucasian = 75),
    regions = "France (three Paris hospitals)",
    pharmacogenetics = "CYP3A4*1/*1 92%, CYP3A4*1/*22 8%; CYP3A5*3/*3 (non-expressors) 69%",
    notes = paste(
      "Demographics beyond ethnicity and genotype frequencies are not",
      "reported in the abstract. Covariates screened: CYP3A4*22, CYP3A5*3,",
      "CYP1A2*1F, ABCB1 3435C>T and 2677G>T genotypes; age, sex, ethnicity,",
      "BMI, ECOG, smoking status; CYP3A, P-gp, ABCG2 and CYP1A2 inhibitors",
      "or inducers; AST, ALT, CRP, ALP, LDH, bilirubin. Univariate analysis",
      "associated sex, CYP3A5*3, ABCB1 2677G>T, CYP1A2 inducer, P-gp",
      "inhibitor and ethnicity with CL/F, and P-gp inhibitor and ethnicity",
      "with V/F; no coefficient is printed and the multivariate analysis was",
      "ongoing, so none is encoded."
    )
  )

  ini({
    # PAGE 29 (2021) Abstr 9784, Results paragraph; Monolix 2020R1.
    lka <- fixed(log(0.24)); label("First-order absorption rate constant (1/h)") # Results: 'ka was fixed to 0.24 h-1 according to a previously published value [2]' (Brown 2017)
    lcl <- log(10.4); label("Apparent clearance CL/F (L/h)") # Results: CL/F = 10.4 L/h (RSE 10%)
    lvc <- log(651); label("Apparent volume of distribution V/F (L)") # Results: V/F = 651 L (RSE 13%)

    # Monolix reports omega as the SD of the normally distributed eta; the
    # abstract prints 'IIV in CL/F and V/F were 46% and 55%'. Variances are
    # the squares: 0.46^2 = 0.2116 and 0.55^2 = 0.3025.
    etalcl ~ 0.2116 # Results: IIV CL/F = 46 percent, omega SD squared
    etalvc ~ 0.3025 # Results: IIV V/F = 55 percent, omega SD squared

    propSd <- 0.36; label("Proportional residual error (fraction)") # Results: proportional residual variability 36% (RSE 4.1%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the unit of the LC-MS/MS assay.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
