Ghosh_2025_astaxanthin_13Z_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, Slc:ICR, male). One-compartment pharmacokinetic model",
    "with first-order oral absorption, absorption lag time, and oral",
    "bioavailability for (13Z)-astaxanthin after single oral (100 mg/kg) or",
    "intravenous (10 mg/kg) administration in male ICR mice (Ghosh 2025).",
    "Naive-pooled nonlinear least-squares fit (SciPy least_squares) with",
    "200-replicate stratified non-parametric bootstrap median parameter",
    "estimates; clearance and volume are body-weight-normalised (L/h/kg and",
    "L/kg), doses are in mg/kg, and plasma total astaxanthin concentrations",
    "are in mg/L (= ug/mL). No inter-individual variability or residual error",
    "model is reported. Companion models for the other purified geometric",
    "isomers fitted independently in the same study:",
    "Ghosh_2025_astaxanthin_allE_mouse and Ghosh_2025_astaxanthin_9Z_mouse."
  )
  reference <- paste(
    "Ghosh A, Sawada Y, Takahama K, Nishida Y, Honda M. Absorption",
    "characteristics and in vivo behavior of astaxanthin isomers: insights",
    "from the administration of highly purified (all-E)-, (9Z)-, and",
    "(13Z)-astaxanthin in male mice. RSC Adv. 2025;15(51):43605-43619.",
    "doi:10.1039/d5ra06060e. PMID: 41220623. PMCID: PMC12598559."
  )
  vignette <- "Ghosh_2025_astaxanthin_mouse"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "(13Z)-astaxanthin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "astaxanthin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (Slc:ICR, male)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "7-8 weeks at purchase (11-day acclimation prior to dosing)",
    weight_range = "42.8-52.3 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "100 mg/kg PO single dose in soybean oil (n = 4) and 10 mg/kg IV bolus in N,N-dimethylacetamide:PEG400 1:1 v/v (n = 4)",
    regions = "Japan (I Tech Lab. Co., Ltd., Gifu, Japan)",
    notes = paste(
      "Ghosh 2025 Section 2.3 (Animal treatment): 15 male Slc:ICR mice in the",
      "oral study and 15 in the IV study, divided into placebo (n = 3) and",
      "three purified isomer arms (n = 4 per isomer per route; 8 active mice",
      "for (13Z)-astaxanthin, purity 98.8% by HPLC). Plasma was sampled",
      "pre-dose and at 3, 6, 9, 12, and 24 h (PO) or 1, 3, 6, 9, and 12 h",
      "(IV) and assayed by normal-phase HPLC at 470 nm. Body-weight range",
      "42.8-52.3 g is reported across all mice at experiment start. No",
      "inter-individual variability or residual error model is reported",
      "(naive-pooled SciPy least_squares fit; Table 2 reports 200-replicate",
      "stratified bootstrap medians and 95% CIs)."
    )
  )

  ini({
    lcl <- log(0.033); label("Systemic clearance (L/h/kg)") # Table 2, row '(13Z)-Astaxanthin', CL = 0.033 (95% CI 0.021-0.049) L/h/kg
    lvc <- log(1.9); label("Apparent central volume of distribution (L/kg)") # Table 2, row '(13Z)-Astaxanthin', V = 1.9 (95% CI 1.5-2.3) L/kg
    lka <- log(0.17); label("First-order oral absorption rate constant (1/h)") # Table 2, row '(13Z)-Astaxanthin', ka = 0.17 (95% CI 0.05-0.62) 1/h
    lfdepot <- log(0.21); label("Oral bioavailability (fraction)") # Table 2, row '(13Z)-Astaxanthin', F = 0.21 (95% CI 0.10-0.36)
    ltlag <- log(0.12); label("Oral absorption lag time (h)") # Table 2, row '(13Z)-Astaxanthin', Tlag = 0.12 (95% CI 0.04-0.28) h

    propSd <- fixed(0); label("Proportional residual SD; not reported for least-squares fit (fraction)") # Section 2.6: SciPy least_squares fit; residual error not reported
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg/kg over volume in L/kg yields concentration in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
