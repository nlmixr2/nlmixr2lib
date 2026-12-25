Schertz_2018_fumonisinB1_pig_iv_total <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous toxicokinetic model for",
    "total fumonisin B1 plus hydrolyzed metabolites (FB1+m: molar sum of FB1,",
    "HFB1, pHFB1a and pHFB1b) in growing German Landrace barrows following a",
    "single 139 nmol/kg BW (100 ug/kg BW) intravenous bolus of FB1 (Schertz",
    "2018). The paper fits each pig individually in Dell Statistica 13 to the",
    "biexponential c(t) = A*exp(-alpha*t) + B*exp(-beta*t) (Eq. 1; Table 1,",
    "FB1+m, n = 6); the central volume, clearance, intercompartmental clearance",
    "and peripheral volume carried here are the exact transformation of the",
    "published mean A, alpha, B and beta at the 139 nmol/kg dose and reproduce",
    "that biexponential equation. All states and parameters are expressed per",
    "kg body weight (amounts in nmol/kg, volumes in L/kg, clearances in",
    "L/h/kg, serum concentrations in nmol/L). Because Schertz 2018 performed",
    "two-stage individual nonlinear curve fits rather than a population",
    "mixed-effects analysis, no between-subject variability is available;",
    "structural parameters are fixed at the values derived from the Table 1",
    "means and the additive residual SD is fixed at the mean residual standard",
    "deviation (RSD) across the six fits. Companion models from the same paper",
    "cover parent IV FB1 alone (Schertz_2018_fumonisinB1_pig_iv), IV",
    "hydrolyzed FB1 (Schertz_2018_hydrolyzedFumonisinB1_pig_iv and",
    "Schertz_2018_hydrolyzedFumonisinB1_pig_iv_total), and oral FB1",
    "(Schertz_2018_fumonisinB1_pig_oral and",
    "Schertz_2018_fumonisinB1_pig_oral_total)."
  )
  reference <- paste(
    "Schertz H, Kluess J, Frahm J, Schatzmayr D, Dohnal I, Bichl G,",
    "Schwartz-Zimmermann H, Breves G, Danicke S (2018). Oral and Intravenous",
    "Fumonisin Exposure in Pigs - A Single-Dose Treatment Experiment Evaluating",
    "Toxicokinetics and Detoxification. Toxins (Basel) 10(4):150.",
    "doi:10.3390/toxins10040150"
  )
  vignette <- "Schertz_2018_fumonisin"
  units <- list(time = "h", dosing = "nmol/kg", concentration = "nmol/L")

  compartmentData <- list(
    central = list(
      analyte = "fumonisin B1 plus hydrolyzed metabolites (FB1+m)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "fumonisin B1 plus hydrolyzed metabolites (FB1+m)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (German Landrace barrows)",
    n_subjects = 6,
    n_studies = 1,
    age_median = "approximately 14 weeks at PK study (10 weeks at study start plus 27 days)",
    weight_range = "31.0-35.4 kg",
    weight_mean = "33.6 +/- 1.8 kg (FB1iv arm); 34.4 +/- 2.7 kg across all 31 study barrows",
    sex_female_pct = 0,
    disease_state = "healthy growing pigs",
    dose_range = "139 nmol/kg BW (100 ug/kg BW) FB1 single IV bolus",
    regions = "Germany",
    notes = paste(
      "Schertz 2018 Sections 4.1-4.2 and Tables 1 and 6: 6 castrated male",
      "German Landrace barrows (animals 4, 5, 15, 18, 23, 29; BW 31.0-35.4 kg,",
      "mean 33.6 +/- 1.8 kg), the same cohort as Schertz_2018_fumonisinB1_pig_iv",
      "evaluated on the molar sum of FB1, HFB1, pHFB1a and pHFB1b in serum",
      "(Table 1, FB1+m). Serum sampled up to 120 h post bolus and assayed by",
      "HPLC-MS/MS (Table 7)."
    )
  )

  ini({
    # Two-compartment IV disposition derived from Schertz 2018 Table 1 (FB1+m,
    # Mean of n = 6 individual biexponential fits at D = 139 nmol/kg BW):
    #   A = 593 nmol/L, alpha = 11.0 /h, B = 156.7 nmol/L, beta = 1.7 /h.
    # Exact macro-to-micro conversion:
    #   vc  = D / (A + B)                  = 139 / 749.7    = 0.185407 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B) = 2731.8 / 749.7 = 3.643858 /h
    #   k10 = alpha * beta / k21           = 18.7 / 3.643858 = 5.131924 /h
    #   k12 = alpha + beta - k21 - k10     = 3.924218 /h
    #   cl  = k10 * vc = 0.951497 L/h/kg
    #   q   = k12 * vc = 0.727580 L/h/kg
    #   vp  = q / k21  = 0.199673 L/kg
    lvc <- fixed(log(0.185407)); label("Central volume of distribution (L/kg)")  # Derived from Table 1 FB1+m mean A=593, B=156.7 nmol/L at D=139 nmol/kg
    lcl <- fixed(log(0.951497)); label("Elimination clearance (L/h/kg)")  # Derived from Table 1 FB1+m mean A=593, alpha=11.0, B=156.7, beta=1.7
    lq <- fixed(log(0.727580)); label("Intercompartmental clearance (L/h/kg)")  # Derived from Table 1 FB1+m mean A=593, alpha=11.0, B=156.7, beta=1.7
    lvp <- fixed(log(0.199673)); label("Peripheral volume of distribution (L/kg)")  # Derived from Table 1 FB1+m mean A=593, alpha=11.0, B=156.7, beta=1.7

    # Mean residual standard deviation (RSD) across the 6 fits (Table 1, FB1+m,
    # row 'RSD' = 3.2 +/- 1.8 nmol/L).
    addSd <- fixed(3.2); label("Additive residual standard deviation (nmol/L)")  # Table 1 FB1+m, mean RSD = 3.2 nmol/L
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
