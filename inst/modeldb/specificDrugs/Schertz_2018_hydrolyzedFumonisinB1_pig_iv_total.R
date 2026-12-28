Schertz_2018_hydrolyzedFumonisinB1_pig_iv_total <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous toxicokinetic model for",
    "total hydrolyzed fumonisin B1 plus partially hydrolyzed metabolites",
    "(HFB1+m: molar sum of HFB1, pHFB1a and pHFB1b) in growing German Landrace",
    "barrows following a single 139 nmol/kg BW (56.2 ug/kg BW) intravenous",
    "bolus of HFB1 (Schertz 2018). The paper fits each pig individually in Dell",
    "Statistica 13 to the biexponential c(t) = A*exp(-alpha*t) + B*exp(-beta*t)",
    "(Eq. 1; Table 2, HFB1+m, n = 5); the central volume, clearance,",
    "intercompartmental clearance and peripheral volume carried here are the",
    "exact transformation of the published mean A, alpha, B and beta at the",
    "139 nmol/kg dose and reproduce that biexponential equation. All states and",
    "parameters are expressed per kg body weight (amounts in nmol/kg, volumes",
    "in L/kg, clearances in L/h/kg, serum concentrations in nmol/L). Because",
    "Schertz 2018 performed two-stage individual nonlinear curve fits rather",
    "than a population mixed-effects analysis, no between-subject variability",
    "is available; structural parameters are fixed at the values derived from",
    "the Table 2 means and the additive residual SD is fixed at the mean",
    "residual standard deviation (RSD) across the five fits. Companion models",
    "from the same paper cover parent IV HFB1 alone",
    "(Schertz_2018_hydrolyzedFumonisinB1_pig_iv), IV FB1",
    "(Schertz_2018_fumonisinB1_pig_iv and",
    "Schertz_2018_fumonisinB1_pig_iv_total), and oral FB1",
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
      analyte = "hydrolyzed fumonisin B1 plus partially hydrolyzed metabolites (HFB1+m)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "hydrolyzed fumonisin B1 plus partially hydrolyzed metabolites (HFB1+m)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (German Landrace barrows)",
    n_subjects = 5,
    n_studies = 1,
    age_median = "approximately 14 weeks at PK study (10 weeks at study start plus 27 days)",
    weight_range = "32.0-35.6 kg",
    weight_mean = "34.0 +/- 1.4 kg (HFB1iv kinetic subset, n = 5); 34.4 +/- 2.7 kg across all 31 study barrows",
    sex_female_pct = 0,
    disease_state = "healthy growing pigs",
    dose_range = "139 nmol/kg BW (56.2 ug/kg BW) HFB1 single IV bolus",
    regions = "Germany",
    notes = paste(
      "Schertz 2018 Sections 4.1-4.2 and Tables 2 and 6: 5 barrows (animals 1,",
      "8, 13, 21, 28; BW 32.0-35.6 kg, mean 34.0 +/- 1.4 kg), the same cohort",
      "as Schertz_2018_hydrolyzedFumonisinB1_pig_iv evaluated on the molar sum",
      "of HFB1, pHFB1a and pHFB1b in serum (Table 2, HFB1+m). Serum sampled up",
      "to 120 h post bolus and assayed by HPLC-MS/MS (Table 7)."
    )
  )

  ini({
    # Two-compartment IV disposition derived from Schertz 2018 Table 2 (HFB1+m,
    # Mean of n = 5 individual biexponential fits at D = 139 nmol/kg BW):
    #   A = 287.6 nmol/L, alpha = 13.9 /h, B = 14.4 nmol/L, beta = 0.9 /h.
    # Exact macro-to-micro conversion:
    #   vc  = D / (A + B)                  = 139 / 302.0     = 0.460265 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B) = 459.0 / 302.0   = 1.519868 /h
    #   k10 = alpha * beta / k21           = 12.51 / 1.519868 = 8.230981 /h
    #   k12 = alpha + beta - k21 - k10     = 5.049151 /h
    #   cl  = k10 * vc = 3.788431 L/h/kg
    #   q   = k12 * vc = 2.323947 L/h/kg
    #   vp  = q / k21  = 1.529046 L/kg
    lvc <- fixed(log(0.460265)); label("Central volume of distribution (L/kg)")  # Derived from Table 2 HFB1+m mean A=287.6, B=14.4 nmol/L at D=139 nmol/kg
    lcl <- fixed(log(3.788431)); label("Elimination clearance (L/h/kg)")  # Derived from Table 2 HFB1+m mean A=287.6, alpha=13.9, B=14.4, beta=0.9
    lq <- fixed(log(2.323947)); label("Intercompartmental clearance (L/h/kg)")  # Derived from Table 2 HFB1+m mean A=287.6, alpha=13.9, B=14.4, beta=0.9
    lvp <- fixed(log(1.529046)); label("Peripheral volume of distribution (L/kg)")  # Derived from Table 2 HFB1+m mean A=287.6, alpha=13.9, B=14.4, beta=0.9

    # Mean residual standard deviation (RSD) across the 5 fits (Table 2,
    # HFB1+m, row 'RSD' = 1.5 +/- 1.1 nmol/L).
    addSd <- fixed(1.5); label("Additive residual standard deviation (nmol/L)")  # Table 2 HFB1+m, mean RSD = 1.5 nmol/L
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
