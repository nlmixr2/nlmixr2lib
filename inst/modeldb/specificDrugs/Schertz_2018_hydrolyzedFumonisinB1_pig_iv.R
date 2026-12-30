Schertz_2018_hydrolyzedFumonisinB1_pig_iv <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous toxicokinetic model for",
    "parent hydrolyzed fumonisin B1 (HFB1 alone, HFB1-m) in growing German",
    "Landrace barrows following a single 139 nmol/kg BW (56.2 ug/kg BW)",
    "intravenous bolus (Schertz 2018). The paper fits each pig individually in",
    "Dell Statistica 13 to the biexponential c(t) = A*exp(-alpha*t) +",
    "B*exp(-beta*t) (Eq. 1; Table 2, HFB1-m, n = 5); the central volume,",
    "clearance, intercompartmental clearance and peripheral volume carried here",
    "are the exact transformation of the published mean A, alpha, B and beta at",
    "the 139 nmol/kg dose and reproduce that biexponential equation. All states",
    "and parameters are expressed per kg body weight (amounts in nmol/kg,",
    "volumes in L/kg, clearances in L/h/kg, serum concentrations in nmol/L).",
    "Because Schertz 2018 performed two-stage individual nonlinear curve fits",
    "rather than a population mixed-effects analysis, no between-subject",
    "variability is available; structural parameters are fixed at the values",
    "derived from the Table 2 means and the additive residual SD is fixed at",
    "the mean residual standard deviation (RSD) across the five fits. Companion",
    "models from the same paper cover total IV HFB1 plus metabolites",
    "(Schertz_2018_hydrolyzedFumonisinB1_pig_iv_total), IV FB1",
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
      analyte = "hydrolyzed fumonisin B1",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "hydrolyzed fumonisin B1",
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
      "Schertz 2018 Sections 4.1-4.2 and Tables 2 and 6: 6 barrows were dosed",
      "in group HFB1iv (Table 6), and 5 barrows (animals 1, 8, 13, 21, 28; BW",
      "32.0-35.6 kg, mean 34.0 +/- 1.4 kg) were kinetically evaluated in Table 2.",
      "Serum was sampled up to 120 h post bolus and assayed by HPLC-MS/MS",
      "(HFB1 serum LOD 0.10 ng/mL, LOQ 0.30 ng/mL; Table 7)."
    )
  )

  ini({
    # Two-compartment IV disposition derived from Schertz 2018 Table 2 (HFB1-m,
    # Mean of n = 5 individual biexponential fits at D = 139 nmol/kg BW):
    #   A = 283.8 nmol/L, alpha = 14.5 /h, B = 20 nmol/L, beta = 1.3 /h.
    # Exact macro-to-micro conversion:
    #   vc  = D / (A + B)                  = 139 / 303.8     = 0.457538 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B) = 658.94 / 303.8  = 2.168993 /h
    #   k10 = alpha * beta / k21           = 18.85 / 2.168993 = 8.690670 /h
    #   k12 = alpha + beta - k21 - k10     = 4.940337 /h
    #   cl  = k10 * vc = 3.976310 L/h/kg
    #   q   = k12 * vc = 2.260391 L/h/kg
    #   vp  = q / k21  = 1.042139 L/kg
    lvc <- fixed(log(0.457538)); label("Central volume of distribution (L/kg)")  # Derived from Table 2 HFB1-m mean A=283.8, B=20 nmol/L at D=139 nmol/kg
    lcl <- fixed(log(3.976310)); label("Elimination clearance (L/h/kg)")  # Derived from Table 2 HFB1-m mean A=283.8, alpha=14.5, B=20, beta=1.3
    lq <- fixed(log(2.260391)); label("Intercompartmental clearance (L/h/kg)")  # Derived from Table 2 HFB1-m mean A=283.8, alpha=14.5, B=20, beta=1.3
    lvp <- fixed(log(1.042139)); label("Peripheral volume of distribution (L/kg)")  # Derived from Table 2 HFB1-m mean A=283.8, alpha=14.5, B=20, beta=1.3

    # Mean residual standard deviation (RSD) across the 5 fits (Table 2,
    # HFB1-m, row 'RSD' = 1.4 +/- 1.0 nmol/L).
    addSd <- fixed(1.4); label("Additive residual standard deviation (nmol/L)")  # Table 2 HFB1-m, mean RSD = 1.4 nmol/L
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
