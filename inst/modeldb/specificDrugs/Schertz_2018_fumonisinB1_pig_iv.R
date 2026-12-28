Schertz_2018_fumonisinB1_pig_iv <- function() {
  description <- paste(
    "Preclinical (pig). Two-compartment intravenous toxicokinetic model for",
    "parent fumonisin B1 (FB1 alone, FB1-m) in growing German Landrace barrows",
    "following a single 139 nmol/kg BW (100 ug/kg BW) intravenous bolus",
    "(Schertz 2018). The paper fits each pig individually in Dell Statistica 13",
    "to the biexponential c(t) = A*exp(-alpha*t) + B*exp(-beta*t) (Eq. 1;",
    "Table 1, FB1-m, n = 6); the central volume, clearance, intercompartmental",
    "clearance and peripheral volume carried here are the exact transformation",
    "of the published mean A, alpha, B and beta at the 139 nmol/kg dose and",
    "reproduce that biexponential equation. All states and parameters are",
    "expressed per kg body weight (amounts in nmol/kg, volumes in L/kg,",
    "clearances in L/h/kg, serum concentrations in nmol/L). Because Schertz",
    "2018 performed two-stage individual nonlinear curve fits rather than a",
    "population mixed-effects analysis, no between-subject variability is",
    "available; structural parameters are fixed at the values derived from the",
    "Table 1 means and the additive residual SD is fixed at the mean residual",
    "standard deviation (RSD) across the six fits. Companion models from the",
    "same paper cover total IV FB1 plus metabolites",
    "(Schertz_2018_fumonisinB1_pig_iv_total), IV hydrolyzed FB1",
    "(Schertz_2018_hydrolyzedFumonisinB1_pig_iv and",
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
      analyte = "fumonisin B1",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "fumonisin B1",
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
      "mean 33.6 +/- 1.8 kg) from a 31-pig parallel 5-group study, housed",
      "individually in metabolism crates on a fumonisin-free barley-based basal",
      "diet (2 x 700 g/day) with bilateral jugular venous catheters. Serum was",
      "sampled predose and at 5, 10, 15, 20, 30, 45 min and 1, 1.5, 2, 2.5, 3,",
      "3.5, 4, 6, 12, 24, 48, 72, 96 and 120 h post bolus and assayed by",
      "HPLC-MS/MS (FB1 serum LOD 0.10 ng/mL, LOQ 0.30 ng/mL; Table 7)."
    )
  )

  ini({
    # Two-compartment IV disposition derived from Schertz 2018 Table 1 (FB1-m,
    # Mean of n = 6 individual biexponential fits at D = 139 nmol/kg BW):
    #   A = 535.4 nmol/L, alpha = 10.8 /h, B = 144.5 nmol/L, beta = 1.7 /h.
    # Exact macro-to-micro conversion:
    #   vc  = D / (A + B)                  = 139 / 679.9    = 0.204442 L/kg
    #   k21 = (A*beta + B*alpha) / (A + B) = 2470.78 / 679.9 = 3.634034 /h
    #   k10 = alpha * beta / k21           = 18.36 / 3.634034 = 5.052236 /h
    #   k12 = alpha + beta - k21 - k10     = 3.813730 /h
    #   cl  = k10 * vc = 1.032888 L/h/kg
    #   q   = k12 * vc = 0.779686 L/h/kg
    #   vp  = q / k21  = 0.214551 L/kg
    lvc <- fixed(log(0.204442)); label("Central volume of distribution (L/kg)")  # Derived from Table 1 FB1-m mean A=535.4, B=144.5 nmol/L at D=139 nmol/kg
    lcl <- fixed(log(1.032888)); label("Elimination clearance (L/h/kg)")  # Derived from Table 1 FB1-m mean A=535.4, alpha=10.8, B=144.5, beta=1.7
    lq <- fixed(log(0.779686)); label("Intercompartmental clearance (L/h/kg)")  # Derived from Table 1 FB1-m mean A=535.4, alpha=10.8, B=144.5, beta=1.7
    lvp <- fixed(log(0.214551)); label("Peripheral volume of distribution (L/kg)")  # Derived from Table 1 FB1-m mean A=535.4, alpha=10.8, B=144.5, beta=1.7

    # Mean residual standard deviation (RSD) of the unweighted nonlinear
    # regressions across the 6 pigs (Table 1, FB1-m, row 'RSD' = 2.9 +/- 1.7).
    addSd <- fixed(2.9); label("Additive residual standard deviation (nmol/L)")  # Table 1 FB1-m, mean RSD = 2.9 nmol/L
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
