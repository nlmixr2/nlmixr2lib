Schertz_2018_fumonisinB1_pig_oral_total <- function() {
  description <- paste(
    "Preclinical (pig). One-compartment first-order-absorption oral",
    "toxicokinetic model for total fumonisin B1 plus hydrolyzed metabolites",
    "(FB1+m: molar sum of FB1, HFB1, pHFB1a and pHFB1b) in growing German",
    "Landrace barrows following a single oral bolus of Fusarium verticillioides",
    "culture material mixed into the morning feed (mean 3425 nmol/kg BW FB1",
    "among the 4 evaluated pigs; Schertz 2018). The paper fits each pig",
    "individually in Dell Statistica 13 to the Bateman equation c(t) =",
    "(F*D/Vd) * (ka/(ka - ke)) * (exp(-ke*t) - exp(-ka*t)) (Eq. 2; Table 3,",
    "FB1+m, n = 4 of 6 pigs). The four primary regression parameters ka, ke,",
    "Vd and F are carried directly from the Table 3 means; note that F in the",
    "Bateman regression (0.012, dimensionless fraction) is distinct from the",
    "dose-normalized oral-to-IV AUC ratio FAUC (5.2%) because Vd in Eq. 2 was",
    "co-estimated freely alongside F from oral data alone. All states and",
    "parameters are expressed per kg body weight (amounts in nmol/kg, volume in",
    "L/kg, serum concentrations in nmol/L). Because Schertz 2018 performed",
    "two-stage individual fits rather than a population mixed-effects analysis,",
    "no between-subject variability is available; structural parameters are",
    "fixed at the Table 3 means and the additive residual SD is fixed at the",
    "mean RSD across the four fits. Companion models cover parent oral FB1",
    "alone (Schertz_2018_fumonisinB1_pig_oral), IV FB1",
    "(Schertz_2018_fumonisinB1_pig_iv and",
    "Schertz_2018_fumonisinB1_pig_iv_total), and IV HFB1",
    "(Schertz_2018_hydrolyzedFumonisinB1_pig_iv and",
    "Schertz_2018_hydrolyzedFumonisinB1_pig_iv_total)."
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
    depot = list(
      analyte = "fumonisin B1 plus hydrolyzed metabolites (FB1+m)",
      units = "nmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "fumonisin B1 plus hydrolyzed metabolites (FB1+m)",
      units = "nmol/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (German Landrace barrows)",
    n_subjects = 4,
    n_studies = 1,
    age_median = "approximately 14 weeks at PK study (10 weeks at study start plus 27 days)",
    weight_range = "31.6-37.5 kg",
    weight_mean = "34.2 +/- 2.8 kg (FUMpo kinetic subset, n = 4); 34.4 +/- 2.7 kg across all 31 study barrows",
    sex_female_pct = 0,
    disease_state = "healthy growing pigs",
    dose_range = "3103-3683 nmol/kg BW (mean 3425 +/- 281 nmol/kg BW) FB1 single oral bolus in feed",
    regions = "Germany",
    notes = paste(
      "Schertz 2018 Sections 4.1-4.2, 4.4.2 and Tables 3 and 6: 4 barrows",
      "(animals 2, 14, 17, 25; BW 31.6-37.5 kg, mean 34.2 +/- 2.8 kg; FB1 dose",
      "3103-3683 nmol/kg, mean 3425 +/- 281 nmol/kg), the same cohort as",
      "Schertz_2018_fumonisinB1_pig_oral evaluated on the molar sum of FB1,",
      "HFB1, pHFB1a and pHFB1b in serum (Table 3, FB1+m). Serum sampled up to",
      "120 h and assayed by HPLC-MS/MS (Table 7)."
    )
  )

  ini({
    # One-compartment first-order absorption Bateman model (Schertz 2018 Eq. 2,
    # Table 3 FB1+m, Mean of n = 4 individual fits). Section 4.4.2 prints
    # ka/(ke - ka) in Eq. 2 with a sign typo in the denominator; the positive
    # Bateman difference form ka/(ka - ke) * (exp(-ke*t) - exp(-ka*t)) matches
    # all tabulated Cmax and AUC values in Table 3 and is encoded by the ODEs
    # below. Row 'F' in Table 3 bottom holds dimensionless regression fractions
    # (0.004, 0.007, 0.019, 0.018; mean 0.012), confirmed by C0 = F * D / Vd.
    lka <- fixed(log(0.14)); label("First-order absorption rate constant (1/h)")  # Table 3 FB1+m, mean ka = 0.14 +/- 0.08 /h
    lkel <- fixed(log(0.04)); label("First-order elimination rate constant (1/h)")  # Table 3 FB1+m, mean ke = 0.04 +/- 0.02 /h
    lvc <- fixed(log(7.7)); label("Apparent volume of distribution (L/kg)")  # Table 3 FB1+m, mean Vd = 7.7 +/- 4.3 L/kg
    lfdepot <- fixed(log(0.012)); label("Oral bioavailable fraction in Bateman regression (fraction)")  # Table 3 FB1+m, mean F = 0.012 +/- 0.008 (dimensionless fraction)

    # Mean residual standard deviation (RSD) across the 4 fits (Table 3, FB1+m,
    # row 'RSD' = 0.7 +/- 0.4 nmol/L).
    addSd <- fixed(0.7); label("Additive residual standard deviation (nmol/L)")  # Table 3 FB1+m, mean RSD = 0.7 nmol/L
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- exp(lfdepot)

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
