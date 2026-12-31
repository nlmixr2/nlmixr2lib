Zheng_2023_compoundh_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Mean-data PK/PD model of Compound H",
    "(CpdH, HSA-GDF15, a half-life-extended GDF15 analog) in spontaneously",
    "obese male cynomolgus monkeys dosed subcutaneously once weekly for 12",
    "weeks. One-compartment PK with first-order absorption, per kg body",
    "weight. A first-order-delayed Emax drug effect reduces energy intake;",
    "percent change in body weight follows the energy imbalance (Hall",
    "energy-balance form), with energy expenditure falling and a",
    "compensatory appetite term rising in proportion to the weight lost.",
    "Outputs are vehicle-subtracted percent changes from baseline in",
    "energy intake and body weight (Zheng 2023)."
  )
  reference <- paste(
    "Zheng S, Polidori D, Wang Y, Geist B, Lin-Schmidt X, Furman JL,",
    "Nelson S, Nawrocki AR, Hinke SA. A long-acting GDF15 analog causes",
    "robust, sustained weight loss and reduction of food intake in an",
    "obese nonhuman primate model. Clin Transl Sci. 2023;16(8):1431-1444.",
    "doi:10.1111/cts.13543. PMID 37154518. PMCID PMC10432867.",
    sep = " "
  )
  vignette <- "Zheng_2023_gdf15_obesity"

  # Table 1 reports CL/F (mL/day/kg) and Vd/F (mL/kg) per kg body weight and
  # doses were given per kg (0.048, 0.16 and 1.6 mg/kg). Doses are therefore in
  # mg/kg and compartment amounts in mg/kg, so central / vc is mg/mL; the
  # factor 1000 gives the ug/mL of the Table 1 EC50.
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "Compound H",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "Compound H",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    effect = list(
      analyte = "delayed drug effect on energy intake (%)",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    ),
    bw_pctcfb = list(
      analyte = "body weight, percent change from baseline",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 32,
    n_studies = 1,
    age_range = "8-20 years at recruitment",
    age_mean = "12.8 years (SEM 0.6)",
    weight_range = "7.7-11.7 kg at recruitment",
    weight_mean = "9.1 kg (SEM 0.2)",
    sex_female_pct = 0,
    disease_state = paste(
      "Spontaneously overweight, biologic-naive adult males;",
      "BMI 46.0 kg/m^2 (SEM 1.0), body fat 15.1% (SEM 1.5)"
    ),
    dose_range = paste(
      "CpdH 0.048, 0.16 or 1.6 mg/kg SC once weekly for 12 weeks",
      "(doses on days 0-77) followed by a 4-week washout; 6-7 animals",
      "per group, plus 7 vehicle animals"
    ),
    regions = "China (Crown Bioscience, Taicang)",
    notes = paste(
      "The model was fitted to the GROUP-MEAN PK, energy-intake and",
      "body-weight profiles of Figures 1-3, so between-animal variability",
      "was fixed to zero. CpdH animals that lost exposure (putative",
      "anti-drug antibodies; all 0.048 mg/kg animals by day 51) were",
      "excluded from that point on. Energy intake and body weight are",
      "baseline-normalised and vehicle-subtracted. Baseline demographics:",
      "Tables S1-S2."
    )
  )

  ini({
    # PK (Table 1, CpdH column); estimated from PK data alone and then held
    # constant during the PD fit (Methods 'PK/PD model').
    lka <- log(0.265); label("First-order SC absorption rate constant ka (1/day)") # Table 1 'K a (1/day)' 0.265 (RSE 13%)
    lcl <- log(4.4); label("Apparent clearance CL/F per kg body weight (mL/day/kg)") # Table 1 'CL/F (mL/day/kg)' 4.4 (RSE 4%)
    lvc <- log(16.7); label("Apparent volume Vd/F per kg body weight (mL/kg)") # Table 1 'Vd/F (mL/kg)' 16.7 (RSE 14%)

    # Drug effect on energy intake (Equation 3)
    emax <- fixed(-100); label("Maximal drug effect on energy intake Emax (%)") # Table 1 'E max (%)' -100, footnote a: fixed at the theoretical maximum
    lec50 <- log(5.9); label("CpdH concentration giving half-maximal effect EC50 (ug/mL)") # Table 1 'EC50 (ug/mL)' 5.9 (RSE 9%)
    hill <- fixed(1); label("Hill coefficient gamma (unitless)") # Table 1 'gamma' 1, footnote b: fixed, no improvement when estimated
    lmtt <- log(1.7); label("Time constant tau of the first-order delay between concentration and effect (day)") # Table 1 'tau (day)' 1.7 (RSE 30%)

    # Energy balance (Equations 4-6)
    ltime_constant_bw <- log(97); label("Energy-balance time constant rho linking energy imbalance to body-weight change (day)") # Table 1 'rho (day)' 97 (RSE 7%)
    lslope_ee_bw <- log(3.1); label("Percent change in energy expenditure per percent change in body weight epsilon (unitless)") # Table 1 'epsilon (unitless)' 3.1 (RSE 5%)
    lkcomp_ei <- log(2.8); label("Compensatory percent change in energy intake per percent body-weight loss kcomp (unitless)") # Table 1 'k comp (unitless)' 2.8 (RSE 6%)

    # Residual error. Table 1 prints the NONMEM $SIGMA variances (an
    # additive SD of 267% on an energy intake that ranges -80 to +20% is
    # impossible), so each SD is the square root of the printed value.
    addSd <- 5.31; label("Additive residual error, CpdH concentration (ug/mL)") # Table 1 'Additive (for PK)' 28.2 (RSE 22%) = variance; sqrt(28.2) = 5.31
    addSd_energyintakecfb <- 16.3; label("Additive residual error, percent change in energy intake (%)") # Table 1 'Additive (for FI)' 267 (RSE 9%) = variance; sqrt(267) = 16.3
    addSd_bw_pctcfb <- 1.58; label("Additive residual error, percent change in body weight (%)") # Table 1 'Additive (for BW)' 2.5 (RSE 16%) = variance; sqrt(2.5) = 1.58
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    mtt <- exp(lmtt)
    time_constant_bw <- exp(ltime_constant_bw)
    slope_ee_bw <- exp(lslope_ee_bw)
    kcomp_ei <- exp(lkcomp_ei)

    kel <- cl / vc

    # Equations 1-2: one-compartment SC PK, per kg body weight
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # mg/mL -> ug/mL
    Cc <- central / vc * 1000

    # Equation 3: effect relaxes towards the Emax function with time constant tau
    e_target <- emax * Cc^hill / (Cc^hill + ec50^hill)
    d/dt(effect) <- (e_target - effect) / mtt

    # Equations 4-6: dW = percent change in body weight; dEE = eps * dW;
    # dEI = E - kcomp * dW; rho * d(dW)/dt = dEI - dEE
    eecfb <- slope_ee_bw * bw_pctcfb
    energyintakecfb <- effect - kcomp_ei * bw_pctcfb
    d/dt(bw_pctcfb) <- (energyintakecfb - eecfb) / time_constant_bw

    Cc ~ add(addSd)
    energyintakecfb ~ add(addSd_energyintakecfb)
    bw_pctcfb ~ add(addSd_bw_pctcfb)
  })
}
