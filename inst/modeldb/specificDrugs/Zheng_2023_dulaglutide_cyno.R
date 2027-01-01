Zheng_2023_dulaglutide_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Mean-data PK/PD model of dulaglutide",
    "(translational control) in spontaneously obese male cynomolgus monkeys",
    "dosed 0.02 mg/kg subcutaneously once weekly for 12 weeks.",
    "One-compartment PK with first-order absorption, per kg body weight. A",
    "first-order-delayed linear drug effect reduces energy intake; percent",
    "change in body weight follows the energy imbalance (Hall",
    "energy-balance form), with energy expenditure falling and a",
    "compensatory appetite term (fixed from the Compound H fit) rising in",
    "proportion to the weight lost. Outputs are vehicle-subtracted percent",
    "changes from baseline in energy intake and body weight (Zheng 2023)."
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
  # the dose was given per kg (0.02 mg/kg). Doses are therefore in mg/kg and
  # compartment amounts in mg/kg, so central / vc is mg/mL; the factor 1e6
  # gives the ng/mL in which the Table 1 slope E_dula is expressed.
  units <- list(time = "day", dosing = "mg/kg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "dulaglutide",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dulaglutide",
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
    n_subjects = 6,
    n_studies = 1,
    age_mean = "13.0 years (SEM 1.7)",
    weight_mean = "9.0 kg (SEM 0.4)",
    sex_female_pct = 0,
    disease_state = paste(
      "Spontaneously overweight, biologic-naive adult males;",
      "BMI 45.8 kg/m^2 (SEM 2.4), body fat 14.5% (SEM 3.8)"
    ),
    dose_range = paste(
      "Dulaglutide 0.02 mg/kg SC once weekly for 12 weeks (doses on",
      "days 0-77) followed by a 4-week washout"
    ),
    regions = "China (Crown Bioscience, Taicang)",
    notes = paste(
      "Dulaglutide arm (n = 6) of the 32-animal study; vehicle n = 7.",
      "The model was fitted to the GROUP-MEAN PK, energy-intake and",
      "body-weight profiles of Figures 1 and 3, so between-animal",
      "variability was fixed to zero. No animal lost dulaglutide exposure.",
      "Energy intake and body weight are baseline-normalised and",
      "vehicle-subtracted. Baseline demographics: Table S2."
    )
  )

  ini({
    # PK (Table 1, dulaglutide column); estimated from PK data alone and then
    # held constant during the PD fit (Methods 'PK/PD model').
    lka <- log(0.25); label("First-order SC absorption rate constant ka (1/day)") # Table 1 'K a (1/day)' 0.25 (RSE 12%)
    lcl <- log(23.5); label("Apparent clearance CL/F per kg body weight (mL/day/kg)") # Table 1 'CL/F (mL/day/kg)' 23.5 (RSE 10%)
    lvc <- log(18.3); label("Apparent volume Vd/F per kg body weight (mL/kg)") # Table 1 'Vd/F (mL/kg)' 18.3 (RSE 37%)

    # Drug effect on energy intake (Equation 7)
    slope_drug <- -0.27; label("Linear drug effect on energy intake E_dula (%/(ng/mL))") # Table 1 'E dula (%/1 ng/mL)' -0.27 (RSE 3%)
    lmtt <- log(0.43); label("Time constant tau of the first-order delay between concentration and effect (day)") # Table 1 'tau (day)' 0.43 (RSE 27%)

    # Energy balance (Equations 4-6)
    ltime_constant_bw <- log(149); label("Energy-balance time constant rho linking energy imbalance to body-weight change (day)") # Table 1 'rho (day)' 149 (RSE 17%)
    lslope_ee_bw <- log(7.2); label("Percent change in energy expenditure per percent change in body weight epsilon (unitless)") # Table 1 'epsilon (unitless)' 7.2 (RSE 7%)
    lkcomp_ei <- fixed(log(2.8)); label("Compensatory percent change in energy intake per percent body-weight loss kcomp (unitless)") # Table 1 'k comp' 2.8, 'fixed based on CpdH'

    # Residual error. Table 1 prints the NONMEM $SIGMA variances (see the
    # Compound H model), so each SD is the square root of the printed value.
    addSd <- 14.2; label("Additive residual error, dulaglutide concentration (ng/mL)") # Table 1 'Additive (for PK)' 201 (RSE 34%) = variance; sqrt(201) = 14.2
    addSd_energyintakecfb <- 9.50; label("Additive residual error, percent change in energy intake (%)") # Table 1 'Additive (for FI)' 90.2 (RSE 14%) = variance; sqrt(90.2) = 9.50
    addSd_bw_pctcfb <- 0.608; label("Additive residual error, percent change in body weight (%)") # Table 1 'Additive (for BW)' 0.37 (RSE 28%) = variance; sqrt(0.37) = 0.608
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    mtt <- exp(lmtt)
    time_constant_bw <- exp(ltime_constant_bw)
    slope_ee_bw <- exp(lslope_ee_bw)
    kcomp_ei <- exp(lkcomp_ei)

    kel <- cl / vc

    # Equations 1-2: one-compartment SC PK, per kg body weight
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # mg/mL -> ng/mL
    Cc <- central / vc * 1e6

    # Equation 7: effect relaxes towards E_dula * C with time constant tau
    e_target <- slope_drug * Cc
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
