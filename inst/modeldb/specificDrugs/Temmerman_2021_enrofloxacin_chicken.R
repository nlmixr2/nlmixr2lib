Temmerman_2021_enrofloxacin_chicken <- function() {
  description <- "Preclinical (chicken, broiler). One-compartment population PK model of enrofloxacin in broiler chickens with a 'drinking behaviour PK' (DBPK) input: IV doses enter central as a zero-order infusion over an estimated IV delay, oral gavage doses are absorbed first-order from the depot after a lag time with logit-scale bioavailability, and drinking-water doses enter the same depot as diurnal and nocturnal zero-order infusions whose bioavailability is multiplied by the bird's daily water uptake, which decreases linearly with the drinking-water dose level and carries additive between-bird variability. Correlated IIV on CL, V and ka; combined additive and proportional residual error (Temmerman 2021)"
  reference <- "Temmerman R, Pelligand L, Schelstraete W, Antonissen G, Garmyn A, Devreese M. Enrofloxacin Dose Optimization for the Treatment of Colibacillosis in Broiler Chickens Using a Drinking Behaviour Pharmacokinetic Model. Antibiotics (Basel). 2021;10(5):604. doi:10.3390/antibiotics10050604"
  vignette <- "Temmerman_2021_enrofloxacin_chicken"
  # IV and gavage doses are mg enrofloxacin per kg body weight. Drinking-water
  # dose records instead carry the enrofloxacin concentration of the medicated
  # water in mg/mL times the fraction of the day's water drunk in that period
  # (Methods 4.3: the Phoenix ADDL infusions were set from the timespan of the
  # light/dark period and the water concentration); f(depot) = F * water_intake
  # (mL/kg per 24 h) turns that into mg/kg. Volume and clearance are per kg in
  # mL, so Cc = 1e6 * central / vc is ng/mL, the unit of the paper's data.
  units <- list(
    time = "h",
    dosing = "mg/kg (IV and gavage); mg/mL water concentration x fraction of the day's water (drinking water, FORM_ENROFLOXACIN_WATER = 1)",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FORM_ENROFLOXACIN_WATER = list(
      description = "1 = enrofloxacin given in the medicated drinking water (DBPK input); 0 = single IV or oral-gavage dose",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Switches the depot bioavailability from F to F * water_intake (Temmerman 2021 Eq. 5). Constant within a bird in the source studies (each bird received one route). Ignored for IV doses, which go to central.",
      source_name = "drinking water administration trial (dataset indicator)"
    ),
    DOSE_ENROFLOXACIN_MGKG = list(
      description = "Nominal enrofloxacin drinking-water dose level of the bird's treatment group",
      units = "mg/kg/24h",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred on 10.5 mg/kg/24h, the mean of the five administered drinking-water doses (2.5, 5, 10, 15 and 20 mg/kg/24h; Methods 4.3 after Eq. 6). Only enters the model through water_intake, so its value is irrelevant when FORM_ENROFLOXACIN_WATER = 0.",
      source_name = "dose (Eq. 6)"
    )
  )

  population <- list(
    species = "chicken (broiler)",
    n_subjects = 211L,
    n_studies = 4L,
    age_range = "4 weeks (IV and rich gavage), 27-36 days (sparse gavage), 6 weeks at drinking-water dosing (5 weeks at allocation plus 1 week acclimatization)",
    weight_range = "mean 1.63 kg in the drinking-water trial (Results); not reported for the other trials",
    sex_female_pct = NA_real_,
    disease_state = "Healthy broiler chickens",
    dose_range = "10 mg/kg single IV (wing vein) or oral gavage; 2.5, 5, 10, 15 or 20 mg/kg/24h in the drinking water for 3 days (Baytril 10% oral solution)",
    regions = "Belgium (Ghent University)",
    sampling = "IV and rich gavage: 0, 5, 10, 20, 30, 45, 60 min and 1.5, 2, 3, 4, 6, 8, 10, 24 h. Sparse gavage: 5 samples per bird between 5 min and 32 h (Supplementary S6). Drinking water: 7, 23, 31, 46, 55 and 79 h after the first medication. LC-MS/MS, LOQ 50 ng/mL; BLQ excluded (M1).",
    notes = "211 birds: 8 IV, 8 rich gavage, 120 sparse gavage (12 groups of 10) and 75 drinking-water birds (5 dose groups of 3 pens x 5 birds). Housed at 20 C with a 16 h photoperiod (7 a.m.-11 p.m.) and 8 h scotoperiod; medicated water introduced at 9 a.m. Video analysis of 15 birds put 89.5% of the daily water uptake in the photoperiod and 10.5% in the scotoperiod. Sequential fit in Phoenix NLME 8.2 (Laplace): CL, V, ka, F, Tlag, IV delay and the CL/V/ka OMEGA block were estimated from the IV and gavage data and fixed while water_intake, its BSV and dVddose were estimated from the drinking-water data. Sex was determined post mortem but not reported."
  )

  ini({
    lcl <- log(458.1); label("Clearance CL (mL/kg/h)") # Table 1 step 1, tvCl = 458.1 mL/kg/h
    lvc <- log(4671.9); label("Volume of distribution V (mL/kg)") # Table 1 step 1, tvV = 4671.9 mL/kg
    lka <- log(0.685); label("First-order absorption rate constant ka (1/h)") # Table 1 step 1, tvKa = 0.685 1/h
    ltlag <- log(0.041); label("Oral absorption lag time Tlag (h)") # Table 1 step 1, tvTlag = 0.041 h
    ld1 <- log(0.054); label("Duration of the zero-order IV input, IV delay (h)") # Table 1 step 1, tvIV_delay = 0.054 h
    logitfdepot <- 1.313; label("Logit of oral bioavailability F (unitless)") # Table 1 step 1, logit(tvF) = 1.313 (footnote: invlogit = 0.788)
    water_intake <- 193.9; label("Typical daily water uptake Drink at the mean drinking-water dose (mL/kg/day)") # Table 1 step 2, tvDrink = 193.9 mL/kg/24 h
    cov_dose_water_intake <- -1.849; label("Change in water uptake per unit drinking-water dose, dVddose; mL/kg/24h per mg/kg/24h (mL/mg)") # Table 1 step 2, dVddose = -1.849

    # Table 2 OMEGA block (variances on the diagonal, covariances below)
    etalcl + etalvc + etalka ~ c(
      0.012,
      0.008, 0.048,
      -0.023, 0.150, 0.694
    )
    etawater_intake ~ 1542.23 # Table 2 footnote, variance of nDrink = 1542.23 (additive on the mL/kg/24h scale)

    propSd <- 0.096; label("Proportional residual error (fraction)") # Table 1 step 2, tvCMultStdev = 0.096
    addSd <- 116.8; label("Additive residual error (ng/mL)") # Table 1 step 2, stdev0 = 116.8 ng/mL
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    d1 <- exp(ld1)
    kel <- cl / vc

    # Eq. 2: F = invlogit(logit(tvF)), no BSV
    fpo <- expit(logitfdepot)
    # Eq. 6: Drink = tvDrink + (dose - 10.5) * dVddose + eta (additive)
    drink <- water_intake + (DOSE_ENROFLOXACIN_MGKG - 10.5) * cov_dose_water_intake + etawater_intake
    # Eq. 5: drinking-water bioavailability F * Drink
    fdepot <- fpo * (1 - FORM_ENROFLOXACIN_WATER) + fpo * drink * FORM_ENROFLOXACIN_WATER

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot
    alag(depot) <- tlag
    dur(central) <- d1

    # mg/kg / (mL/kg) = mg/mL; x 1e6 for ng/mL
    Cc <- 1e6 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
