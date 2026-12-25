Lin_2016_tulathromycin_goat <- function() {
  description <- paste0(
    "Preclinical (goat). Two-compartment population PK model with first-order ",
    "subcutaneous absorption and an irreversible milk-excretion compartment ",
    "for parent tulathromycin plasma concentrations and marker residue ",
    "CP-60,300 cumulative excreted amounts in milk of lactating dairy and ",
    "market-age meat goats (Lin 2016)."
  )
  reference <- paste(
    "Lin Z, Cuneo M, Rowe JD, Li M, Tell LA, Allison S, Carlson J, Riviere JE, Gehring R.",
    "Estimation of tulathromycin depletion in plasma and milk after subcutaneous injection",
    "in lactating goats using a nonlinear mixed-effects pharmacokinetic modeling approach.",
    "BMC Vet Res. 2016;12:258. doi:10.1186/s12917-016-0884-4.",
    "PMID: 27863483. PMCID: PMC5116175.",
    sep = " "
  )
  vignette <- "Lin_2016_tulathromycin_goat"
  units <- list(time = "h", dosing = "ng", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "tulathromycin",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tulathromycin",
      units = "ng",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tulathromycin",
      units = "ng",
      specimen = "plasma",
      verified = TRUE
    ),
    milk = list(
      analyte = "CP-60,300 (tulathromycin marker residue)",
      units = "ng",
      specimen = "milk",
      verified = TRUE
    )
  )

  population <- list(
    species = "goat (Capra hircus; lactating dairy and market-age meat goats)",
    n_subjects = 26L,
    n_studies = 3L,
    age_range = "6 months to 7 years (lactating dairy: 1-7 years; market meat: 6 months)",
    weight_range = "72.5-109 kg (lactating dairy, n = 16); mean 19.9 kg (market meat, n = 10)",
    weight_mean = "88 kg (present lactating cohort, n = 8)",
    sex_female_pct = 61.5,
    breeds = "Saanen (n = 4), LaMancha (n = 3), Toggenburg (n = 1) in present study; lactating dairy goats (n = 8) in Grismer et al. (2014); mixed dairy breed (n = 5) and Boer (n = 5) in Clothier et al. (2011)",
    milk_production = "mean 10.8 lb/day (range 7-14 lb/day) in present lactating cohort (1st-6th lactation, >=45 days in milk)",
    disease_state = "healthy",
    dose_range = "2.5 mg/kg SC single injection (n = 18) or two injections 7 days apart (n = 8); absolute doses 49.75-272.5 mg (4.975e7-2.725e8 ng)",
    regions = "USA (University of California, Davis, CA)",
    notes = paste0(
      "Pooled dataset of 26 goats from three studies (Methods, Pharmacokinetic analysis ",
      "and Additional file 3): n = 8 lactating dairy does receiving two 2.5 mg/kg SC ",
      "doses 7 days apart (present study), n = 8 lactating dairy does receiving a single ",
      "2.5 mg/kg SC dose (Grismer et al. 2014), and n = 10 market-age male meat goats ",
      "receiving a single 2.5 mg/kg SC dose with dense early absorption sampling from ",
      "1 min post-dose (Clothier et al. 2011). Plasma was assayed for parent ",
      "tulathromycin (LOD 1.2 ng/mL, LOQ 4.0 ng/mL) and milk for marker residue ",
      "CP-60,300 (LOD 1.8 ng/mL, LOQ 5.0 ng/mL). No covariates were retained in the ",
      "final model because individual demographics were not available across all studies ",
      "(Discussion)."
    )
  )

  ini({
    # Structural PK parameters (Table 3, final 2-compartment + milk NLME-PK model)
    lka <- log(0.295)
    label("Subcutaneous absorption rate constant (1/h)") # Table 3, row 'Ka (1/h)' = 0.295 (bootstrap 0.938, 95% CI 0.327-2.318)
    lcl <- log(21109.2)
    label("Central clearance (mL/h)") # Table 3, row 'Cl (mL/h)' = 21109.2 (bootstrap 19214.724, 95% CI 16224.881-22463.998)
    lvc <- log(326627)
    label("Central volume of distribution (mL)") # Table 3, row 'V (mL)' = 326627 (bootstrap 260011.65, 95% CI 169213.19-369548.19)
    lvp <- log(676758)
    label("Peripheral volume of distribution (mL)") # Table 3, row 'V2 (mL)' = 676758 (bootstrap 721665.92, 95% CI 567400.38-835445.28)
    lq <- log(12550.5)
    label("Inter-compartmental clearance between central and peripheral compartments (mL/h)") # Table 3, row 'Cl2 (mL/h)' = 12550.5 (bootstrap 16958.522, 95% CI 11499.469-24340.243)
    lcl_milk <- log(882.461)
    label("Clearance from central compartment to milk (mL/h)") # Table 3, row 'CLmilk (mL/h)' = 882.461 (bootstrap 816.285, 95% CI 686.264-957.191)

    # Inter-individual variability (diagonal Omega variances reported in Phoenix NLME Table 3)
    etalka ~ 6.255 # Table 3, row 'Ka (1/h)' IIV variance = 6.255
    etalcl ~ 0.184 # Table 3, row 'Cl (mL/h)' IIV variance = 0.184
    etalvc ~ 1.072 # Table 3, row 'V (mL)' IIV variance = 1.072
    etalvp ~ 0.232 # Table 3, row 'V2 (mL)' IIV variance = 0.232
    etalq ~ 0.710 # Table 3, row 'Cl2 (mL/h)' IIV variance = 0.710
    etalcl_milk ~ 0.121 # Table 3, row 'CLmilk (mL/h)' IIV variance = 0.121

    # Residual error (proportional error SD fractions; Table 3)
    propSd <- 0.485
    label("Proportional residual error for plasma tulathromycin concentrations (fraction)") # Table 3, row 'Residue error 1 (%)' = 0.485 (bootstrap 0.484, 95% CI 0.419-0.549)
    propSd_Amilk <- 0.0234
    label("Proportional residual error for cumulative CP-60,300 amount excreted in milk (fraction)") # Table 3, row 'Residue error 2 (%)' = 0.0234 (bootstrap 0.0228, 95% CI 0.0157-0.0279)
  })

  model({
    # Individual PK parameters (exponential IIV; Methods, Pharmacokinetic analysis)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    cl_milk <- exp(lcl_milk + etalcl_milk)

    # Concentrations in central and peripheral compartments (Equations 4-5)
    Cc <- central / vc
    C2 <- peripheral1 / vp

    # ODE system (Equations 1-3 and 6; Figure 1)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc - q * (Cc - C2) - cl_milk * Cc
    d/dt(peripheral1) <- q * (Cc - C2)
    d/dt(milk) <- cl_milk * Cc

    # Cumulative excreted amount in milk
    Amilk <- milk

    # Proportional residual error models (Table 3)
    Cc ~ prop(propSd)
    Amilk ~ prop(propSd_Amilk)
  })
}
