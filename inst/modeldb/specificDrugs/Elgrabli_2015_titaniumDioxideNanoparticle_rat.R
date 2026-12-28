Elgrabli_2015_titaniumDioxideNanoparticle_rat <- function() {
  description <- paste(
    "Preclinical (rat). Four-compartment (blood, liver, spleen, lung) plus",
    "cumulative faecal/biliary excretion sink kinetic model of anatase",
    "titanium dioxide (TiO2) nanoparticles (< 25 nm) in healthy male",
    "Sprague-Dawley rats after a single intravenous bolus of 1.7 mg TiO2",
    "(7.7 to 9.4 mg/kg). First-order inter-organ transfer rates act on organ",
    "TiO2 amounts (ug/organ), with spleen draining into liver (portal",
    "pathway) and irreversible biliary/faecal elimination from liver; no",
    "organ volumes or between-subject random effects were estimated (pooled",
    "destructive-sampling MLE, assumed log-normal residual error GSD = 1.1).",
    "Selected by AIC/BIC over a comparator PBPK model in the source",
    "publication."
  )
  reference <- paste(
    "Elgrabli D, Beaudouin R, Jbilou N, Floriani M, Pery A, Rogerieux F,",
    "Lacroix G. Biodistribution and Clearance of TiO2 Nanoparticles in Rats",
    "after Intravenous Injection. PLoS ONE. 2015;10(4):e0124490.",
    "doi:10.1371/journal.pone.0124490."
  )
  vignette <- "Elgrabli_2015_titaniumDioxideNanoparticle_rat"
  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "ug/organ"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "titanium dioxide nanoparticle",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    spleen = list(
      analyte = "titanium dioxide nanoparticle",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(
      analyte = "titanium dioxide nanoparticle",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(
      analyte = "titanium dioxide nanoparticle",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_feces = list(
      analyte = "titanium dioxide nanoparticle",
      units = "ug",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "6-7 weeks",
    weight_range = "180-220 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single IV bolus of 1.7 mg (1700 ug) anatase TiO2 nanoparticles per rat",
      "(333 uL of 5 mg/mL suspension in 0.9% NaCl; 7.7 to 9.4 mg/kg)"
    ),
    regions = "France (INERIS, Verneuil-en-Halatte)",
    notes = paste(
      "Anatase TiO2 nanoparticles (< 25 nm primary diameter, density 3.9 g/mL,",
      "Sigma-Aldrich ref 637254; DLS agglomerates 1400-1800 nm [73.3-95%] and",
      "4000-5000 nm [5-26.7%], zeta potential +20 mV in 0.9% NaCl).",
      "Destructive sampling of 6 exposed rats per time point at 10 min, 1 h,",
      "1, 7, 28 and 56 days post-injection (n = 36 exposed rats total; control",
      "means subtracted prior to kinetic analysis). Titanium quantified in",
      "organs and urine by ICP-OES (Table 1) and converted to TiO2 mass for",
      "Fig 4 and kinetic modeling. Parameters estimated by pooled maximum",
      "likelihood in MCSim assuming independent log-normal measurement error",
      "(GSD = 1.1) and no between-subject random effects."
    )
  )

  ini({
    # First-order inter-organ transfer and biliary elimination rate constants
    # (Table 2, 'Compartmental model', p. 11; estimated by MLE in MCSim).
    lk_central_spleen <- log(9.6994); label("Transfer rate constant from blood to spleen Kd_blood_spleen (1/day)") # Table 2: 'Kd_blood_spleen' = 9.6994 d^-1
    lk_central_liver <- log(946.12); label("Transfer rate constant from blood to liver Kd_blood_liver (1/day)") # Table 2: 'Kd_blood_liver' = 946.12 d^-1
    lk_central_lung <- log(1.9863); label("Transfer rate constant from blood to lungs Kd_blood_lungs (1/day)") # Table 2: 'Kd_blood_lungs' = 1.9863 d^-1
    lk_spleen_liver <- log(0.02068); label("Transfer rate constant from spleen to liver Kd_spleen_liver (1/day)") # Table 2: 'Kd_spleen_liver' = 0.02068 d^-1
    lk_liver_central <- log(0.0569); label("Transfer rate constant from liver to blood Kd_liver_blood (1/day)") # Table 2: 'Kd_liver_blood' = 0.0569 d^-1
    lk_lung_central <- log(0.0191); label("Transfer rate constant from lungs to blood Kd_lungs_blood (1/day)") # Table 2: 'Kd_lungs_blood' = 0.0191 d^-1
    lkbile <- log(0.0551); label("Biliary/faecal elimination rate constant from liver Kd_liver_bile (1/day)") # Table 2: 'Kd_liver_bile' = 0.0551 d^-1

    # Assumed log-normal measurement error SD on the natural-log scale
    # (Methods 'Statistics', pp. 10-11: independent log-normal error with
    # geometric standard deviation GSD = 1.1, approximately 10% error;
    # ln(1.1) = 0.09531).
    expSd <- fixed(log(1.1)); label("Log-normal residual error SD for blood; assumed GSD 1.1 (unitless)") # Methods Statistics, pp. 10-11: assumed GSD = 1.1
    expSd_Aliver <- fixed(log(1.1)); label("Log-normal residual error SD for liver; assumed GSD 1.1 (unitless)") # Methods Statistics, pp. 10-11: assumed GSD = 1.1
    expSd_Aspleen <- fixed(log(1.1)); label("Log-normal residual error SD for spleen; assumed GSD 1.1 (unitless)") # Methods Statistics, pp. 10-11: assumed GSD = 1.1
    expSd_Alung <- fixed(log(1.1)); label("Log-normal residual error SD for lung; assumed GSD 1.1 (unitless)") # Methods Statistics, pp. 10-11: assumed GSD = 1.1
  })

  model({
    # 1. Structural transfer rate constants (1/day)
    k_central_spleen <- exp(lk_central_spleen)
    k_central_liver <- exp(lk_central_liver)
    k_central_lung <- exp(lk_central_lung)
    k_spleen_liver <- exp(lk_spleen_liver)
    k_liver_central <- exp(lk_liver_central)
    k_lung_central <- exp(lk_lung_central)
    kbile <- exp(lkbile)

    # 2. Mass-balance ODE system for organ TiO2 amounts (ug/organ;
    #    Methods 'Models to analyze the kinetic data', p. 9, and Fig 5, p. 10).
    d/dt(central) <- -(k_central_spleen + k_central_liver + k_central_lung) * central +
      k_liver_central * liver + k_lung_central * lung
    d/dt(spleen) <- k_central_spleen * central - k_spleen_liver * spleen
    d/dt(lung) <- k_central_lung * central - k_lung_central * lung
    d/dt(liver) <- k_central_liver * central + k_spleen_liver * spleen -
      (k_liver_central + kbile) * liver
    d/dt(a_feces) <- kbile * liver

    # 3. Observations (organ TiO2 amounts in ug/organ; Fig 4) and assumed
    #    log-normal residual error (Methods 'Statistics', pp. 10-11).
    #    No organ volumes are fitted; Cc holds blood TiO2 amount (ug/organ).
    Cc <- central
    Aliver <- liver
    Aspleen <- spleen
    Alung <- lung
    Afeces <- a_feces

    Cc ~ lnorm(expSd)
    Aliver ~ lnorm(expSd_Aliver)
    Aspleen ~ lnorm(expSd_Aspleen)
    Alung ~ lnorm(expSd_Alung)
  })
}
