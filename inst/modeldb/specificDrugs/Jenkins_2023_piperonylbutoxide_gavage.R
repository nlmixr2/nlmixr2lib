Jenkins_2023_piperonylbutoxide_gavage <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment population PK model for piperonyl",
    "butoxide (PBO) after single oral gavage in olive oil to non-pregnant",
    "female C57BL/6J mice (Jenkins 2023; gavage cohort, 22-1800 mg/kg).",
    "Absorption was too rapid and early sampling too sparse to identify an",
    "absorption rate, so the dose is delivered directly into the central",
    "(serum) compartment and bioavailability is fixed at 1 (apparent CL and",
    "V are therefore CL/F and V/F). Inter-individual variability is carried",
    "on clearance and volume. This gavage fit supplies the CL and V that the",
    "companion dietary model (Jenkins_2023_piperonylbutoxide_dietary) holds",
    "fixed while estimating the chow bioavailability.",
    sep = " "
  )
  reference <- paste(
    "Jenkins AE, Scarlett CO, Beames TG, Rivera-Gonzalez KS, Sun MR,",
    "Martin AA, Hutson PR, Lipinski RJ.",
    "Pharmacokinetic analysis of acute and dietary exposure to piperonyl",
    "butoxide in the mouse.",
    "Toxicol Rep. 2023;11:263-270.",
    "doi:10.1016/j.toxrep.2023.09.017",
    sep = " "
  )
  vignette <- "Jenkins_2023_piperonylbutoxide"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Jenkins 2023 Sample processing: PBO assayed in serum by HPLC-MS/MS
  # (calibrators 0.3-1000 ng/mL). The single modelled state holds the drug
  # amount whose concentration is read against serum.
  compartmentData <- list(
    central = list(analyte = "piperonyl butoxide", units = "mg", specimen = "serum", verified = TRUE)
  )

  # Body weight was tested as a covariate but did not improve the fit, and no
  # covariate was retained in the gavage PK model (Jenkins 2023 Pharmacokinetic
  # model: 'Adding mouse weight did not improve the fit, and in the end no
  # covariates were included').
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      notes = paste(
        "Screened but not retained: adding mouse weight did not improve the",
        "gavage-model fit (Jenkins 2023 Pharmacokinetic model section). Used",
        "outside the model to convert the mg/kg gavage dose to an absolute",
        "per-mouse amount in mg."
      )
    )
  )

  population <- list(
    species = "mouse (C57BL/6J, female, non-pregnant)",
    n_subjects = 63L,
    n_studies = 1L,
    age_range = "8-14 weeks",
    disease_state = "healthy non-pregnant female mice",
    dose_range = "single oral gavage 22.22, 66.67, 200, 600 or 1800 mg/kg PBO in olive oil",
    regions = "United States (University of Wisconsin-Madison)",
    notes = paste(
      "Jenkins 2023 Table 2 (Gavage Doses column). 168 evaluable serum PBO",
      "concentrations from 63 mice across the gavage and dietary cohorts; the",
      "gavage fit used the acute-exposure animals (3-4 serum samples per",
      "mouse). Three animals at the highest gavage doses showed unexplained",
      "rising concentrations ~12 h post-dose and were excluded. The final",
      "model was fit in NONMEM 7.5 (FOCE with interaction). Mouse body weight",
      "was not tabulated; female C57BL/6J mice at 8-14 weeks are ~18-25 g."
    )
  )

  ini({
    # Structural parameters are apparent (CL/F, V/F): the gavage dose in olive
    # oil was the reference bioavailability of 1, and the dose is given
    # directly to the central compartment (no absorption rate identifiable).
    lcl <- log(83.3)
    label("Apparent oral clearance CL/F (mL/h)") # Table 2 'CL (mL/h)' 83.3 (gavage)
    lvc <- log(791)
    label("Apparent central volume V/F (mL)") # Table 2 'V (mL)' 791 (gavage); Pharmacokinetic model 'oral distribution volume of 791 mL'

    lfcentral <- fixed(log(1))
    label("Bioavailability of the gavage dose in olive oil (fraction)") # Table 2 'Fgavage 1 FIXED'

    # IIV exponential on CL and V (Jenkins 2023: 'Between subject variability
    # (IIV) ... using an exponential model'). omega^2 = log(1 + CV^2).
    etalcl ~ 0.7611 # Table 2 'IIV CL' 106.8% CV (gavage); log(1 + 1.068^2) = 0.7611
    etalvc ~ 0.66015 # Table 2 'IIV V' 96.7% CV (gavage); log(1 + 0.967^2) = 0.66015

    # Residual error modelled as additive on the log scale, i.e. proportional
    # on the linear scale (Jenkins 2023 Base model development).
    propSd <- 0.58
    label("Proportional residual error (fraction)") # Table 2 'Proportional Residual Error' 58.0% (gavage)
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    fcentral <- exp(lfcentral)

    kel <- cl / vc

    d/dt(central) <- -kel * central
    f(central) <- fcentral

    # Amount in mg, volume in mL -> mg/mL; x1e6 gives ng/mL (assay units).
    Cc <- 1e6 * central / vc
    Cc ~ prop(propSd)
  })
}
