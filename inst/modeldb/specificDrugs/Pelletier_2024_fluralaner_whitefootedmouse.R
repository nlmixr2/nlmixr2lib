Pelletier_2024_fluralaner_whitefootedmouse <- function() {
  description <- "Preclinical (white-footed mouse, Peromyscus leucopus). Two-compartment PK model with first-order oral absorption for the isoxazoline acaricide fluralaner after a single 50 mg/kg force-fed dose, fitted to the P. leucopus profile completed past day 10 with CD-1 mouse data, and written in the concentration scale of the published treatment-scenario simulations (dose in mg/kg into a unit apparent volume of 1 L/kg)"
  reference <- "Pelletier J, Bouchard C, Aenishaenslin C, Beaudry F, Ogden NH, Leighton PA, Rocheleau JP. Pharmacological studies and pharmacokinetic modelling to support the development of interventions targeting ecological reservoirs of Lyme disease. Sci Rep. 2024;14:13537. doi:10.1038/s41598-024-63799-x. PMID 38866918; PMCID PMC11169648."
  vignette <- "Pelletier_2024_fluralaner"
  units <- list(time = "day", dosing = "mg/kg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "fluralaner", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fluralaner", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fluralaner", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "white-footed mouse (Peromyscus leucopus, Pexx; Peromyscus Genetic Stock Center)",
    n_subjects = 37L,
    n_studies = 1L,
    age_range = "6-12 months",
    weight_range = "19.9 +/- 3.1 g (mean +/- SD over all 58 P. leucopus mice of the study)",
    sex_female_pct = 50,
    disease_state = "Healthy captive-bred P. leucopus, the main North American reservoir of Borrelia burgdorferi (group Pexx-1)",
    dose_range = "50 mg/kg fluralaner single oral dose by force-feeding (peanut-oil solution)",
    regions = "Canada (laboratory study)",
    notes = "Naive-pooled fit (PKsolver 2108 for Excel) of the mean plasma concentration at each time point. The Pexx-1 profile was unquantifiable past day 10, so the two-compartment model behind these micro-constants was fitted to Pexx-1 data up to day 10 completed with the CD1-1 data from day 14 onward (Figure 1b, red points; Table S5 footnote a). No inter-individual variability or residual-error model is reported. Methods 'Animals' and 'Blood samples'; Table 1."
  )

  ini({
    # Supplementary Table S5, column Pexx-1: micro-constants of the
    # two-compartment model fitted to the Pexx-1 profile completed with CD1-1
    # data past 10 days (PKsolver).
    lka <- log(21.06); label("First-order absorption rate constant, gut to central (1/day)") # Table S5, Pexx-1: ka = 21.06 1/d
    lkel <- log(0.41); label("Elimination rate constant from the central compartment, k10 (1/day)") # Table S5, Pexx-1: k10 = 0.41 1/d
    lk12 <- log(0.02); label("Central-to-peripheral rate constant (1/day)") # Table S5, Pexx-1: k12 = 0.02 1/d
    lk21 <- log(0.03); label("Peripheral-to-central rate constant (1/day)") # Table S5, Pexx-1: k21 = 0.03 1/d
    # The printed ODEs (Methods, 'Pharmacokinetic model') carry no volume: the
    # dose enters the gut state G and the central state is the plasma
    # concentration Cp in ng/mL. The scenario simulations of Figures 3 and 4
    # and the Results percentages are reproduced exactly only when a dose of
    # D mg/kg is entered as 1000*D ng/mL, i.e. an apparent volume of 1 L/kg.
    lvc <- fixed(log(1)); label("Apparent central volume implicit in the published simulation equations (L/kg)") # Implicit in the volume-free ODEs; settled by Figure 3 and the Results scenario counts (see vignette)
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)

    # Methods, 'Pharmacokinetic model': dG/dt, dCp/dt and dP/dt
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg divided by L/kg is mg/L (ug/mL); x1000 gives ng/mL
    Cc <- 1000 * central / vc
  })
}
