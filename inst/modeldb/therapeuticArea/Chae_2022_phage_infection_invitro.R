Chae_2022_phage_infection_invitro <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa 15-4). Mechanistic bacterial growth and",
    "bacteriophage infection ODE model for three phage strains (1304a, 1172,",
    "and 1787) targeting carbapenem-resistant Pseudomonas aeruginosa strain",
    "15-4 (Chae 2022, PAGE 30 Abstr 10022). Eight ODE states track two",
    "phage-susceptible bacterial subpopulations with distinct carrying",
    "capacities (B1, B2), a phage-resistant subpopulation (R), two-stage",
    "infected and lysing transit compartments per susceptible subpopulation",
    "(I1, L1, I2, L2), and phage titer (P, in OD600-equivalents where",
    "1 OD600 = 2e8 CFU/mL or PFU/mL). Phage strain (1304a reference vs 1172",
    "and 1787) and experimental replicate (Experiment 1 vs Experiment 2",
    "initial OD600) are selected via binary STUDY_* covariates; initial phage",
    "exposure is dosed as a bolus into P (amt = MOI * B0 in OD600-equivalents).",
    "Fitted to 6 h in vitro OD600 kinetic assays in Monolix R2021a; IIV and",
    "residual error were not reported in the PAGE abstract or poster",
    "(typical-value model with residual error set to 0).",
    sep = " "
  )
  reference <- "Chae D, Cha JS, Kim K, Cho Y, Lee YJ, Chang R, Jang Y, Hyun Y, Lee KH, Yong D. Dynamical modeling of phage therapy using in vitro and in vivo preclinical data. PAGE 30 (2022) Abstr 10022 [www.page-meeting.org/?abstract=10022]."
  vignette <- "Chae_2022_phage_pseudomonas"

  units <- list(
    time = "h",
    dosing = "OD600",
    concentration = "OD600"
  )

  # Initial phage is administered as a bolus into P (OD600-equivalents,
  # where amt = MOI * B0 and 1 OD600-eq = 2e8 PFU/mL); bacterial states
  # self-initialise from B0, f_b2, and f_res.
  dosing <- c("P")

  covariateData <- list(
    STUDY_EXP2 = list(
      description = "Binary replicate-experiment indicator (1 = Experiment 2 with B0 = 0.008 OD600; 0 = Experiment 1 with B0 = 0.017 OD600)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Experiment 1)",
      notes = "Time-fixed per experiment. Selects between the two initial bacteria OD600 estimates in poster Table 1.",
      source_name = "Experiment 2"
    ),
    STUDY_PHAGE1172 = list(
      description = "Binary bacteriophage strain indicator (1 = phage 1172; 0 = other; reference = phage 1304a when STUDY_PHAGE1787 = 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phage 1304a when STUDY_PHAGE1787 = 0)",
      notes = "Time-fixed per experiment. Selects k_i = 6 mL/h/OD600 and g' = 1.17 /h from poster Table 1. Must not be set to 1 simultaneously with STUDY_PHAGE1787.",
      source_name = "1172"
    ),
    STUDY_PHAGE1787 = list(
      description = "Binary bacteriophage strain indicator (1 = phage 1787; 0 = other; reference = phage 1304a when STUDY_PHAGE1172 = 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phage 1304a when STUDY_PHAGE1172 = 0)",
      notes = "Time-fixed per experiment. Selects k_i = 12.63 mL/h/OD600, g' = 0 /h, and f_R = 0 from poster Table 1. Must not be set to 1 simultaneously with STUDY_PHAGE1172.",
      source_name = "1787"
    )
  )

  paper_specific_compartments <- c("B1", "B2", "P", "I1", "L1", "I2", "L2", "R")
  paper_specific_parameters <- c(
    "f_susceptible_high_capacity",
    "lkads_1304a",
    "lkads_1172",
    "lkads_1787",
    "f_res_1304a_1172",
    "f_res_1787",
    "lk_infected_lysing",
    "lklysis_infected",
    "lburst"
  )

  compartmentData <- list(
    B1 = list(
      analyte = "P. aeruginosa 15-4 phage-susceptible subpopulation 1 (majority, lower carrying capacity)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    B2 = list(
      analyte = "P. aeruginosa 15-4 phage-susceptible subpopulation 2 (minority, higher carrying capacity)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    P = list(
      analyte = "bacteriophage titer (1304a, 1172, or 1787) in OD600-equivalents (1 OD600-eq = 2e8 PFU/mL)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    I1 = list(
      analyte = "phage-infected bacterial subpopulation 1 (eclipse/replication transit stage)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    L1 = list(
      analyte = "lysing bacterial subpopulation 1 (pre-lysis transit stage)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    I2 = list(
      analyte = "phage-infected bacterial subpopulation 2 (eclipse/replication transit stage)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    L2 = list(
      analyte = "lysing bacterial subpopulation 2 (pre-lysis transit stage)",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    ),
    R = list(
      analyte = "P. aeruginosa 15-4 phage-resistant subpopulation",
      units = "OD600",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa strain 15-4)",
    disease_state = "carbapenem-resistant Pseudomonas aeruginosa strain 15-4",
    dose_range = "in vitro lysis kinetics and one-step growth assays with phage strains 1304a, 1172, and 1787 across MOI 0.0001 to 10 over 0-6 h",
    n_studies = 2L,
    notes = paste(
      "Nonlinear regression / mixed-effects fit in Monolix R2021a using",
      "untreated bacterial growth measurements followed by phage-induced lysis",
      "and one-step growth data (two initial-density experiments: Experiment 1",
      "B0 = 0.017 OD600 and Experiment 2 B0 = 0.008 OD600). The poster also",
      "describes a linked in vivo mouse/rat survival analysis (48 mice and",
      "48 rats, Weibull shape = 2, phage 1304a MOI = 50), whose hazard scale",
      "and burden-proportionality parameters were not reported and are",
      "therefore omitted from this file; see vignette Errata.",
      sep = " "
    )
  )

  ini({
    # ---- Initial bacterial density (Poster Table 1) ----
    linoculum_high_density <- log(0.017)
    label("Initial bacterial density, Experiment 1, in OD600 units (unitless)") # Poster Table 1: Initial bacteria OD600 Experiment 1 = 0.017 (SE 0.0012, RSE 7.26%)
    linoculum_low_density <- log(0.008)
    label("Initial bacterial density, Experiment 2, in OD600 units (unitless)") # Poster Table 1: Initial bacteria OD600 Experiment 2 = 0.008 (SE 0.0019, RSE 23.58%)

    # ---- Bacterial growth rate constants (Poster Table 1) ----
    lkgrow <- log(1.66)
    label("Phage-susceptible bacterial growth rate constant g (1/h)") # Poster Table 1: B1/B2 growth rate constant (g, /h) = 1.66 (SE 0.029, RSE 1.73%)
    lkgrow_res_1304a <- log(1.65)
    label("Phage-resistant bacterial growth rate constant g', phage 1304a (1/h)") # Poster Table 1: R growth rate constant (g', /h) 1304a = 1.65 (SE 0.025, RSE 1.54%)
    lkgrow_res_1172 <- log(1.17)
    label("Phage-resistant bacterial growth rate constant g', phage 1172 (1/h)") # Poster Table 1: R growth rate constant (g', /h) 1172 = 1.17 (SE 0.0031, RSE 0.27%)
    kgrow_res_1787 <- fixed(0)
    label("Phage-resistant bacterial growth rate constant g', phage 1787 (1/h)") # Poster Table 1: R growth rate constant (g', /h) 1787 = 0.0 (SE '-', RSE '-')

    # ---- Subpopulation split and carrying capacities (Poster Table 1) ----
    # Poster Table 1 prints 'Fraction of B2 = 0.042' and 'Carrying capacity
    # (OD600): B1 = 2.62 (RSE 0.809%), B2 = 1.07 (RSE 0.147%)'. Pairing 95.8%
    # with 2.62 overshoots Figure 1 (y-axis ceiling 1.75) to 2.60 OD600 and
    # leaves 1.07 unidentifiable; pairing the 95.8% majority B1 with 1.07 and
    # the 4.2% minority B2 with 2.62 reproduces all three panels of Figure 1
    # and matches the tighter RSE on 1.07. See vignette Errata.
    f_susceptible_high_capacity <- 0.042
    label("Initial fraction of susceptible bacterial subpopulation B2 (fraction)") # Poster Table 1: Fraction of B2 = 0.042 (SE 0.0013, RSE 3.06%)
    lpopmax_susceptible_low_capacity <- log(1.07)
    label("Carrying capacity of majority susceptible subpopulation B1, in OD600 units; transposed with B2 from Table 1 (unitless)") # Poster Table 1: Carrying capacity B2 printed as 1.07 (SE 0.0016, RSE 0.147%); assigned to majority B1 to match Figure 1
    lpopmax_susceptible_high_capacity <- log(2.62)
    label("Carrying capacity of minority susceptible subpopulation B2, in OD600 units; transposed with B1 from Table 1 (unitless)") # Poster Table 1: Carrying capacity B1 printed as 2.62 (SE 0.021, RSE 0.809%); assigned to minority B2 to match Figure 1
    lbmax_res <- log(1.8)
    label("Carrying capacity of phage-resistant subpopulation R, in OD600 units (unitless)") # Poster Table 1: Carrying capacity R = 1.8 OD600 (SE 0.011, RSE 0.59%)

    # ---- Phage adsorption, resistance fraction, latent period, burst size (Poster Table 1) ----
    lkads_1304a <- log(0.38)
    label("Adsorption rate constant of phage 1304a, per OD600 unit (1/h)") # Poster Table 1: Adsorption rate constant 1304a = 0.38 mL/h/OD600 (SE 0.14, RSE 35.9%; abstract 1.85e-9 mL/h)
    lkads_1172 <- log(6)
    label("Adsorption rate constant of phage 1172, per OD600 unit (1/h)") # Poster Table 1: Adsorption rate constant 1172 = 6 mL/h/OD600 (SE 1.56, RSE 26.1%; abstract 3.0e-8 mL/h)
    lkads_1787 <- log(12.63)
    label("Adsorption rate constant of phage 1787, per OD600 unit (1/h)") # Poster Table 1: Adsorption rate constant 1787 = 12.63 mL/h/OD600 (SE 0.12, RSE 0.935%; abstract 6.32e-8 mL/h)

    f_res_1304a_1172 <- 0.0091
    label("Initial fraction of phage-resistant bacteria for phages 1304a and 1172 (fraction)") # Poster Table 1: Fraction of resistant bacteria fR 1304a/1172 = 0.0091 (SE 0.0051, RSE 56.5%)
    f_res_1787 <- fixed(0)
    label("Initial fraction of phage-resistant bacteria for phage 1787 (fraction)") # Poster Table 1: Fraction of resistant bacteria fR 1787 = 0.0 (SE '-', RSE '-')

    lk_infected_lysing <- log(0.39)
    label("Intracellular phage replication rate constant v (1/h)") # Poster Table 1: v = 0.39 /h (SE 0.042, RSE 11.0%)
    lklysis_infected <- log(11.29)
    label("Infected bacterial lysis rate constant w (1/h)") # Poster Table 1: w = 11.29 /h (SE 0.087, RSE 0.773%)
    lburst <- log(124.2)
    label("Phage burst size b per lysed bacterium (virions/cell)") # Poster Table 1: b = 124.2 (SE 13.01, RSE 10.5%; abstract 124)

    # ---- Inter-individual / inter-experiment variability ----
    # Not reported in the PAGE 2022 abstract or poster (even though Figure 1
    # displays a Monolix VPC); no eta declarations are included so the model
    # produces deterministic typical-value predictions. See vignette Errata.

    # ---- Residual error ----
    # Not reported in the PAGE 2022 abstract or poster; encoded as 0 (never a
    # class-typical placeholder). See vignette Errata.
    addSd <- fixed(0)
    label("Additive residual SD on total bacterial OD600 readout; not reported in source (unitless)") # Not reported in Chae 2022 PAGE abstract or poster; set to 0
  })

  model({
    # 1. Experiment- and strain-selected structural parameters
    b0 <- exp(linoculum_high_density) * (1 - STUDY_EXP2) + exp(linoculum_low_density) * STUDY_EXP2
    kgrow <- exp(lkgrow)
    popmax_susceptible_low_capacity <- exp(lpopmax_susceptible_low_capacity)
    popmax_susceptible_high_capacity <- exp(lpopmax_susceptible_high_capacity)
    bmax_res <- exp(lbmax_res)

    is_1304a <- 1 - STUDY_PHAGE1172 - STUDY_PHAGE1787
    kgrow_res <- exp(lkgrow_res_1304a) * is_1304a +
      exp(lkgrow_res_1172) * STUDY_PHAGE1172 +
      kgrow_res_1787 * STUDY_PHAGE1787
    kads <- exp(lkads_1304a) * is_1304a +
      exp(lkads_1172) * STUDY_PHAGE1172 +
      exp(lkads_1787) * STUDY_PHAGE1787
    f_res <- f_res_1304a_1172 * (1 - STUDY_PHAGE1787) +
      f_res_1787 * STUDY_PHAGE1787

    k_infected_lysing <- exp(lk_infected_lysing)
    klysis_infected <- exp(lklysis_infected)
    burst <- exp(lburst)

    # 2. Initial conditions (nested partition of B0 into R, B1, and B2)
    # P(0) is supplied via a bolus dose event into compartment P (amt = MOI * B0).
    B1(0) <- b0 * (1 - f_res) * (1 - f_susceptible_high_capacity)
    B2(0) <- b0 * (1 - f_res) * f_susceptible_high_capacity
    R(0) <- b0 * f_res
    I1(0) <- 0
    L1(0) <- 0
    I2(0) <- 0
    L2(0) <- 0
    P(0) <- 0

    # 3. Total bacterial density (Poster Eq. 9)
    Btot <- B1 + B2 + I1 + I2 + L1 + L2 + R

    # 4. ODE system (Poster Eqs. 1-8)
    # Note: Poster Eqs. 4 and 6 misprint '-k_i P_i B_1' and '-k_i P_i B_2' on
    # the infection inflow into I1 and I2; mass balance from Eqs. 1 and 2
    # requires '+kads * P * B1' and '+kads * P * B2'. See vignette Errata.
    d/dt(B1) <- kgrow * B1 * (1 - Btot / popmax_susceptible_low_capacity) - kads * P * B1
    d/dt(B2) <- kgrow * B2 * (1 - Btot / popmax_susceptible_high_capacity) - kads * P * B2
    d/dt(P) <- -kads * P * (B1 + B2) + burst * klysis_infected * (L1 + L2)
    d/dt(I1) <- kads * P * B1 - k_infected_lysing * I1
    d/dt(L1) <- k_infected_lysing * I1 - klysis_infected * L1
    d/dt(I2) <- kads * P * B2 - k_infected_lysing * I2
    d/dt(L2) <- k_infected_lysing * I2 - klysis_infected * L2
    d/dt(R) <- kgrow_res * R * (1 - Btot / bmax_res)

    # 5. Observation and residual error
    Btot ~ add(addSd)
  })
}
