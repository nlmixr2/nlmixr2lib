Ronaghinia_2021_tylosin_mink_pkpd <- function() {
  description <- paste(
    "Preclinical (mink, Neovison vison) PK driving an in vitro-estimated PD.",
    "Semi-mechanistic PK/PD model of tylosin against Staphylococcus delphini as",
    "assembled by Ronaghinia 2021 ('Prediction of the TYL PKPD index') to simulate",
    "the in silico bacterial load after single daily oral doses (Figure 7) and to",
    "derive the PK/PD index and targets (Tables 3-4). PK: the two-compartment mink",
    "model of Table 2 (Ronaghinia_2021_tylosin_mink). PD: the two-state time-kill",
    "model of Table 1 (Ronaghinia_2021_tylosin_Sdelphini_timekill), driven by the",
    "free serum concentration (free fraction 69%), with the in vitro kel = 0 term",
    "replaced by the in vivo PK. EC50 is scaled in proportion to the MIC of the",
    "simulated strain relative to the measured MIC of 0.25 mg/L (Emax unchanged),",
    "supplied as the MIC covariate. The simulated inoculum is 5 x 10^5 CFU/mL, all",
    "susceptible. PK between-animal variability (V1, CL) and the PK residual error",
    "are carried from Table 2; the time-kill between-curve variability on Bmax is",
    "not (it described curve-to-curve differences in vitro). Outputs: Cc (total",
    "serum tylosin, mg/L) and log_cfu (natural log of the total count)."
  )
  reference <- paste(
    "Ronaghinia AA, Birch JM, Frandsen HL, Toutain PL, Damborg P, Struve T. (2021).",
    "Evaluating a tylosin dosage regimen for treatment of Staphylococcus delphini",
    "infection in mink (Neovison vison): a pharmacokinetic-pharmacodynamic approach.",
    "Veterinary Research 52:34. doi:10.1186/s13567-021-00906-0. PMCID: PMC7913401.",
    "PK: Table 2. PD: Eqs. 1-4 and Table 1. Coupling, free fraction and MIC scaling:",
    "Methods 'Prediction of the TYL PKPD index' and Results 'Serum protein binding'.",
    "Simulations: Figures 7-8 and Tables 3-4.",
    sep = " "
  )
  vignette <- "Ronaghinia_2021_tylosin"

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (Cc, total serum tylosin); natural log CFU/mL (log_cfu)"
  )
  dosing <- c("depot", "central")

  paper_specific_compartments <- c("bact_s", "bact_r")

  compartmentData <- list(
    depot = list(analyte = "tylosin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tylosin", units = "mg/kg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tylosin", units = "mg/kg", specimen = "serum", verified = TRUE),
    bact_s = list(
      analyte = "Staphylococcus delphini, growing drug-susceptible subpopulation (S)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_r = list(
      analyte = "Staphylococcus delphini, resting drug-insusceptible subpopulation (P)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    MIC = list(
      description = "Tylosin MIC of the simulated Staphylococcus delphini strain",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ronaghinia 2021 simulated MICs of 0.125, 0.25, 0.5 and 1 mg/L, assuming Emax unchanged and",
        "the MIC difference due to potency alone, so EC50 = 0.55 * MIC / 0.25 (0.25 mg/L being the",
        "measured MIC of the two time-kill isolates). MIC = 0.25 reproduces the in vitro EC50. The",
        "tentative epidemiological cut-off (TECOFF) used for dosing is 2 mg/L. Must be positive.",
        sep = " "
      ),
      source_name = "MIC (Ronaghinia 2021 'Prediction of the TYL PKPD index'; Figures 7-8 panels)"
    ),
    ROUTE_IV = list(
      description = "Indicator for intravenous administration of tylosin",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral tylosin in feed)",
      notes = "Selects the additive PK residual SD (Table 2 'SD IV' vs 'SD Oral'), as in Ronaghinia_2021_tylosin_mink. Ronaghinia 2021 simulated oral dosing only (ROUTE_IV = 0).",
      source_name = "IV / oral experiment (Ronaghinia 2021 Table 2)"
    )
  )

  population <- list(
    species = "mink (Neovison vison; PK) + in vitro (Staphylococcus delphini; PD)",
    n_subjects = 12L,
    n_studies = 3L,
    age_range = "not reported (adult farmed mink)",
    weight_range = "not reported; doses and parameters are per kg body weight",
    sex_female_pct = 0,
    disease_state = "healthy mink (PK); in silico S. delphini infection (PD)",
    dose_range = "simulated: a drug-free control and 12 single daily oral doses in twofold steps (Figure 7); studied: 10 mg/kg IV or oral",
    regions = "Denmark",
    organism = "Staphylococcus delphini; measured MIC 0.25 mg/L for the time-kill isolates; simulated MICs 0.125-1 mg/L; TECOFF 2 mg/L",
    notes = "PK from 12 healthy male mink (6 IV, 6 oral); PD from the in vitro time-kill of two mink isolates. See the two sibling files for the separate fits."
  )

  ini({
    # ---- PK (Table 2) ----
    lka <- log(0.23)
    label("Absorption rate constant ka (1/h)") # Table 2: Ka = 0.23 1/h
    lvc <- log(2.24)
    label("Central volume of distribution V1 (L/kg)") # Table 2: V1 = 2.24 L/kg
    lvp <- log(1.33)
    label("Peripheral volume of distribution V2 (L/kg)") # Table 2: V2 = 1.33 L/kg
    lcl <- log(3.41)
    label("Clearance CL (L/h/kg)") # Table 2: CL = 3.41 L/h/kg
    lq <- log(1.97)
    label("Intercompartmental clearance Q (L/h/kg)") # Table 2: Q = 1.97 L/h/kg
    lfdepot <- log(0.41)
    label("Oral bioavailability F (fraction)") # Table 2: F = 0.41
    fu <- fixed(0.69)
    label("Unbound fraction of tylosin in mink serum (fraction)") # Results 'Serum protein binding rate of TYL': mean free fraction 69%

    # ---- PD (Table 1) ----
    lkgrow <- log(0.63)
    label("Bacterial growth rate constant of the susceptible state kgrowth (1/h)") # Table 1: Kgrowthmax = 0.63 1/h
    lkdeath <- fixed(log(0.17))
    label("Natural bacterial death rate constant kdeath (1/h)") # Table 1: Kdeath = 0.17 1/h (fixed)
    lbmax <- log(4.8e9)
    label("Maximum total bacterial concentration Bmax (CFU/mL)") # Table 1: Bmax = 4.8 x 10^9 CFU/mL
    lemax <- log(0.75)
    label("Maximum tylosin kill rate Emax (1/h)") # Table 1: Emax = 0.75 1/h
    lec50 <- log(0.55)
    label("Free tylosin concentration producing half the maximum kill rate at MIC 0.25 mg/L, EC50 (mg/L)") # Table 1: EC50 = 0.55 mg/L
    lhill <- log(2.73)
    label("Sigmoidicity coefficient gamma (unitless)") # Table 1: Gamma = 2.73
    linoculum <- fixed(log(5e5))
    label("Simulated initial bacterial load, all in the susceptible state (CFU/mL)") # Methods 'Prediction of the TYL PKPD index': initial load of 5 x 10^5 CFU/mL

    # ---- Between-animal variability (Table 2) ----
    etalvc ~ 0.04400 # Table 2: BSV V1 = 21.21 CV%; log(1 + 0.2121^2) = 0.04400
    etalcl ~ 0.009950 # Table 2: BSV CL = 10.00 CV%; log(1 + 0.10^2) = 0.009950

    # ---- Residual error ----
    propSd <- 0.15
    label("Proportional (multiplicative) residual SD on Cc (fraction)") # Table 2: MultiSD = 0.15
    addSd_Cc_iv <- 0.020
    label("Additive residual SD on Cc, intravenous experiment (mg/L)") # Table 2: SD IV = 0.020 ug/mL
    addSd_Cc_oral <- 0.006
    label("Additive residual SD on Cc, oral experiment (mg/L)") # Table 2: SD Oral = 0.006 ug/mL
    addSd_log_cfu <- 1.16
    label("Additive residual SD on the natural-log count (ln CFU/mL)") # Table 1: SD = 1.16, exponential residual model of the time-kill fit
  })

  model({
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    cl <- exp(lcl + etalcl)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    kgrow <- exp(lkgrow)
    kdeath <- exp(lkdeath)
    bmax <- exp(lbmax)
    emax <- exp(lemax)
    hill <- exp(lhill)
    # Potency scales with the simulated MIC; 0.25 mg/L is the measured MIC
    # of the time-kill isolates.
    ec50 <- exp(lec50) * MIC / 0.25

    # ---- PK ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)
    Cc <- central / vc

    # ---- PD driven by the free serum concentration ----
    # max(., 0): integration noise past washout can make Cc slightly
    # negative, where the non-integer Hill power is NaN.
    Cc_unbound <- max(fu * Cc, 0)
    kdrug <- emax * Cc_unbound^hill / (ec50^hill + Cc_unbound^hill)

    bact_total <- bact_s + bact_r
    ksp <- (kgrow - kdeath) / bmax * bact_total
    d/dt(bact_s) <- kgrow * bact_s - (kdeath + kdrug) * bact_s - ksp * bact_s
    d/dt(bact_r) <- ksp * bact_s - kdeath * bact_r
    bact_s(0) <- exp(linoculum)

    log_cfu <- log(bact_total)

    addSd <- addSd_Cc_oral + (addSd_Cc_iv - addSd_Cc_oral) * ROUTE_IV
    Cc ~ prop(propSd) + add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
