Chauzy_2022_polymyxinB_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic thigh infection). PK/PD model of",
    "polymyxin B (PMB) against a clinical Acinetobacter baumannii isolate",
    "(CS01) that quantifies the in vivo inoculum effect. PK: two-compartment",
    "model with saturable (Michaelis-Menten) absorption from a subcutaneous",
    "injection site and linear elimination, fitted to total and unbound",
    "plasma concentrations with a constant unbound fraction (fu = 0.166).",
    "PD: one drug-susceptible bacterial population in the thigh with logistic",
    "growth to Bmax and a PMB kill rate that is a power function of the",
    "unbound concentration, kPMB = kslope * Cu^gamma; the inoculum effect is",
    "a linear decrease of kslope with the nominal log10 starting inoculum",
    "(-32% from 5 to 7 log10 CFU/thigh). Time zero is the time of infection;",
    "PMB was given 2 h later. Naive-pooled fit to destructive sampling, so",
    "there is no between-animal variability.",
    sep = " "
  )
  reference <- paste(
    "Chauzy A, Akrong G, Aranzana-Climent V, Moreau J, Prouvensier L,",
    "Mirfendereski H, Buyck JM, Couet W, Marchand S. PKPD Modeling of the",
    "Inoculum Effect of Acinetobacter baumannii on Polymyxin B in vivo.",
    "Front Pharmacol. 2022;13:842921. doi:10.3389/fphar.2022.842921.",
    "PMID: 35370719. PMCID: PMC8966651. PK structure: Results, 'Polymyxin B",
    "Pharmacokinetics Study', and Figure 1; PK estimates: Table 1. PD",
    "structure: Equations 1, 2, 5 and 6 and Figure 1; PD estimates: Table 2.",
    sep = " "
  )
  vignette <- "Chauzy_2022_polymyxinB_mouse"
  units <- list(
    time = "h (from thigh infection; PMB was dosed 2 h after infection)",
    dosing = "mg/kg",
    concentration = "mg/L (Cc total, Cu unbound); log10 CFU/thigh (log_cfu)"
  )

  dosing <- c("depot")

  paper_specific_compartments <- c("bact")

  # Amounts are per kilogram of body weight: the subcutaneous doses, the
  # maximum absorption rate, the absorption Km and the volumes are all
  # weight-normalised (Table 1), so central / vc is in mg/L.
  compartmentData <- list(
    depot = list(
      analyte = "polymyxin B",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "polymyxin B",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "polymyxin B",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    bact = list(
      analyte = "Acinetobacter baumannii CS01, drug-susceptible growing population in the infected thigh",
      units = "CFU/thigh",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    INOC_LOG10CFU_THIGH = list(
      description = "Bacterial inoculum actually injected into the thigh at infection (time zero), log10 CFU/thigh. Sets the initial bacterial count, bact(0) = 10^INOC_LOG10CFU_THIGH.",
      units = "log10 CFU/thigh",
      type = "continuous",
      reference_category = NULL,
      source_name = "not named in the source (inoculum count of the inoculation suspension)",
      notes = paste(
        "Results, 'Polymyxin B Pharmacodynamic Study': the three groups received 1.5e5, 1.4e6 and 1.3e7 CFU/thigh",
        "(5.18, 6.15 and 7.11 log10 CFU/thigh), counted by plating the inoculation suspensions (Methods).",
        "The paper does not print the initial condition. Logistic growth from these measured inocula over the",
        "2 h before dosing reproduces the median of the Figure 3 control VPCs at the start of treatment",
        "(5.69, 6.65 and 7.52 log10 CFU/thigh against 5.67, 6.67 and 7.57 read from the figure), whereas the",
        "nominal inocula give 5.51, 6.51 and 7.43; see the vignette."
      )
    ),
    INOC_NOMINAL_LOG10CFU_THIGH = list(
      description = "Nominal (theoretical) starting inoculum of the thigh infection, log10 CFU/thigh (5, 6 or 7 in the source study). Drives the inoculum effect, kslope = kslope_med + kinoc * (INOC_NOMINAL_LOG10CFU_THIGH - 6).",
      units = "log10 CFU/thigh",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference value: 6 log10 CFU/thigh (Equation 6: the median of the nominal inocula 5, 6 and 7; kslope = kslope_med).",
      source_name = "starting inoculum",
      notes = paste(
        "Equation 6 and the sentence after Table 2 call it the 'theoretical starting inoculum'. Table 3 and the",
        "Results kslope values (1.19 and 0.81 L/mg.h at 5 and 7 log10 CFU/thigh) are reproduced exactly with the",
        "nominal values 5, 6 and 7, not with the measured inocula, so the covariate is the nominal design value."
      )
    )
  )

  population <- list(
    species = "mouse (Swiss RjOrl, male, neutropenic thigh infection)",
    n_subjects = 296L,
    n_studies = 1L,
    age_range = "5 weeks at delivery",
    weight_range = "34 +/- 2 g (mean +/- SD)",
    sex_female_pct = 0,
    organism = "Acinetobacter baumannii CS01, a clinical isolate from a meningitis patient (Seville, Spain) collected before colistin treatment",
    disease_state = paste(
      "Neutropenic thigh infection: cyclophosphamide 150 and 100 mg/kg IP 4 days and 1 day before infection;",
      "0.1 mL intramuscular inoculum of 1e5, 1e6 or 1e7 CFU/thigh (nominal; measured 1.5e5, 1.4e6 and 1.3e7)."
    ),
    dose_range = paste(
      "Single subcutaneous PMB dose 2 h after infection: 1, 15 or 40 mg/kg (1e6 and 1e7 inocula) and 15 or",
      "40 mg/kg (1e5 inoculum); saline in control mice."
    ),
    notes = paste(
      "PK in 56 mice infected with 1e6 CFU/thigh (3 mice per time point, 7 time points per dose, plasma up to 24 h);",
      "unbound concentrations by ultrafiltration corrected for non-specific membrane binding (Equations 3-4).",
      "PD in 240 mice sacrificed at 0, 2, 4, 6, 8 and 24 h after dosing (3-6 per time point); counts in log10",
      "CFU/thigh, LOQ 2.9 log10 CFU/thigh handled with Beal's M3 method. PK fitted first, then fixed for the PD fit.",
      "NONMEM 7.4.2, LAPLACIAN; uncertainty by SIR. Group sizes: 76, 146 and 74 mice for the 1e5, 1e6 and 1e7",
      "inocula (48, 116 and 45 treated)."
    )
  )

  ini({
    # --- PK (Table 1) ---
    lvmax <- log(14.7)
    label("Maximum subcutaneous absorption rate (mg/h/kg)") # Table 1: 'Maximum absorption rate' = 14.7 mg/h/kg (RSE 10.3%)
    lkm <- log(2.24)
    label("Amount at the injection site giving half the maximum absorption rate (mg/kg)") # Table 1: 2.24 mg/kg (RSE 41.4%)
    lcl <- log(0.437)
    label("Clearance (L/h/kg)") # Table 1: 'Clearance' = 0.437 L/h/kg (RSE 3.9%)
    lvc <- log(0.740)
    label("Central volume of distribution (L/kg)") # Table 1: 0.740 L/kg (RSE 16.7%)
    lvp <- log(0.743)
    label("Peripheral volume of distribution (L/kg)") # Table 1: 0.743 L/kg (RSE 16.4%)
    lq <- log(0.315)
    label("Intercompartmental clearance (L/h/kg)") # Table 1: 0.315 L/h/kg (RSE 27.3%)
    fu <- 0.166
    label("Unbound fraction of PMB in mouse plasma (fraction)") # Table 1: 'Fraction unbound' = 0.166 (RSE 9.3%)

    # --- PD (Table 2) ---
    lknet <- log(0.594)
    label("Apparent (net) bacterial growth rate constant knet (1/h)") # Table 2: knet = 0.594 1/h (RSE 16.6%)
    log10_cfumax <- 8.00
    label("Maximum bacterial count per thigh, Bmax (log10 CFU)") # Table 2: Bmax = 8.00 log10 CFU/thigh (RSE 2.0%)
    slope <- 1.00
    label("PMB kill-rate coefficient kslope at the reference inoculum of 6 log10 CFU/thigh; the unit carries the estimated exponent gamma = 0.162 ((mg/L)^-0.162/h)") # Table 2: kslope,med = 1.00 'L/mg.h' (RSE 12.1%)
    cov_inoc_slope <- -0.194
    label("Linear change in kslope per log10 CFU/thigh of nominal inoculum above 6; the unit carries the estimated exponent gamma = 0.162 ((mg/L)^-0.162/h)") # Table 2: kinoc = -0.194 (RSE 22.3%)
    lpow_drug_effect <- log(0.162)
    label("Power exponent of the unbound PMB concentration in the kill rate gamma (unitless)") # Table 2: gamma = 0.162 (RSE 20.1%)

    # --- Residual error ---
    propSd <- 0.24
    label("Proportional residual SD, total PMB concentration (fraction)") # Table 1: 24% (RSE 11.4%)
    addSd <- 0.0115
    label("Additive residual SD, total PMB concentration (mg/L)") # Table 1: 0.0115 mg/L (RSE 40.6%)
    propSd_Cc_unbound <- 0.35
    label("Proportional residual SD, unbound PMB concentration (fraction)") # Table 1: 35% (RSE 14.7%)
    addSd_Cc_unbound <- 0.0457
    label("Additive residual SD, unbound PMB concentration (mg/L)") # Table 1: 0.0457 mg/L (RSE 36.8%)
    addSd_log_cfu <- sqrt(1.63)
    label("Additive residual SD on the log10 bacterial count per thigh (log10 CFU)") # Table 2: sigma = 1.63, a NONMEM SIGMA variance (SD 1.277): the 80% PIs of the Figure 3 VPCs are +/-1.64 log10 wide
  })

  model({
    vmax <- exp(lvmax)
    km <- exp(lkm)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Saturable absorption from the subcutaneous injection site (Results,
    # 'Polymyxin B Pharmacokinetics Study'; Table 1 Vmax and Km).
    abs_rate <- vmax * depot / (km + depot)

    d/dt(depot) <- -abs_rate
    d/dt(central) <- abs_rate - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc_unbound <- fu * Cc

    # Bacterial sub-model (Equations 2, 5 and 6).
    knet <- exp(lknet)
    bmax <- 10^log10_cfumax
    pow_drug_effect <- exp(lpow_drug_effect)
    kslope <- slope + cov_inoc_slope * (INOC_NOMINAL_LOG10CFU_THIGH - 6)
    kpmb <- kslope * Cc_unbound^pow_drug_effect

    d/dt(bact) <- knet * (1 - bact / bmax) * bact - kpmb * bact
    bact(0) <- 10^INOC_LOG10CFU_THIGH

    log_cfu <- log10(bact)

    Cc ~ add(addSd) + prop(propSd)
    Cc_unbound ~ add(addSd_Cc_unbound) + prop(propSd_Cc_unbound)
    log_cfu ~ add(addSd_log_cfu)
  })
}
