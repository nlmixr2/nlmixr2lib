Song_2026_citrulline_arginine_rat <- function() {
  description <- paste(
    "Preclinical (rat). Joint population pharmacokinetic model of L-citrulline",
    "(CIT, the parent/precursor) and L-arginine (ARG, the metabolite) in",
    "Sprague-Dawley rats after single intravenous and oral doses of either",
    "amino acid (Song 2026). Both analytes are described by two-compartment",
    "disposition with first-order absorption from a gut depot and first-order",
    "central elimination. CIT central clearance is partitioned by a metabolic",
    "conversion fraction Fmet: that fraction forms ARG (an input to ARG",
    "central), the remainder is true CIT elimination. Endogenous amino-acid",
    "baselines B_CIT and B_ARG are estimated and used both to set the",
    "pre-dose steady-state initial conditions and to derive the zero-order",
    "endogenous synthesis rates Syn_CIT and Syn_ARG in model(). Oral",
    "bioavailability (F_CIT, F_ARG) and Fmet are estimated on the logit scale.",
    "ARG carries the metabolite suffix `_arg`; CIT keeps the unsuffixed",
    "canonical names. Amounts are per kg (umol/kg); concentrations are uM."
  )
  reference <- paste(
    "Song G, et al. Quantitative characterization of L-citrulline as a",
    "precursor of L-arginine in rats: pharmacokinetic basis for nitric",
    "oxide-mediated effects. Front Pharmacol. 2026;17:1889835.",
    "doi:10.3389/fphar.2026.1889835"
  )
  vignette <- "Song_2026_citrulline_arginine_rat"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Both analytes are dosed by both routes: oral doses enter the gut depots,
  # intravenous doses enter the central compartments (Song 2026 Figure 6).
  dosing <- c("depot", "central", "depot_arg", "central_arg")

  # Amounts in the gut/central/peripheral states are per-kg (umol/kg); the
  # endogenous baselines B (uM) multiply the per-kg volumes (L/kg) to give the
  # per-kg steady-state amounts. Concentration = amount / volume = uM.
  compartmentData <- list(
    depot = list(analyte = "L-citrulline", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "L-citrulline", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "L-citrulline", units = "umol", specimen = "plasma", verified = TRUE),
    depot_arg = list(analyte = "L-arginine", units = "umol", specimen = "administration site", verified = TRUE),
    central_arg = list(analyte = "L-arginine", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1_arg = list(analyte = "L-arginine", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "8 weeks",
    sex_female_pct = 0,
    disease_state = "healthy; fasted 12 h before dosing",
    dose_range = paste(
      "Single dose. Intravenous (jugular vein): ARG 250 mg/kg (n = 4), CIT",
      "250 mg/kg (n = 4). Oral gavage: ARG 500 mg/kg (n = 6), CIT 500 mg/kg",
      "(n = 5). Both ARG and CIT were quantified in plasma after each compound."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Male Sprague-Dawley rats, 8 weeks old. Plasma ARG and CIT by",
      "HILIC-ESI-MS/MS. Baseline (pre-dose) plasma concentrations were the mean",
      "of samples at -2, -1 and 0 h. popPK fit to the single-dose IV + oral data",
      "in S-ADAPT. Demographics and design from Song 2026 Methods",
      "(Single-dose study) and Table 2."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Final population estimates: Song 2026 Table 2 ('Population
    # pharmacokinetic parameter estimates for ARG and CIT'). CIT is the
    # unsuffixed parent; ARG takes the metabolite suffix `_arg`. BSV is
    # reported as the exponential-error variance (omega^2): log-normal for
    # the structural parameters, logit-normal for F_CIT, F_ARG and Fmet.
    # -------------------------------------------------------------------

    # CIT (parent) structural parameters
    lka <- log(1.63); label("Absorption rate constant of CIT, ka,CIT (1/h)") # Table 2 ka,CIT = 1.63 (SE 9.2%)
    lcl <- log(0.757); label("Systemic clearance of CIT, CL_CIT (L/h/kg)") # Table 2 CL_CIT = 0.757 (SE 4.8%)
    lvc <- log(0.359); label("Central volume of distribution of CIT, V1,CIT (L/kg)") # Table 2 V1,CIT = 0.359 (SE 7.8%)
    lvp <- log(0.824); label("Peripheral volume of distribution of CIT, V2,CIT (L/kg)") # Table 2 V2,CIT = 0.824 (SE 5.8%)
    lq <- log(0.54); label("Distributional clearance of CIT, CLD_CIT (L/h/kg)") # Table 2 CLD_CIT = 0.54 (SE 25.6%)

    # ARG (metabolite) structural parameters
    lka_arg <- log(1.17); label("Absorption rate constant of ARG, ka,ARG (1/h)") # Table 2 ka,ARG = 1.17 (SE 9%)
    lcl_arg <- log(1.62); label("Systemic clearance of ARG, CL_ARG (L/h/kg)") # Table 2 CL_ARG = 1.62 (SE 12.7%)
    lvc_arg <- log(1.49); label("Central volume of distribution of ARG, V1,ARG (L/kg)") # Table 2 V1,ARG = 1.49 (SE 21.8%)
    lvp_arg <- log(2.89); label("Peripheral volume of distribution of ARG, V2,ARG (L/kg)") # Table 2 V2,ARG = 2.89 (SE 67.8%)
    lq_arg <- log(1.39); label("Distributional clearance of ARG, CLD_ARG (L/h/kg)") # Table 2 CLD_ARG = 1.39 (SE 35.9%)

    # Oral bioavailability (logit scale) and metabolic conversion fraction
    logitfdepot <- log(0.822 / (1 - 0.822)); label("Oral bioavailability of CIT, F_CIT, logit scale (unitless)") # Table 2 F_CIT = 0.822 (SE 44.4%)
    logitfdepot_arg <- log(0.526 / (1 - 0.526)); label("Oral bioavailability of ARG, F_ARG, logit scale (unitless)") # Table 2 F_ARG = 0.526 (SE 377%)
    logitfm <- log(0.999 / (1 - 0.999)); label("Fraction of CIT clearance converted to ARG, Fmet, logit scale (unitless)") # Table 2 Fmet = 0.999 (SE 15.7%)

    # Endogenous baselines (estimated); set ICs and derive zero-order synthesis
    lrbase <- log(60.4); label("Endogenous baseline plasma CIT concentration, B_CIT (uM)") # Table 2 B_CIT = 60.4 (SE 3.9%)
    lrbase_arg <- log(158); label("Endogenous baseline plasma ARG concentration, B_ARG (uM)") # Table 2 B_ARG = 158 (SE 4.2%)

    # BSV: exponential-error variances (omega^2), Table 2 'BSV (SE%)' column.
    # Diagonal (no correlations reported). Logit-scale variance for the F /
    # Fmet etas. SINGLE-quoted source text only (rxode2 label promotion).
    etalka ~ 0.00636 # Table 2 'BSV' of ka,CIT = 0.00636 (SE 188%)
    etalcl ~ 0.00046 # Table 2 'BSV' of CL_CIT = 0.00046 (SE 194%)
    etalvc ~ 0.0105 # Table 2 'BSV' of V1,CIT = 0.0105 (SE 101%)
    etalvp ~ 0.00272 # Table 2 'BSV' of V2,CIT = 0.00272 (SE 190%)
    etalq ~ 0.0339 # Table 2 'BSV' of CLD_CIT = 0.0339 (SE 351%)
    etalka_arg ~ 0.00512 # Table 2 'BSV' of ka,ARG = 0.00512 (SE 234%)
    etalcl_arg ~ 0.0166 # Table 2 'BSV' of CL_ARG = 0.0166 (SE 261%)
    etalvc_arg ~ 0.773 # Table 2 'BSV' of V1,ARG = 0.773 (SE 33.6%)
    etalvp_arg ~ 1.48 # Table 2 'BSV' of V2,ARG = 1.48 (SE 59%)
    etalq_arg ~ 0.804 # Table 2 'BSV' of CLD_ARG = 0.804 (SE 77.3%)
    etalogitfdepot ~ 1.82 # Table 2 'BSV' of F_CIT = 1.82 (SE 74.3%), logit scale
    etalogitfdepot_arg ~ 0.226 # Table 2 'BSV' of F_ARG = 0.226 (SE 124%), logit scale
    etalogitfm ~ 4.61 # Table 2 'BSV' of Fmet = 4.61 (SE 63.3%), logit scale
    etalrbase ~ 0.0109 # Table 2 'BSV' of B_CIT = 0.0109 (SE 87.1%)
    etalrbase_arg ~ 0.0184 # Table 2 'BSV' of B_ARG = 0.0184 (SE 59.1%)

    # Residual error: Song 2026 states a combined additive + proportional
    # error model but Table 2 reports no residual values. Encoded as the
    # stated structure with fixed(0) per the unreported-RUV policy; see the
    # vignette 'Assumptions and deviations'. Separate terms per analyte (Cc
    # for CIT, Cc_arg for ARG).
    propSd <- fixed(0); label("Proportional residual error, plasma CIT (fraction)") # combined error model stated; value not reported (Table 2)
    addSd <- fixed(0); label("Additive residual error, plasma CIT (uM)") # combined error model stated; value not reported (Table 2)
    propSd_arg <- fixed(0); label("Proportional residual error, plasma ARG (fraction)") # combined error model stated; value not reported (Table 2)
    addSd_arg <- fixed(0); label("Additive residual error, plasma ARG (uM)") # combined error model stated; value not reported (Table 2)
  })

  model({
    # 1. Individual parameters
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)
    ka_arg <- exp(lka_arg + etalka_arg)
    cl_arg <- exp(lcl_arg + etalcl_arg)
    vc_arg <- exp(lvc_arg + etalvc_arg)
    vp_arg <- exp(lvp_arg + etalvp_arg)
    q_arg <- exp(lq_arg + etalq_arg)
    # Bioavailability and conversion fraction, recovered from the logit scale
    fcit <- expit(logitfdepot + etalogitfdepot)
    farg <- expit(logitfdepot_arg + etalogitfdepot_arg)
    fm <- expit(logitfm + etalogitfm)
    rbase <- exp(lrbase + etalrbase) # B_CIT (uM)
    rbase_arg <- exp(lrbase_arg + etalrbase_arg) # B_ARG (uM)

    # 2. Zero-order endogenous synthesis, derived from the baselines and
    #    clearances (Song 2026 Eqs. 7-8). Syn_CIT = B_CIT * CL_CIT;
    #    Syn_ARG = B_ARG * CL_ARG - Fmet * CL_CIT * B_CIT. These hold each
    #    analyte at its baseline before any dose.
    syn <- rbase * cl
    syn_arg <- rbase_arg * cl_arg - fm * cl * rbase

    # 3. Plasma concentrations (amount / volume), uM
    Cc <- central / vc
    cpcit <- peripheral1 / vp
    Cc_arg <- central_arg / vc_arg
    cparg <- peripheral1_arg / vp_arg

    # 4. ODE system (Song 2026 Eqs. 1-6). CIT central loses its full
    #    clearance cl*Cc; the fraction fm of that flux forms ARG
    #    (fm*cl*Cc enters ARG central), the remainder (1-fm)*cl*Cc is true
    #    CIT elimination.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + syn - cl * Cc - q * Cc + q * cpcit
    d/dt(peripheral1) <- q * Cc - q * cpcit
    d/dt(depot_arg) <- -ka_arg * depot_arg
    d/dt(central_arg) <- ka_arg * depot_arg + syn_arg + fm * cl * Cc - cl_arg * Cc_arg - q_arg * Cc_arg + q_arg * cparg
    d/dt(peripheral1_arg) <- q_arg * Cc_arg - q_arg * cparg

    # 5. Endogenous steady-state initial conditions (central(0) = B * V1,
    #    peripheral(0) = B * V2 for each analyte)
    central(0) <- rbase * vc
    peripheral1(0) <- rbase * vp
    central_arg(0) <- rbase_arg * vc_arg
    peripheral1_arg(0) <- rbase_arg * vp_arg

    # 6. Oral bioavailability on the gut depots (IV doses enter central)
    f(depot) <- fcit
    f(depot_arg) <- farg

    # 7. Observations: plasma CIT (Cc) and ARG (Cc_arg), uM, combined error
    Cc ~ add(addSd) + prop(propSd)
    Cc_arg ~ add(addSd_arg) + prop(propSd_arg)
  })
}
