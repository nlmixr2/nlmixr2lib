Soheili_2026_glucosamine <- function() {
  description <- paste(
    "QSP. Soheili 2026 quantitative systems pharmacology model of glucosamine",
    "in knee osteoarthritis, calibrated to published trial-arm means (3-year",
    "joint space width from Reginster 2001 and Pavelka 2002; 24-week WOMAC",
    "pain from GAIT 2006). One ODE: normalized cartilage glycosaminoglycan",
    "(GAG) turnover, dGAG/dt = ksyn * Esyn - kdeg * (1 - Idrug) * GAG, with",
    "a primary anti-catabolic Imax effect (Imax,deg 1.0, IC50,deg 3.0 ug/mL)",
    "and a minor anabolic Emax effect (Emax,syn 0.15, EC50,syn 2.0 ug/mL) of",
    "the steady-state effective synovial glucosamine concentration. There is",
    "no PK time course: the concentration is a constant reference scaling of",
    "the daily dose and the formulation's bioavailability,",
    "Csyn = 0.30 * (F / 0.22) * (DOSE_GLUCOSAMINE_MGD / 1500) ug/mL, with",
    "F = 0.22 for crystalline glucosamine sulfate and 0.11 for glucosamine",
    "hydrochloride. Joint space width is linear in GAG, JSW = 4.2 mm * GAG /",
    "GAG0; WOMAC pain (0-100) = Pain0 + 150 * max(0, GAG0 - GAG) - Pmax *",
    "(1 - exp(-0.02/day * t)) - 5 * Csyn / (3 + Csyn). Five parameters were",
    "estimated by weighted least squares (ksyn, kdeg, Imax,deg, Pain0, Pmax);",
    "all others are assumed. The between-subject variability is the",
    "authors' assumed virtual-population variability (CV 15-50 percent), not",
    "an estimate. The predicted structural benefit depends on the assumed",
    "potency anchor: the authors show it falls below 0.1 mm once IC50,deg",
    "reaches about 10 ug/mL, the low end of the in vitro range.",
    sep = " "
  )
  reference <- paste(
    "Soheili M, Gilzad Kohan H (2026).",
    "A mechanistic quantitative systems pharmacology framework for",
    "glucosamine sulfate in knee osteoarthritis: linking exposure, cartilage",
    "biology, and clinical outcomes. J Pharm Pharm Sci 29:16471.",
    "doi:10.3389/jpps.2026.16471. PMID 42964955. PMCID PMC13720903.",
    "Equations: Methods 'Module A' to 'Module C' and Supplementary Appendix",
    "S1.1-S1.3. Parameter values: Table 4 and Supplementary Appendix S1.",
    "Implementation details (time base, reference scaling, bounds and the",
    "virtual-population variability) from the authors' MATLAB code,",
    "https://github.com/hamedgilzadkohan/glucosamine-qsp (commit 9d84db2):",
    "simulate_glucosamine.m, M01_model_structure.m, M04_set_parameters.m and",
    "M09_virtual_population.m.",
    sep = " "
  )
  vignette <- "Soheili_2026_glucosamine"

  units <- list(
    time = "week",
    dosing = "mg/day (the steady-state daily glucosamine dose, supplied as the covariate DOSE_GLUCOSAMINE_MGD; the model consumes no rxode2 dose events)",
    concentration = "ug/mL (csyn, the effective steady-state synovial glucosamine concentration; outputs are jsw in mm and womacpain on the 0-100 normalized WOMAC pain scale)"
  )

  covariateData <- list(
    DOSE_GLUCOSAMINE_MGD = list(
      description = "Once-daily oral glucosamine dose, in mg/day; 0 for placebo.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the steady-state reference scaling Csyn = 0.30 * (F / 0.22) * (DOSE_GLUCOSAMINE_MGD / 1500) ug/mL (Methods 'Module A: pharmacokinetics'; Supplementary Appendix S1.1; simulate_glucosamine.m). Calibration and validation trials used 1500 mg/day; the translational simulations used 250-3000 mg/day. Constant within a subject: the model has no PK time course, so a dose change takes effect instantly. Placebo is DOSE_GLUCOSAMINE_MGD = 0 (the code sets F = 0, which is equivalent).",
      source_name = "dose_mg (simulate_glucosamine.m); 'Dose' (Module A equation)"
    ),
    FORM_GLUCOSAMINE_HYDROCHLORIDE = list(
      description = "Glucosamine salt form: 1 = glucosamine hydrochloride, 0 = crystalline glucosamine sulfate.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (crystalline glucosamine sulfate)",
      notes = "Selects the oral bioavailability: F = 0.22 for the sulfate and 0.11 for the hydrochloride (Table 4; Methods 'Module A'), an assumed two-fold difference the authors note is not firmly established (Table 7 tests equal F). Ignored when DOSE_GLUCOSAMINE_MGD = 0. GAIT 2006 used the hydrochloride; Reginster 2001, Pavelka 2002 and GUIDE 2007 the crystalline sulfate.",
      source_name = "formulation = 'sulfate' / 'HCl' (simulate_glucosamine.m)"
    )
  )

  # Both the state and the joint-space-width output are cartilage-model
  # quantities with no canonical compartment role; womacpain is the
  # registered WOMAC pain subscale output, here on the 0-100 normalized scale.
  paper_specific_compartments <- c("gag", "jsw")
  paper_specific_parameters <- c("ceff_ref", "pow_jsw", "lfsulfate", "pain0")

  compartmentData <- list(
    gag = list(
      analyte = "glycosaminoglycan (articular cartilage matrix)",
      units = "fraction of the healthy reference content",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1997L,
    n_studies = 3L,
    age_range = "adults (not tabulated in the source)",
    disease_state = "Knee osteoarthritis (Kellgren-Lawrence grade >= 2 by the review's inclusion criteria)",
    dose_range = "1500 mg/day oral glucosamine (crystalline sulfate in Reginster 2001 and Pavelka 2002; hydrochloride in GAIT 2006) or placebo",
    regions = "Europe (Reginster 2001, Pavelka 2002) and USA (GAIT 2006)",
    notes = paste(
      "Calibrated to 18 published trial-arm MEANS, not to individual data:",
      "joint space width change at years 1 and 3 in each arm of Reginster",
      "2001 (n = 212) and Pavelka 2002 (n = 202), and WOMAC pain at baseline",
      "and weeks 4, 8, 16 and 24 in the placebo and glucosamine",
      "hydrochloride arms of GAIT 2006 (n = 1583 randomized) (Table 1;",
      "Table 5). n_subjects is the sum of the three calibration trials'",
      "randomized totals. External validation: GUIDE 2007 (n = 318, 6",
      "months, crystalline glucosamine sulfate). Exploratory comparison:",
      "MOVES 2015 (chondroitin + glucosamine hydrochloride, no placebo arm).",
      "Demographics of the trials are not tabulated in the source."
    )
  )

  ini({
    # Estimated parameters (Table 4 'Estimated parameters (from calibration)';
    # the authors' code carries the same estimates to six decimals).
    lksyn <- log(0.175258)
    label("Log GAG synthesis rate constant ksyn; paper: ksyn (1/year)") # Table 4 'ksyn' = 0.1753 year-1 (95% CI 0.0932-0.2000); M04_set_parameters.m k_syn = 0.175258
    lkdeg <- log(0.207263)
    label("Log first-order GAG degradation rate constant kdeg; paper: kdeg (1/year)") # Table 4 'kdeg' = 0.2073 year-1 (95% CI 0.1127-0.2402); M04_set_parameters.m k_deg = 0.207263
    limax_deg <- log(1)
    label("Log maximum fractional inhibition of GAG degradation; paper: Imax,deg, estimated at its upper bound of 1 (fraction)") # Table 4 'Imax,deg' = 1.0000 (95% CI 0.6348-1.0000); M04_set_parameters.m Imax_deg = 1.000000
    pain0 <- 46.651892
    label("Baseline WOMAC pain score; paper: Pain0; WOMAC points on the 0-100 scale (unitless)") # Table 4 'Pain0' = 46.65 (95% CI 40.49-46.97); M04_set_parameters.m Pain_0 = 46.651892
    lpmax <- log(17.624509)
    label("Log maximum placebo response on WOMAC pain; paper: Pmax; WOMAC points on the 0-100 scale (unitless)") # Table 4 'Pmax' = 17.62 (95% CI 13.58-22.37); M04_set_parameters.m Pmax = 17.624509

    # Fixed (assumed) pharmacokinetic and potency parameters
    lfsulfate <- fixed(log(0.22))
    label("Log oral bioavailability of crystalline glucosamine sulfate; paper: Fsulfate (fraction)") # Table 4 'Fsulfate' = 0.22, assumed
    lfdepot_glucosamine_hydrochloride <- fixed(log(0.11))
    label("Log oral bioavailability of glucosamine hydrochloride; paper: FHCl (fraction)") # Table 4 'FHCl' = 0.11, assumed
    ceff_ref <- fixed(0.30)
    label("Effective synovial concentration at 1500 mg/day of crystalline sulfate (F = 0.22); paper: Ceff,ref (ug/mL)") # Model calibration 'Ceff,ref = 0.30 ug/mL' fixed; Supplementary Appendix S1.1 'Ceff = 0.30 x (F/0.22) x (Dose/1500)'; simulate_glucosamine.m C_eff_reference = 0.30
    ic50_deg <- fixed(3.0)
    label("Synovial concentration for half-maximal inhibition of GAG degradation; paper: IC50,deg (ug/mL)") # Table 4 'IC50,deg' = 3.0 ug/mL, assumed potency anchor
    emax_syn <- fixed(0.15)
    label("Maximum fractional stimulation of GAG synthesis; paper: Emax,syn (fraction)") # Table 4 'Emax,syn' = 0.15, fixed
    ec50_syn <- fixed(2.0)
    label("Synovial concentration for half-maximal stimulation of GAG synthesis; paper: EC50,syn (ug/mL)") # Table 4 'EC50,syn' = 2.0 ug/mL, fixed

    # Fixed cartilage and clinical-outcome parameters
    rbase_gag <- fixed(0.95)
    label("Initial GAG content, normalized to the healthy reference; paper: GAG0 (fraction)") # Table 4 'GAG0' = 0.95, assumed (mild OA)
    rbase_jsw <- fixed(4.2)
    label("Baseline joint space width; paper: JSW0 (mm)") # Table 4 'JSW0' = 4.2 mm (Reginster 2001; Pavelka 2002)
    pow_jsw <- fixed(1.0)
    label("Exponent of the JSW-GAG power relationship; paper: gamma (unitless)") # Table 4 'gamma' = 1.0, fixed (linear)
    kon_placebo <- fixed(0.02)
    label("Onset rate constant of the placebo response on pain; paper: kpl (1/day)") # Table 4 'kpl' = 0.02 day-1, fixed
    slope_pain_struct <- fixed(150)
    label("WOMAC pain increase per unit of GAG lost from baseline; paper: alpha_struct; WOMAC points per unit fraction of GAG (unitless)") # Table 4 'alpha_struct' = 150 WOMAC points/fraction GAG, fixed
    emax_pain <- fixed(5.0)
    label("Maximum direct analgesic effect on WOMAC pain; paper: beta_drug; WOMAC points on the 0-100 scale (unitless)") # Table 4 'beta_drug' = 5.0 WOMAC points, assumed
    ec50_pain <- fixed(3.0)
    label("Synovial concentration for half-maximal direct analgesic effect; paper: EC50,pain (ug/mL)") # Table 4 'EC50,pain' = 3.0 ug/mL, assumed

    # Assumed virtual-population variability, M09_virtual_population.m
    # 'iiv_cv' (Results 'Internal validation': CVs 15-50 percent). Log-normal
    # parameters: omega^2 = log(1 + CV^2). Normal parameters: additive eta
    # with SD = CV * typical value. None was estimated.
    etalksyn ~ fixed(0.1484200051) # M09 k_syn CV 40 percent, lognormal
    etalkdeg ~ fixed(0.1484200051) # M09 k_deg CV 40 percent, lognormal
    etalimax_deg ~ fixed(0.08617769624) # M09 Imax_deg CV 30 percent, lognormal
    etarbase_gag ~ fixed(0.02030625) # M09 GAG_0 CV 15 percent, normal: SD = 0.15 x 0.95 = 0.1425
    etapain0 ~ fixed(136.0249392) # M09 Pain_0 CV 25 percent, normal: SD = 0.25 x 46.651892 = 11.663
    etalpmax ~ fixed(0.2231435513) # M09 Pmax CV 50 percent, lognormal
    etalfsulfate ~ fixed(0.1155583406) # M09 F_sulfate CV 35 percent, lognormal
    etalfdepot_glucosamine_hydrochloride ~ fixed(0.1155583406) # M09 F_HCl CV 35 percent, lognormal

    # Observation model (Methods 'Model calibration', 'Observation Model')
    addSd_jsw <- fixed(0.08)
    label("Additive residual SD of joint space width; paper: sigma_JSW (mm)") # Model calibration 'sigma_JSW = 0.08 mm'
    addSd_womacpain <- fixed(5.0)
    label("Additive residual SD of WOMAC pain; paper: sigma_Pain; WOMAC points on the 0-100 scale (unitless)") # Model calibration 'sigma_Pain = 5.0 WOMAC points'
  })

  model({
    # Individual parameters with the bounds the authors' virtual-population
    # generator applies (M09 generate_virtual_population). At the typical
    # values none of the bounds binds.
    ksyn_y <- exp(lksyn + etalksyn)
    kdeg_y <- exp(lkdeg + etalkdeg)
    # M09: OA requires net degradation, so a draw with kdeg <= ksyn is reset
    # to kdeg = 1.2 * ksyn.
    if (kdeg_y <= ksyn_y) {
      kdeg_y <- 1.2 * ksyn_y
    }
    imax_deg <- min(max(exp(limax_deg + etalimax_deg), 0.05), 1)
    gag0_i <- min(max(rbase_gag + etarbase_gag, 0.70), 1.05)
    pain0_i <- min(max(pain0 + etapain0, 20), 80)
    pmax <- exp(lpmax + etalpmax)
    fsulfate <- min(max(exp(lfsulfate + etalfsulfate), 0.05), 0.50)
    fdepot_glucosamine_hydrochloride <- min(max(exp(lfdepot_glucosamine_hydrochloride + etalfdepot_glucosamine_hydrochloride), 0.03), 0.30)

    # The code works in weeks with 52 weeks per year and 7 days per week
    # (simulate_glucosamine.m: k_syn / 52, time_days = weeks * 7).
    ksyn <- ksyn_y / 52
    kdeg <- kdeg_y / 52
    tday <- t * 7

    # Module A: steady-state effective synovial concentration by reference
    # scaling (Supplementary Appendix S1.1; simulate_glucosamine.m). The
    # 0.22 and 1500 are the reference bioavailability and dose of the
    # scaling, not the individual's F.
    fbio <- fsulfate * (1 - FORM_GLUCOSAMINE_HYDROCHLORIDE) + fdepot_glucosamine_hydrochloride * FORM_GLUCOSAMINE_HYDROCHLORIDE
    csyn <- ceff_ref * (fbio / 0.22) * (DOSE_GLUCOSAMINE_MGD / 1500)

    # Module B: GAG turnover (Methods equation; Supplementary Appendix S1.2).
    # The code bounds the inhibition to [0, 0.99].
    esyn <- 1 + emax_syn * csyn / (ec50_syn + csyn)
    idrug <- min(max(imax_deg * csyn / (ic50_deg + csyn), 0), 0.99)

    gag(0) <- gag0_i
    d/dt(gag) <- ksyn * esyn - kdeg * (1 - idrug) * gag

    # simulate_glucosamine.m holds GAG within [0.50, 1.05] at every step.
    # With covariates constant within a subject the trajectory is monotone
    # from gag0_i (itself within the bounds), so bounding the solution is the
    # same as bounding each step, without the discontinuous ODE right-hand
    # side that stalls the solver at a bound.
    gag_b <- min(max(gag, 0.50), 1.05)

    # Module C: joint space width (Methods equation; Appendix S1.3).
    jsw <- rbase_jsw * (gag_b / gag0_i)^pow_jsw
    jswcfb <- jsw - rbase_jsw

    # Module C: WOMAC pain, 0-100 normalized scale (Methods equation;
    # Appendix S1.3); the code bounds it to [0, 100].
    pain_struct <- slope_pain_struct * max(0, gag0_i - gag_b)
    pain_placebo <- pmax * (1 - exp(-kon_placebo * tday))
    pain_drug <- emax_pain * csyn / (ec50_pain + csyn)
    womacpain <- min(max(pain0_i + pain_struct - pain_placebo - pain_drug, 0), 100)

    jsw ~ add(addSd_jsw)
    womacpain ~ add(addSd_womacpain)
  })
}
