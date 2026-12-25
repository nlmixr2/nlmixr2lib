Xu_2024_remdesivirUp_nitazoxanideDown <- function() {
  description <- paste(
    "In vitro (Vero E6 cells, SARS-CoV-2). Two-way pharmacodynamic (TWPD)",
    "model of the static nitazoxanide + remdesivir combination, Model A:",
    "remdesivir is the assumed upstream drug and nitazoxanide the assumed",
    "downstream drug. The combined percent inhibition of infection is the",
    "remdesivir monotherapy sigmoid Emax effect plus a nitazoxanide sigmoid",
    "Emax effect whose maximum is the efficacy remdesivir leaves",
    "(1 - E_remdesivir) and whose IC50 and Hill coefficient are",
    "non-mechanistic functions of the remdesivir concentration (Xu 2024",
    "Equations 1-3 and Supplementary Figure S4A-C). Algebraic model with no",
    "ODE: both concentrations enter as covariates. The IC50 and Hill functions",
    "were fitted over 0-5 uM remdesivir and are held at their 5 uM values",
    "above that. No residual error was reported, so addSd is fixed at 0.",
    "Competing direction: Xu_2024_nitazoxanideUp_remdesivirDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S4A-C; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_REMDESIVIR_UM = list(
      description = "Static in-vitro remdesivir concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 4A). Drives the remdesivir monotherapy effect and, through min(CONC_REMDESIVIR_UM, 5), the nitazoxanide IC50 and Hill functions. Set to 0 for nitazoxanide alone.",
      source_name = "C_R (Supplementary Figure S4)"
    ),
    CONC_NITAZOXANIDE_UM = list(
      description = "Static in-vitro nitazoxanide concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 4A). Set to 0 for remdesivir alone.",
      source_name = "C_N / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_nitazoxanide_amp",
    "ic50_nitazoxanide_c50",
    "ic50_nitazoxanide_hill",
    "ic50_remdesivir"
  )

  population <- list(
    species = "in vitro (Vero E6 African green monkey kidney cells; SARS-CoV-2)",
    n_subjects = 36L,
    n_studies = 1L,
    system = "Vero E6 cells infected with SARS-CoV-2; 6 x 6 static concentration matrix of nitazoxanide and remdesivir, data of Bobrowski et al. 2021 reproduced in Xu 2024 Figure 4A.",
    disease_state = "in vitro SARS-CoV-2 infection",
    dose_range = "nitazoxanide 0-10 uM x remdesivir 0-10 uM, static",
    notes = "n_subjects counts the 36 cells of the dose-response matrix; one combined-efficacy value per cell was modelled. Fitting by least squares in Python (lmfit)."
  )

  ini({
    # Remdesivir monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the nitazoxanide Emax through
    # Equation 3.
    emax_remdesivir <- 1
    label("Maximal fractional inhibition by remdesivir alone (fraction)") # Supplementary Table S6 row 'Nitazoxanide 0 uM' Emax,R = 1; Supplementary Figure S4A '1 x C_R^3.626'
    ic50_remdesivir <- 8.934
    label("Remdesivir monotherapy IC50 (uM)") # Supplementary Figure S4A; Supplementary Table S6 row 'Nitazoxanide 0 uM' IC50,R = 8.934
    hill_remdesivir <- 3.626
    label("Remdesivir monotherapy Hill coefficient (unitless)") # Supplementary Figure S4A; Supplementary Table S6 row 'Nitazoxanide 0 uM' n_R = 3.626

    # Nitazoxanide IC50 as a decreasing sigmoid in C_R, Supplementary Figure
    # S4B (R2 = 0.951).
    ic50_nitazoxanide_int <- 6.96
    label("Nitazoxanide IC50 without remdesivir, upper plateau (uM)") # Supplementary Figure S4B, IC50,N = 6.96 - ...
    ic50_nitazoxanide_amp <- 3.66
    label("Nitazoxanide IC50 sigmoid decrease (uM)") # Supplementary Figure S4B, 3.66 C_R^3.26
    ic50_nitazoxanide_c50 <- 1.07
    label("Remdesivir concentration at the half-maximal nitazoxanide IC50 change (uM)") # Supplementary Figure S4B, 1.07^3.26
    ic50_nitazoxanide_hill <- 3.26
    label("Exponent of the nitazoxanide IC50 sigmoid (unitless)") # Supplementary Figure S4B, exponent 3.26

    # Nitazoxanide Hill coefficient as an exponential decay in C_R,
    # Supplementary Figure S4C (R2 = 0.962).
    hill_nitazoxanide_int <- 1.02
    label("Nitazoxanide Hill coefficient asymptote at high remdesivir (unitless)") # Supplementary Figure S4C, n_N = 0.89 exp(-2.99 C_R) + 1.02
    hill_nitazoxanide_amp <- 0.89
    label("Nitazoxanide Hill-coefficient decay amplitude (unitless)") # Supplementary Figure S4C, 0.89
    hill_nitazoxanide_kconc <- 2.99
    label("Decay constant of the nitazoxanide Hill coefficient in remdesivir concentration (1/uM)") # Supplementary Figure S4C, exp(-2.99 C_R)

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_REMDESIVIR_UM, 0)
    cdown <- max(CONC_NITAZOXANIDE_UM, 0)

    # Equation 2: upstream (remdesivir) efficacy in the absence of nitazoxanide.
    eff_up <- emax_remdesivir * cup^hill_remdesivir / (ic50_remdesivir^hill_remdesivir + cup^hill_remdesivir)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S4B-C, fitted to the downstream parameters estimated
    # at 0-5 uM remdesivir (Supplementary Table S7); at 10 uM they were not
    # identifiable, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_nitazoxanide_int - ic50_nitazoxanide_amp * cfit^ic50_nitazoxanide_hill / (ic50_nitazoxanide_c50^ic50_nitazoxanide_hill + cfit^ic50_nitazoxanide_hill)
    hill_down <- hill_nitazoxanide_int + hill_nitazoxanide_amp * exp(-hill_nitazoxanide_kconc * cfit)

    # Equation 3: downstream (nitazoxanide) efficacy in the presence of remdesivir.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 4A and 4D.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
