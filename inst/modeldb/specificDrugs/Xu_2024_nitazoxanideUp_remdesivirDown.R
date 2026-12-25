Xu_2024_nitazoxanideUp_remdesivirDown <- function() {
  description <- paste(
    "In vitro (Vero E6 cells, SARS-CoV-2). Two-way pharmacodynamic (TWPD)",
    "model of the static nitazoxanide + remdesivir combination, Model B:",
    "nitazoxanide is the assumed upstream drug and remdesivir the assumed",
    "downstream drug. The combined percent inhibition of infection is the",
    "nitazoxanide monotherapy sigmoid Emax effect plus a remdesivir sigmoid",
    "Emax effect whose maximum is the efficacy nitazoxanide leaves",
    "(1 - E_nitazoxanide) and whose IC50 and Hill coefficient are",
    "non-mechanistic functions of the nitazoxanide concentration (Xu 2024",
    "Equations 1-3 and Supplementary Figure S4D-F). Algebraic model with no",
    "ODE: both concentrations enter as covariates. The IC50 and Hill functions",
    "were fitted over 0-5 uM nitazoxanide and are held at their 5 uM values",
    "above that; the published cubic for the remdesivir Hill coefficient is",
    "negative between about 2.8 and 4.7 uM nitazoxanide. No residual error",
    "was reported, so addSd is fixed at 0. Competing direction:",
    "Xu_2024_remdesivirUp_nitazoxanideDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S4D-F; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_NITAZOXANIDE_UM = list(
      description = "Static in-vitro nitazoxanide concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 4A). Drives the nitazoxanide monotherapy effect and, through min(CONC_NITAZOXANIDE_UM, 5), the remdesivir IC50 and Hill functions. Set to 0 for remdesivir alone.",
      source_name = "C_N (Supplementary Figure S4)"
    ),
    CONC_REMDESIVIR_UM = list(
      description = "Static in-vitro remdesivir concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 4A). Set to 0 for nitazoxanide alone.",
      source_name = "C_R / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_remdesivir_amp",
    "ic50_remdesivir_int",
    "ic50_remdesivir_kconc"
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
    # Nitazoxanide monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the remdesivir Emax through
    # Equation 3.
    emax_nitazoxanide <- 1
    label("Maximal fractional inhibition by nitazoxanide alone (fraction)") # Supplementary Table S9 row 'Arbidol 0 uM' Emax = 1; Supplementary Figure S4D '1 x C_N^1.917'
    ic50_nitazoxanide <- 6.634
    label("Nitazoxanide monotherapy IC50 (uM)") # Supplementary Figure S4D; Supplementary Table S7 row 'Remdesivir 0 uM' first column = 6.634
    hill_nitazoxanide <- 1.917
    label("Nitazoxanide monotherapy Hill coefficient (unitless)") # Supplementary Figure S4D; Supplementary Table S7 row 'Remdesivir 0 uM' second column = 1.917

    # Remdesivir IC50 as an exponential decay in C_N, Supplementary Figure S4E
    # (R2 = 0.980).
    ic50_remdesivir_int <- 3.13
    label("Remdesivir IC50 asymptote at high nitazoxanide (uM)") # Supplementary Figure S4E, IC50,R = 13.94 exp(-1.53 C_N) + 3.13
    ic50_remdesivir_amp <- 13.94
    label("Remdesivir IC50 decay amplitude (uM)") # Supplementary Figure S4E, 13.94
    ic50_remdesivir_kconc <- 1.53
    label("Decay constant of the remdesivir IC50 in nitazoxanide concentration (1/uM)") # Supplementary Figure S4E, exp(-1.53 C_N)

    # Remdesivir Hill coefficient as a cubic in C_N, Supplementary Figure S4
    # right-hand panel C (R2 = 0.984).
    hill_remdesivir_int <- 2.74
    label("Remdesivir Hill coefficient, cubic intercept (unitless)") # Supplementary Figure S4 right-hand panel C, n_R = 0.40 C_N^3 - 2.82 C_N^2 + 3.78 C_N + 2.74
    hill_remdesivir_slope <- 3.78
    label("Remdesivir Hill coefficient, linear coefficient in C_N (1/uM)") # Supplementary Figure S4 right-hand panel C, 3.78 C_N
    hill_remdesivir_quad <- -2.82
    label("Remdesivir Hill coefficient, quadratic coefficient in C_N (1/uM^2)") # Supplementary Figure S4 right-hand panel C, -2.82 C_N^2
    hill_remdesivir_cub <- 0.40
    label("Remdesivir Hill coefficient, cubic coefficient in C_N (1/uM^3)") # Supplementary Figure S4 right-hand panel C, 0.40 C_N^3

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_NITAZOXANIDE_UM, 0)
    cdown <- max(CONC_REMDESIVIR_UM, 0)

    # Equation 2: upstream (nitazoxanide) efficacy in the absence of remdesivir.
    eff_up <- emax_nitazoxanide * cup^hill_nitazoxanide / (ic50_nitazoxanide^hill_nitazoxanide + cup^hill_nitazoxanide)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S4E-F, fitted to the downstream parameters estimated
    # at 0-5 uM nitazoxanide (Supplementary Table S6); at 10 uM they were not
    # identifiable, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_remdesivir_int + ic50_remdesivir_amp * exp(-ic50_remdesivir_kconc * cfit)
    hill_down <- hill_remdesivir_int + hill_remdesivir_slope * cfit + hill_remdesivir_quad * cfit^2 + hill_remdesivir_cub * cfit^3

    # Equation 3: downstream (remdesivir) efficacy in the presence of
    # nitazoxanide. The guard keeps a zero remdesivir concentration at zero
    # effect where the published Hill cubic is negative.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 4A and 4H.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
