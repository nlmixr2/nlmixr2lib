Xu_2024_nitazoxanideUp_umifenovirDown <- function() {
  description <- paste(
    "In vitro (Vero E6 cells, SARS-CoV-2). Two-way pharmacodynamic (TWPD)",
    "model of the static nitazoxanide + umifenovir (arbidol) combination,",
    "Model B: nitazoxanide is the assumed upstream drug and umifenovir the",
    "assumed downstream drug. The combined percent inhibition of infection is",
    "the nitazoxanide monotherapy sigmoid Emax effect plus a umifenovir",
    "sigmoid Emax effect whose maximum is the efficacy nitazoxanide leaves",
    "(1 - E_nitazoxanide) and whose IC50 and Hill coefficient are",
    "non-mechanistic functions of the nitazoxanide concentration (Xu 2024",
    "Equations 1-3 and Supplementary Figure S5D-F). Algebraic model with no",
    "ODE: both concentrations enter as covariates. The IC50 and Hill functions",
    "were fitted over 0-5 uM nitazoxanide and are held at their 5 uM values",
    "above that. No residual error was reported, so addSd is fixed at 0.",
    "Competing direction: Xu_2024_umifenovirUp_nitazoxanideDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S5D-F; authors' code at",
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
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 5A). Drives the nitazoxanide monotherapy effect and, through min(CONC_NITAZOXANIDE_UM, 5), the umifenovir IC50 and Hill functions. Set to 0 for umifenovir alone.",
      source_name = "C_N (Supplementary Figure S5)"
    ),
    CONC_UMIFENOVIR_UM = list(
      description = "Static in-vitro umifenovir (arbidol) concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 5A). Set to 0 for nitazoxanide alone.",
      source_name = "C_A, arbidol / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_umifenovir_amp",
    "ic50_umifenovir_int",
    "ic50_umifenovir_kconc"
  )

  population <- list(
    species = "in vitro (Vero E6 African green monkey kidney cells; SARS-CoV-2)",
    n_subjects = 36L,
    n_studies = 1L,
    system = "Vero E6 cells infected with SARS-CoV-2; 6 x 6 static concentration matrix of nitazoxanide and umifenovir (arbidol), data of Bobrowski et al. 2021 reproduced in Xu 2024 Figure 5A.",
    disease_state = "in vitro SARS-CoV-2 infection",
    dose_range = "nitazoxanide 0-10 uM x umifenovir 0-10 uM, static",
    notes = "n_subjects counts the 36 cells of the dose-response matrix; one combined-efficacy value per cell was modelled. Fitting by least squares in Python (lmfit). The paper uses the trade name arbidol; umifenovir is the INN."
  )

  ini({
    # Nitazoxanide monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the umifenovir Emax through
    # Equation 3.
    emax_nitazoxanide <- 1
    label("Maximal fractional inhibition by nitazoxanide alone (fraction)") # Supplementary Table S9 row 'Arbidol 0 uM' Emax = 1; Supplementary Figure S5D '1 x C_N^1.917'
    ic50_nitazoxanide <- 6.634
    label("Nitazoxanide monotherapy IC50 (uM)") # Supplementary Figure S5D; Supplementary Table S9 row 'Arbidol 0 uM' IC50 = 6.634
    hill_nitazoxanide <- 1.917
    label("Nitazoxanide monotherapy Hill coefficient (unitless)") # Supplementary Figure S5D; Supplementary Table S9 row 'Arbidol 0 uM' n = 1.917

    # Umifenovir IC50 as an exponential decay in C_N, Supplementary Figure
    # S5E (R2 = 0.972).
    ic50_umifenovir_int <- 6.11
    label("Umifenovir IC50 asymptote at high nitazoxanide (uM)") # Supplementary Figure S5E, IC50,A = 6.10 exp(-2.56 C_N) + 6.11
    ic50_umifenovir_amp <- 6.10
    label("Umifenovir IC50 decay amplitude (uM)") # Supplementary Figure S5E, 6.10
    ic50_umifenovir_kconc <- 2.56
    label("Decay constant of the umifenovir IC50 in nitazoxanide concentration (1/uM)") # Supplementary Figure S5E, exp(-2.56 C_N)

    # Umifenovir Hill coefficient as a quadratic in C_N, Supplementary Figure
    # S5 right-hand panel C (R2 = 0.46).
    hill_umifenovir_int <- 3.92
    label("Umifenovir Hill coefficient, quadratic intercept (unitless)") # Supplementary Figure S5 right-hand panel C, n_A = -0.48 C_N^2 + 2.17 C_N + 3.92
    hill_umifenovir_slope <- 2.17
    label("Umifenovir Hill coefficient, linear coefficient in C_N (1/uM)") # Supplementary Figure S5 right-hand panel C, 2.17 C_N
    hill_umifenovir_quad <- -0.48
    label("Umifenovir Hill coefficient, quadratic coefficient in C_N (1/uM^2)") # Supplementary Figure S5 right-hand panel C, -0.48 C_N^2

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_NITAZOXANIDE_UM, 0)
    cdown <- max(CONC_UMIFENOVIR_UM, 0)

    # Equation 2: upstream (nitazoxanide) efficacy in the absence of umifenovir.
    eff_up <- emax_nitazoxanide * cup^hill_nitazoxanide / (ic50_nitazoxanide^hill_nitazoxanide + cup^hill_nitazoxanide)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S5E-F, fitted to the downstream parameters estimated
    # at 0-5 uM nitazoxanide (Supplementary Table S8); at 10 uM they were not
    # identifiable, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_umifenovir_int + ic50_umifenovir_amp * exp(-ic50_umifenovir_kconc * cfit)
    hill_down <- hill_umifenovir_int + hill_umifenovir_slope * cfit + hill_umifenovir_quad * cfit^2

    # Equation 3: downstream (umifenovir) efficacy in the presence of nitazoxanide.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 5A and 5H.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
