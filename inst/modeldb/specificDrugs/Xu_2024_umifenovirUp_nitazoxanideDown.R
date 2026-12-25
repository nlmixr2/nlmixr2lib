Xu_2024_umifenovirUp_nitazoxanideDown <- function() {
  description <- paste(
    "In vitro (Vero E6 cells, SARS-CoV-2). Two-way pharmacodynamic (TWPD)",
    "model of the static nitazoxanide + umifenovir (arbidol) combination,",
    "Model A: umifenovir is the assumed upstream drug and nitazoxanide the",
    "assumed downstream drug. The combined percent inhibition of infection is",
    "the umifenovir monotherapy sigmoid Emax effect plus a nitazoxanide sigmoid",
    "Emax effect whose maximum is the efficacy umifenovir leaves",
    "(1 - E_umifenovir) and whose IC50 and Hill coefficient are",
    "non-mechanistic functions of the umifenovir concentration (Xu 2024",
    "Equations 1-3 and Supplementary Figure S5A-C). Algebraic model with no",
    "ODE: both concentrations enter as covariates. The IC50 and Hill functions",
    "were fitted over 0-5 uM umifenovir and are held at their 5 uM values",
    "above that. No residual error was reported, so addSd is fixed at 0.",
    "Competing direction: Xu_2024_nitazoxanideUp_umifenovirDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S5A-C; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_UMIFENOVIR_UM = list(
      description = "Static in-vitro umifenovir (arbidol) concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 5A). Drives the umifenovir monotherapy effect and, through min(CONC_UMIFENOVIR_UM, 5), the nitazoxanide IC50 and Hill functions. Set to 0 for nitazoxanide alone.",
      source_name = "C_A, arbidol (Supplementary Figure S5)"
    ),
    CONC_NITAZOXANIDE_UM = list(
      description = "Static in-vitro nitazoxanide concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.625, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 5A). Set to 0 for umifenovir alone.",
      source_name = "C_N / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_nitazoxanide_quad",
    "ic50_nitazoxanide_slope",
    "ic50_umifenovir"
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
    # Umifenovir monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the nitazoxanide Emax through
    # Equation 3.
    emax_umifenovir <- 1
    label("Maximal fractional inhibition by umifenovir alone (fraction)") # Supplementary Table S8 row 'Nitazoxanide 0 uM' Emax,A = 1; Supplementary Figure S5A '1 x C_A^2.843'
    ic50_umifenovir <- 12.2
    label("Umifenovir monotherapy IC50 (uM)") # Supplementary Figure S5A; Supplementary Table S8 row 'Nitazoxanide 0 uM' IC50,A = 12.2
    hill_umifenovir <- 2.843
    label("Umifenovir monotherapy Hill coefficient (unitless)") # Supplementary Figure S5A; Supplementary Table S8 row 'Nitazoxanide 0 uM' n_A = 2.843

    # Nitazoxanide IC50 as a quadratic in C_A, Supplementary Figure S5B
    # (R2 = 0.861).
    ic50_nitazoxanide_int <- 7.38
    label("Nitazoxanide IC50, quadratic intercept (uM)") # Supplementary Figure S5B, IC50,N = -0.37 C_A^2 + 1.17 C_A + 7.38
    ic50_nitazoxanide_slope <- 1.17
    label("Nitazoxanide IC50, linear coefficient in C_A (unitless)") # Supplementary Figure S5B, 1.17 C_A
    ic50_nitazoxanide_quad <- -0.37
    label("Nitazoxanide IC50, quadratic coefficient in C_A (1/uM)") # Supplementary Figure S5B, -0.37 C_A^2

    # Nitazoxanide Hill coefficient as an exponential decay in C_A,
    # Supplementary Figure S5C (R2 = 0.934).
    hill_nitazoxanide_int <- 1.27
    label("Nitazoxanide Hill coefficient asymptote at high umifenovir (unitless)") # Supplementary Figure S5C, n_N = 0.68 exp(-1.39 C_A) + 1.27
    hill_nitazoxanide_amp <- 0.68
    label("Nitazoxanide Hill-coefficient decay amplitude (unitless)") # Supplementary Figure S5C, 0.68
    hill_nitazoxanide_kconc <- 1.39
    label("Decay constant of the nitazoxanide Hill coefficient in umifenovir concentration (1/uM)") # Supplementary Figure S5C, exp(-1.39 C_A)

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_UMIFENOVIR_UM, 0)
    cdown <- max(CONC_NITAZOXANIDE_UM, 0)

    # Equation 2: upstream (umifenovir) efficacy in the absence of nitazoxanide.
    eff_up <- emax_umifenovir * cup^hill_umifenovir / (ic50_umifenovir^hill_umifenovir + cup^hill_umifenovir)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S5B-C, fitted to the downstream parameters estimated
    # at 0-5 uM umifenovir (Supplementary Table S9); at 10 uM the fit did not
    # converge, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_nitazoxanide_int + ic50_nitazoxanide_slope * cfit + ic50_nitazoxanide_quad * cfit^2
    hill_down <- hill_nitazoxanide_int + hill_nitazoxanide_amp * exp(-hill_nitazoxanide_kconc * cfit)

    # Equation 3: downstream (nitazoxanide) efficacy in the presence of umifenovir.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 5A and 5D.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
