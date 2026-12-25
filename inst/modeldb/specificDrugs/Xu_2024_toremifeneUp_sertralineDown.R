Xu_2024_toremifeneUp_sertralineDown <- function() {
  description <- paste(
    "In vitro (Huh7 cells, Ebola virus). Two-way pharmacodynamic (TWPD) model",
    "of the static sertraline + toremifene combination, Model A: toremifene is",
    "the assumed upstream drug and sertraline the assumed downstream drug. The",
    "combined percent inhibition of infection is the toremifene monotherapy",
    "sigmoid Emax effect plus a sertraline sigmoid Emax effect whose maximum is",
    "the efficacy toremifene leaves (1 - E_toremifene) and whose IC50 and Hill",
    "coefficient are non-mechanistic functions of the toremifene concentration",
    "(Xu 2024 Equations 1-3 and Supplementary Figure S3A-C). Algebraic model",
    "with no ODE: both concentrations enter as covariates. The IC50 and Hill",
    "functions were fitted over 0-5 uM toremifene, the full tested range; they",
    "are held at their 5 uM values above that. No residual error was reported,",
    "so addSd is fixed at 0. Competing direction:",
    "Xu_2024_sertralineUp_toremifeneDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S3A-C; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_TOREMIFENE_UM = list(
      description = "Static in-vitro toremifene concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.31, 0.63, 1.25, 2.5 and 5 uM (Xu 2024 Figure 3A). Drives the toremifene monotherapy effect and, through min(CONC_TOREMIFENE_UM, 5), the sertraline IC50 and Hill functions. Set to 0 for sertraline alone.",
      source_name = "C_T (Supplementary Figure S3)"
    ),
    CONC_SERTRALINE_UM = list(
      description = "Static in-vitro sertraline concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 3A). Set to 0 for toremifene alone.",
      source_name = "C_S / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_sertraline_kconc",
    "ic50_toremifene"
  )

  population <- list(
    species = "in vitro (Huh7 human hepatoma cells; Ebola virus)",
    n_subjects = 36L,
    n_studies = 1L,
    system = "Huh7 cells infected with Ebola virus; 6 x 6 static concentration matrix of sertraline and toremifene, data of Dyall et al. 2018 reproduced in Xu 2024 Figure 3A.",
    disease_state = "in vitro Ebola virus infection",
    dose_range = "sertraline 0-10 uM x toremifene 0-5 uM, static",
    notes = "n_subjects counts the 36 cells of the dose-response matrix; one combined-efficacy value per cell was modelled. Fitting by least squares in Python (lmfit)."
  )

  ini({
    # Toremifene monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the sertraline Emax through
    # Equation 3.
    emax_toremifene <- 1
    label("Maximal fractional inhibition by toremifene alone (fraction)") # Supplementary Table S4 row 'Sertraline 0 uM' Emax,T = 1; Supplementary Figure S3A '1 x C_T^1.799'
    ic50_toremifene <- 1.26
    label("Toremifene monotherapy IC50 (uM)") # Supplementary Figure S3A; Supplementary Table S4 row 'Sertraline 0 uM' IC50,T = 1.26
    hill_toremifene <- 1.799
    label("Toremifene monotherapy Hill coefficient (unitless)") # Supplementary Figure S3A; Supplementary Table S4 row 'Sertraline 0 uM' n_T = 1.799

    # Sertraline IC50 as an exponential decay in C_T, Supplementary Figure S3B
    # (R2 = 0.969).
    ic50_sertraline_int <- 0.51
    label("Sertraline IC50 asymptote at high toremifene (uM)") # Supplementary Figure S3B, IC50,S = 2.27 exp(-2.59 C_T) + 0.51
    ic50_sertraline_amp <- 2.27
    label("Sertraline IC50 decay amplitude (uM)") # Supplementary Figure S3B, 2.27
    ic50_sertraline_kconc <- 2.59
    label("Decay constant of the sertraline IC50 in toremifene concentration (1/uM)") # Supplementary Figure S3B, exp(-2.59 C_T)

    # Sertraline Hill coefficient as a cubic in C_T, Supplementary Figure S3C
    # (R2 = 0.961). The figure prints the coefficients against the wrong
    # powers ('-0.52 C^3 + 0.68 C^2 - 0.13 C + 2.03'); the drawn curve, the
    # Supplementary Table S5 points and the authors' fitting function
    # a*x + b*x^2 + c*x^3 + d all give -0.52 C + 0.68 C^2 - 0.13 C^3 + 2.03.
    hill_sertraline_int <- 2.03
    label("Sertraline Hill coefficient, cubic intercept (unitless)") # Supplementary Figure S3C, + 2.03
    hill_sertraline_slope <- -0.52
    label("Sertraline Hill coefficient, linear coefficient in C_T (1/uM)") # Supplementary Figure S3C, -0.52 (printed against C^3; see the note above)
    hill_sertraline_quad <- 0.68
    label("Sertraline Hill coefficient, quadratic coefficient in C_T (1/uM^2)") # Supplementary Figure S3C, 0.68 C^2
    hill_sertraline_cub <- -0.13
    label("Sertraline Hill coefficient, cubic coefficient in C_T (1/uM^3)") # Supplementary Figure S3C, -0.13 (printed against C; see the note above)

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_TOREMIFENE_UM, 0)
    cdown <- max(CONC_SERTRALINE_UM, 0)

    # Equation 2: upstream (toremifene) efficacy in the absence of sertraline.
    eff_up <- emax_toremifene * cup^hill_toremifene / (ic50_toremifene^hill_toremifene + cup^hill_toremifene)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S3B-C, fitted to the downstream parameters estimated
    # at 0-5 uM toremifene (Supplementary Table S5); held at 5 uM above that.
    cfit <- min(cup, 5)
    ic50_down <- ic50_sertraline_int + ic50_sertraline_amp * exp(-ic50_sertraline_kconc * cfit)
    hill_down <- hill_sertraline_int + hill_sertraline_slope * cfit + hill_sertraline_quad * cfit^2 + hill_sertraline_cub * cfit^3

    # Equation 3: downstream (sertraline) efficacy in the presence of toremifene.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 3A and 3D.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
