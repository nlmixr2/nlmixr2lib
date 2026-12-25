Xu_2024_sertralineUp_bepridilDown <- function() {
  description <- paste(
    "In vitro (Huh7 cells, Ebola virus). Two-way pharmacodynamic (TWPD) model",
    "of the static sertraline + bepridil combination, Model B: sertraline is",
    "the assumed upstream drug and bepridil the assumed downstream drug. The",
    "combined percent inhibition of infection is the sertraline monotherapy",
    "sigmoid Emax effect plus a bepridil sigmoid Emax effect whose maximum is",
    "the efficacy sertraline leaves (1 - E_sertraline) and whose IC50 and Hill",
    "coefficient are non-mechanistic functions of the sertraline concentration",
    "(Xu 2024 Equations 1-3 and Supplementary Figure S2D-F). Algebraic model",
    "with no ODE: both concentrations enter as covariates. The IC50 and Hill",
    "functions were fitted over 0-5 uM sertraline and are held at their 5 uM",
    "values above that. No residual error was reported, so addSd is fixed at",
    "0. Competing direction: Xu_2024_bepridilUp_sertralineDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S2D-F; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_SERTRALINE_UM = list(
      description = "Static in-vitro sertraline concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 2A). Drives the sertraline monotherapy effect and, through min(CONC_SERTRALINE_UM, 5), the bepridil IC50 and Hill functions. Set to 0 for bepridil alone.",
      source_name = "C_S (Supplementary Figure S2)"
    ),
    CONC_BEPRIDIL_UM = list(
      description = "Static in-vitro bepridil concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 2A). Set to 0 for sertraline alone.",
      source_name = "C_B / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_bepridil_amp",
    "ic50_bepridil_int",
    "ic50_bepridil_kconc"
  )

  population <- list(
    species = "in vitro (Huh7 human hepatoma cells; Ebola virus)",
    n_subjects = 36L,
    n_studies = 1L,
    system = "Huh7 cells infected with Ebola virus; 6 x 6 static concentration matrix of sertraline and bepridil, data of Dyall et al. 2018 reproduced in Xu 2024 Figure 2A.",
    disease_state = "in vitro Ebola virus infection",
    dose_range = "sertraline 0-10 uM x bepridil 0-10 uM, static",
    notes = "n_subjects counts the 36 cells of the dose-response matrix; one combined-efficacy value per cell was modelled. Fitting by least squares in Python (lmfit)."
  )

  ini({
    # Sertraline monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the bepridil Emax through
    # Equation 3.
    emax_sertraline <- 1
    label("Maximal fractional inhibition by sertraline alone (fraction)") # Supplementary Table S2 row 'Bepridil 0 uM' Emax,S = 1; Supplementary Figure S2D '1 x C_S^3.146'
    ic50_sertraline <- 3.85
    label("Sertraline monotherapy IC50 (uM)") # Supplementary Figure S2D; Supplementary Table S2 row 'Bepridil 0 uM' IC50,S = 3.85
    hill_sertraline <- 3.146
    label("Sertraline monotherapy Hill coefficient (unitless)") # Supplementary Figure S2D; Supplementary Table S2 row 'Bepridil 0 uM' n_S = 3.146

    # Bepridil IC50 as an exponential decay in C_S, Supplementary Figure S2E
    # (R2 = 0.994).
    ic50_bepridil_int <- 0.72
    label("Bepridil IC50 asymptote at high sertraline (uM)") # Supplementary Figure S2E, IC50,B = 3.21 exp(-0.67 C_S) + 0.72
    ic50_bepridil_amp <- 3.21
    label("Bepridil IC50 decay amplitude (uM)") # Supplementary Figure S2E, 3.21
    ic50_bepridil_kconc <- 0.67
    label("Decay constant of the bepridil IC50 in sertraline concentration (1/uM)") # Supplementary Figure S2E, exp(-0.67 C_S)

    # Bepridil Hill coefficient as a cubic in C_S, Supplementary Figure S2F
    # (R2 = 0.979).
    hill_bepridil_int <- 6.04
    label("Bepridil Hill coefficient, cubic intercept (unitless)") # Supplementary Figure S2F, n_B = -0.18 C_S^3 + 1.36 C_S^2 - 3.06 C_S + 6.04
    hill_bepridil_slope <- -3.06
    label("Bepridil Hill coefficient, linear coefficient in C_S (1/uM)") # Supplementary Figure S2F, -3.06 C_S
    hill_bepridil_quad <- 1.36
    label("Bepridil Hill coefficient, quadratic coefficient in C_S (1/uM^2)") # Supplementary Figure S2F, 1.36 C_S^2
    hill_bepridil_cub <- -0.18
    label("Bepridil Hill coefficient, cubic coefficient in C_S (1/uM^3)") # Supplementary Figure S2F, -0.18 C_S^3

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_SERTRALINE_UM, 0)
    cdown <- max(CONC_BEPRIDIL_UM, 0)

    # Equation 2: upstream (sertraline) efficacy in the absence of bepridil.
    eff_up <- emax_sertraline * cup^hill_sertraline / (ic50_sertraline^hill_sertraline + cup^hill_sertraline)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S2E-F. The functions were fitted to the downstream
    # parameters estimated at 0-5 uM sertraline (Supplementary Table S3); at
    # 10 uM they were not identifiable, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_bepridil_int + ic50_bepridil_amp * exp(-ic50_bepridil_kconc * cfit)
    hill_down <- hill_bepridil_int + hill_bepridil_slope * cfit + hill_bepridil_quad * cfit^2 + hill_bepridil_cub * cfit^3

    # Equation 3: downstream (bepridil) efficacy in the presence of sertraline.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 2A and 2H.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
