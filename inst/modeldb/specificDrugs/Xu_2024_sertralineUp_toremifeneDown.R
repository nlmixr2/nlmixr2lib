Xu_2024_sertralineUp_toremifeneDown <- function() {
  description <- paste(
    "In vitro (Huh7 cells, Ebola virus). Two-way pharmacodynamic (TWPD) model",
    "of the static sertraline + toremifene combination, Model B: sertraline is",
    "the assumed upstream drug and toremifene the assumed downstream drug. The",
    "combined percent inhibition of infection is the sertraline monotherapy",
    "sigmoid Emax effect plus a toremifene sigmoid Emax effect whose maximum is",
    "the efficacy sertraline leaves (1 - E_sertraline) and whose IC50 and Hill",
    "coefficient are non-mechanistic functions of the sertraline concentration",
    "(Xu 2024 Equations 1-3 and Supplementary Figure S3D-F). Algebraic model",
    "with no ODE: both concentrations enter as covariates. The IC50 and Hill",
    "functions were fitted over 0-5 uM sertraline and are held at their 5 uM",
    "values above that. No residual error was reported, so addSd is fixed at",
    "0. Competing direction: Xu_2024_toremifeneUp_sertralineDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S3D-F; authors' code at",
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
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 3A). Drives the sertraline monotherapy effect and, through min(CONC_SERTRALINE_UM, 5), the toremifene IC50 and Hill functions. Set to 0 for toremifene alone.",
      source_name = "C_S (Supplementary Figure S3)"
    ),
    CONC_TOREMIFENE_UM = list(
      description = "Static in-vitro toremifene concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.31, 0.63, 1.25, 2.5 and 5 uM (Xu 2024 Figure 3A). Set to 0 for sertraline alone.",
      source_name = "C_T / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_toremifene_amp",
    "ic50_toremifene_int",
    "ic50_toremifene_kconc"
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
    # Sertraline monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy, fitted to the sertraline-alone row of this
    # experiment (it differs from the sertraline + bepridil experiment).
    emax_sertraline <- 1
    label("Maximal fractional inhibition by sertraline alone (fraction)") # Supplementary Table S5 row 'Toremifene 0 uM' Emax,S = 1; Supplementary Figure S3D '1 x C_S^2.945'
    ic50_sertraline <- 2.744
    label("Sertraline monotherapy IC50 (uM)") # Supplementary Figure S3D; Supplementary Table S5 row 'Toremifene 0 uM' IC50,S = 2.744
    hill_sertraline <- 2.945
    label("Sertraline monotherapy Hill coefficient (unitless)") # Supplementary Figure S3D; Supplementary Table S5 row 'Toremifene 0 uM' n_S = 2.945

    # Toremifene IC50 as an exponential decay in C_S, Supplementary Figure S3E
    # (R2 = 0.980).
    ic50_toremifene_int <- 0.23
    label("Toremifene IC50 asymptote at high sertraline (uM)") # Supplementary Figure S3E, IC50,T = 1.1 exp(-1.19 C_S) + 0.23
    ic50_toremifene_amp <- 1.1
    label("Toremifene IC50 decay amplitude (uM)") # Supplementary Figure S3E, 1.1
    ic50_toremifene_kconc <- 1.19
    label("Decay constant of the toremifene IC50 in sertraline concentration (1/uM)") # Supplementary Figure S3E, exp(-1.19 C_S)

    # Toremifene Hill coefficient as a cubic in C_S, Supplementary Figure S3
    # second panel C (R2 = 0.876). As in panel C for sertraline, the
    # coefficients are printed against the wrong powers
    # ('-0.90 C^3 + 0.84 C^2 - 0.14 C + 1.8'); the drawn curve, the
    # Supplementary Table S4 points and the authors' fitting function give
    # -0.90 C + 0.84 C^2 - 0.14 C^3 + 1.8.
    hill_toremifene_int <- 1.8
    label("Toremifene Hill coefficient, cubic intercept (unitless)") # Supplementary Figure S3 right-hand panel C, + 1.8
    hill_toremifene_slope <- -0.90
    label("Toremifene Hill coefficient, linear coefficient in C_S (1/uM)") # Supplementary Figure S3 right-hand panel C, -0.90 (printed against C^3; see the note above)
    hill_toremifene_quad <- 0.84
    label("Toremifene Hill coefficient, quadratic coefficient in C_S (1/uM^2)") # Supplementary Figure S3 right-hand panel C, 0.84 C^2
    hill_toremifene_cub <- -0.14
    label("Toremifene Hill coefficient, cubic coefficient in C_S (1/uM^3)") # Supplementary Figure S3 right-hand panel C, -0.14 (printed against C; see the note above)

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_SERTRALINE_UM, 0)
    cdown <- max(CONC_TOREMIFENE_UM, 0)

    # Equation 2: upstream (sertraline) efficacy in the absence of toremifene.
    eff_up <- emax_sertraline * cup^hill_sertraline / (ic50_sertraline^hill_sertraline + cup^hill_sertraline)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S3E-F, fitted to the downstream parameters estimated
    # at 0-5 uM sertraline (Supplementary Table S4); at 10 uM they were not
    # identifiable, so the functions are held at 5 uM.
    cfit <- min(cup, 5)
    ic50_down <- ic50_toremifene_int + ic50_toremifene_amp * exp(-ic50_toremifene_kconc * cfit)
    hill_down <- hill_toremifene_int + hill_toremifene_slope * cfit + hill_toremifene_quad * cfit^2 + hill_toremifene_cub * cfit^3

    # Equation 3: downstream (toremifene) efficacy in the presence of sertraline.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 3A and 3H.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
