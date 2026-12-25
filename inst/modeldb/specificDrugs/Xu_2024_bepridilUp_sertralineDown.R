Xu_2024_bepridilUp_sertralineDown <- function() {
  description <- paste(
    "In vitro (Huh7 cells, Ebola virus). Two-way pharmacodynamic (TWPD) model",
    "of the static sertraline + bepridil combination, Model A: bepridil is the",
    "assumed upstream drug and sertraline the assumed downstream drug. The",
    "combined percent inhibition of infection is the bepridil monotherapy",
    "sigmoid Emax effect plus a sertraline sigmoid Emax effect whose maximum is",
    "the efficacy bepridil leaves (1 - E_bepridil) and whose IC50 and Hill",
    "coefficient are non-mechanistic functions of the bepridil concentration",
    "(Xu 2024 Equations 1-3 and Supplementary Figure S2A-C). Algebraic model",
    "with no ODE: both concentrations enter as covariates. The IC50 and Hill",
    "functions were fitted over 0-5 uM bepridil and are held at their 5 uM",
    "values above that. No residual error was reported, so addSd is fixed at",
    "0. Competing direction: Xu_2024_sertralineUp_bepridilDown."
  )
  reference <- paste(
    "Xu S, Esmaeili S, Cardozo-Ojeda EF, Goyal A, White JM, Polyak SJ,",
    "Schiffer JT. Two-way pharmacodynamic modeling of drug combinations and its",
    "application to pairs of repurposed Ebola and SARS-CoV-2 agents.",
    "Antimicrob Agents Chemother. 2024;68(4):e01015-23.",
    "doi:10.1128/aac.01015-23. PMCID: PMC10989026. Function coefficients from",
    "Supplementary Figure S2A-C; authors' code at",
    "https://github.com/sEsmaeili/Combo_Therapy_Modeling."
  )
  vignette <- "Xu_2024_twpd_antiviral_combinations"
  units <- list(
    time = "h (static assay; the model has no time dependence)",
    dosing = "uM (static concentrations, supplied as covariates)",
    concentration = "percent inhibition of infection (viral_inhibition)"
  )

  covariateData <- list(
    CONC_BEPRIDIL_UM = list(
      description = "Static in-vitro bepridil concentration in the culture medium (assumed upstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 2A). Drives the bepridil monotherapy effect and, through min(CONC_BEPRIDIL_UM, 5), the sertraline IC50 and Hill functions. Set to 0 for sertraline alone.",
      source_name = "C_B (Supplementary Figure S2)"
    ),
    CONC_SERTRALINE_UM = list(
      description = "Static in-vitro sertraline concentration in the culture medium (assumed downstream drug)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested 0, 0.63, 1.25, 2.5, 5 and 10 uM (Xu 2024 Figure 2A). Set to 0 for bepridil alone.",
      source_name = "C_S / C_down (Xu 2024 Equation 3)"
    )
  )

  paper_specific_parameters <- c(
    "ic50_bepridil",
    "ic50_sertraline_c50",
    "ic50_sertraline_hill"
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
    # Bepridil monotherapy sigmoid Emax (Xu 2024 Equation 2), the upstream
    # baseline efficacy; the same curve sets the sertraline Emax through
    # Equation 3.
    emax_bepridil <- 1
    label("Maximal fractional inhibition by bepridil alone (fraction)") # Supplementary Table S3 row 'Sertraline 0 uM' Emax,B = 1; Supplementary Figure S2A '1 x C_B^6.038'
    ic50_bepridil <- 3.932
    label("Bepridil monotherapy IC50 (uM)") # Supplementary Figure S2A; Supplementary Table S3 row 'Sertraline 0 uM' IC50,B = 3.932
    hill_bepridil <- 6.038
    label("Bepridil monotherapy Hill coefficient (unitless)") # Supplementary Figure S2A; Supplementary Table S3 row 'Sertraline 0 uM' n_B = 6.038

    # Sertraline IC50 as a sigmoid function of (5 - C_B), Supplementary
    # Figure S2B (R2 = 0.997). The figure prints the denominator power as
    # (5 - C_B)^3.55; the numerator power 5.55, the drawn curve, the
    # Supplementary Table S2 estimates and the authors' single-exponent fitting
    # function all give 5.55.
    ic50_sertraline_int <- 0.31
    label("Sertraline IC50 at bepridil 5 uM, lower plateau (uM)") # Supplementary Figure S2B, IC50,S = 0.31 + ...
    ic50_sertraline_amp <- 3.71
    label("Sertraline IC50 sigmoid amplitude (uM)") # Supplementary Figure S2B, 3.71 x (5 - C_B)^5.55
    ic50_sertraline_c50 <- 3.43
    label("Value of (5 - C_B) at the half-maximal sertraline IC50 change (uM)") # Supplementary Figure S2B, 3.43^5.55
    ic50_sertraline_hill <- 5.55
    label("Exponent of the sertraline IC50 sigmoid (unitless)") # Supplementary Figure S2B, exponent 5.55

    # Sertraline Hill coefficient as a sigmoid function of (5 - C_B),
    # Supplementary Figure S2C (R2 = 0.999). The figure prints C_B^20.33 in the
    # denominator; the authors' fitting function a + b (5 - x)^d /
    # (e^d + (5 - x)^d), the drawn curve and Supplementary Table S2 all give
    # (5 - C_B)^20.33.
    hill_sertraline_int <- 1.90
    label("Sertraline Hill coefficient at bepridil 5 uM, lower plateau (unitless)") # Supplementary Figure S2C, n_S = 1.90 + ...
    hill_sertraline_amp <- 1.25
    label("Sertraline Hill-coefficient sigmoid amplitude (unitless)") # Supplementary Figure S2C, 1.25 x (5 - C_B)^20.33
    hill_sertraline_c50 <- 3.13
    label("Value of (5 - C_B) at the half-maximal sertraline Hill change (uM)") # Supplementary Figure S2C, 3.13^20.33
    hill_sertraline_hill <- 20.33
    label("Exponent of the sertraline Hill-coefficient sigmoid (unitless)") # Supplementary Figure S2C, exponent 20.33

    # Least-squares fits; no residual variability was reported.
    addSd <- fixed(0)
    label("Additive residual SD; not reported (%)") # Xu 2024 reports SSE, R2 and AICc only
  })

  model({
    cup <- max(CONC_BEPRIDIL_UM, 0)
    cdown <- max(CONC_SERTRALINE_UM, 0)

    # Equation 2: upstream (bepridil) efficacy in the absence of sertraline.
    eff_up <- emax_bepridil * cup^hill_bepridil / (ic50_bepridil^hill_bepridil + cup^hill_bepridil)

    # Equation 3: the downstream Emax is the efficacy left by the upstream drug.
    emax_down <- 1 - eff_up

    # Supplementary Figure S2B-C. The functions were fitted to the downstream
    # parameters estimated at 0-5 uM bepridil (Supplementary Table S2); at
    # 10 uM they were not identifiable, so the functions are held at 5 uM.
    # The sigmoid is in (5 - C_B), with 5 a fixed constant of the authors'
    # fitting function.
    cfit <- min(cup, 5)
    ic50_down <- ic50_sertraline_int + ic50_sertraline_amp * (5 - cfit)^ic50_sertraline_hill / (ic50_sertraline_c50^ic50_sertraline_hill + (5 - cfit)^ic50_sertraline_hill)
    hill_down <- hill_sertraline_int + hill_sertraline_amp * (5 - cfit)^hill_sertraline_hill / (hill_sertraline_c50^hill_sertraline_hill + (5 - cfit)^hill_sertraline_hill)

    # Equation 3: downstream (sertraline) efficacy in the presence of bepridil.
    eff_down <- 0
    if (cdown > 0) {
      eff_down <- emax_down * cdown^hill_down / (ic50_down^hill_down + cdown^hill_down)
    }

    # Equation 1, in percent as in Xu 2024 Figures 2A and 2D.
    viral_inhibition <- 100 * (eff_up + eff_down)
    viral_inhibition ~ add(addSd)
  })
}
