Reeves_2021_hiv <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Population nonlinear mixed-effects",
    "mechanistic model of primary HIV-1 infection viral dynamics (Holte/Cardozo",
    "nonlinear infected-cell death model, Model 2h of 30 candidates) fitted by",
    "Reeves et al. (2021) to longitudinal plasma HIV-1 RNA viral loads from 46",
    "untreated acute HIV-1 participants in the RV217 cohort (Thailand and",
    "Uganda). Three ODE states in per-uL units: uninfected HIV-susceptible CD4+",
    "target cells 'target' (S, cells/uL; constant production alphaS, natural",
    "death deltaS, mass-action infection beta*S*V), productively infected cells",
    "'infected' (I, cells/uL; density-dependent nonlinear death kappa*I^(h+1)",
    "approximating innate/adaptive immunity without an explicit effector state),",
    "and free plasma virus 'virus' (V, copies/uL; production rho*I, clearance",
    "gamma*V with gamma fixed at 23 /day, infection loss beta*S*V). Time t = 0",
    "is the start of the deterministic phase (-tdet days relative to first",
    "positive viral load) initialized at S(0) = alphaS/deltaS, V(0) = V0/1000",
    "with V0 fixed at 0.01 copies/mL (1e-5 copies/uL), and I(0) = gamma*V(0)/rho.",
    "Plasma viral load is viral_load_mL = 1000*virus (copies/mL) and the",
    "observation model is log10_viral_load = log10(viral_load_mL) with additive",
    "residual SD 0.45 log10 copies/mL. Parameters beta and pi (coded as rho to",
    "avoid shadowing R's constant pi) were modeled as normal on the log10 scale",
    "in Monolix and are equivalently encoded on the natural-log scale with",
    "variances scaled by log(10)^2; the 4x4 correlated random-effects block",
    "(deltaS, beta, rho, kappa) applies Higham nearest positive-definite repair",
    "(max correlation shift 0.0018, rounding back identically to every published",
    "two-decimal correlation).",
    sep = " "
  )
  reference <- paste(
    "Reeves DB, Rolland M, Dearlove BL, Li Y, Robb ML, Schiffer JT, Gilbert P,",
    "Cardozo-Ojeda EF, Mayer BT.",
    "Timing HIV infection with a simple and accurate population viral dynamics model.",
    "J R Soc Interface. 2021;18(179):20210314. doi:10.1098/rsif.2021.0314.",
    "Model equations are from Methods Section 4.3 (Equation 4.1); population",
    "parameter estimates, random-effects SDs/correlations and residual SD are",
    "from Electronic Supplementary Material Tables S1-S3",
    "(doi:10.6084/m9.figshare.14793954.v1).",
    sep = " "
  )
  vignette <- "Reeves_2021_hiv"

  paper_specific_parameters <- c("ldur_deterministic_phase", "lkilling_exponent", "lk_production_virus")

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history primary HIV-1 viral dynamics)",
    concentration = "copies/mL (observed as log10 copies/mL); cells/uL for target and infected cells; copies/uL for internal ODE virus state"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected HIV-susceptible CD4+ target cells (S)",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively HIV-infected cells (I)",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HIV-1 viral RNA (V)",
      units = "copies/uL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 1L,
    age_range = "Adults (specific age range not tabulated in Reeves 2021; RV217 cohort of Robb et al. 2016).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Thai and Ugandan men, women, and transgender individuals (RV217 cohort).",
    disease_state = "Acute primary HIV-1 infection; untreated participants (no ART initiated during the modelled acute-infection window) with >3 detectable longitudinal plasma viral load observations.",
    dose_range = "No antiretroviral treatment during the modelled observation window.",
    regions = "Thailand and Uganda (RV217 study; overall RV217 enrolled 3173 high-risk uninfected individuals across Kenya, Tanzania, Thailand, and Uganda with 155 diagnosed acute HIV-1 infections).",
    notes = paste(
      "Participants were screened twice weekly prior to diagnosis with the",
      "Aptima HIV-1 RNA Qualitative Assay (Hologic, 0.5 mL fingerstick); after",
      "two Aptima-positive visits, quantitative PCR measured plasma HIV-1 RNA",
      "twice weekly (~10 visits in the first month; limit of detection",
      "20 copies/mL). Early viral load at Aptima diagnosis was imputed via",
      "linear regression on raw Aptima signal (upper bound 34) for 28/46",
      "participants. Last negative visits were included as left-censored",
      "observations in Monolix SAEM fitting. Single vs multi-founder infection",
      "(n = 24 vs n = 9) showed no significant parameter differences",
      "(Mann-Whitney p > 0.1, Supplementary Figure S6)."
    )
  )

  ini({
    # =========================================================================
    # Structural population parameters (Supplementary Table S2, Model 2h;
    # Methods Section 4.2-4.3). Parameters tdet, alphaS, deltaS, kappa, and h
    # were modeled as log-normal in Monolix (theta_ik = theta_k_pop * exp(eta)).
    # Parameters beta and pi (coded here as rho to avoid shadowing R/C constant
    # pi) were modeled as log10(theta_ik) = theta_k_pop + eta_ik; equivalently
    # on the natural-log scale, ltheta = theta_k_pop * log(10) and
    # eta_ln = log(10) * eta_log10.
    # =========================================================================

    ldur_deterministic_phase <- log(10.52)
    label("Deterministic phase duration from V0 to first positive viral load tdet (day)") # Table S2: tdet_pop = 10.52 days (RSE 5.69%)
    lkprod_target <- log(42.7)
    label("Constant production rate of susceptible target cells alphaS (cells/uL/day)") # Table S2: alphaS_pop = 42.7 cells/uL/day (RSE 49.78%); no IIV in Model 2h
    lkdeath_target <- log(0.001)
    label("Natural death rate of susceptible target cells deltaS (1/day)") # Table S2: deltaS_pop = 0.001 1/day (RSE 28.17%)
    lkinfect <- -4.31 * log(10)
    label("Mass-action viral infectivity beta (uL/virion/day)") # Table S2: log10(beta)_pop = -4.31 (RSE 2.95%); 10^-4.31 = 4.898e-5 uL/virion/day
    lk_production_virus <- 1.33 * log(10)
    label("Virion production rate pi per infected cell (virions/cell/day)") # Table S2: log10(pi)_pop = 1.33 (RSE 16.51%); 10^1.33 = 21.38 virions/cell/day (coded as rho)
    lkdeath_infected <- log(0.42)
    label("Density-dependent infected-cell killing rate kappa (1/day)") # Table S2: kappa_pop = 0.42 (cells/uL)^-h/day (RSE 39.14%)
    lkilling_exponent <- log(0.15)
    label("Density-dependent infected-cell killing exponent h (unitless)") # Table S2: h_pop = 0.15 (RSE 17.73%)

    # Fixed structural / initial-condition constants (Methods Section 4.2 & Table S3)
    lkel_virus <- fixed(log(23))
    label("Free plasma virion clearance rate gamma; from Ramratnam 1999 (1/day)") # Methods Section 4.2 & Table S3: gamma = 23 1/day (fixed)
    lrbase_viral_load <- fixed(log(0.01))
    label("Deterministic threshold plasma viral load V0 at t = -tdet (copies/mL)") # Methods Section 4.2 & Table S3: V(-tdet) = 0.01 copies/mL (fixed)

    # =========================================================================
    # Inter-individual variability (Supplementary Table S1 Model 2h & Table S2).
    # Table S2 prints omega_deltaI = 0.50 and corr(deltaS, deltaI) = 0.60, a
    # notation carryover from Model 1 for Model 2h's kappa (confirmed by Table S1
    # row 2h listing sigma_kappa and Omega(deltaS, kappa), and by Table S3).
    #
    # Natural-log variances:
    #   tdet:   0.52^2 = 0.2704
    #   deltaS: 1.42^2 = 2.0164
    #   beta:   (0.61 * log(10))^2 = 1.972836  (log10 SD = 0.61)
    #   rho:    (0.50 * log(10))^2 = 1.325475  (log10 SD = 0.50)
    #   kappa:  0.50^2 = 0.2500
    #   h:      0.22^2 = 0.0484
    #
    # Positive-definiteness repair for the 4x4 block (deltaS, beta, rho, kappa):
    # As rounded to 2 decimals in Table S2, the printed correlations
    # (0.67, 0.51, 0.60, -0.21, 0.58, 0.47) yield a barely indefinite matrix
    # (smallest eigenvalue -0.00368) so chol() fails. Higham nearest-PD repair
    # (Matrix::nearPD with corr = TRUE, keepDiag = TRUE, posd.tol = 1e-4) gives
    # correlations (0.668276, 0.508548, 0.600804, -0.208214, 0.578935, 0.469103),
    # moving no entry by more than 0.00179 (well inside the +/-0.005 two-decimal
    # rounding half-width) and rounding back identically to Table S2.
    # =========================================================================

    etaldur_deterministic_phase ~ 0.2704 # Table S2: omega_tdet = 0.52 (RSE 11.46%); 0.52^2
    etalkilling_exponent ~ 0.0484 # Table S2: omega_h = 0.22 (RSE 41.45%); 0.22^2

    etalkdeath_target + etalkinfect + etalk_production_virus + etalkdeath_infected ~ c(
      2.016400,
      1.332876, 1.972836,
      0.831391, -0.336698, 1.325475,
      0.426571, 0.406579, 0.270038, 0.250000
    ) # Table S2: 4x4 block (deltaS, log10beta*ln10, log10pi*ln10, kappa) with nearPD-repaired correlations

    # Residual error (Methods Section 4.2 & Table S2)
    addSd <- 0.45
    label("Additive residual SD on log10 plasma viral load (log10 copies/mL)") # Table S2: sigma_V = 0.45 (RSE 3.25%)
  })

  model({
    # 1. Individual parameters (Methods Section 4.2 & Table S2)
    dur_deterministic_phase <- exp(ldur_deterministic_phase + etaldur_deterministic_phase)
    kprod_target <- exp(lkprod_target)
    kdeath_target <- exp(lkdeath_target + etalkdeath_target)
    kinfect <- exp(lkinfect + etalkinfect)
    k_production_virus <- exp(lk_production_virus + etalk_production_virus)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    h <- exp(lkilling_exponent + etalkilling_exponent)
    kel_virus <- exp(lkel_virus)
    rbase_viral_load <- exp(lrbase_viral_load)

    # 2. Initial conditions at t = 0 (start of deterministic phase, -tdet days
    # relative to first positive viral load; Methods Section 4.2). ODE states
    # target (S), infected (I) and virus (V) are in per-uL units, so
    # V(0) = V0 (copies/mL) / 1000 = 1e-5 copies/uL.
    V0_uL <- rbase_viral_load / 1000
    S0 <- kprod_target / kdeath_target
    I0 <- kel_virus * V0_uL / k_production_virus

    target(0) <- S0
    infected(0) <- I0
    virus(0) <- V0_uL

    # 3. ODE system: Holte/Cardozo nonlinear infected-cell death model
    # (Methods Section 4.3, Equation 4.1; Supplementary Table S1 Model 2h).
    # Guard infected with max(infected, 0) to prevent NaN from non-integer
    # power (h + 1) if LSODA makes a tiny negative trial excursion.
    I_pos <- max(infected, 0)
    d/dt(target) <- kprod_target - kdeath_target * target - kinfect * target * virus
    d/dt(infected) <- kinfect * target * virus - kdeath_infected * I_pos^(h + 1)
    d/dt(virus) <- k_production_virus * infected - kel_virus * virus - kinfect * target * virus

    # 4. Derived time axis and observation outputs
    t_rel_first_pos <- t - dur_deterministic_phase
    viral_load_mL <- 1000 * max(virus, 1e-15)
    log10_viral_load <- log10(viral_load_mL)
    log10_viral_load ~ add(addSd)
  })
}
