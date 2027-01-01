Clapham_2014_dengue_secondary_df_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Target-cell-limited virus/immune",
    "dynamic model of plasma DENV-1 RNA (Clapham 2014), parameterised for the",
    "SECONDARY dengue fever (DF) patient group (best-fit model 4: virus",
    "parameters beta, kappa group-specific; immune parameters z0, eta and the",
    "incubation period patient-specific). Four ODE states: uninfected target",
    "cells 'target' (produced at A = kT*T0, die at kT, infected at beta*v*x),",
    "infected cells 'infected' (die at delta and are cleared by the immune",
    "response at alpha*z), free virus 'virus' (produced at (1-d)*omega*y,",
    "cleared at kappa) and a clearing immune response 'immune' (grows at",
    "eta*y*z). Time zero is infection; symptoms (and clinical observation)",
    "begin after the ~5.8 day incubation period. A hypothetical antiviral that",
    "completely blocks virion production is switched on by the time-varying",
    "ON_TREATMENT covariate (d = ON_TREATMENT in Clapham eq 3; default 0 = no",
    "antiviral). Deterministic typical-value model: the authors fitted each",
    "patient's z0, eta and incubation period separately by MCMC without a",
    "parametric between-patient distribution, so there is no IIV; this file",
    "reproduces the group median trajectory. Consistent with the theory of",
    "antibody-dependent enhancement, beta and kappa are larger than in the",
    "primary group (Clapham_2014_dengue_primary_df_qsp); the secondary-DHF",
    "group is Clapham_2014_dengue_secondary_dhf_qsp.",
    sep = " "
  )
  reference <- paste(
    "Clapham HE, Tricou V, Van Vinh Chau N, Simmons CP, Ferguson NM.",
    "Within-host viral dynamics of dengue serotype 1 infection.",
    "J R Soc Interface. 2014;11(96):20140094. doi:10.1098/rsif.2014.0094.",
    "Model equations (1) and (3); assigned parameters from Table 1; estimated",
    "parameters (model 4) from Table 3, secondary DF column. Immune-response",
    "structure after Ben-Shachar & Koelle; data from Tricou et al. 2010",
    "(clinical trial of chloroquine, Ho Chi Minh City, Vietnam).",
    sep = " "
  )
  vignette <- "Clapham_2014_dengue"

  paper_specific_compartments <- c("immune")

  # Viral-dynamics stems shared with Goeyvaerts_2026_mosnodenvir_vdm (which
  # replicates this model); grandfathered there, declared here because they
  # are not yet registered as canonical parameter stems.
  paper_specific_parameters <- c(
    "lbeta_infect",
    "lprod_virus",
    "lphi_immune",
    "lalpha_immune",
    "lrbase_virus",
    "lrbase_immune"
  )

  units <- list(
    time = "day",
    dosing = "no dosing (the antiviral enters as the ON_TREATMENT covariate)",
    concentration = paste(
      "copies/mL for virus; cells/mL for target and infected cells;",
      "immune effector cells (arbitrary units) for the immune response"
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = paste(
        "Hypothetical antiviral that completely blocks virion production",
        "(Clapham eq 3, factor d): 1 = antiviral active, 0 = no antiviral.",
        "Time-varying; the paper switches it on at hospital admission and",
        "assumes supratherapeutic drug levels thereafter."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no antiviral; untreated natural-history dynamics)",
      notes = paste(
        "No pharmacokinetics are modelled: the drug is assumed above",
        "therapeutic levels immediately and for the remainder of infection",
        "(Clapham 'Modelling antiviral treatment'). Default 0 reproduces the",
        "untreated trajectory used for figure 3 and the Table 3 fits."
      ),
      source_name = "d"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected DENV target cells (macrophage/monocyte lineage)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "DENV-infected target cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free DENV-1 virus (plasma viral RNA)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    immune = list(
      analyte = "clearing (adaptive) immune effector response",
      units = "immune effector cells (arbitrary units)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 91L,
    n_studies = 1L,
    age_range = "adults (hospitalised dengue patients, Ho Chi Minh City)",
    disease_state = paste(
      "Secondary DENV-1 dengue fever (DF). Plasma viral RNA by RT-PCR, sampled",
      "twice daily from admission (always within 72 h of reported symptom",
      "onset); assay LOD 1500 or 15000 copies/mL."
    ),
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City)",
    notes = paste(
      "Group median incubation period (infection to symptom onset) 5.77 days",
      "(IQR 5.42-6.02; Table 3). The incubation period is a patient-specific",
      "data-alignment parameter, not part of the ODE system, so it is not an",
      "ini() parameter; use it to place the clinical observation window",
      "(symptoms at t = IP days post-infection). Mean basic reproduction",
      "number R0 approximately 30 (95% CI 27-34) for this group."
    )
  )

  ini({
    # ================================================================
    # Assigned (global) parameters -- Table 1. All fixed; not estimated.
    # ================================================================
    lrbase_target <- fixed(log(1e7))
    label("Baseline target cell density x0 = A/gamma (cells/mL)") # Table 1 and Table 3: target cell density A/gamma = 1e7 /mL (A = 1.4e6, gamma = 0.14)
    lkdeg_target <- fixed(log(0.14))
    label("Uninfected target cell death rate gamma (1/day)") # Table 1: gamma = 0.14 /day (7 day mean lifespan)
    lkdeg_infected <- fixed(log(0.14))
    label("Baseline infected cell death rate delta (1/day)") # Table 1: delta = 0.14 /day (7 day mean lifespan)
    lprod_virus <- fixed(log(1e4))
    label("Virion production rate per infected cell omega (copies/mL/cell/day)") # Table 1: omega = 1e4 /day
    lalpha_immune <- fixed(log(0.001))
    label("Infected cell removal rate per immune cell alpha (1/(cell*day))") # Table 1: alpha = 0.001 /day (arbitrary; scales with z0)
    lrbase_virus <- fixed(log(1))
    label("Initial virus inoculum v0 at infection (copies/mL)") # Table 1: v0 = 1 copy/mL (fixed)

    # ================================================================
    # Estimated parameters -- model 4 (Table 3, secondary DF column).
    # beta, kappa are group-specific; z0, eta are the group medians of
    # the patient-specific posteriors. Fixed to the published medians;
    # the per-patient MCMC fits carry no parametric between-patient
    # variance, so there is no IIV.
    # ================================================================
    lbeta_infect <- fixed(log(2.30e-10))
    label("Target cell infection rate beta (1/(virion*day))") # Table 3, secondary DF: beta = 2.30e-10 (95% CI 2.17e-10, 2.43e-10)
    lkdeg_virus <- fixed(log(5.29))
    label("Virion clearance rate kappa (1/day)") # Table 3, secondary DF: kappa = 5.29 (95% CI 5.08, 5.52)
    lphi_immune <- fixed(log(2.95e-5))
    label("Immune effector proliferation rate eta (1/(cell*day))") # Table 3, secondary DF: eta median = 2.95e-5 (IQR 6.77e-6, 9.48e-5)
    lrbase_immune <- fixed(log(0.411))
    label("Initial immune effector population z0 (unitless)") # Table 3, secondary DF: z0 median = 0.411 (IQR 0.338, 0.466); arbitrary units (scales with alpha); constrained < 1

    expSd <- fixed(1)
    label("Additive residual SD on log viral titre (unitless)") # Methods: log viraemia errors normal with sigma^2 = 1 (fixed)
  })

  model({
    t0_target <- exp(lrbase_target)
    kdeg_target <- exp(lkdeg_target)
    kdeg_infected <- exp(lkdeg_infected)
    prod_virus <- exp(lprod_virus)
    alpha_immune <- exp(lalpha_immune)
    v0 <- exp(lrbase_virus)
    beta_infect <- exp(lbeta_infect)
    kdeg_virus <- exp(lkdeg_virus)
    phi_immune <- exp(lphi_immune)
    z0 <- exp(lrbase_immune)

    # Zero-order target-cell production A = gamma*x0 holds target at its
    # disease-free equilibrium x0 before infection (Clapham Table 1: A/gamma).
    kin_target <- kdeg_target * t0_target

    # Clapham eq 1 (natural history) with eq 3's antiviral switch: virion
    # production is multiplied by (1 - d), d = ON_TREATMENT (complete block).
    d/dt(target) <- kin_target - kdeg_target * target - beta_infect * virus * target
    d/dt(infected) <- beta_infect * virus * target - kdeg_infected * infected -
      alpha_immune * immune * infected
    d/dt(virus) <- (1 - ON_TREATMENT) * prod_virus * infected - kdeg_virus * virus
    d/dt(immune) <- phi_immune * infected * immune
    target(0) <- t0_target
    infected(0) <- 0
    virus(0) <- v0
    immune(0) <- z0

    # Basic reproduction number (Clapham Material and methods):
    # R0 = beta*x0*omega / (kappa*(delta + alpha*z0)). Group mean ~30.
    R0 <- beta_infect * t0_target * prod_virus /
      (kdeg_virus * (kdeg_infected + alpha_immune * z0))

    viral_load <- virus
    viral_load ~ lnorm(expSd)
  })
}
