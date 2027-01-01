Phan_2026_azd5582_qsp <- function() {
  description <- "QSP. Preclinical (rhesus macaque, SIV). Mechanistic viral-dynamics model (Phan 2026, best model M26) of AZD5582 latency reversal in ART-suppressed SIV-infected macaques. A one-compartment AZD plasma PK (central, nM) with EC50-saturated Emax drives reactivation of the latent reservoir (latent) through a ten-stage activation chain (lstage1..lstage10) into AZD-reactivated virus-producing cells (reactivated), which either die (at a fraction epsA of the productively-infected death rate) or pass through a ten-stage refractory chain (rstage1..rstage10) back to latency; natural reactivation feeds productively infected cells (infected); plasma SIV RNA is virus. Two outputs: vl = log10 plasma viral load and cadna = log10 of the CA-DNA-scaled reservoir (scaling zeta differs by treatment cohort via CONMED_RHMAB / CONMED_N803). AZD PK and the Emax PD (EC50 = 7.5 nM) are fixed, not fitted. Deterministic (mean-field); simulate with a tight-tolerance stiff/dop853 solver. Do not dose with ss = 1."
  reference <- paste(
    "Phan T, Zitzmann C, Mavigner M, Dashti A, Chahroudi A, Ribeiro RM,",
    "Ke R, Perelson AS. (2026). AZD5582-based regimens robustly reactivate",
    "latently infected cells and clear the majority of those reactivated",
    "from the SIV reservoir. PLoS Pathog 22. doi:10.1371/journal.ppat.1014328.",
    "Macaque data from Dashti et al. and Mavigner et al.; AZD5582 plasma PK",
    "from Nixon et al.; EC50 from Sampey et al.",
    sep = " "
  )
  vignette <- "Phan_2026_azd5582"

  # Abstract cell-population and virus states of the SIV viral-dynamics model;
  # none maps onto a canonical PK compartment.
  paper_specific_compartments <- c(
    "latent",
    "lstage1",
    "lstage2",
    "lstage3",
    "lstage4",
    "lstage5",
    "lstage6",
    "lstage7",
    "lstage8",
    "lstage9",
    "lstage10",
    "reactivated",
    "rstage1",
    "rstage2",
    "rstage3",
    "rstage4",
    "rstage5",
    "rstage6",
    "rstage7",
    "rstage8",
    "rstage9",
    "rstage10",
    "infected",
    "virus"
  )
  paper_specific_parameters <- c(
    "k_latent_infected",
    "ratio_reactivated_infected_pop",
    "latent0",
    "log10_prod_virus",
    "log10_scale_cadna_pop"
  )

  units <- list(
    time = "day",
    dosing = "nM (AZD plasma-concentration equivalent: the deposited model doses the Z concentration state directly, so a weekly infusion raises central by ~465 nM; there is no explicit volume term)",
    concentration = "nM for AZD (central); cells/mL for the latent, activation, reactivated, refractory and productively-infected cell states; copies/mL for virus"
  )

  # Every cell-population state is a count per mL of blood with no assayed
  # specimen of its own (they feed the plasma-virus and CA-DNA observables).
  compartmentData <- list(
    central = list(analyte = "AZD5582", units = "nM", specimen = "plasma", verified = TRUE),
    latent = list(
      analyte = "drug-susceptible latently infected cells (L0)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage1 = list(
      analyte = "activation transit stage 1 (L1)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage2 = list(
      analyte = "activation transit stage 2 (L2)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage3 = list(
      analyte = "activation transit stage 3 (L3)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage4 = list(
      analyte = "activation transit stage 4 (L4)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage5 = list(
      analyte = "activation transit stage 5 (L5)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage6 = list(
      analyte = "activation transit stage 6 (L6)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage7 = list(
      analyte = "activation transit stage 7 (L7)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage8 = list(
      analyte = "activation transit stage 8 (L8)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage9 = list(
      analyte = "activation transit stage 9 (L9)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    lstage10 = list(
      analyte = "activation transit stage 10 (L10)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    reactivated = list(
      analyte = "fully AZD-reactivated virus-producing cells (A)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage1 = list(
      analyte = "refractory stage 1 (R1)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage2 = list(
      analyte = "refractory stage 2 (R2)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage3 = list(
      analyte = "refractory stage 3 (R3)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage4 = list(
      analyte = "refractory stage 4 (R4)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage5 = list(
      analyte = "refractory stage 5 (R5)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage6 = list(
      analyte = "refractory stage 6 (R6)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage7 = list(
      analyte = "refractory stage 7 (R7)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage8 = list(
      analyte = "refractory stage 8 (R8)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage9 = list(
      analyte = "refractory stage 9 (R9)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    rstage10 = list(
      analyte = "refractory stage 10 (R10)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells from natural reactivation (I)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(analyte = "plasma SIV RNA", units = "copies/mL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CONMED_RHMAB = list(
      description = "SIV Env-specific rhesus monoclonal antibodies (RhmAbs) co-administered with AZD5582 (treatment-cohort indicator)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = no RhmAbs (anti-CD8alpha + AZD cohort)",
      notes = paste(
        "Treatment group entered the fitted model only as a categorical covariate",
        "on the CA-DNA scaling constant zeta (log10 zeta, 'L_scale_exp'). The three",
        "macaque cohorts are coded here with two additive co-medication indicators",
        "that reproduce the deposited Monolix per-category estimates exactly: the",
        "reference cohort (anti-CD8alpha MT807R1 + AZD, both indicators 0),",
        "RhmAbs + AZD (CONMED_RHMAB = 1), and RhmAbs + N-803 + AZD",
        "(CONMED_RHMAB = 1, CONMED_N803 = 1)."
      ),
      source_name = "Group (categorical covariate on L_scale_exp)"
    ),
    CONMED_N803 = list(
      description = "N-803 (IL-15 superagonist) co-administered with AZD5582 and RhmAbs (treatment-cohort indicator)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = no N-803",
      notes = "See CONMED_RHMAB. Present only in the RhmAbs + N-803 + AZD cohort.",
      source_name = "Group (categorical covariate on L_scale_exp)"
    )
  )

  population <- list(
    species = "rhesus macaque",
    n_subjects = 23,
    n_studies = 2,
    disease_state = paste(
      "Adult rhesus macaques infected with 3000 TCID50 SIVmac239, started on ART",
      "(TDF/FTC/DTG) 8 weeks post-infection, then given AZD5582 latency-reversal",
      "regimens after ~81-87 weeks on ART."
    ),
    dose_range = "AZD5582 0.1 mg/kg intravenously weekly; 10 doses (cohorts 1-2; dose 5-6 interval extended to 10 days) or 5 doses (cohort 3)",
    regions = "Not applicable (preclinical; macaques from a single laboratory)",
    notes = paste(
      "Three cohorts pooled (23 macaques): cohort 1 (n=9) AZD + RhmAbs + N-803;",
      "cohort 2 (n=8, one excluded) AZD + RhmAbs; cohort 3 (n=6) anti-CD8alpha",
      "(MT807R1) + AZD. Data: longitudinal plasma SIV RNA and peripheral-blood SIV",
      "CA-DNA. Best model M26 of a 31-model ensemble (Fig 2C variation, N = M = 10",
      "transition stages, no explicit effector compartment). AZD plasma PK was fit",
      "separately in three other macaques (Nixon et al.) and fixed."
    )
  )

  ini({
    # ---- Estimated population parameters (M26; S1 Appendix Table E /
    #      deposited populationParameters.txt). Each fitted parameter has a
    #      Monolix logit-normal distribution between the Table B fitting bounds;
    #      the bounds are applied in model() via rxode2 logit()/expit(x, lo, hi),
    #      so the typical subject (eta = 0) reproduces the value below exactly. ----
    log10_prod_virus <- 4.22663
    label("log10 of viral production rate p, bounds [3, 5] (copies/cell/day)")  # Table E 'log10 p' = 4.23 (populationParameters.txt p_power_pop)
    latent0 <- 9.9639
    label("Initial latent reservoir L0(0), bounds [0.01, 10], no between-animal variability (cells/mL)")  # Table E 'L0(0)' = 9.96 (L0_pop); rode the upper bound (S3 Text identifiability)
    emax_reactivation_pop <- 4.5561
    label("Maximum AZD reactivation rate alpha, bounds [0.01, 100] (1/day)")  # Table E 'alpha' = 4.56 (alpha_pop)
    ktr_activation_pop <- 2.2534
    label("Activation transit rate gamma, bounds [0.1, 10] (1/day)")  # Table E 'gamma' = 2.25 (gamma_pop)
    ktr_refractory_pop <- 0.040016
    label("Refractory transit rate omega, bounds [0.01, 10] (1/day)")  # Table E 'omega' = 0.0400 (omega_pop); least well determined (RSE 398%)
    ratio_reactivated_infected_pop <- 0.158653
    label("Relative reactivation efficiency ratio epsA, bounds [0.01, 1] (unitless)")  # Table E 'epsA' = 0.159 (eps_A_pop)
    log10_scale_cadna_pop <- 1.28224
    label("log10 of CA-DNA scaling zeta, reference cohort (anti-CD8alpha + AZD), bounds [1, 3] (unitless)")  # Table E 'log10 zeta1' = 1.28 (L_scale_exp_pop)
    cov_conmed_rhmab_scale_cadna <- 1.08398
    label("CONMED_RHMAB effect on the logit of log10 zeta (unitless)")  # populationParameters.txt beta_L_scale_exp_Group_RhmAb_AZD5582 = 1.084
    cov_conmed_n803_scale_cadna <- -0.506349
    label("Additional CONMED_N803 effect on the logit of log10 zeta (unitless)")  # beta_RhmAb_N803 (0.5776) - beta_RhmAb (1.084): additive decomposition of the 3-level Monolix Group covariate

    # ---- Fixed structural constants (S1 Appendix Table B; not estimated) ----
    k_latent_infected <- fixed(0.001)
    label("Natural reactivation rate of latently infected cells a (1/day)")  # Table B a = 0.001 [ref 9]
    kdeath_latent <- fixed(0.004)
    label("Death rate of the latent reservoir dL (1/day)")  # Table B dL = 0.004 (= 4*a) [refs 64,100]
    kel_virus <- fixed(23)
    label("Viral clearance rate c (1/day)")  # Table B c = 23 [ref 101]
    kdeath_infected <- fixed(1)
    label("Death rate of productively infected cells deltaI (1/day)")  # Table B deltaI = 1 [refs 71,102]
    ec50 <- fixed(7.5)
    label("AZD5582 half-maximal effective concentration EC50 (nM)")  # Table B EC50 = 7.5 [ref 31, Sampey]
    kel <- fixed(90)
    label("AZD5582 plasma elimination (tissue-distribution) rate k (1/day)")  # Table A/B k = 90 (median of 3 macaque fits), Nixon data

    # ---- Between-animal variability (SD on the logit-normal scale;
    #      Table E 'standard deviation of the random effects') ----
    etalog10_prod_virus ~ 1.775673  # omega_p = 1.333 -> 1.333^2
    etaemax_reactivation ~ 0.187008    # omega_alpha = 0.432 -> 0.432^2 (pairs with alphapop)
    etaktr_activation ~ 0.380325    # omega_gamma = 0.617 -> 0.617^2 (pairs with gammapop)
    etaktr_refractory ~ 1.155690   # omega_omega = 1.075 -> 1.075^2 (pairs with omegarpop)
    etaratio_reactivated_infected ~ 0.057513     # omega_eps_A = 0.240 -> 0.240^2
    etalog10_scale_cadna ~ 0.040347     # omega_L_scale_exp = 0.201 -> 0.201^2

    # ---- Residual error (Monolix constant error model, additive on log10) ----
    addSd_vl <- 0.515713
    label("Constant residual SD on log10 plasma viral load (unitless)")  # Table E aVL = 0.516
    addSd_cadna <- 0.292937
    label("Constant residual SD on log10 CA-DNA (unitless)")  # Table E aLR = 0.293
  })
  model({
    # ---- Individual parameters: Monolix logit-normal between the fitting
    #      bounds; covariate on log10 zeta enters on the logit scale ----
    pprod10i <- expit(logit(log10_prod_virus, 3, 5) + etalog10_prod_virus, 3, 5)
    pprod <- 10^pprod10i
    alphar <- expit(logit(emax_reactivation_pop, 0.01, 100) + etaemax_reactivation, 0.01, 100)
    kact <- expit(logit(ktr_activation_pop, 0.1, 10) + etaktr_activation, 0.1, 10)
    kref <- expit(logit(ktr_refractory_pop, 0.01, 10) + etaktr_refractory, 0.01, 10)
    epsA <- expit(logit(ratio_reactivated_infected_pop, 0.01, 1) + etaratio_reactivated_infected, 0.01, 1)
    zeta10i <- expit(
      logit(log10_scale_cadna_pop, 1, 3) + cov_conmed_rhmab_scale_cadna * CONMED_RHMAB + cov_conmed_n803_scale_cadna * CONMED_N803 + etalog10_scale_cadna,
      1, 3
    )
    zeta <- 10^zeta10i

    # Latent-reservoir net turnover: proliferation balances natural death and
    # reactivation up to the slow 44-month reservoir half-life (rho = a + dL -
    # ln(2)/t_half; t_half = 44 months * 30 days).
    rho <- k_latent_infected + kdeath_latent - log(2) / (44 * 30)

    # ---- Pre-dose steady-state initial conditions (deposited code) ----
    latent(0) <- latent0
    infected(0) <- k_latent_infected * latent0 / kdeath_infected
    virus(0) <- (pprod / kel_virus) * (k_latent_infected * latent0 / kdeath_infected)

    # ---- AZD5582 plasma PK and EC50-saturated latency-reversal drive ----
    d/dt(central) <- -kel * central
    Cc <- central
    drive <- central / (central + ec50)

    # ---- Susceptible latent reservoir and 10-stage activation chain ----
    d/dt(latent) <- rho * latent - kdeath_latent * latent - k_latent_infected * latent -
      alphar * drive * latent + kref * rstage10
    d/dt(lstage1) <- alphar * drive * latent - kact * lstage1
    d/dt(lstage2) <- kact * (lstage1 - lstage2)
    d/dt(lstage3) <- kact * (lstage2 - lstage3)
    d/dt(lstage4) <- kact * (lstage3 - lstage4)
    d/dt(lstage5) <- kact * (lstage4 - lstage5)
    d/dt(lstage6) <- kact * (lstage5 - lstage6)
    d/dt(lstage7) <- kact * (lstage6 - lstage7)
    d/dt(lstage8) <- kact * (lstage7 - lstage8)
    d/dt(lstage9) <- kact * (lstage8 - lstage9)
    d/dt(lstage10) <- kact * (lstage9 - lstage10)

    # ---- AZD-reactivated virus-producing cells and 10-stage refractory chain ----
    d/dt(reactivated) <- kact * lstage10 - kref * reactivated - epsA * kdeath_infected * reactivated
    d/dt(rstage1) <- kref * (reactivated - rstage1)
    d/dt(rstage2) <- kref * (rstage1 - rstage2)
    d/dt(rstage3) <- kref * (rstage2 - rstage3)
    d/dt(rstage4) <- kref * (rstage3 - rstage4)
    d/dt(rstage5) <- kref * (rstage4 - rstage5)
    d/dt(rstage6) <- kref * (rstage5 - rstage6)
    d/dt(rstage7) <- kref * (rstage6 - rstage7)
    d/dt(rstage8) <- kref * (rstage7 - rstage8)
    d/dt(rstage9) <- kref * (rstage8 - rstage9)
    d/dt(rstage10) <- kref * (rstage9 - rstage10)

    # ---- Naturally reactivated productively infected cells and plasma virus ----
    d/dt(infected) <- k_latent_infected * latent - kdeath_infected * infected
    d/dt(virus) <- pprod * (infected + epsA * reactivated) - kel_virus * virus

    # ---- Outputs: log10 plasma viral load and log10 CA-DNA-scaled reservoir ----
    reservoir <- latent + lstage1 + lstage2 + lstage3 + lstage4 + lstage5 +
      lstage6 + lstage7 + lstage8 + lstage9 + lstage10 +
      rstage1 + rstage2 + rstage3 + rstage4 + rstage5 +
      rstage6 + rstage7 + rstage8 + rstage9 + rstage10
    vl <- log10(max(virus, 1e-7))
    cadna <- log10(max(zeta * reservoir, 1e-7))
    vl ~ add(addSd_vl)
    cadna ~ add(addSd_cadna)
  })
}
