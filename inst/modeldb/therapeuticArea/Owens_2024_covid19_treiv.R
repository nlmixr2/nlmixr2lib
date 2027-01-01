Owens_2024_covid19_treiv <- function() {
  description <- paste(
    "Within-host SARS-CoV-2 viral dynamics model of untreated upper-respiratory",
    "infection (the 'TREIV model with time-dependent clearance of infected",
    "cells', model M7) fitted by Owens et al. (2024) with Monolix SAEM to",
    "nasal-swab viral loads from 1,510 infections in the National Basketball",
    "Association (NBA) occupational cohort. Five ODE states: susceptible target",
    "cells 'target' (S) are infected by free virus at rate beta*S*V and become",
    "refractory to infection ('refractory', R) at rate phi*IP*S, reverting at",
    "rate rho*R; newly infected cells pass through an eclipse phase",
    "('eclipse', IE) at rate k into productively infected cells ('infected',",
    "IP), which are cleared at rate delta plus an additional acquired-immune",
    "rate m once the time since detection exceeds tau; free virus ('virus', V,",
    "RNA copies/mL) is produced at rate pi per productive cell (zero while",
    "IP < 1) and cleared at rate gamma. Time is days since INFECTION:",
    "S(0) = 1e7 cells, V(0) = 97 copies/mL, and detection occurs tdet days",
    "after infection (logit-normal on [0, 20] days); the output time_detect =",
    "t - tdet is the time relative to detection. Covariates: infecting lineage",
    "(Omicron or undetermined, versus pre-VOC/Alpha/Delta) shifts log10 phi and",
    "log tau; second-dose or booster vaccination shifts log tau. Correlated",
    "IIV on (pi, phi, delta) and (tau, rho). Additive residual error on log10",
    "viral load fixed at 0.4 log10 copies/mL. No drug: natural-history model."
  )
  reference <- paste(
    "Owens K, Esmaeili-Wellman S, Schiffer JT. Heterogeneous SARS-CoV-2",
    "kinetics due to variable timing and intensity of immune responses.",
    "JCI Insight. 2024;9(9):e176286. doi:10.1172/jci.insight.176286.",
    "Final population estimates: Supplemental Table S4 and the authors'",
    "deposited Monolix output EstimatedParameters/populationParameters.txt",
    "(https://github.com/lacyk3/SARS-CoV-2Kinetics, commit 7bd6567)."
  )
  vignette <- "Owens_2024_covid19_treiv"

  paper_specific_compartments <- c("eclipse", "refractory")
  paper_specific_parameters <- c("lk_refractory_target", "lk_target_refractory")

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics)",
    concentration = "virus: RNA copies/mL (observed as log10 copies/mL); target, refractory, eclipse and infected: number of cells"
  )

  covariateData <- list(
    SARS_VARIANT_OMICRON = list(
      description = "1 = infecting SARS-CoV-2 lineage is Omicron; 0 = pre-VOC, Alpha or Delta (reference) or undetermined",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source column tCat_LineageBroad = 'G_Omicron' (reference level 'G_Delta_Other'). Shifts log10 phi by +0.324 and log tau by -0.364.",
      source_name = "tCat_LineageBroad"
    ),
    SARS_VARIANT_UNKNOWN = list(
      description = "1 = infecting SARS-CoV-2 lineage was not determined; 0 = lineage known",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source column tCat_LineageBroad = 'G_None' (101 of 1,510 infections). Mutually exclusive with SARS_VARIANT_OMICRON. Shifts log10 phi by +1.53 and log tau by -0.422.",
      source_name = "tCat_LineageBroad"
    ),
    SARS_VACCINE_GE2DOSES = list(
      description = "1 = at least two recorded SARS-CoV-2 vaccine doses before infection (second dose or booster); 0 = unvaccinated, a single dose, or no vaccination record",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source column tCat_VaccStatus = 'G_Boosted_Second dose' (reference level 'G_First dose_No record_Unvaccinated'; only 5 infections had a single dose). The Methods text and the Table S4 row label describe the grouping as unvaccinated/no record versus at least one dose; the deposited Monolix output is the as-run grouping. Shifts log tau by -0.141.",
      source_name = "tCat_VaccStatus"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible upper-respiratory epithelial target cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "target cells refractory to infection (innate-immune protected)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "infected cells in the eclipse phase (not yet producing virus)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1442L,
    n_infections = 1510L,
    n_studies = 1L,
    age_range = "Adults; 46% of infections under 30 years, 42% 30-50 years, 12% over 50 years (Figure 1F).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = "Untreated SARS-CoV-2 infection (asymptomatic or symptomatic) detected by frequent occupational RT-qPCR screening; 17% of infections were reinfections.",
    dose_range = "No drug.",
    regions = "United States (NBA players, staff and vendors).",
    variants = "pre-VOC 177, Alpha 46, Delta 163 (pooled as the reference lineage group, 386); Omicron 1,023; lineage undetermined 101 (deposited covariate table; the Methods count of 1,124 Omicron infections includes the undetermined group).",
    vaccination = "Boosted 605, second dose 333, first dose 5, unvaccinated 151, no record 416 (deposited covariate table).",
    notes = paste(
      "NBA occupational cohort data published by Hay et al. (eLife 2022),",
      "June 2020 to January 2022. Infections with at least 4 positive",
      "quantitative samples were fitted; Ct values were converted to RNA",
      "copies/mL with the Kissler et al. calibration. Sex was not recorded",
      "and males are likely over-represented. For individuals without",
      "confirmed clearance, five 'assumed negative' results were imputed at",
      "2-day intervals from day 40 after detection; values below the limit of",
      "quantification were treated as left-censored."
    )
  )

  ini({
    # Monolix estimated beta, pi, rho and phi as NORMAL random variables on
    # the log10 scale (Table S4, 'Distribution of random effects: normal');
    # they are carried here on the natural-log scale, value * log(10).
    lkinfect <- -7.30607420630409 * log(10)
    label("Viral infectivity beta ((copies/mL)^-1*day^-1)") # Table S4 log10 beta = -7.31; populationParameters.txt log10beta_pop = -7.30607
    lprod_virus <- 2.73846784020757 * log(10)
    label("Viral production rate pi per productive cell (copies/mL/cell/day)") # Table S4 log10 pi = 2.74; populationParameters.txt log10pi_pop = 2.73847
    lk_refractory_target <- -1.62033020291191 * log(10)
    label("Reversion rate of refractory cells to susceptible, rho (1/day)") # Table S4 log10 rho = -1.62; populationParameters.txt log10rho_pop = -1.62033
    lk_target_refractory <- -5.29266529735545 * log(10)
    label("Conversion rate of susceptible to refractory cells, phi (cell^-1*day^-1)") # Table S4 log10 phi = -5.29; populationParameters.txt log10phi_pop = -5.29267
    lkdeath_infected <- log(1.37931300333376)
    label("Infected-cell clearance rate delta (1/day)") # Table S4 delta = 1.38; populationParameters.txt delta_pop = 1.37931
    lm_adapt <- log(16.3608670452505)
    label("Additional infected-cell clearance after acquired-immunity onset, m (1/day)") # Table S4 m = 16.4; populationParameters.txt m_pop = 16.36087
    ltdelay_adapt <- log(15.9489447947577)
    label("Onset of acquired immunity relative to detection, tau (day)") # Table S4 tau = 15.9; populationParameters.txt tau_pop = 15.94894
    logitt_detection <- -2.156065658
    label("Delay from infection to detection tdet, logit of tdet/20 (day)") # Table S4 t0 = 2.08 day, logit [0, 20]; populationParameters.txt tzero_pop = 2.07532 -> log(2.07532 / (20 - 2.07532))

    # Categorical covariate effects (reference: pre-VOC/Alpha/Delta lineage,
    # unvaccinated / one dose / no record). phi effects are additive on the
    # log10 scale (converted to log); tau effects are additive on log tau.
    cov_omicron_lk_target_refractory <- 0.323548693982717 * log(10)
    label("Omicron shift in log10 phi, converted to the natural-log scale (unitless)") # Table S4 0.324; populationParameters.txt beta_log10phi_tCat_LineageBroad_G_Omicron = 0.32355
    cov_variant_unknown_lk_target_refractory <- 1.52549534775414 * log(10)
    label("Undetermined-lineage shift in log10 phi, converted to the natural-log scale (unitless)") # Table S4 1.53; populationParameters.txt beta_log10phi_tCat_LineageBroad_G_None = 1.52550
    cov_omicron_ltdelay_adapt <- -0.364109364644388
    label("Omicron shift in log tau (unitless)") # Table S4 -.364; populationParameters.txt beta_tau_tCat_LineageBroad_G_Omicron = -0.36411
    cov_variant_unknown_ltdelay_adapt <- -0.422382733980479
    label("Undetermined-lineage shift in log tau (unitless)") # Table S4 -.422; populationParameters.txt beta_tau_tCat_LineageBroad_G_None = -0.42238
    cov_vaccine_ge2doses_ltdelay_adapt <- -0.141254868951679
    label("Second-dose or booster vaccination shift in log tau (unitless)") # Table S4 -.141 (row label 'unvaccinated/no record'); populationParameters.txt beta_tau_tCat_VaccStatus_G_Boosted_Second_dose = -0.14125

    # Fixed structural constants (Methods; Table S4 'Source' column)
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive transition rate k (1/day)") # Methods: k = 4 per Ke et al.; Table S4 1/k = 1/4
    lkel_virus <- fixed(log(15))
    label("Free-virus clearance rate gamma (1/day)") # Methods: gamma = 15 per Goyal et al.; Table S4
    lvirus0 <- fixed(log(97))
    label("Initial free virus at infection V0 (copies/mL)") # Methods: V0 fixed at 97; Table S4 caption
    ltarget0 <- fixed(log(1e7))
    label("Initial susceptible target cells S0 (cells)") # Methods: (S0, R0, IE0, IP0, V0) = (1e7, 0, 0, 0, V0)

    # IIV. log10-scale SDs from Table S4 / populationParameters.txt are
    # multiplied by log(10) before squaring; correlations are from
    # populationParameters.txt (Table S4 reports the SDs only).
    etalkinfect ~ 0.01165063675 # omega_log10beta = 0.0468769 (Table S4 4.69e-2); (0.0468769 * log(10))^2
    # Block (pi, phi, delta): SDs omega_log10pi = 0.316065, omega_log10phi = 1.19884 (log10), omega_delta = 0.564902 (log);
    # corr_log10pi_log10phi = 0.184842, corr_log10pi_delta = 0.326866, corr_log10phi_delta = -0.243699
    etalprod_virus + etalk_target_refractory + etalkdeath_infected ~ c(
      0.5296429597,
      0.3713382784, 7.619992267,
      0.1343798662, -0.3800176959, 0.3191140212
    )
    # Block (tau, rho): SDs omega_tau = 0.461212 (log), omega_log10rho = 0.972320 (log10); corr_tau_log10rho = -0.538223
    etaltdelay_adapt + etalk_refractory_target ~ c(
      0.2127164822,
      -0.5557605073, 5.012447542
    )
    etalm_adapt ~ 0.252460198 # omega_m = 0.502454 (Table S4 0.502); 0.502454^2
    etalogitt_detection ~ 0.2141430972 # omega_tzero = 0.462756 on the logit scale (populationParameters.txt; Table S4 prints 0.900); 0.462756^2

    addSd <- fixed(0.4)
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Methods and Table S4 caption: a = 0.4 log10 copies/mL, fixed
  })

  model({
    kinfect <- exp(lkinfect + etalkinfect)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    k_refractory_target <- exp(lk_refractory_target + etalk_refractory_target)
    k_target_refractory <- exp(lk_target_refractory + cov_omicron_lk_target_refractory * SARS_VARIANT_OMICRON +
      cov_variant_unknown_lk_target_refractory * SARS_VARIANT_UNKNOWN + etalk_target_refractory)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    m_adapt <- exp(lm_adapt + etalm_adapt)
    tdelay_adapt <- exp(ltdelay_adapt + cov_omicron_ltdelay_adapt * SARS_VARIANT_OMICRON +
      cov_variant_unknown_ltdelay_adapt * SARS_VARIANT_UNKNOWN +
      cov_vaccine_ge2doses_ltdelay_adapt * SARS_VACCINE_GE2DOSES + etaltdelay_adapt)
    # Logit-normal on [0, 20] days (Methods: t0 restricted to 0-20 days)
    tdet_ind <- logitt_detection + etalogitt_detection
    t_detection <- 20 / (1 + exp(-tdet_ind))
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    V0 <- exp(lvirus0)
    T0 <- exp(ltarget0)

    # tau is measured from detection (Table S4); the deposited simulation
    # code integrates from -t0 on a detection-relative clock and switches m
    # on when that clock passes tau. Here t is days since infection.
    time_detect <- t - t_detection
    m_acq <- m_adapt * (time_detect > tdelay_adapt)
    # Methods: viral production is zero when IP < 1
    virus_production_rate <- prod_virus * infected * (infected >= 1)

    # Solver round-off drives virus to about -1e-10 once it is cleared;
    # the infection flux uses the non-negative part (identical whenever
    # virus >= 0), and the log10 output is floored at 1e-12 copies/mL.
    virus_pos <- max(virus, 0)

    d/dt(target) <- -kinfect * target * virus_pos - k_target_refractory * infected * target + k_refractory_target * refractory
    d/dt(refractory) <- k_target_refractory * infected * target - k_refractory_target * refractory
    d/dt(eclipse) <- kinfect * target * virus_pos - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected - m_acq * infected
    d/dt(virus) <- virus_production_rate - kel_virus * virus
    target(0) <- T0
    virus(0) <- V0

    log10_viral_load <- log10(max(virus, 1e-12))
    log10_viral_load ~ add(addSd)
  })
}
