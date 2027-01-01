Neant_2021_covid19_mortality <- function() {
  description <- paste(
    "Joint SARS-CoV-2 viral-kinetic / survival model of Neant et al. (2021),",
    "fitted to nasopharyngeal viral load and mortality in 655 hospitalised",
    "patients of the French COVID cohort (final model, Table 2). Viral load",
    "follows a target-cell limited model with an eclipse phase and an",
    "antigen-driven immune response (the paper's 'Model F'): target cells",
    "'target' are infected by infectious virus 'virus' at rate beta into",
    "eclipse-phase cells 'eclipse', which become productively infected cells",
    "'infected' at rate k and are lost at the baseline rate delta plus a",
    "saturable antigen-driven term phi * immune / (immune + theta); infected",
    "cells produce virions at rate p, of which a fraction mu is infectious",
    "('virus') and the rest noninfectious ('virus_ni'), both cleared at rate",
    "c. A dimensionless immune effector 'immune' is stimulated by infected",
    "cells and decays at rate df. Time is days since INFECTION (one",
    "productively infected cell in the 30 mL upper respiratory tract, i.e.",
    "infected(0) = 1/30 cells/mL, target(0) = T0 = 1.33e5 cells/mL); the",
    "estimated time to infection Tinf maps it to days since symptom onset",
    "(output tsymptom = time - Tinf). The maximal immune clearance phi takes",
    "separate typical values for patients aged >= 65 years (AGE_GE65). A",
    "joint parametric (exponential) overall-survival sub-model couples the",
    "current log10 viral load to the mortality hazard (hazard ratio 1.31 per",
    "log10 copies/mL) alongside the risk factors male gender (2.55), age >=",
    "65 y (2.58) and chronic pulmonary disease (2.31). The baseline hazard",
    "rate lambda was estimated but NOT reported in the paper, so cumhaz_os /",
    "sur_os are a RELATIVE overall-survival hazard (lambda held at 1/day);",
    "absolute survival is not reproducible. See the vignette Errata."
  )
  reference <- paste(
    "Neant N, Lingas G, Le Hingrat Q, Ghosn J, Engelmann I, Lepiller Q,",
    "Gaymard A, Ferre V, Hartard C, Plantier JC, Thibault V, Marlet J,",
    "Montes B, Bouiller K, Lescure FX, Timsit JF, Faure E, Poissy J,",
    "Chidiac C, Raffi F, Kimmoun A, Etienne M, Richard JC, Tattevin P,",
    "Garot D, Le Moing V, Bachelet D, Tardivon C, Duval X, Yazdanpanah Y,",
    "Mentre F, Laouenan C, Visseaux B, Guedj J; French COVID cohort",
    "investigators and study group. Modeling SARS-CoV-2 viral kinetics and",
    "association with mortality in hospitalized patients from the French",
    "COVID cohort. Proc Natl Acad Sci U S A. 2021;118(8):e2017962118.",
    "doi:10.1073/pnas.2017962118"
  )
  vignette <- "Neant_2021_covid19_mortality"

  # Eclipse-phase cells, the noninfectious virion pool, and the dimensionless
  # immune effector are states of this viral-kinetic framework with no
  # register entry.
  paper_specific_compartments <- c("eclipse", "virus_ni", "immune")

  paper_specific_parameters <- c("lprod_virus_rbase_target", "lk_eclipse_infected", "f_virus_infectious")

  units <- list(
    time = "day",
    dosing = "no dosing (natural infection; no drug administered)",
    concentration = paste(
      "cells (target, eclipse, infected) and virions (virus, virus_ni) per mL",
      "of upper respiratory tract; dimensionless immune effector; viral load",
      "observed as log10 copies per mL; cumhaz_os is a relative cumulative",
      "overall-survival hazard"
    )
  )

  covariateData <- list(
    AGE_GE65 = list(
      description = "Age 65 years or older at admission (1 = age >= 65 y, 0 = age < 65 y)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (age < 65 years)",
      notes = paste(
        "Selects the age-specific typical value of the maximal immune",
        "clearance rate phi (Table 2 rows phi age(<65) / phi age(>=65)); the",
        "two strata share one random effect. Also a risk factor in the",
        "overall-survival hazard (Table 2 hazard ratio 2.58)."
      ),
      source_name = "age >= 65 years"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Risk factor in the overall-survival hazard. The paper reports the",
        "hazard ratio for MALE gender (2.55, Table 2); the model applies it",
        "to (1 - SEXF) so a male subject (SEXF = 0) carries the hazard",
        "ratio. Does not enter the viral-kinetic sub-model."
      ),
      source_name = "male gender"
    ),
    DIS_PULM_CHRONIC = list(
      description = "Chronic pulmonary disease, excluding asthma (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no chronic pulmonary disease)",
      notes = paste(
        "ISARIC comorbidity 'chronic pulmonary disease (not asthma)'; broader",
        "than COPD alone (DIS_COPD). Risk factor in the overall-survival",
        "hazard (Table 2 hazard ratio 2.31). Does not enter the viral-kinetic",
        "sub-model. Time-fixed per subject."
      ),
      source_name = "chronic pulmonary disease (not asthma)"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected upper-respiratory-tract epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (not yet productive) infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "infectious SARS-CoV-2 virions",
      units = "virions/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni = list(
      analyte = "noninfectious SARS-CoV-2 virions",
      units = "virions/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "dimensionless antigen-driven immune effector",
      units = "(dimensionless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz_os = list(
      analyte = "relative overall-survival cumulative hazard (baseline rate not reported)",
      units = "(dimensionless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 655L,
    n_studies = 1L,
    age_range = "Adults; median 60 years (IQR 48-72); 41% aged >= 65 years",
    age_median = "60 years",
    weight_range = "Not reported",
    sex_female_pct = 41.0,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Hospitalised adults with laboratory-confirmed SARS-CoV-2 infection",
      "(COVID-19), admitted before 1 April 2020 (pre-variant, pre-vaccine).",
      "77% in a conventional ward and 23% in intensive care at admission;",
      "median 7 days (IQR 3-9) from symptom onset to admission."
    ),
    dose_range = "Not applicable (no drug modelled; natural infection)",
    regions = "France (18 hospitals, French COVID multicentre prospective cohort)",
    notes = paste(
      "French COVID cohort, enrolled 5 February to 1 April 2020. 655",
      "patients; 587 nasopharyngeal swabs within 2 days of admission",
      "(median viral load 6.3 log10 copies/mL); 284 with at least two viral",
      "load measurements (longitudinal sub-cohort). 78 (12%) died during",
      "follow-up (median time to death 17 days after symptom onset). Viral",
      "load below the limit of detection (Ct > 37; ~2 log10 for E gene, 2.7",
      "log10 for IP4) was censored in the fit. Covariate screen retained only",
      "age >= 65 y on the viral-kinetic parameter phi, and male gender, age",
      ">= 65 y and chronic pulmonary disease on the mortality hazard.",
      "Baseline characteristics: Table 1. Fitted in Monolix 2018R2 (SAEM)."
    )
  )

  ini({
    # Viral-kinetic parameters (final 'Model F', Table 2; log-normal IIV).
    # Random effects are log-normal: psi_i = gamma * exp(eta_i), so the
    # 'Random effect SD' column is the SD of eta_i and the variances below
    # are its square.
    lkinfect <- log(1.46e-5)
    label("Infection rate beta (mL/virion/day)") # Table 2 Model F: beta = 1.46e-5 mL.virus^-1.d^-1 (RSE 23.4%)
    lprod_virus_rbase_target <- log(1.48e11)
    label("Product p*T0 of viral production rate and target-cell density (virions/mL/day)") # Table 2 Model F: pT0 = 1.48e11 virus.mL^-1.d^-1 (RSE 26.8%); only the product is identifiable
    lkdeath_infected <- log(0.33)
    label("Baseline loss rate of productively infected cells delta (1/day)") # Table 2 Model F: delta = 0.33 1/day (RSE 30.0%)
    lkkill_immune_agelt65 <- log(0.92)
    label("Maximal antigen-driven immune clearance of infected cells phi, age < 65 years (1/day)") # Table 2 Model F: phi age(<65) = 0.92 1/day (RSE 8.67%)
    lkkill_immune_agege65 <- log(0.65)
    label("Maximal antigen-driven immune clearance of infected cells phi, age >= 65 years (1/day)") # Table 2 Model F: phi age(>=65) = 0.65 1/day (RSE 23.3%)
    lec50_kill_effector <- log(70)
    label("Immune-effector level giving half-maximal clearance theta (unitless)") # Table 2 Model F: theta = 70 F.mL^-1 (RSE 80.8%)
    ltdelay_symptom_onset <- log(4.8)
    label("Time from infection to symptom onset Tinf (day)") # Table 2 Model F: Tinf = 4.8 days (RSE 3.2%)

    # Viral-kinetic constants held at literature / assumption values
    # (Methods, 'Assumptions on parameter values'; Fig. S7 caption gives the
    # reference model k = 4 d^-1, c = 10 d^-1).
    lk_eclipse_infected <- fixed(log(4))
    label("Eclipse-to-productive transition rate k (1/day)") # Methods / Fig. S7: reference model k = 4 1/day
    lkel_virus <- fixed(log(10))
    label("Virion clearance rate c (1/day)") # Methods: c fixed to 10 1/day
    lkdeath_effector <- fixed(log(0.4))
    label("Immune-effector decay rate df (1/day)") # Methods: df fixed to 0.4 1/day
    f_virus_infectious <- fixed(1e-4)
    label("Fraction of produced virions that are infectious mu (fraction)") # Methods: mu fixed to 10^-4
    target0 <- fixed(1.33e5)
    label("Target-cell density at infection T0 (cells/mL)") # Methods: T0 fixed to 1.33e5 cells/mL (4e8 URT cells / 30 mL * 1% ACE2+)

    # Between-subject variability (Table 2 Model F 'Random effect SD'; the
    # variances are the squares of the reported SDs).
    etalkinfect ~ 0.4225 # Table 2 Model F: SD of beta random effect 0.65 (RSE 26.1%); 0.65^2
    etalprod_virus_rbase_target ~ 3.3124 # Table 2 Model F: SD of pT0 random effect 1.82 (RSE 7.7%); 1.82^2
    etalkdeath_infected ~ 0.8649 # Table 2 Model F: SD of delta random effect 0.93 (RSE 22.3%); 0.93^2
    etalkkill_immune ~ 0.04 # Table 2 Model F: SD of phi random effect 0.20 (RSE 31.2%), shared by both age strata; 0.20^2
    etaltdelay_symptom_onset ~ 0.0144 # Table 2 Model F: SD of Tinf random effect 0.12 (RSE 14.7%); 0.12^2

    # Residual error (Table 2 Model F): additive on the log10 scale.
    addSd_log10_viral_load <- 1.49
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Table 2 Model F: sigma = 1.49 virus.mL^-1 (RSE 4.0%), additive on log10 scale

    # Joint overall-survival (mortality) sub-model, Table 2 Model F. The paper
    # reports hazard ratios; the log-hazard-ratio coefficients are their logs.
    # The baseline exponential rate lambda was estimated but not reported, so
    # it is held at 1/day and cumhaz_os / sur_os are RELATIVE (see Errata).
    cov_male_os <- log(2.55)
    label("OS log-hazard-ratio coefficient for male gender (unitless)") # Table 2 Model F: male gender HR 2.55 (RSE 25.2%)
    cov_age65_os <- log(2.58)
    label("OS log-hazard-ratio coefficient for age >= 65 years (unitless)") # Table 2 Model F: age >= 65 y HR 2.58 (RSE 37.9%)
    cov_cpd_os <- log(2.31)
    label("OS log-hazard-ratio coefficient for chronic pulmonary disease (unitless)") # Table 2 Model F: chronic pulmonary disease HR 2.31 (RSE 36.8%)
    cov_vl_os <- log(1.31)
    label("OS log-hazard-ratio coefficient per log10 viral load, nu (unitless)") # Table 2 Model F: viral load HR 1.31 per log10 copies/mL (RSE 17.0%)
    lhaz_rate_os <- fixed(log(1))
    label("Baseline overall-survival hazard rate lambda; NOT reported, held at 1/day (1/day)") # Methods: exponential baseline hazard with constant rate lambda; value not reported in paper or SI
  })

  model({
    # Individual viral-kinetic parameters; age >= 65 years selects the second
    # typical value of phi (Table 2), with one random effect shared by strata.
    kinfect <- exp(lkinfect + etalkinfect)
    prod_virus_rbase_target <- exp(lprod_virus_rbase_target + etalprod_virus_rbase_target)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    phi <- exp(lkkill_immune_agelt65 * (1 - AGE_GE65) + lkkill_immune_agege65 * AGE_GE65 + etalkkill_immune)
    ec50_kill_effector <- exp(lec50_kill_effector)
    tdelay_symptom_onset <- exp(ltdelay_symptom_onset + etaltdelay_symptom_onset)
    k_eclipse_infected <- exp(lk_eclipse_infected)
    kel_virus <- exp(lkel_virus)
    dfimm <- exp(lkdeath_effector)

    # Only the product p*T0 is identifiable; recover p with T0 fixed.
    p <- prod_virus_rbase_target / target0

    # Equation 2 with the Model F antigen-driven loss term (Equation 1):
    # the productively infected cells are cleared at delta plus the saturable
    # immune term phi * immune / (immune + theta).
    d/dt(target) <- -kinfect * virus * target
    d/dt(eclipse) <- kinfect * virus * target - k_eclipse_infected * eclipse
    d/dt(infected) <- k_eclipse_infected * eclipse - kdeath_infected * infected - phi * immune / (immune + ec50_kill_effector) * infected
    d/dt(virus) <- f_virus_infectious * p * infected - kel_virus * virus
    d/dt(virus_ni) <- (1 - f_virus_infectious) * p * infected - kel_virus * virus_ni
    # Equation 3: immune effector stimulated by infected cells, decays at df.
    d/dt(immune) <- infected - dfimm * immune

    # Initial conditions at infection (Methods, 'Initial conditions at
    # infection'): one productively infected cell in the 30 mL URT gives
    # infected(0) = 1/30 cells/mL; target starts at T0, all other states 0.
    target(0) <- target0
    infected(0) <- 1 / 30

    # Total measured viral load = infectious + noninfectious virions (same
    # clearance c); observed as log10 copies/mL. The 1e-10 floor keeps the
    # log finite at the infection time before virions appear.
    v_total <- virus + virus_ni
    log10_viral_load <- log10(v_total + 1e-10)

    # Map model time (days since infection) to days since symptom onset.
    tsymptom <- t - tdelay_symptom_onset

    # Instantaneous loss rate of productively infected cells (Fig. 3B): the
    # baseline delta plus the saturable antigen-driven term. Ranges from delta
    # (low antigen) to delta + phi (maximal immune effect at peak infection).
    loss_rate <- kdeath_infected + phi * immune / (immune + ec50_kill_effector)

    # Joint overall-survival hazard (Table 2 Model F). hi(t) = lambda *
    # exp(sum gamma_j z_ij + nu * log10 V(t)). The baseline rate lambda is
    # unreported and held at 1/day, so hazard_os / cumhaz_os / sur_os are a
    # RELATIVE overall-survival hazard: the viral-load coupling (HR 1.31 per
    # log10) and the risk-factor hazard ratios are reproduced, but the
    # absolute survival level is not (see vignette Errata).
    haz_rate_os <- exp(lhaz_rate_os)
    rel_hazard_os <- exp(
      cov_male_os * (1 - SEXF) +
        cov_age65_os * AGE_GE65 +
        cov_cpd_os * DIS_PULM_CHRONIC +
        cov_vl_os * log10_viral_load
    )
    hazard_os <- haz_rate_os * rel_hazard_os
    d/dt(cumhaz_os) <- hazard_os
    sur_os <- exp(-cumhaz_os)

    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
