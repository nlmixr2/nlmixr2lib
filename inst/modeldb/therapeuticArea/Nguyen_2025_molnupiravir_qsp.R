Nguyen_2025_molnupiravir_qsp <- function() {
  description <- paste(
    "QSP. Viroimmunologic model of Nguyen et al. (2025) characterising the",
    "antiviral effect of molnupiravir on SARS-CoV-2 in 577 outpatients of the",
    "PANORAMIC trial (final model, Table 1). A refractory target-cell model",
    "with an eclipse phase: uninfected target cells 'target' are infected by",
    "infectious virus 'virus' at rate beta into eclipse-phase cells 'eclipse',",
    "which become productively infected cells 'infected' at rate kappa and die",
    "at rate delta; a fraction of target cells becomes interferon-refractory",
    "('refractory') at rate phi and reverts at rate rho. Infected cells produce",
    "virions at a time-varying rate pi, of which a fixed fraction mu0 is",
    "infectious ('virus') and the rest noninfectious ('virus_ni'), both cleared",
    "at rate c. Spike antibodies follow a Gompertz function and increase the",
    "loss rate of infected cells through an Emax term. Molnupiravir inhibits",
    "viral production by two pathways: a direct maximal effect epsMV (time",
    "course from a phenomenologic intracellular-concentration model between",
    "tstart and tend) and a mutation-mediated effect that raises the transition",
    "mutation proportion and so lowers production via epsP. Outputs are log10",
    "nasopharyngeal viral load (log10 copies/mL), log10 spike antibodies (log10",
    "IU/mL), the transition mutation proportion (percent), and the probability",
    "of a positive viral culture (logistic in log10 infectious virus,",
    "Supplementary Table 5). Time is days since INFECTION, fixed 3 days before",
    "symptom onset; untreated simulations keep tstart = tend = 1e6."
  )
  reference <- paste(
    "Nguyen BT, Bertrand J, Aptekman AA, Zhang S, Standing JF, Lemenuel-Diot A,",
    "Breuer J, Lingas G, Guedj J. A Viroimmunologic Model to Characterize the",
    "Antiviral Effect of Molnupiravir in Outpatients Infected With SARS-CoV-2:",
    "Implication for Treatment Duration. J Infect Dis. 2025;232(1):e100-e110.",
    "doi:10.1093/infdis/jiaf158.",
    "Initial conditions and the identifiability-fixing constants (T0, mu0,",
    "kappa, c, one productively infected cell per 30 mL upper respiratory",
    "tract) follow Neant N, Lingas G, Le Hingrat Q, et al. Modeling SARS-CoV-2",
    "viral kinetics and association with mortality in hospitalized patients",
    "from the French COVID cohort. Proc Natl Acad Sci U S A.",
    "2021;118:e2017962118. doi:10.1073/pnas.2017962118."
  )
  vignette <- "Nguyen_2025_molnupiravir"

  # Eclipse-phase cells, the interferon-refractory target-cell pool and the
  # noninfectious virion pool are states of this viral-kinetic framework with
  # no register entry (Neant 2023 precedent for eclipse / virus_ni).
  paper_specific_compartments <- c("eclipse", "refractory", "virus_ni")
  paper_specific_parameters <- c(
    "bage_ke0",
    "bage_phi",
    "bmale_alpha1",
    "bmale_epsa",
    "lec90_antibody",
    "lantibody_max",
    "lgompertz_asymptote",
    "lgompertz_production",
    "lk_mutation_growth",
    "lk_eclipse_infected",
    "logit_eps_mv",
    "logit_mutation_0",
    "coef_viral_load_culture_positive",
    "ltime_inflection_antibody",
    "f_virus_infectious",
    "time_treatment_stop",
    "tstart",
    "lk_target_refractory",
    "lk_refractory_target",
    "lk_production_virus",
    "intercept_logit_culture_positive"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "no dosing compartment; molnupiravir enters as a closed-form",
      "time-varying efficacy active between tstart and tend (days since",
      "infection); set tstart = tend = 1e6 for an untreated subject"
    ),
    concentration = paste(
      "cells per mL (target, refractory, eclipse, infected) and virions per mL",
      "(virus, virus_ni); viral load observed as log10 copies/mL; spike",
      "antibodies as log10 IU/mL; transition mutation proportion as percent;",
      "effect compartment holds the normalised intracellular drug",
      "concentration (dimensionless, steady state = 1)"
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age at baseline (years)",
      units = "years",
      type = "continuous",
      notes = paste(
        "Linear effect in raw years (unit 'ln.y^-1', Table 1) on the typical",
        "value of the target-to-refractory conversion rate phi (betaAge/phi =",
        "-0.07) and of the molnupiravir effect-compartment rate ke0",
        "(betaAge/ke0 = -0.03), centred on AGEref. The Monolix centring value",
        "was not reported; AGEref is held at 50 years (the PANORAMIC lower",
        "eligibility age) so the Table 1 typical values apply at AGE = 50."
      ),
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "The male category (SEXF = 0) shifts the antibody asymptote coefficient",
        "alpha1 (betaMale/alpha1 = 0.16) and the maximal antibody effect epsA",
        "(betaMale/epsA = -0.34; Table 1). The Table 1 typical alpha1 and epsA",
        "are the female (reference) values."
      ),
      source_name = "male"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected nasopharyngeal epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced refractory (infection-resistant) target cells",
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
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_ni = list(
      analyte = "noninfectious SARS-CoV-2 virions",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    effect = list(
      analyte = "normalised intracellular molnupiravir concentration driving the mutation effect",
      units = "dimensionless (steady state = 1)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 577L,
    n_studies = 1L,
    age_range = "Adults aged >= 50 years, or > 18 years with relevant comorbidities",
    weight_range = "Not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Community (outpatient) adults with early symptomatic SARS-CoV-2",
      "infection (COVID-19), randomised shortly after symptom onset to usual",
      "care alone (untreated, n = 324) or usual care plus molnupiravir",
      "(treated, n = 253)."
    ),
    dose_range = "Usual care alone, or oral molnupiravir 800 mg twice daily for 5 days",
    regions = "United Kingdom",
    notes = paste(
      "PANORAMIC trial virology substudy, December 2021 to April 2022.",
      "Self-collected nasopharyngeal swabs (viral load, lower limit of",
      "quantification 2.0 log10 copies/mL) and dried blood spots (spike",
      "antibodies) on days 1, 5 and 14; transition mutation proportion by",
      "sequencing of positive samples; viral culture positivity as a binary",
      "endpoint (culture model fitted in 481 participants). Infection time was",
      "fixed to 3 days before symptom onset. Estimated with SAEM in Monolix",
      "2021R2 (final model: Table 1)."
    )
  )

  ini({
    # =========================================================================
    # Viral-kinetic parameters (Table 1; log-normal IIV unless noted). beta,
    # delta0, tA, A90 and P0 were estimated without IIV ('...' in Table 1).
    # =========================================================================
    lkinfect <- log(1.2e-5)
    label("Viral infectivity beta (mL/copy/day)") # Table 1: beta = 1.2e-5 copy^-1.mL.d^-1 (RSE 14%), no IIV
    lk_target_refractory <- log(3.2e-5)
    label("Conversion rate from target to refractory cells phi (1/cell/day)") # Table 1: phi = 3.2e-5 cell^-1.d^-1 (RSE 142%)
    lk_refractory_target <- log(2.2e-3)
    label("Reversion rate from refractory to target cells rho (1/day)") # Table 1: rho = 2.2e-3 d^-1 (RSE 40%)
    lkdeath_infected_initial <- log(0.64)
    label("Initial loss rate of productively infected cells delta0 (1/day)") # Table 1: delta0 = 0.64 d^-1 (RSE 5%), no IIV
    lk_production_virus <- log(4.8e4)
    label("Initial viral production rate per infected cell pi0 (copies/cell/day)") # Table 1: pi0 = 4.8e4 copies.cell^-1.d^-1 (RSE 30%)

    # Molnupiravir direct effect on viral production (bounded 0-1: logit-normal)
    logit_eps_mv <- log(0.67 / (1 - 0.67))
    label("Logit of molnupiravir maximal direct effect on viral production epsMV (unitless)") # Table 1: epsMV = 0.67 (RSE 9%); logit(0.67)

    # Viral-kinetic constants fixed for identifiability (Methods, 'Assumption on
    # Parameter Values'; T0, mu0, kappa, c per Neant 2021 [ref 14])
    lk_eclipse_infected <- fixed(log(4))
    label("Eclipse-to-productive transition rate kappa (1/day)") # Methods: kappa = 4 d^-1 (mean eclipse phase 6 h)
    lkel_virus <- fixed(log(10))
    label("Virion clearance rate c (1/day)") # Methods: c = 10 d^-1
    f_virus_infectious <- fixed(1e-4)
    label("Proportion of produced virions that are infectious (fraction)") # Methods: mu0 = 10^-4
    ltarget0 <- fixed(log(4e6))
    label("Initial target-cell density T0 (cells/mL)") # Methods: T0 = 4e6 cells/mL for a 30 mL URT [ref 14]
    ltdelay_symptom_onset <- fixed(log(3))
    label("Delay from infection to symptom onset tI (day)") # Methods: infection fixed 3 days before symptom onset

    # =========================================================================
    # Spike-antibody Gompertz dynamics and Emax effect on infected-cell loss
    # (Table 1). A(t) = Amax * exp(-exp(alpha1 - alpha2 * (t - tA))).
    # =========================================================================
    lantibody_max <- log(2.4e4)
    label("Maximum spike antibodies Amax (IU/mL)") # Table 1: Amax = 2.4e4 IU.mL^-1 (RSE 8%)
    lgompertz_asymptote <- log(0.56)
    label("Gompertz asymptote coefficient alpha1 (unitless)") # Table 1: alpha1 = 0.56 (RSE 9%); female (reference)
    lgompertz_production <- log(0.05)
    label("Gompertz inherent production rate alpha2 (1/day)") # Table 1: alpha2 = 0.05 (RSE 6%)
    ltime_inflection_antibody <- log(9.31)
    label("Time of Gompertz inflexion from infection tA (day)") # Table 1: tA = 9.31 d (RSE 5%), no IIV
    lemax_antibody <- log(1.08)
    label("Maximal antibody effect on infected-cell elimination epsA (unitless)") # Table 1: epsA = 1.08 (RSE 14%); female (reference)
    lec90_antibody <- log(1.7e4)
    label("Spike antibodies giving 90% of maximal antibody effect A90 (IU/mL)") # Table 1: A90 = 1.7e4 IU.mL^-1 (RSE 33%), no IIV

    # =========================================================================
    # Transition-mutation dynamics and the molnupiravir mutation effect
    # (Table 1). logit(P) = logit(P0) + kP * t + epsMP * Ce(t).
    # =========================================================================
    logit_mutation_0 <- log(0.65 / (1 - 0.65))
    label("Logit of the initial transition mutation proportion P0 (unitless)") # Table 1: P0 = 0.65 (RSE 0.3%), no IIV
    lk_mutation_growth <- log(0.02)
    label("Natural growth rate of the transition mutation proportion kP (1/day)") # Table 1: kP = 0.02 d^-1 (RSE 8%)
    lke0 <- log(0.50)
    label("Transfer rate between molnupiravir plasma and effect compartments ke0 (1/day)") # Table 1: ke0 = 0.50 d^-1 (RSE 45%)
    lslope_mutation_effect <- log(3.09)
    label("Effect size of molnupiravir on the transition mutation proportion epsMP (unitless)") # Table 1: epsMP = 3.09 (RSE 9%)
    lslope_mutation_production <- log(1.09)
    label("Effect size of the transition mutation proportion on viral production epsP (unitless)") # Table 1: epsP = 1.09 (RSE 15%)

    # Molnupiravir intracellular elimination rate (fixed; Methods)
    lkel_molnupiravir <- fixed(log(2.5))
    label("Molnupiravir intracellular elimination rate k (1/day)") # Methods: k = 2.5 d^-1 (6 h intracellular half-life) [ref 17]

    # Treatment window (days since infection). Defaults give no treatment; a
    # treated subject sets tstart = tI + (days from symptom onset to treatment)
    # and tend = tstart + treatment duration (5 days in PANORAMIC).
    tstart <- fixed(1e6)
    label("Molnupiravir start time, days since infection (day)") # model input; 1e6 = untreated
    time_treatment_stop <- fixed(1e6)
    label("Molnupiravir stop time, days since infection (day)") # model input; 1e6 = untreated

    # =========================================================================
    # Culture-positivity logistic sub-model (Supplementary Table 5, best model
    # 'Infectious viral load alone'): logit(Pculture) = log(a0) +
    # log(ORv) * log10(virus). la0 IS the logit intercept, lORv the per-log10
    # slope.
    # =========================================================================
    intercept_logit_culture_positive <- log(3.06e-4)
    label("Logit intercept of the culture-positivity model, log(a0) (unitless)") # Supp Table 5: a0 = 3.06e-4 (RSE 18%)
    coef_viral_load_culture_positive <- log(5.07)
    label("Log odds ratio per log10 infectious viral load, log(ORv) (unitless)") # Supp Table 5: ORv = 5.07 (RSE 2%)

    # =========================================================================
    # Covariate effects (Table 1).
    # =========================================================================
    bage_phi <- -0.07
    label("Effect of age on log phi, per year from AGEref (unitless)") # Table 1: betaAge/phi = -0.07 ln.y^-1 (RSE 39%)
    bage_ke0 <- -0.03
    label("Effect of age on log ke0, per year from AGEref (unitless)") # Table 1: betaAge/ke0 = -0.03 ln.y^-1 (RSE 29%)
    bmale_alpha1 <- 0.16
    label("Effect of male sex on alpha1 (unitless)") # Table 1: betaMale/alpha1 = 0.16 (RSE 32%)
    bmale_epsa <- -0.34
    label("Effect of male sex on epsA (unitless)") # Table 1: betaMale/epsA = -0.34 (RSE 24%)

    # =========================================================================
    # Between-subject variability. Table 1 reports SDs of the random effects;
    # the variances below are their squares. Parameters with '...' in Table 1
    # (beta, delta0, tA, A90, P0) carry no IIV.
    # =========================================================================
    etalk_target_refractory ~ 10.0489 # Table 1: SD 3.17 (RSE 7%); 3.17^2
    etalk_refractory_target ~ 3.2041 # Table 1: SD 1.79 (RSE 17%); 1.79^2
    etalk_production_virus ~ 0.3249 # Table 1: SD 0.57 (RSE 38%); 0.57^2
    etalogit_eps_mv ~ 1.1449 # Table 1: SD 1.07 (RSE 33%) on the logit scale; 1.07^2
    etalantibody_max ~ 0.25 # Table 1: SD 0.5 (RSE 6%); 0.5^2
    etalgompertz_asymptote ~ 0.1089 # Table 1: SD 0.33 (RSE 11%); 0.33^2
    etalgompertz_production ~ 0.36 # Table 1: SD 0.60 (RSE 6%); 0.60^2
    etalemax_antibody ~ 0.5184 # Table 1: SD 0.72 (RSE 6%); 0.72^2
    etalk_mutation_growth ~ 0.0001 # Table 1: SD 0.01 (RSE 12%); 0.01^2
    etalke0 ~ 0.7225 # Table 1: SD 0.85 (RSE 9%); 0.85^2
    etalslope_mutation_effect ~ 0.1369 # Table 1: SD 0.37 (RSE 21%); 0.37^2
    etalslope_mutation_production ~ 0.3721 # Table 1: SD 0.61 (RSE 19%); 0.61^2
    etaintercept_logit_culture_positive ~ 0.1764 # Supp Table 5: SD 0.42 (RSE 45%) on the culture intercept; 0.42^2

    # =========================================================================
    # Residual error (Table 1). Additive on each transformed output scale.
    # =========================================================================
    addSd_log10_viral_load <- 0.80
    label("Additive residual SD on log10 viral load (log10 copies/mL)") # Table 1: sigmaV = 0.80 (RSE 2%)
    addSd_log10_spike_ab <- 0.16
    label("Additive residual SD on log10 spike antibodies (log10 IU/mL)") # Table 1: sigmaA = 0.16 (RSE 3%)
    addSd_transition_pct <- 18
    label("Additive residual SD on the transition mutation proportion (%)") # Table 1: sigmaP = 18 (RSE 2%)
  })

  model({
    # =========================================================================
    # Individual parameters. Covariates centred at AGEref = 50 y and the female
    # reference (SEXF = 1); for the reference subject the covariate terms vanish
    # and the Table 1 typical values apply.
    # =========================================================================
    AGEref <- 50

    kinfect <- exp(lkinfect)
    k_target_refractory <- exp(lk_target_refractory + bage_phi * (AGE - AGEref) + etalk_target_refractory)
    k_refractory_target <- exp(lk_refractory_target + etalk_refractory_target)
    kdeath_infected_initial <- exp(lkdeath_infected_initial)
    k_production_virus <- exp(lk_production_virus + etalk_production_virus)
    epsMV <- expit(logit_eps_mv + etalogit_eps_mv)

    k_eclipse_infected <- exp(lk_eclipse_infected)
    kel_virus <- exp(lkel_virus)
    T0 <- exp(ltarget0)

    antibody_max <- exp(lantibody_max + etalantibody_max)
    gompertz_asymptote <- exp(lgompertz_asymptote + bmale_alpha1 * (1 - SEXF) + etalgompertz_asymptote)
    gompertz_production <- exp(lgompertz_production + etalgompertz_production)
    tA <- exp(ltime_inflection_antibody)
    epsA <- exp(lemax_antibody + bmale_epsa * (1 - SEXF) + etalemax_antibody)
    A90 <- exp(lec90_antibody)
    A50 <- A90 / 9 # EA = epsA * A/(A + A50); 90% effect at A90 implies A50 = A90/9

    P0logit <- logit_mutation_0
    k_mutation_growth <- exp(lk_mutation_growth + etalk_mutation_growth)
    ke0 <- exp(lke0 + bage_ke0 * (AGE - AGEref) + etalke0)
    epsMP <- exp(lslope_mutation_effect + etalslope_mutation_effect)
    epsP <- exp(lslope_mutation_production + etalslope_mutation_production)
    kel_molnupiravir <- exp(lkel_molnupiravir)

    a0logit <- intercept_logit_culture_positive + etaintercept_logit_culture_positive
    ORvlog <- coef_viral_load_culture_positive

    # =========================================================================
    # Molnupiravir time course (Supplementary Text 1, Equation 1). The
    # normalised intracellular concentration Cpk has steady state 1, so the
    # direct efficacy is EMV = Cpk / (Cpk + EC50) with EC50 = (1 - epsMV)/epsMV.
    # Time arguments are floored at 0 so the exponentials stay finite outside
    # the branch each indicator selects.
    # =========================================================================
    during <- (t >= tstart) * (t <= time_treatment_stop)
    after <- (t > time_treatment_stop)
    ad <- max(t - tstart, 0) # time since start, floored at 0
    aa <- max(t - time_treatment_stop, 0) # time since end, floored at 0
    trtdur <- time_treatment_stop - tstart # treatment duration (constant)
    expd <- exp(-kel_molnupiravir * ad)
    plateau <- 1 - exp(-kel_molnupiravir * trtdur) # on-treatment plateau reached at tend

    Cpk <- during * (1 - expd) + after * plateau * exp(-kel_molnupiravir * aa)

    EMV_during <- epsMV * (1 - expd) / (1 - epsMV * expd)
    EMV_after <- epsMV * plateau / (epsMV * plateau + (1 - epsMV) * exp(kel_molnupiravir * aa))
    EMV <- during * EMV_during + after * EMV_after

    # =========================================================================
    # Mutation effect compartment (dCe/dt = ke0 * (Cpk - Ce)) and the mutation
    # load term ML(t) = kP * t + epsMP * Ce that drives both the transition
    # proportion and the mutation-mediated viral inhibition.
    # =========================================================================
    EMP <- epsMP * effect
    mutLoad <- k_mutation_growth * t + EMP

    # Time-varying viral production (Results): pi(t) = pi0 * (1 - EMV) *
    # exp(-epsP * [kP*t + EMP]).
    pit <- k_production_virus * (1 - EMV) * exp(-epsP * mutLoad)

    # =========================================================================
    # Spike antibody (Gompertz) and its Emax effect raising infected-cell loss
    # delta(t) = delta0 * (1 + EA(t)).
    # =========================================================================
    Ab <- antibody_max * exp(-exp(gompertz_asymptote - gompertz_production * (t - tA)))
    EA <- epsA * Ab / (Ab + A50)
    deltat <- kdeath_infected_initial * (1 + EA)

    # =========================================================================
    # Refractory target-cell model with eclipse phase and an infectious /
    # noninfectious virion split (Methods / Results). Time is days since
    # infection.
    # =========================================================================
    d/dt(target) <- -kinfect * virus * target - k_target_refractory * infected * target + k_refractory_target * refractory
    d/dt(refractory) <- k_target_refractory * infected * target - k_refractory_target * refractory
    d/dt(eclipse) <- kinfect * virus * target - k_eclipse_infected * eclipse
    d/dt(infected) <- k_eclipse_infected * eclipse - deltat * infected
    d/dt(virus) <- f_virus_infectious * pit * infected - kel_virus * virus
    d/dt(virus_ni) <- (1 - f_virus_infectious) * pit * infected - kel_virus * virus_ni
    d/dt(effect) <- ke0 * Cpk - ke0 * effect

    # Initial conditions at infection (Neant 2021): T = T0, one productively
    # infected cell in the 30 mL URT (infected = 1/30 cells/mL); all other
    # states 0.
    target(0) <- T0
    infected(0) <- 1 / 30

    # =========================================================================
    # Outputs. tsymptom maps model time to days since symptom onset.
    # =========================================================================
    tsymptom <- t - exp(ltdelay_symptom_onset)

    # max() floors keep the log finite before virus appears and guard against a
    # marginally negative state undershoot under extreme random-effect draws.
    log10_viral_load <- log10(max(virus + virus_ni, 1e-10))
    log10_spike_ab <- log10(Ab)
    transition_pct <- 100 * expit(P0logit + mutLoad)

    # Culture-positivity probability (derived; logistic in log10 infectious
    # virus).
    prob_culture <- expit(a0logit + ORvlog * log10(max(virus, 1e-10)))

    # Total molnupiravir inhibition of viral replication, 1 - pi(t)/pi0
    # (Figure 5; reported at 93% at the end of a 5-day course). Derived.
    repl_inhibition_pct <- 100 * (1 - (1 - EMV) * exp(-epsP * mutLoad + epsP * k_mutation_growth * t))

    log10_viral_load ~ add(addSd_log10_viral_load)
    log10_spike_ab ~ add(addSd_log10_spike_ab)
    transition_pct ~ add(addSd_transition_pct)
  })
}
