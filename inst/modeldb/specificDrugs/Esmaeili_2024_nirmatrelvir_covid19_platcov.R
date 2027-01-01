Esmaeili_2024_nirmatrelvir_covid19_platcov <- function() {
  description <- paste(
    "QSP (within-host viral dynamics + PK/PD). Joint fit of the SARS-CoV-2",
    "viral-dynamic + nirmatrelvir PK/PD model of Esmaeili et al. (2024) to",
    "individual viral loads of the PLATCOV trial (85 untreated, 58",
    "nirmatrelvir/ritonavir 300/100 mg twice daily for 5 days; oropharyngeal",
    "swabs) pooled with 1023 symptomatic Omicron infections of the NBA cohort",
    "(Table S5). Same structure as Esmaeili_2024_nirmatrelvir_covid19: five",
    "viral states (target, refractory, eclipse, infected, virus) with an",
    "innate refractory response and an acquired cytolytic response switching",
    "on at tzero + tau days after infection, and nirmatrelvir efficacy",
    "(1 - eps) blocking virion production. PK parameters are fixed at the",
    "population values of Table S2 and PD parameters other than the IC50 at",
    "the in vitro values (Table S4); the in vivo potency reduction factor prf",
    "is estimated with log-normal IIV. Time is days since infection; the",
    "study indicator STUDY_PLATCOV shifts tau and tzero, which in PLATCOV are",
    "measured from the baseline swab rather than from first detection.",
    "Table S5 does not report the IIV correlations it estimated, so the",
    "random effects are uncorrelated here.",
    "Solve with hmax = 0.05 day (or an output grid of 0.05 day or finer):",
    "the acquired-response switch is a discontinuity inside model() that a",
    "coarse integration step can cross late."
  )
  reference <- paste(
    "Esmaeili S, Owens K, Wagoner J, Polyak SJ, White JM, Schiffer JT.",
    "A unifying model to explain frequent SARS-CoV-2 rebound after",
    "nirmatrelvir treatment and limited prophylactic efficacy.",
    "Nat Commun. 2024;15:5478. doi:10.1038/s41467-024-49458-9"
  )
  vignette <- "Esmaeili_2024_nirmatrelvir_covid19"

  paper_specific_compartments <- c("refractory", "eclipse")
  paper_specific_parameters <- c("lratio_ic50_invivo_invitro", "lk_refractory_target", "lk_target_refractory")

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL (nirmatrelvir plasma, Cc); log10 copies/mL (log10_viral_load)"
  )

  covariateData <- list(
    STUDY_PLATCOV = list(
      description = "Subject is a PLATCOV trial participant (either arm)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = NBA cohort (symptomatic Omicron infection)",
      notes = paste(
        "Monolix covariate tCat_Cohort (G_NBA vs G_PLATCOV_PLATCOV_trtmnt).",
        "Shifts log(tau) by -0.831 and logit(tzero) by +1.05. Table S5 prints",
        "both rows as the deviation 'for NBA'; the deposited individual",
        "estimates put the NBA subjects at the reference values (mean",
        "conditional eta about 0) and the PLATCOV subjects at the shifted ones,",
        "and Results states the PLATCOV t0 is the larger. Time in PLATCOV is",
        "measured from the baseline swab, in the NBA cohort from first detection."
      ),
      source_name = "cat_Cohort"
    ),
    SARS_VACCINE_GE2DOSES = list(
      description = "Received at least two SARS-CoV-2 vaccine doses (second dose or later, including boosters)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 = two or more doses is the Table S5 reference group; 0 = unvaccinated, first dose only, or no record",
      notes = paste(
        "Monolix covariate tCat_VaccStatus (G_Boosted_Five dose_Fourth",
        "dose_Second dose vs G_First dose_No record_Unvaccinated). Table S5",
        "reports the shift for the unvaccinated / no-record group (-0.057 on",
        "log tau), so the model applies it to (1 - SARS_VACCINE_GE2DOSES)."
      ),
      source_name = "cat_VaccStatus"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible upper-airway epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced refractory (infection-resistant) epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (infected, not yet virus-producing) epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 viral RNA (free virus, nasal or oropharyngeal swab)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    depot = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "nirmatrelvir",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1166L,
    n_studies = 2L,
    age_range = "PLATCOV: young adults without comorbidities (ranges not reported in the paper).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Symptomatic SARS-CoV-2 Omicron infection. PLATCOV: 85 untreated and 58",
      "nirmatrelvir/ritonavir-treated low-risk adults enrolled within 4 days of",
      "symptom onset (daily oropharyngeal swabs days 0-7 and 14). NBA cohort:",
      "1023 symptomatic Omicron infections, which inform the pre-enrolment",
      "phase of infection."
    ),
    dose_range = "Nirmatrelvir/ritonavir 300 mg / 100 mg twice daily for 5 days (PLATCOV treatment arm).",
    regions = "PLATCOV: not stated in the paper (open-label, randomized adaptive platform trial); NBA: United States.",
    notes = paste(
      "PLATCOV individual viral loads from Schilling et al.; the two tonsil",
      "swabs per visit were averaged. Subject counts are those of the",
      "deposited individual-parameter file (NBA 1023, PLATCOV 85 + 58).",
      "Fitted in Monolix 2023R1."
    )
  )

  ini({
    # ---- Viral dynamics (Table S5) ----
    # log10-scale parameters of the source carried on the natural-log scale:
    # ln(x) = log10(x) * log(10); ln-scale SDs are log10-scale SDs * log(10).
    lkinfect <- log(10^-7.28)
    label("Viral infectivity beta (mL/copies/day)") # Table S5 'log10 beta' = -7.28
    lprod_virus <- log(10^2.72)
    label("Virion production rate per productively infected cell pi (copies/mL/cell/day)") # Table S5 'log10 pi' = 2.72
    lk_refractory_target <- log(10^-1.57)
    label("Reversion rate of refractory to susceptible cells rho (1/day)") # Table S5 'log10 rho' = -1.57
    lk_target_refractory <- log(10^-5.01)
    label("Conversion rate of susceptible to refractory cells phi (1/cell/day)") # Table S5 'log10 phi' = -5.01
    lkdeath_infected <- log(1.49)
    label("Infected-cell clearance rate delta (1/day)") # Table S5 'delta' = 1.49
    lm_adapt <- log(20.9)
    label("Acquired-immunity increase in infected-cell clearance m (1/day)") # Table S5 'm' = 20.9
    ltdelay_adapt <- log(10.8)
    label("Onset of acquired immunity relative to detection, NBA reference tau (day)") # Table S5 'tau' = 10.8
    logitt_detection <- log(2.13 / (20 - 2.13))
    label("Delay from infection to detection, NBA reference tzero, logit of tzero on (0, 20) days (unitless)") # Table S5 't0' = 2.13, 'logit[0,20]'

    cov_unvacc_tau <- -0.057
    label("Unvaccinated / first-dose / no-record shift in log tau, log scale (unitless)") # Table S5 'Deviation from tau for unvaccinated/no record' = -0.057
    cov_platcov_tau <- -0.831
    label("PLATCOV shift in log tau, log scale (unitless)") # Table S5 row 'Deviation from tau' = -0.831 (printed 'for NBA Omicron Individuals'; see vignette)
    cov_platcov_t_detection <- 1.05
    label("PLATCOV shift in logit tzero, logit scale (unitless)") # Table S5 row 'Deviation from t0' = 1.05 (printed 'for NBA'; see vignette)

    lvirus0 <- fixed(log(97))
    label("Viral inoculum at infection V0 (copies/mL)") # Table S5 'V0' = 97 (fixed)
    ltarget0 <- fixed(log(1e7))
    label("Susceptible cells at infection S0 (cells)") # Table S5 'S0' (Ortiz et al.); Methods 'We start the simulations with 10^7 susceptible cells'
    lkel_virus <- fixed(log(15))
    label("Free-virus clearance rate gamma (1/day)") # Table S5 'gamma' = 15 (Goyal et al.)
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive transition rate kappa (1/day)") # Table S5 '1/k' = 1/4

    # ---- Nirmatrelvir PK, fixed at the population values (Table S2) ----
    lka <- fixed(log(9.98))
    label("Absorption rate constant ka (1/day)") # Table S2 'kappa_a' = 9.98; Methods 'We fixed the PK parameters to the estimated population values'
    lk12 <- fixed(log(1.58))
    label("Plasma-to-lung transfer rate constant kPL (1/day)") # Table S2 'kappa_PL' = 1.58
    lk21 <- fixed(log(1.22))
    label("Lung-to-plasma transfer rate constant kLP (1/day)") # Table S2 'kappa_LP' = 1.22
    lkel <- fixed(log(4.96))
    label("Elimination rate constant kCL (1/day)") # Table S2 'kappa_CL' = 4.96
    lvc <- fixed(log(41.743))
    label("Plasma volume Vol (L)") # Table S2 'Vol' = 41743 mL

    # ---- Nirmatrelvir PD (Table S4; IC50 scaled by the estimated prf) ----
    emax <- fixed(0.9999)
    label("Maximum antiviral efficacy Emax (fraction)") # Table S4 'Emax' = 99.9%; authors' code Emax = 0.9999 (see vignette)
    lic50 <- fixed(log(0.0436))
    label("In vitro IC50 of nirmatrelvir (umol/L)") # Table S4 'IC50' = 43.6 (nM); authors' code IC50 = 0.0436 (uM)
    hill <- fixed(3.16)
    label("Hill coefficient n (unitless)") # Table S4 'n' = 3.16
    lratio_ic50_invivo_invitro <- log(40.3)
    label("In vivo potency reduction factor prf = IC50 in vivo / IC50 in vitro (unitless)") # Table S5 'Potency reduction factor for PLATCOV treatment arm' = 40.3

    # ---- IIV (Table S5 SDs; log10-scale SDs x log(10), squared) ----
    etalkinfect ~ 0.0169849 # Table S5 log10 beta SD 5.66e-2
    etalprod_virus ~ 0.512805 # Table S5 log10 pi SD 0.311
    etalk_refractory_target ~ 4.60536 # Table S5 log10 rho SD 0.932
    etalk_target_refractory ~ 7.38236 # Table S5 log10 phi SD 1.18
    etalkdeath_infected ~ 0.309136 # Table S5 delta SD 0.556
    etaltdelay_adapt ~ 0.223729 # Table S5 tau SD 0.473
    etalm_adapt ~ 0.300304 # Table S5 m SD 0.548
    etalogitt_detection ~ 0.207936 # Table S5 t0 SD 0.456 (logit scale)
    etalratio_ic50_invivo_invitro ~ 0.682276 # Table S5 prf SD 0.826

    # ---- Residual error ----
    addSd_log10_viral_load <- fixed(0.25)
    label("Additive residual error, log10 viral load (log10 copies/mL)") # Table S5 caption 'measurement error was fixed at a = 0.25 log10 copies viral RNA/ml'
  })

  model({
    # 1. Individual viral-dynamic parameters
    kinfect <- exp(lkinfect + etalkinfect)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    k_refractory_target <- exp(lk_refractory_target + etalk_refractory_target)
    k_target_refractory <- exp(lk_target_refractory + etalk_target_refractory)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    m_adapt <- exp(lm_adapt + etalm_adapt)
    tdelay_adapt <- exp(ltdelay_adapt + cov_platcov_tau * STUDY_PLATCOV + cov_unvacc_tau * (1 - SARS_VACCINE_GE2DOSES) + etaltdelay_adapt)
    logittzero_i <- logitt_detection + cov_platcov_t_detection * STUDY_PLATCOV + etalogitt_detection
    t_detection <- 20 / (1 + exp(-logittzero_i))
    kel_virus <- exp(lkel_virus)
    ktr_eclipse <- exp(lktr_eclipse)

    # Acquired cytolytic response m(t): on from tzero + tau days since infection
    t_adapt <- t_detection + tdelay_adapt
    madapt_t <- 0
    if (t >= t_adapt) madapt_t <- m_adapt

    # 2. PK parameters (fixed population values, no IIV in the joint fit)
    ka <- exp(lka)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    vc <- exp(lvc)

    # 3. PD: Hill efficacy on the molar plasma concentration (499.5 g/mol)
    ratio_ic50_invivo_invitro <- exp(lratio_ic50_invivo_invitro + etalratio_ic50_invivo_invitro)
    ic50_invivo <- ratio_ic50_invivo_invitro * exp(lic50)
    Cc <- central / vc
    c_umol <- Cc * 1000 / 499.5
    eps <- emax * c_umol^hill / (c_umol^hill + ic50_invivo^hill)

    # 4. ODEs (Eq. 1a-1e with Eq. 4; Eq. 2a-c). virus_pos guards against
    # round-off negatives of a cleared infection.
    virus_pos <- max(virus, 0)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - (kel + k12) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- -kinfect * target * virus_pos - k_target_refractory * infected * target + k_refractory_target * refractory
    d/dt(refractory) <- k_target_refractory * infected * target - k_refractory_target * refractory
    d/dt(eclipse) <- kinfect * target * virus_pos - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected - madapt_t * infected
    d/dt(virus) <- (1 - eps) * prod_virus * infected - kel_virus * virus

    target(0) <- exp(ltarget0)
    virus(0) <- exp(lvirus0)

    # 5. Output
    log10_viral_load <- log10(virus_pos + 1e-300)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
