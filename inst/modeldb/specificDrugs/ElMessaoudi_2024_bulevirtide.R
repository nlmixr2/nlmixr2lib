ElMessaoudi_2024_bulevirtide <- function() {
  description <- "Viral-kinetic model of hepatitis D virus (HDV) RNA and alanine aminotransferase (ALT) in adults with chronic hepatitis D treated with bulevirtide (BLV) 2 mg once daily, alone or combined with weekly pegylated interferon alfa (Peg-IFN), from two French observational cohorts (El Messaoudi 2024). Target-cell-limited model with the HBV-infected target cells held at their pre-treatment steady state T0 = c * delta / (beta * p): bulevirtide blocks de novo infection with logit-normal effectiveness eta_BLV and Peg-IFN blocks virion production with logit-normal effectiveness eps_PEG; both drugs act only while the on-treatment indicators are 1 (no PK). ALT follows the authors' closed-form decline from A0 towards the infection-free level Ainf, with Ainf higher in patients aged 42 years or older and lower in females. Also carries the exponential hazards of definitive BLV and Peg-IFN discontinuation used for the paper's intention-to-treat projections."

  reference <- paste(
    "El Messaoudi S, Brichler S, Fougerou-Leurent C, Gordien E, Gerber A,",
    "Kortebi A, Lagadic G, Subic-Levrero M, Metivier S, Pol S, Minello A,",
    "Ratziu V, Leroy V, Mathurin P, Alric L, Coulibaly F, Pawlotsky JM,",
    "Zoulim F, de Ledinghen V, Guedj J; ANRS HD EP01 BULEDELTA Study Group.",
    "Effect of Peg-IFN on the viral kinetics of patients with HDV infection",
    "treated with bulevirtide. JHEP Rep. 2024;6(8):101070.",
    "doi:10.1016/j.jhepr.2024.101070"
  )
  vignette <- "ElMessaoudi_2024_bulevirtide"

  units <- list(
    time = "day",
    dosing = "no dosing; bulevirtide and Peg-IFN enter through the TRT_BULEVIRTIDE and TRT_PEGINTERFERON_ALFA on-treatment indicators",
    concentration = "HDV RNA IU/mL (virus state; log10_viral_load in log10 IU/mL); infected cells per mL; ALT U/L"
  )

  covariateData <- list(
    TRT_BULEVIRTIDE = list(
      description = "Bulevirtide on-treatment indicator (1 = receiving bulevirtide 2 mg SC once daily at this record, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving bulevirtide)",
      notes = paste(
        "Time-varying. Multiplies the infection term by (1 - eps_blv * TRT_BULEVIRTIDE)",
        "(paper Eq. 1; supplementary Monolix code 'eps_beta = eps_beta_BLV' while BLV = 1).",
        "Set to 0 before treatment start and after a definitive or temporary",
        "interruption: the paper sets the efficacy to 0 after treatment",
        "interruption, with no delay on start or stop."
      ),
      source_name = "BLV (Monolix regressors First_stop_BLV, Restart_BLV_1, End_BLV_2, Restart_BLV_2)"
    ),
    TRT_PEGINTERFERON_ALFA = list(
      description = "Peg-IFN alfa effect indicator (1 = Peg-IFN acting at this record, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no Peg-IFN effect)",
      notes = paste(
        "Time-varying. Multiplies virion production by (1 - eps_pegifn * TRT_PEGINTERFERON_ALFA)",
        "(supplementary Monolix code 'ddt_VL = p*(1-eps_p)*IC - c*VL').",
        "The source applies a fixed pharmacological delay of 8.5 days to the",
        "START of each Peg-IFN course (Monolix 'PEG = 1 if t >= Start_PEG + tlag'),",
        "while the effect stops immediately when Peg-IFN is stopped. Supply the",
        "column with that delay built in: 1 from 8.5 days after each Peg-IFN",
        "start or restart until the stop date, 0 otherwise. Peg-IFN dose",
        "(45-180 ug weekly) is not a model input."
      ),
      source_name = "PEG (Monolix regressors Start_PEG, End_PEG_1, Restart_PEG_1, End_PEG_2, Restart_PEG_2, End_PEG_3; tlag = 8.5 days)"
    ),
    SEXF = list(
      description = "Biological sex, female indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the lower ALT level in absence of infection (Table 2 row 'Ainf-Females' 33.1 vs 43.4 IU/L in young males; text '0.76-fold decrease').",
      source_name = "sex"
    ),
    AGE = list(
      description = "Age at bulevirtide initiation",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Dichotomised at the cohort median of 42 years (Methods: continuous covariates categorised at the median; Results: young = younger than 42 years). AGE >= 42 selects the higher ALT level in absence of infection (Table 2 row 'Ainf-elderly' 58.2 vs 43.4 IU/L in young males).",
      source_name = "age"
    )
  )

  paper_specific_parameters <- c(
    "lhaz_drop_blv",
    "lhaz_drop_pegifn"
  )

  compartmentData <- list(
    infected = list(
      analyte = "HDV-HBV co-infected hepatocytes",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(analyte = "HDV RNA (free virions)", units = "IU/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 2L,
    n_bulevirtide = 114L,
    n_bulevirtide_peginterferon = 69L,
    age_median = "42 years (IQR 35-51 BLV; 36-51 BLV + Peg-IFN)",
    sex_female_pct = 33,
    bmi_median = "25.1 kg/m^2 (BLV); 24.5 kg/m^2 (BLV + Peg-IFN)",
    disease_state = "Chronic hepatitis D (HDV-HBV co-infection) with compensated liver disease; 73-75% cirrhosis, 12-19% HIV co-infection, 74-85% on nucleos(t)ide analogues, 85-92% HBeAg-negative; median baseline HDV RNA 6.5-6.7 log10 IU/mL and ALT 78-84 IU/L.",
    dose_range = "Bulevirtide 2 mg SC once daily for 48 weeks, alone or with Peg-IFN alfa 45-180 ug SC once weekly (physician's choice); data after any switch to bulevirtide 10 mg excluded.",
    regions = "France (French early-access programme cATU and the ANRS HD EP01 BuleDelta cohort, NCT04166266)",
    notes = "Baseline characteristics from El Messaoudi 2024 Table 1. HDV RNA, HBV DNA, ALT and HBsAg measured at weeks 0, 4, 8, 12, 24, 36 and 48; HDV RNA lower limit of quantification 100-1000 IU/mL depending on centre, harmonised with calibration curves from the French National Reference Center on HDV. Only data from the first 48 weeks were analysed."
  )

  ini({
    # Disease parameters (Table 2; log-normal between-subject variability)
    lkdeath_infected <- log(3.04e-2)
    label("Loss rate of HDV-infected cells delta (1/day)") # Table 2: delta = 3.04 10-2 day-1 (RSE 11.2%)
    lrbase <- log(10^5.93)
    label("Pre-treatment HDV RNA V0; source 5.93 log10 IU/mL (IU/mL)") # Table 2: V0 = 5.93 log IU/ml (RSE 1.90%), estimated on the log10 scale
    lkel_virus <- fixed(log(0.24))
    label("Clearance rate of free HDV virions c (1/day)") # Methods: c fixed to 0.24 day-1
    lprod_virus <- fixed(log(10))
    label("HDV RNA production rate per infected cell p (IU/cell/day)") # Methods: p fixed to 10 RNA cell-1 day-1

    # ALT dynamics (Table 2)
    lkout_alt <- log(1.56)
    label("ALT clearance rate ca (1/day)") # Table 2: ca = 1.56 day-1 (RSE 11.6%)
    lrbase_alt <- log(102)
    label("ALT value at baseline A0 (U/L)") # Table 2: A0 = 102 U/L (RSE 8.11%)
    lrmin_alt <- log(43.4)
    label("ALT value in absence of infection Ainf, males younger than 42 years (U/L)") # Table 2: Ainf-young = 43.4 IU/L (RSE 7.17%)
    cov_sexf_rmin_alt <- log(33.1 / 43.4)
    label("Log-ratio of Ainf in females to males (unitless)") # Table 2: Ainf-Females = 33.1 IU/L (RSE 8.74%) vs Ainf-young 43.4; log(33.1/43.4) = -0.2710
    cov_age_rmin_alt <- log(58.2 / 43.4)
    label("Log-ratio of Ainf at age 42 years or older to younger (unitless)") # Table 2: Ainf-elderly = 58.2 IU/L (RSE 6.64%) vs Ainf-young 43.4; log(58.2/43.4) = 0.2934

    # Drug effects (Table 2; logit-normal between-subject variability)
    logitefficacy_blv <- log(0.903 / (1 - 0.903))
    label("Logit of bulevirtide effectiveness in blocking infection (unitless)") # Table 2: eps_beta BLV = 0.903 (RSE 15.7%); log(0.903/0.097) = 2.2311
    logitefficacy_pegifn <- log(0.924 / (1 - 0.924))
    label("Logit of Peg-IFN effectiveness in blocking viral production (unitless)") # Table 2: eps_p PEG = 0.924 (RSE 5.75%); log(0.924/0.076) = 2.4980

    # Treatment discontinuation (Table 2 survival analysis; exponential model, Supplement 'Survival analysis')
    lhaz_drop_blv <- log(0.00075)
    label("Hazard of definitive bulevirtide discontinuation (1/day)") # Table 2: lambda BLV = 0.00075 day-1 (RSE 14.4%)
    lhaz_drop_pegifn <- log(0.00152)
    label("Hazard of definitive Peg-IFN discontinuation (1/day)") # Table 2: lambda PEG = 0.00152 day-1 (RSE 3.39%)

    # Between-subject variability. Table 2 reports the SD of each random
    # effect; the variances below are their squares.
    etalkdeath_infected ~ 0.515524 # Table 2: SD 0.718 (RSE 12.8%); 0.718^2
    etalrbase ~ (1.39 * log(10))^2 # Table 2: SD 1.39 log10 IU/mL (RSE 6.24%), normal on log10 V0; (1.39 * log(10))^2 on the natural-log scale
    etalkout_alt ~ 0.082944 # Table 2: SD 0.288 (RSE 29.3%); 0.288^2
    etalrbase_alt ~ 0.525625 # Table 2: SD 0.725 (RSE 8.9%); 0.725^2
    etalrmin_alt ~ 0.293764 # Table 2: SD 0.542 (RSE 6.0%), shared by the three Ainf strata; 0.542^2
    etalogitefficacy_blv ~ 30.0304 # Table 2: SD 5.48 (RSE 43.1%) on the logit scale; 5.48^2
    etalogitefficacy_pegifn ~ 19.8916 # Table 2: SD 4.46 (RSE 23.2%) on the logit scale; 4.46^2

    # Residual error (Table 2)
    addSd_log10_viral_load <- 0.807
    label("Additive residual SD on log10 HDV RNA (log10 IU/mL)") # Table 2: a HDV RNA = 0.807 log10 IU/ml (RSE 3.28%)
    propSd_alt <- 0.304
    label("Proportional residual SD on ALT (fraction)") # Table 2: b ALT = 0.304 (RSE 2.79%)
  })

  model({
    # Individual disease parameters
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    v0 <- exp(lrbase + etalrbase)
    kel_virus <- exp(lkel_virus)
    prod_virus <- exp(lprod_virus)

    # Logit-normal drug effectiveness, active only while on treatment
    efficacy_blv <- expit(logitefficacy_blv + etalogitefficacy_blv)
    efficacy_pegifn <- expit(logitefficacy_pegifn + etalogitefficacy_pegifn)
    eps_infection <- efficacy_blv * TRT_BULEVIRTIDE
    eps_production <- efficacy_pegifn * TRT_PEGINTERFERON_ALFA

    # Target cells are held at their steady state T0 = c * delta / (beta * p),
    # so the infection term beta * T0 * V reduces to (c * delta / p) * V and the
    # fixed infectivity beta = 1e-7 mL/(IU*day) cancels (Methods).
    d/dt(infected) <- (1 - eps_infection) * (kel_virus * kdeath_infected / prod_virus) * virus - kdeath_infected * infected
    d/dt(virus) <- prod_virus * (1 - eps_production) * infected - kel_virus * virus

    # Pre-treatment steady state (Monolix code: IC_0 = beta*V0*T0/delta = c*V0/p)
    infected(0) <- kel_virus * v0 / prod_virus
    virus(0) <- v0

    # ALT: closed form of Eq. 4, written exactly as in the supplementary Monolix
    # code 'ALT = An*(1 - (A0-An)/(An*(ca-delta))*(delta*exp(-ca*t)-exp(-delta*t)))'
    # with t the time since bulevirtide initiation. The infection-free level Ainf
    # is lower in females and higher at age 42 years or older (Table 2).
    kout_alt <- exp(lkout_alt + etalkout_alt)
    rbase_alt <- exp(lrbase_alt + etalrbase_alt)
    age_ge42 <- AGE >= 42
    rmin_alt <- exp(lrmin_alt + cov_sexf_rmin_alt * SEXF + cov_age_rmin_alt * age_ge42 + etalrmin_alt)
    alt <- rmin_alt * (1 - (rbase_alt - rmin_alt) / (rmin_alt * (kout_alt - kdeath_infected)) *
      (kdeath_infected * exp(-kout_alt * t) - exp(-kdeath_infected * t)))

    # Probability of still being on each treatment (exponential model, no
    # random effects); used for the paper's intention-to-treat projections.
    haz_drop_blv <- exp(lhaz_drop_blv)
    haz_drop_pegifn <- exp(lhaz_drop_pegifn)
    sur_drop_blv <- exp(-haz_drop_blv * t)
    sur_drop_pegifn <- exp(-haz_drop_pegifn * t)

    # The floor only keeps the log finite; the cure boundary is 10^-4.22 IU/mL.
    log10_viral_load <- log10(max(virus, 1e-30))

    log10_viral_load ~ add(addSd_log10_viral_load)
    alt ~ prop(propSd_alt)
  })
}
