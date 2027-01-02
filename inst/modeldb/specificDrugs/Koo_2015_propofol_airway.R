Koo_2015_propofol_airway <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax models for the cumulative probability of",
    "propofol-induced airway obstruction at each threshold (m >= 2 deep",
    "breathing, m >= 3 snoring, m >= 4 severe airway obstruction) of the",
    "four-category airway-obstruction scale versus propofol effect-site",
    "concentration (Ce, ug/mL) in 25 ASA I-II adults with obstructive sleep",
    "apnea-hypopnea syndrome (OSAHS) undergoing drug-induced sleep endoscopy",
    "(Koo 2015). Each threshold is an independent ascending Hill sigmoid",
    "P(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m)) with",
    "log-normal IIV on Ce50(m) and threshold-specific steepness lambda(m)",
    "(IIV on lambda fixed at zero). The baseline polysomnographic",
    "apnea-hypopnea index (APNEA_HYPOPNEA_INDEX, events/h) is a significant",
    "linear-additive covariate on Ce50(4) for severe airway obstruction:",
    "Ce50(4) = 1.98 - 0.012 * (APNEA_HYPOPNEA_INDEX - 46) (OFV drop 507.0 to",
    "501.4, P = 0.018), so patients with higher AHI experience severe airway",
    "obstruction at lower propofol Ce. Propofol PK is not fitted in the",
    "source paper; effect-site concentration is supplied as the time-varying",
    "covariate CEFFECT (predicted by the Schnider 1998/1999 TCI controller in",
    "the source study). Each threshold is a Bernoulli observation matching the",
    "source NONMEM VII LIKELIHOOD LAPLACE METHOD=conditional fit. Companion",
    "sedation model: modellib('Koo_2015_propofol_sedation').",
    sep = " "
  )
  reference <- paste(
    "Koo BN, Shin S, Kim SY, Kang YR, Jeong KH, Han DW. (2015).",
    "Pharmacodynamic Estimate of Propofol-Induced Sedation and Airway",
    "Obstruction Effects in Obstructive Sleep Apnea-Hypopnea Syndrome.",
    "Yonsei Medical Journal 56(5):1408-1414.",
    "doi:10.3349/ymj.2015.56.5.1408. PMID:26256988. PMC4541675.",
    sep = " "
  )
  vignette <- "Koo_2015_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; propofol effect-site concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT); outputs are probabilities in 0-1"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) driving the cumulative probability of each airway-obstruction threshold",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study, CEFFECT is the propofol effect-site",
        "concentration predicted by the Orchestra Base Primea TCI pump",
        "(Fresenius Vial, France) running the Schnider et al. (1998/1999)",
        "propofol PK/effect-site model. The initial target Ce was 0.5 ug/mL",
        "and was increased by 0.1 ug/mL every 5 min until an OAA/S score of",
        "5 was reached; airway-obstruction scores were recorded just before",
        "each target increment by a blinded anesthesiologist (Koo 2015",
        "Materials and Methods). Users supply CEFFECT from a TCI simulation,",
        "a propofol PK + effect-site model, or a Ce grid."
      ),
      source_name = "Ce"
    ),
    APNEA_HYPOPNEA_INDEX = list(
      description = "Baseline polysomnographic apnea-hypopnea index (mean apnea + hypopnea events per hour of sleep)",
      units = "events/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient, measured by unattended 8-channel",
        "polysomnography (MAP Poly-MESAM). Cohort inclusion AHI > 5",
        "events/h (mild 5-15, moderate 15-30, severe > 30); cohort mean +/-",
        "SD 42.4 +/- 21.5 events/h (Koo 2015 Table 2). Enters C50(4) for",
        "severe airway obstruction via the linear-additive centred form",
        "C50(4) = 1.98 - 0.012 * (APNEA_HYPOPNEA_INDEX - 46) (Table 3;",
        "delta-OFV = -5.6, P = 0.018). The linear form hits zero at",
        "AHI = 46 + 1.98 / 0.012 = 211 events/h, well above physiological",
        "values (cohort max ~ 94 events/h in Figure 3)."
      ),
      source_name = "AHI"
    )
  )

  # Covariates screened in forward inclusion / backward elimination
  # (delta-OFV >= 3.85, P < 0.05, df = 1) and not retained in any
  # airway-obstruction model (Koo 2015 Materials and Methods, Results).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age at study entry",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained in the airway-obstruction models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 47.8 +/- 10.1 years; inclusion > 20 years (Table 2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained in the airway-obstruction models (Koo 2015 Materials and Methods). Cohort split: 21 male / 4 female (16% female; Table 2).",
      source_name = "sex"
    ),
    HT = list(
      description = "Patient height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained in the airway-obstruction models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 168.1 +/- 7.3 cm (Table 2).",
      source_name = "height"
    ),
    WT = list(
      description = "Patient body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained in the airway-obstruction models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 75.3 +/- 12.0 kg (Table 2).",
      source_name = "weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened and not retained despite positive correlation with AHI (r = 0.59, P < 0.0001; Figure 3B), likely because only 2 patients had BMI > 30 kg/m^2 (Koo 2015 Discussion). Cohort mean +/- SD: 26.5 +/- 2.9 kg/m^2 (Table 2).",
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "> 20 years (inclusion); mean +/- SD 47.8 +/- 10.1 years (Table 2)",
    weight_range = "mean +/- SD 75.3 +/- 12.0 kg (Table 2)",
    height_range = "mean +/- SD 168.1 +/- 7.3 cm (Table 2)",
    bmi_range = "mean +/- SD 26.5 +/- 2.9 kg/m^2; 2 patients with BMI > 30 kg/m^2 (Table 2, Discussion)",
    sex_female_pct = 100 * 4 / 25,
    apnea_hypopnea_index = "inclusion AHI > 5 events/h; mean +/- SD 42.4 +/- 21.5 events/h (Table 2)",
    disease_state = paste(
      "ASA physical status I or II adults with obstructive sleep",
      "apnea-hypopnea syndrome (OSAHS; AHI > 5 events/h on unattended",
      "8-channel polysomnography, MAP Poly-MESAM) scheduled for",
      "drug-induced sleep endoscopy. Excluded: hepatic, renal, or",
      "pulmonary disease; chronic CNS-active drug use; adverse drug",
      "reaction history; heart block; impaired hearing; neurological",
      "deficits; Glasgow Coma Scale < 15."
    ),
    dose_range = paste(
      "2% propofol (Fresofol 2%) effect-site TCI (Orchestra Base Primea,",
      "Schnider 1998/1999 PK model) starting at Ce = 0.5 ug/mL and",
      "increasing by 0.1 ug/mL every 5 min until OAA/S score 5 was",
      "reached; 0.1 mg IV glycopyrrolate antisialagogue; oxygen 5 L/min;",
      "Hartmann's solution 4 mL/kg/h. No concurrent opioids or sedatives."
    ),
    regions = "Korea (Yonsei University College of Medicine / Gangnam Severance Hospital, Seoul)",
    notes = paste(
      "Prospective single-centre study approved by Yonsei University",
      "Health System Ethics Committee (Koo 2015 Materials and Methods,",
      "Table 1 and Table 2). Airway obstruction scored on a four-category",
      "scale (1 = normal breathing, 2 = deep breathing, 3 = snoring,",
      "4 = severe airway obstruction). Fit in NONMEM VII with LIKELIHOOD",
      "LAPLACE METHOD=conditional; 2000-replicate non-parametric bootstrap",
      "in PsN 3.6.2."
    )
  )

  ini({
    # Koo 2015 Table 3 ('Summary of the Results of the Final Population
    # Pharmacodynamic Models Selected for Sedation and Airway Obstruction',
    # Airway obstruction section). Three separate threshold models
    # (m >= 2, 3, 4). Log-normal IIV on each Ce50(m); Table 3 reports NONMEM
    # omega^2 directly alongside %CV = 100 * sqrt(omega^2). IIV on lambda
    # was fixed at zero per Methods.

    lec50_ge2 <- log(1.53)
    label("Propofol effect-site Ce at 50% probability of airway obstruction score >= 2 (ug/mL)") # Table 3 Airway obstruction C50(2) = 1.53 ug/mL (3.59% RSE); bootstrap median 1.54 (1.38-1.68)
    lec50_ge3 <- log(1.64)
    label("Propofol effect-site Ce at 50% probability of airway obstruction score >= 3 (ug/mL)") # Table 3 Airway obstruction C50(3) = 1.64 ug/mL (3.09% RSE); bootstrap median 1.63 (1.56-1.72)
    lec50_ge4 <- log(1.98)
    label("Propofol effect-site Ce at 50% probability of severe airway obstruction at AHI = 46 events/h (ug/mL)") # Table 3 Airway obstruction C50(4) = theta1 - theta2*(AHI - 46): theta1 = 1.98 ug/mL (6.52% RSE); bootstrap median 2.05 (1.64-2.32)

    cov_ahi_ec50_ge4 <- -0.012
    label("Additive linear AHI slope on C50(4), centred at AHI = 46 events/h (ug*h/mL/event)") # Table 3 Airway obstruction C50(4) = theta1 - theta2*(AHI - 46): -theta2 = -0.012 (48.39% RSE); bootstrap median 0.012 (0.0008-0.02); OFV drop 507.0 -> 501.4 (P = 0.018)

    hill_ge2 <- 26.3
    label("Hill steepness coefficient lambda for airway obstruction score >= 2 (unitless)") # Table 3 Airway obstruction lambda(2) = 26.3 (26.08% RSE); bootstrap median 25.1 (15.04-37.56); natural-scale estimate, IIV fixed at zero
    hill_ge3 <- 14.4
    label("Hill steepness coefficient lambda for airway obstruction score >= 3 (unitless)") # Table 3 Airway obstruction lambda(3) = 14.4 (33.96% RSE); bootstrap median 16.5 (1.19-27.61); natural-scale estimate, IIV fixed at zero
    hill_ge4 <- 7.68
    label("Hill steepness coefficient lambda for severe airway obstruction score >= 4 (unitless)") # Table 3 Airway obstruction lambda(4) = 7.68 (32.55% RSE); bootstrap median 7.79 (2.20-13.16); natural-scale estimate, IIV fixed at zero

    # Inter-individual variability on Ce50(m) (log-normal; NONMEM omega^2
    # printed directly in Table 3 'Interindividual variability (%CV)' column).
    etalec50_ge2 ~ 0.016 # Table 3 Airway obstruction C50(2) IIV omega^2 = 0.016 (12.61% CV)
    etalec50_ge3 ~ 0.016 # Table 3 Airway obstruction C50(3) IIV omega^2 = 0.016 (12.61% CV)
    etalec50_ge4 ~ 0.065 # Table 3 Airway obstruction C50(4) IIV omega^2 = 0.065 (25.46% CV)
  })

  model({
    # 1. Effect-site propofol concentration (ug/mL) from the CEFFECT column.
    ce <- CEFFECT

    # 2. Individual Ce50(m) parameters with log-normal IIV (Methods).
    #    For severe airway obstruction (m >= 4), baseline AHI enters in the
    #    additive-linear centred form printed in Table 3:
    #      C50(4) = (1.98 - 0.012 * (AHI - 46)) * exp(etalec50_ge4)
    #    (same multiplicative log-normal IIV on linear-additive typical value
    #    as Koo_2012_propofol.R from the same Yonsei research group).
    ec50_ge2 <- exp(lec50_ge2 + etalec50_ge2)
    ec50_ge3 <- exp(lec50_ge3 + etalec50_ge3)
    ec50_ge4 <- (exp(lec50_ge4) +
      cov_ahi_ec50_ge4 * (APNEA_HYPOPNEA_INDEX - 46)) *
      exp(etalec50_ge4)

    # 3. Cumulative probabilities of reaching at least airway-obstruction
    #    score m (Koo 2015 Materials and Methods equation; Figures 4B and 5):
    #      P_ij(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m)).
    prob_airway_obstruction_ge2 <- ce^hill_ge2 /
      (ce^hill_ge2 + ec50_ge2^hill_ge2)
    prob_airway_obstruction_ge3 <- ce^hill_ge3 /
      (ce^hill_ge3 + ec50_ge3^hill_ge3)
    prob_airway_obstruction_ge4 <- ce^hill_ge4 /
      (ce^hill_ge4 + ec50_ge4^hill_ge4)

    # 4. Bernoulli observations (NONMEM VII LIKELIHOOD LAPLACE
    #    METHOD=conditional, one independent model per threshold m = 2..4).
    airway_obstruction_ge2 ~ dbinom(1, prob_airway_obstruction_ge2)
    airway_obstruction_ge3 ~ dbinom(1, prob_airway_obstruction_ge3)
    airway_obstruction_ge4 ~ dbinom(1, prob_airway_obstruction_ge4)
  })
}
