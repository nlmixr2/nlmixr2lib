Koo_2015_propofol_sedation <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax models for the cumulative probability of",
    "propofol-induced sedation at each threshold (m >= 2, 3, 4, and 5) of the",
    "ascending five-level Observer's Assessment of Alertness/Sedation (OAA/S)",
    "scale (1 = alert, 5 = unresponsive) versus propofol effect-site",
    "concentration (Ce, ug/mL) in 25 ASA I-II adults with obstructive sleep",
    "apnea-hypopnea syndrome (OSAHS) undergoing drug-induced sleep endoscopy",
    "(Koo 2015). Each of the four thresholds is an independent ascending Hill",
    "sigmoid P(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m))",
    "with its own Ce50(m), log-normal inter-individual variability on Ce50(m),",
    "and threshold-specific steepness lambda(m) (IIV on lambda fixed at zero).",
    "No tested demographic or clinical covariate (age, sex, height, weight,",
    "BMI, AHI) was retained for sedation. Propofol PK is not fitted in the",
    "source paper; effect-site concentration is supplied as the time-varying",
    "covariate CEFFECT (predicted by the Schnider 1998/1999 TCI controller in",
    "the source study). Each threshold is a Bernoulli observation matching the",
    "source NONMEM VII LIKELIHOOD LAPLACE METHOD=conditional fit. Companion",
    "airway-obstruction model: modellib('Koo_2015_propofol_airway').",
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
      description = "Time-varying propofol effect-site concentration (ug/mL) driving the cumulative probability of each OAA/S sedation threshold",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study, CEFFECT is the propofol effect-site",
        "concentration predicted by the Orchestra Base Primea TCI pump",
        "(Fresenius Vial, France) running the Schnider et al. (1998/1999)",
        "propofol PK/effect-site model. The initial target Ce was 0.5 ug/mL",
        "and was increased by 0.1 ug/mL every 5 min until an OAA/S score of",
        "5 was reached; sedation and airway-obstruction scores were recorded",
        "just before each target increment by a blinded anesthesiologist",
        "(Koo 2015 Materials and Methods). Users supply CEFFECT from a TCI",
        "simulation, a propofol PK + effect-site model, or a Ce grid."
      ),
      source_name = "Ce"
    )
  )

  # Covariates screened in forward inclusion / backward elimination
  # (delta-OFV >= 3.85, P < 0.05, df = 1) and not retained in any sedation
  # model (Koo 2015 Materials and Methods, Results).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age at study entry",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained in the sedation models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 47.8 +/- 10.1 years; inclusion > 20 years (Table 2).",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained in the sedation models (Koo 2015 Materials and Methods). Cohort split: 21 male / 4 female (16% female; Table 2).",
      source_name = "sex"
    ),
    HT = list(
      description = "Patient height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained in the sedation models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 168.1 +/- 7.3 cm (Table 2).",
      source_name = "height"
    ),
    WT = list(
      description = "Patient body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained in the sedation models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 75.3 +/- 12.0 kg (Table 2).",
      source_name = "weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened and not retained in the sedation models (Koo 2015 Materials and Methods). Cohort mean +/- SD: 26.5 +/- 2.9 kg/m^2; only 2 patients > 30 kg/m^2 (Table 2, Discussion).",
      source_name = "BMI"
    ),
    APNEA_HYPOPNEA_INDEX = list(
      description = "Polysomnographic apnea-hypopnea index (AHI)",
      units = "events/h",
      type = "continuous",
      notes = "Screened and not retained in the sedation models (retained only on C50(4) of the companion airway-obstruction model, Koo_2015_propofol_airway). Cohort inclusion AHI > 5 events/h; mean +/- SD: 42.4 +/- 21.5 events/h (Table 2).",
      source_name = "AHI"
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
      "Table 1 and Table 2). OAA/S is numbered in ASCENDING order of",
      "sedation depth (1 = responds readily to name in normal tone to",
      "5 = does not respond to mild prodding or shaking). Fit in NONMEM",
      "VII with LIKELIHOOD LAPLACE METHOD=conditional; 2000-replicate",
      "non-parametric bootstrap in PsN 3.6.2."
    )
  )

  ini({
    # Koo 2015 Table 3 ('Summary of the Results of the Final Population
    # Pharmacodynamic Models Selected for Sedation and Airway Obstruction',
    # Sedation section). Four separate threshold models (m >= 2, 3, 4, 5).
    # Log-normal IIV on each Ce50(m); Table 3 reports NONMEM omega^2
    # directly alongside %CV = 100 * sqrt(omega^2). IIV on lambda was fixed
    # at zero per Methods ('whereas the inter-individual random variability
    # of gamma was fixed at zero').

    lec50_ge2 <- log(1.61)
    label("Propofol effect-site Ce at 50% probability of OAA/S score >= 2 (ug/mL)") # Table 3 Sedation C50(2) = 1.61 ug/mL (3.40% RSE); bootstrap median 1.61 (1.46-1.71)
    lec50_ge3 <- log(1.78)
    label("Propofol effect-site Ce at 50% probability of OAA/S score >= 3 (ug/mL)") # Table 3 Sedation C50(3) = 1.78 ug/mL (3.78% RSE); bootstrap median 1.80 (1.57-1.91)
    lec50_ge4 <- log(1.91)
    label("Propofol effect-site Ce at 50% probability of OAA/S score >= 4 (ug/mL)") # Table 3 Sedation C50(4) = 1.91 ug/mL (4.42% RSE); bootstrap median 1.94 (1.69-2.07)
    lec50_ge5 <- log(2.17)
    label("Propofol effect-site Ce at 50% probability of OAA/S score >= 5 (ug/mL)") # Table 3 Sedation C50(5) = 2.17 ug/mL (5.85% RSE); bootstrap median 2.17 (1.98-2.58)

    hill_ge2 <- 12.8
    label("Hill steepness coefficient lambda for OAA/S score >= 2 (unitless)") # Table 3 Sedation lambda(2) = 12.8 (22.11% RSE); bootstrap median 12.5 (9.39-19.07); natural-scale estimate, IIV fixed at zero
    hill_ge3 <- 13.2
    label("Hill steepness coefficient lambda for OAA/S score >= 3 (unitless)") # Table 3 Sedation lambda(3) = 13.2 (26.44% RSE); bootstrap median 13.1 (9.12-25.51); natural-scale estimate, IIV fixed at zero
    hill_ge4 <- 14.7
    label("Hill steepness coefficient lambda for OAA/S score >= 4 (unitless)") # Table 3 Sedation lambda(4) = 14.7 (26.46% RSE); bootstrap median 15.0 (9.21-25.85); natural-scale estimate, IIV fixed at zero
    hill_ge5 <- 22.8
    label("Hill steepness coefficient lambda for OAA/S score >= 5 (unitless)") # Table 3 Sedation lambda(5) = 22.8 (38.33% RSE); bootstrap median 23.4 (9.51-55.99); natural-scale estimate, IIV fixed at zero

    # Inter-individual variability on Ce50(m) (log-normal; NONMEM omega^2
    # printed directly in Table 3 'Interindividual variability (%CV)' column).
    etalec50_ge2 ~ 0.016 # Table 3 Sedation C50(2) IIV omega^2 = 0.016 (12.65% CV)
    etalec50_ge3 ~ 0.025 # Table 3 Sedation C50(3) IIV omega^2 = 0.025 (15.65% CV)
    etalec50_ge4 ~ 0.038 # Table 3 Sedation C50(4) IIV omega^2 = 0.038 (19.42% CV)
    etalec50_ge5 ~ 0.066 # Table 3 Sedation C50(5) IIV omega^2 = 0.066 (25.75% CV)
  })

  model({
    # 1. Effect-site propofol concentration (ug/mL) from the CEFFECT column.
    ce <- CEFFECT

    # 2. Individual Ce50(m) parameters with log-normal IIV (Methods).
    ec50_ge2 <- exp(lec50_ge2 + etalec50_ge2)
    ec50_ge3 <- exp(lec50_ge3 + etalec50_ge3)
    ec50_ge4 <- exp(lec50_ge4 + etalec50_ge4)
    ec50_ge5 <- exp(lec50_ge5 + etalec50_ge5)

    # 3. Cumulative probabilities of reaching at least ascending OAA/S score m
    #    (Koo 2015 Materials and Methods equation; Figure 4A):
    #      P_ij(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m)).
    prob_oaas_ge2 <- ce^hill_ge2 / (ce^hill_ge2 + ec50_ge2^hill_ge2)
    prob_oaas_ge3 <- ce^hill_ge3 / (ce^hill_ge3 + ec50_ge3^hill_ge3)
    prob_oaas_ge4 <- ce^hill_ge4 / (ce^hill_ge4 + ec50_ge4^hill_ge4)
    prob_oaas_ge5 <- ce^hill_ge5 / (ce^hill_ge5 + ec50_ge5^hill_ge5)

    # 4. Bernoulli observations (NONMEM VII LIKELIHOOD LAPLACE
    #    METHOD=conditional, one independent model per threshold m = 2..5).
    oaas_ge2 ~ dbinom(1, prob_oaas_ge2)
    oaas_ge3 ~ dbinom(1, prob_oaas_ge3)
    oaas_ge4 ~ dbinom(1, prob_oaas_ge4)
    oaas_ge5 ~ dbinom(1, prob_oaas_ge5)
  })
}
