Koo_2015_propofol_sedation <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax model for the probability of propofol-induced",
    "SEDATION in patients with obstructive sleep apnea-hypopnea syndrome (OSAHS)",
    "undergoing drug-induced sleep endoscopy (Koo 2015, n = 25 adults). Sedation",
    "depth was scored on the Observer's Assessment of Alertness/Sedation (OAA/S)",
    "scale; the model returns, for a given propofol effect-site concentration",
    "(Ce, ug/mL), the cumulative probability of reaching at least OAA/S level m",
    "for m = 2, 3, 4 and 5 (deeper = higher score; level 1 is the drug-free",
    "baseline and is not modelled). Each threshold is a stimulatory sigmoid",
    "Emax (ascending logistic) in Ce, P(effect >= m) = Ce^lambda /",
    "(Ce^lambda + Ce50(m)^lambda), with its own effect-site concentration at 50%",
    "probability Ce50(m) and its own steepness lambda(m). Inter-individual",
    "variability is log-normal on each Ce50 (reported as the log-scale variance",
    "in Koo 2015 Table 3); lambda has no IIV (fixed at zero in the source). No",
    "covariate was retained for sedation (age, sex, height, weight, AHI and BMI",
    "were screened). Propofol PK is not fit in the source paper -- the",
    "per-record effect-site propofol concentration is supplied as the",
    "time-varying covariate CEFFECT (driven by the Schnider 1998/1999 TCI",
    "controller in the source study). NONMEM VII Bernoulli LAPLACE likelihood",
    "in the source; this implementation exposes the typical-value probabilities",
    "with placeholder additive residuals, following the sibling",
    "Koo_2012_propofol.R and Shin_2014_sevoflurane.R extractions. Companion",
    "airway-obstruction model: Koo_2015_propofol_airway.R.",
    sep = " "
  )
  reference <- paste(
    "Koo CH, Lee JR, Oh CS, Cho K, Koo BN. (2015).",
    "Pharmacodynamic Estimate of Propofol-Induced Sedation and Airway",
    "Obstruction Effects in Obstructive Sleep Apnea-Hypopnea Syndrome.",
    "Yonsei Medical Journal 56(5):1408-1414.",
    "doi:10.3349/ymj.2015.56.5.1408. PMID 26256988; PMCID PMC4541675.",
    "Values from Table 3 ('Final' population pharmacodynamic model, Sedation",
    "panel); sigmoid equation from the unnumbered probability equation in",
    "Materials and Methods (rendered as image ymj-56-1408-e001.jpg).",
    sep = " "
  )
  vignette <- "Koo_2015_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "prob_sedation_ge2 / ge3 / ge4 / ge5 (cumulative probability of reaching at least OAA/S level m, 0-1); the PD driver CEFFECT is propofol effect-site Ce in ug/mL"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) supplied as the PD driver of the sigmoid Emax probability of sedation",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "For this model the canonical effect-site PD driver CEFFECT carries",
        "the propofol effect-site concentration in ug/mL. In the source study,",
        "CEFFECT is the Ce targeted by a commercial propofol TCI pump (Orchestra",
        "Base Primea, Fresenius Vial) running the Schnider 1998/1999 propofol PK",
        "+ effect-site model; the initial target was 0.5 ug/mL, increased by",
        "0.1 ug/mL every 5 minutes (Koo 2015 Materials and Methods). No blood",
        "samples were drawn, so the model is conditional on the Schnider-predicted",
        "Ce (Koo 2015 Discussion, limitations). For downstream simulations, users",
        "supply CEFFECT either from a Schnider-style TCI simulation, from a",
        "propofol PK + effect-site model in the registry chained with an external",
        "effect-site link, or from observed plasma concentrations equilibrated",
        "with an effect-site rate constant."
      ),
      source_name = "(none; effect-site Ce is computed externally by the Schnider TCI controller and not stored as a named NONMEM data column with a standard alias)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age in years",
      units = "years",
      type = "continuous",
      notes = "Screened as a covariate on sedation Ce50 but not retained in the final model (Koo 2015 Materials and Methods: forward inclusion / backward elimination among age, sex, height, weight, AHI and BMI; delta-OFV threshold 3.85). Cohort mean +/- SD 47.8 +/- 10.1 years (Table 2)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      notes = "Screened but not retained. Cohort 21 male / 4 female (Table 2)."
    ),
    HEIGHT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened but not retained. Cohort mean +/- SD 168.1 +/- 7.3 cm (Table 2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened but not retained. Cohort mean +/- SD 75.3 +/- 12.0 kg (Table 2)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened but not retained. Cohort mean +/- SD 26.5 +/- 2.9 kg/m^2 (Table 2)."
    ),
    APNEA_HYPOPNEA_INDEX = list(
      description = "Apnea-hypopnea index from unattended polysomnography (mean number of apnea plus hypopnea events per hour of sleep)",
      units = "events/hour",
      type = "continuous",
      notes = "Screened but not retained for sedation (it IS retained for severe airway obstruction in the companion Koo_2015_propofol_airway.R). Cohort mean +/- SD 42.4 +/- 21.5 (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_observations = "sedation (OAA/S) scores recorded before each 0.1 ug/mL effect-site up-titration in 25 patients",
    age_range = "all > 20 years; cohort mean +/- SD 47.8 +/- 10.1 years (Koo 2015 Table 2)",
    weight_range = "cohort mean +/- SD 75.3 +/- 12.0 kg (Table 2)",
    height_range = "cohort mean +/- SD 168.1 +/- 7.3 cm (Table 2)",
    bmi_range = "cohort mean +/- SD 26.5 +/- 2.9 kg/m^2 (Table 2)",
    sex_female_pct = 100 * 4 / 25,
    disease_state = paste(
      "Obstructive sleep apnea-hypopnea syndrome (OSAHS; apnea-hypopnea index",
      "> 5 on polysomnography) in ASA I-II adults undergoing drug-induced sleep",
      "endoscopy. Cohort AHI mean +/- SD 42.4 +/- 21.5; OSAHS severity",
      "categorised mild (AHI 5-15), moderate (15-30), severe (> 30). Excluded:",
      "hepatic / renal / pulmonary disease; chronic CNS-active drug use; history",
      "of adverse drug reaction; heart block; impaired hearing; neurological",
      "deficit; Glasgow Coma Scale < 15."
    ),
    dose_range = paste(
      "2% propofol by effect-site target-controlled infusion (Orchestra Base",
      "Primea pump; Schnider 1998/1999 PK + effect-site model). Initial target",
      "Ce 0.5 ug/mL, increased 0.1 ug/mL every 5 min until OAA/S reached 5.",
      "Glycopyrrolate 0.1 mg iv antisialagogue; oxygen 5 L/min; Hartmann's",
      "solution 4 mL/kg/hr."
    ),
    regions = "Korea (Yonsei University Health System, Seoul)",
    notes = paste(
      "Single-centre prospective study. Propofol given alone, without",
      "premedication or analgesics. NONMEM VII (LIKELIHOOD LAPLACE",
      "METHOD=conditional); forward inclusion / backward elimination covariate",
      "selection (delta-OFV threshold 3.85, P < 0.05, df = 1) among age, sex,",
      "height, weight, AHI and BMI -- none retained for sedation. Non-parametric",
      "bootstrap (2000 replicates, PsN 3.6.2) for the 95% confidence intervals",
      "in Table 3. All parameters estimated with RSE < 50%."
    )
  )

  ini({
    # ================================================================
    # Koo 2015 Table 3, 'Sedation' panel ('Final' population PD model).
    # Each OAA/S threshold m is a separate stimulatory sigmoid Emax
    # (ascending logistic) in propofol effect-site concentration Ce:
    #   P(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m))
    # Population mean Ce50(m) are stored on the log scale (log-normal
    # IIV); the Table 3 'Interindividual variability (%CV)' column
    # reports the log-scale VARIANCE (omega^2) with the %CV in
    # parentheses (e.g. 0.016 -> sqrt(exp(0.016) - 1) = 12.7% ~ 12.65).
    # lambda has no IIV (Table 3 shows '-'; Methods: 'the
    # inter-individual random variability of gamma was fixed at zero').
    # ================================================================

    # ----- Ce50 by OAA/S threshold (ug/mL, log scale) -----
    lec50_ge2 <- log(1.61); label("Log of propofol Ce50 for OAA/S >= 2 (ug/mL)") # Table 3 Sedation C50(2) = 1.61 ug/mL (RSE 3.40%)
    lec50_ge3 <- log(1.78); label("Log of propofol Ce50 for OAA/S >= 3 (ug/mL)") # Table 3 Sedation C50(3) = 1.78 ug/mL (RSE 3.78%)
    lec50_ge4 <- log(1.91); label("Log of propofol Ce50 for OAA/S >= 4 (ug/mL)") # Table 3 Sedation C50(4) = 1.91 ug/mL (RSE 4.42%)
    lec50_ge5 <- log(2.17); label("Log of propofol Ce50 for OAA/S >= 5 (ug/mL)") # Table 3 Sedation C50(5) = 2.17 ug/mL (RSE 5.85%)

    # ----- Hill steepness lambda by OAA/S threshold (unitless, no IIV) -----
    hill_ge2 <- 12.8; label("Sigmoid steepness lambda for OAA/S >= 2 (unitless)") # Table 3 Sedation lambda(2) = 12.8 (RSE 22.11%)
    hill_ge3 <- 13.2; label("Sigmoid steepness lambda for OAA/S >= 3 (unitless)") # Table 3 Sedation lambda(3) = 13.2 (RSE 26.44%)
    hill_ge4 <- 14.7; label("Sigmoid steepness lambda for OAA/S >= 4 (unitless)") # Table 3 Sedation lambda(4) = 14.7 (RSE 26.46%)
    hill_ge5 <- 22.8; label("Sigmoid steepness lambda for OAA/S >= 5 (unitless)") # Table 3 Sedation lambda(5) = 22.8 (RSE 38.33%)

    # ----- Log-normal IIV on each Ce50 (log-scale variance omega^2) -----
    etalec50_ge2 ~ 0.016 # Table 3 Sedation C50(2) IIV variance 0.016 (CV 12.65%)
    etalec50_ge3 ~ 0.025 # Table 3 Sedation C50(3) IIV variance 0.025 (CV 15.65%)
    etalec50_ge4 ~ 0.038 # Table 3 Sedation C50(4) IIV variance 0.038 (CV 19.42%)
    etalec50_ge5 ~ 0.066 # Table 3 Sedation C50(5) IIV variance 0.066 (CV 25.75%)

    # ----- Placeholder additive residuals (NOT from source) -----
    # The source likelihood is Bernoulli (NONMEM LIKELIHOOD LAPLACE); rxode2 /
    # nlmixr2 need an error model attached to each typical-value probability
    # output. These placeholders are not published quantities; see the vignette
    # 'Assumptions and deviations' and the sibling Koo_2012_propofol.R.
    addSd_prob_sedation_ge2 <- 0.05; label("Placeholder additive residual SD on P(OAA/S >= 2); NOT from source (fraction)")
    addSd_prob_sedation_ge3 <- 0.05; label("Placeholder additive residual SD on P(OAA/S >= 3); NOT from source (fraction)")
    addSd_prob_sedation_ge4 <- 0.05; label("Placeholder additive residual SD on P(OAA/S >= 4); NOT from source (fraction)")
    addSd_prob_sedation_ge5 <- 0.05; label("Placeholder additive residual SD on P(OAA/S >= 5); NOT from source (fraction)")
  })

  model({
    # Per-record effect-site propofol concentration (ug/mL) from CEFFECT.
    conc <- CEFFECT

    # Individual Ce50 (log-normal IIV); lambda has no IIV so each hill_ge*
    # population parameter is used directly.
    ec50_ge2 <- exp(lec50_ge2 + etalec50_ge2)
    ec50_ge3 <- exp(lec50_ge3 + etalec50_ge3)
    ec50_ge4 <- exp(lec50_ge4 + etalec50_ge4)
    ec50_ge5 <- exp(lec50_ge5 + etalec50_ge5)

    # Stimulatory sigmoid Emax (ascending logistic): P increases from 0 at
    # Ce = 0 to 1 as Ce -> Inf, with P = 0.5 at Ce = Ce50 (Koo 2015 eq.
    # ymj-56-1408-e001.jpg: P = Ce^lambda / (Ce^lambda + Ce50^lambda)).
    prob_sedation_ge2 <- conc^hill_ge2 / (conc^hill_ge2 + ec50_ge2^hill_ge2)
    prob_sedation_ge3 <- conc^hill_ge3 / (conc^hill_ge3 + ec50_ge3^hill_ge3)
    prob_sedation_ge4 <- conc^hill_ge4 / (conc^hill_ge4 + ec50_ge4^hill_ge4)
    prob_sedation_ge5 <- conc^hill_ge5 / (conc^hill_ge5 + ec50_ge5^hill_ge5)

    prob_sedation_ge2 ~ add(addSd_prob_sedation_ge2)
    prob_sedation_ge3 ~ add(addSd_prob_sedation_ge3)
    prob_sedation_ge4 ~ add(addSd_prob_sedation_ge4)
    prob_sedation_ge5 ~ add(addSd_prob_sedation_ge5)
  })
}
