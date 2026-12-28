Koo_2015_propofol_airway <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax model for the probability of propofol-induced",
    "AIRWAY OBSTRUCTION in patients with obstructive sleep apnea-hypopnea",
    "syndrome (OSAHS) undergoing drug-induced sleep endoscopy (Koo 2015,",
    "n = 25 adults). Airway obstruction was scored on a four-category scale",
    "(1 normal breathing, 2 deep breathing, 3 snoring, 4 severe airway",
    "obstruction); the model returns, for a given propofol effect-site",
    "concentration (Ce, ug/mL), the cumulative probability of reaching at least",
    "obstruction level m for m = 2, 3 and 4 (level 1 is the drug-free baseline",
    "and is not modelled). Each threshold is a stimulatory sigmoid Emax",
    "(ascending logistic) in Ce, P(effect >= m) = Ce^lambda /",
    "(Ce^lambda + Ce50(m)^lambda). The apnea-hypopnea index (AHI, canonical",
    "APNEA_HYPOPNEA_INDEX) is a significant covariate on the severe-obstruction",
    "threshold only: Ce50(4) = 1.98 - 0.012 * (AHI - 46) ug/mL, so patients with",
    "a higher AHI reach severe obstruction at a LOWER propofol Ce. No covariate",
    "was retained for the milder thresholds. Inter-individual variability is",
    "log-normal on each Ce50 (reported as the log-scale variance in Koo 2015",
    "Table 3); lambda has no IIV. Propofol PK is not fit in the source paper --",
    "the per-record effect-site propofol concentration is supplied as the",
    "time-varying covariate CEFFECT (driven by the Schnider 1998/1999 TCI",
    "controller in the source study). NONMEM VII Bernoulli LAPLACE likelihood",
    "in the source; this implementation exposes the typical-value probabilities",
    "with placeholder additive residuals, following the sibling",
    "Koo_2012_propofol.R and Shin_2014_sevoflurane.R extractions. Companion",
    "sedation model: Koo_2015_propofol_sedation.R.",
    sep = " "
  )
  reference <- paste(
    "Koo CH, Lee JR, Oh CS, Cho K, Koo BN. (2015).",
    "Pharmacodynamic Estimate of Propofol-Induced Sedation and Airway",
    "Obstruction Effects in Obstructive Sleep Apnea-Hypopnea Syndrome.",
    "Yonsei Medical Journal 56(5):1408-1414.",
    "doi:10.3349/ymj.2015.56.5.1408. PMID 26256988; PMCID PMC4541675.",
    "Values from Table 3 ('Final' population pharmacodynamic model, Airway",
    "obstruction panel); sigmoid equation from the unnumbered probability",
    "equation in Materials and Methods (rendered as image ymj-56-1408-e001.jpg).",
    sep = " "
  )
  vignette <- "Koo_2015_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "prob_airway_ge2 / ge3 / ge4 (cumulative probability of reaching at least airway-obstruction level m, 0-1); the PD driver CEFFECT is propofol effect-site Ce in ug/mL"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) supplied as the PD driver of the sigmoid Emax probability of airway obstruction",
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
    ),
    APNEA_HYPOPNEA_INDEX = list(
      description = "Apnea-hypopnea index from unattended polysomnography (mean number of apnea plus hypopnea events per hour of sleep), recorded during natural sleep before the procedure",
      units = "events/hour",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Retained as a covariate on the SEVERE",
        "airway-obstruction threshold only: Ce50(4) = 1.98 - 0.012 * (AHI - 46)",
        "ug/mL (Koo 2015 Table 3), centred at AHI = 46. A higher AHI lowers the",
        "propofol Ce at which severe obstruction becomes 50% probable: Table 3",
        "theta1 = 1.98 (RSE 6.52%), theta2 = 0.012 (RSE 48.39%). Including AHI",
        "dropped the objective function from 507.0 to 501.4 (P = 0.018). Results",
        "report predicted Ce50(4) of 2.41 / 2.05 / 1.81 ug/mL at AHI 10 / 40 / 70",
        "(the model gives 2.41 / 2.05 / 1.69; the 1.81 printed for AHI = 70 is not",
        "reproduced by the linear equation as printed -- see vignette Errata).",
        "Cohort AHI mean +/- SD 42.4 +/- 21.5 (Table 2); OSAHS severity bands",
        "mild 5-15, moderate 15-30, severe > 30. Not retained for the milder",
        "thresholds (ge2, ge3) or for sedation."
      ),
      source_name = "AHI"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age in years",
      units = "years",
      type = "continuous",
      notes = "Screened as a covariate but not retained for airway obstruction (Koo 2015 Materials and Methods: forward inclusion / backward elimination among age, sex, height, weight, AHI and BMI). Cohort mean +/- SD 47.8 +/- 10.1 years (Table 2)."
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
      notes = "Screened as a potential covariate for airway obstruction but not retained, despite correlating with AHI (Fig. 3B, Y = 0.0726 X + 23.294; r = 0.59, P < 0.0001); Koo 2015 attributes this to only two obese patients (BMI > 30) in the cohort. Cohort mean +/- SD 26.5 +/- 2.9 kg/m^2 (Table 2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_observations = "airway-obstruction scores recorded before each 0.1 ug/mL effect-site up-titration in 25 patients",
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
      "height, weight, AHI and BMI. Only AHI was retained, and only on the",
      "severe-obstruction (ge4) threshold. Non-parametric bootstrap (2000",
      "replicates, PsN 3.6.2) for the 95% confidence intervals in Table 3. All",
      "parameters estimated with RSE < 50%."
    )
  )

  ini({
    # ================================================================
    # Koo 2015 Table 3, 'Airway obstruction' panel ('Final' PD model).
    # Each threshold m is a separate stimulatory sigmoid Emax
    # (ascending logistic) in propofol effect-site concentration Ce:
    #   P(effect >= m) = Ce^lambda(m) / (Ce^lambda(m) + Ce50(m)^lambda(m))
    # Ce50(2) and Ce50(3) are stored on the log scale (log-normal IIV).
    # Ce50(4) carries the AHI covariate as a linear-additive centred
    # form Ce50(4) = theta1 - theta2 * (AHI - 46); theta1 is stored as
    # log(1.98) so the typical intercept enters via exp(lec50_ge4), and
    # the AHI slope cov_ahi_ec50_ge4 = -0.012 (theta2 = 0.012 with a
    # negative sign in the equation). The Table 3 'Interindividual
    # variability (%CV)' column reports the log-scale VARIANCE (omega^2)
    # with the %CV in parentheses. lambda has no IIV (Table 3 shows '-';
    # Methods: the IIV of gamma was fixed at zero).
    # ================================================================

    # ----- Ce50 by obstruction threshold (ug/mL, log scale) -----
    lec50_ge2 <- log(1.53); label("Log of propofol Ce50 for airway obstruction >= 2 (ug/mL)") # Table 3 Airway C50(2) = 1.53 ug/mL (RSE 3.59%)
    lec50_ge3 <- log(1.64); label("Log of propofol Ce50 for airway obstruction >= 3 (ug/mL)") # Table 3 Airway C50(3) = 1.64 ug/mL (RSE 3.09%)
    lec50_ge4 <- log(1.98); label("Log of propofol Ce50 intercept (theta1) for severe airway obstruction >= 4 at AHI = 46 (ug/mL)") # Table 3 Airway C50(4) theta1 = 1.98 ug/mL (RSE 6.52%)

    # ----- AHI covariate on Ce50(4): Ce50(4) = 1.98 - 0.012 * (AHI - 46) -----
    cov_ahi_ec50_ge4 <- -0.012; label("Additive linear AHI slope on severe-obstruction Ce50, centred at AHI = 46, i.e. ug/mL per event/hour (ug*h/mL)") # Table 3 Airway C50(4) = theta1 - theta2 * (AHI - 46); theta2 = 0.012 (RSE 48.39%), enters with a negative sign

    # ----- Hill steepness lambda by obstruction threshold (unitless, no IIV) -----
    hill_ge2 <- 26.3; label("Sigmoid steepness lambda for airway obstruction >= 2 (unitless)") # Table 3 Airway lambda(2) = 26.3 (RSE 26.08%)
    hill_ge3 <- 14.4; label("Sigmoid steepness lambda for airway obstruction >= 3 (unitless)") # Table 3 Airway lambda(3) = 14.4 (RSE 33.96%)
    hill_ge4 <- 7.68; label("Sigmoid steepness lambda for severe airway obstruction >= 4 (unitless)") # Table 3 Airway lambda(4) = 7.68 (RSE 32.55%)

    # ----- Log-normal IIV on each Ce50 (log-scale variance omega^2) -----
    etalec50_ge2 ~ 0.016 # Table 3 Airway C50(2) IIV variance 0.016 (CV 12.61%)
    etalec50_ge3 ~ 0.016 # Table 3 Airway C50(3) IIV variance 0.016 (CV 12.61%)
    etalec50_ge4 ~ 0.065 # Table 3 Airway C50(4) IIV variance 0.065 (CV 25.46%)

    # ----- Placeholder additive residuals (NOT from source) -----
    # The source likelihood is Bernoulli (NONMEM LIKELIHOOD LAPLACE); rxode2 /
    # nlmixr2 need an error model attached to each typical-value probability
    # output. These placeholders are not published quantities; see the vignette
    # 'Assumptions and deviations' and the sibling Koo_2012_propofol.R.
    addSd_prob_airway_ge2 <- 0.05; label("Placeholder additive residual SD on P(airway obstruction >= 2); NOT from source (fraction)")
    addSd_prob_airway_ge3 <- 0.05; label("Placeholder additive residual SD on P(airway obstruction >= 3); NOT from source (fraction)")
    addSd_prob_airway_ge4 <- 0.05; label("Placeholder additive residual SD on P(airway obstruction >= 4); NOT from source (fraction)")
  })

  model({
    # Per-record effect-site propofol concentration (ug/mL) from CEFFECT.
    conc <- CEFFECT

    # Individual Ce50 (log-normal IIV). ge2 and ge3 have no covariate; ge4
    # carries the linear-additive AHI effect centred at AHI = 46, multiplied
    # by the log-normal IIV term (mirrors the additive-on-linear with
    # log-normal IIV encoding of the sibling Koo_2012_propofol.R).
    ec50_ge2 <- exp(lec50_ge2 + etalec50_ge2)
    ec50_ge3 <- exp(lec50_ge3 + etalec50_ge3)
    ec50_ge4 <- (exp(lec50_ge4) + cov_ahi_ec50_ge4 * (APNEA_HYPOPNEA_INDEX - 46)) * exp(etalec50_ge4)

    # Stimulatory sigmoid Emax (ascending logistic): P increases from 0 at
    # Ce = 0 to 1 as Ce -> Inf, with P = 0.5 at Ce = Ce50 (Koo 2015 eq.
    # ymj-56-1408-e001.jpg: P = Ce^lambda / (Ce^lambda + Ce50^lambda)).
    prob_airway_ge2 <- conc^hill_ge2 / (conc^hill_ge2 + ec50_ge2^hill_ge2)
    prob_airway_ge3 <- conc^hill_ge3 / (conc^hill_ge3 + ec50_ge3^hill_ge3)
    prob_airway_ge4 <- conc^hill_ge4 / (conc^hill_ge4 + ec50_ge4^hill_ge4)

    prob_airway_ge2 ~ add(addSd_prob_airway_ge2)
    prob_airway_ge3 ~ add(addSd_prob_airway_ge3)
    prob_airway_ge4 ~ add(addSd_prob_airway_ge4)
  })
}
