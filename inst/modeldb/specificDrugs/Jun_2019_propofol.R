Jun_2019_propofol <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid (Hill) model for the cumulative probability of",
    "propofol-induced sedation at each level of the five-point Observer's",
    "Assessment of Alertness/Sedation (OAA/S) scale versus the propofol",
    "effect-site concentration (Ce, ug/mL) in 30 ASA I-II adults undergoing",
    "upper-limb surgery under a brachial-plexus block (Jun 2019). The",
    "original OAA/S scale runs 5 (responds readily to name spoken in a normal",
    "tone) down to 1 (does not respond to mild prodding or shaking, i.e. loss",
    "of consciousness); it is the FIVE-level scale, distinct from the",
    "six-level Modified OAA/S (MOAA/S, scored 0-5). For each threshold i the",
    "probability of being at most as alert as OAA/S score i is the ascending",
    "sigmoid P(OAA/S <= i) = Ce^gamma / (Ce50_i^gamma + Ce^gamma), with a",
    "shared slope gamma and a separate Ce50_i per threshold (i = 1..4; the",
    "P(OAA/S <= 5) curve is identically 1). The per-score probabilities are",
    "obtained by differencing adjacent cumulative curves. Propofol PK is not",
    "fit in the source paper -- the per-record effect-site propofol",
    "concentration is supplied as the time-varying covariate CEFFECT (driven",
    "by the Schnider 1998 effect-site TCI controller in the source study).",
    "Between-subject variability of Ce50 was fixed at zero in the source",
    "model, so this is a typical-value (fixed-effects) PD model with no IIV;",
    "NONMEM Bernoulli LAPLACE likelihood in the source paper. This",
    "implementation exposes the typical-value cumulative and per-score",
    "probabilities with a placeholder additive residual error the user can",
    "tune at fit time (see vignette Assumptions and deviations), following",
    "the Koo_2012_propofol.R and Zhou_2018_remimazolam_moaas.R precedents.",
    sep = " "
  )
  reference <- paste(
    "Jun MR, Yoo JY, Kim JD, Son JS, Choi S, Chae YJ. (2019).",
    "Assessment of phase-lag entropy, a new measure of electroencephalographic",
    "signals, for propofol-induced sedation.",
    "Korean Journal of Anesthesiology 72(4):351-356.",
    "doi:10.4097/kja.d.19.00019.",
    sep = " "
  )
  vignette <- "Jun_2019_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "ug/mL (propofol effect-site concentration via CEFFECT)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL) supplied as the PD driver of the sigmoid cumulative-probability-of-sedation model",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "For this model the canonical effect-site PD driver CEFFECT carries",
        "the propofol effect-site concentration in ug/mL. In the source study,",
        "CEFFECT is the Ce produced by the Schnider 1998 propofol",
        "effect-site target-controlled-infusion controller (Orchestra Base",
        "Primea pump, Fresenius Vial, France) operating against per-patient",
        "anthropometric input. The target Ce was started at 0.5 ug/mL and",
        "increased in 0.2 ug/mL (then 0.1 ug/mL below OAA/S 3) steps until an",
        "OAA/S score of 1 (loss of consciousness) was reached; PLE, BIS and",
        "the sedation level were recorded 3 min after each target Ce was",
        "reached, giving 315 paired observations across the 30 patients",
        "(Jun 2019 Methods and Results). For downstream simulations, users",
        "supply CEFFECT either from a Schnider-style TCI simulation, from a",
        "propofol PK + effect-site model in the registry (e.g.",
        "modellib('Knibbe_2005_propofol_human') chained with an external",
        "effect-site link), or from observed plasma concentrations",
        "equilibrated with an effect-site rate constant."
      ),
      source_name = "(none; effect-site Ce is computed externally by the Schnider TCI controller and not stored as a named NONMEM data column with a standard alias)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = 315L,
    age_range = ">= 18 years (ASA I-II); cohort mean +/- SD 53.6 +/- 14.8 years (Jun 2019 Table 1)",
    sex_female_pct = 50,
    bmi_range = "cohort mean +/- SD 23.8 +/- 2.7 kg/m^2 (Jun 2019 Table 1; BMI >= 30 excluded by inclusion criterion)",
    lean_body_mass = "cohort mean +/- SD 48.5 +/- 7.6 kg, Janmahasatian formula (Jun 2019 Table 1)",
    disease_state = paste(
      "ASA physical status I-II adults scheduled for elective upper-limb",
      "surgery under an ultrasound-guided axillary brachial-plexus block",
      "(20 mL 0.45% ropivacaine). Exclusion criteria: neurological, hepatic",
      "or renal disease; history of obstructive sleep apnoea; BMI >= 30",
      "kg/m^2; history of adverse drug reaction to propofol or local",
      "anaesthetics; soybean allergy; pregnancy; CNS-affecting medication",
      "(anticonvulsants, hypnotics, analgesics)."
    ),
    dose_range = paste(
      "Propofol effect-site TCI (Schnider 1998 PK + effect-site model): target",
      "Ce started at 0.5 ug/mL and up-titrated in 0.2 ug/mL increments until",
      "OAA/S 3, then in 0.1 ug/mL increments until OAA/S 1 (loss of",
      "consciousness). No propofol dose/amount is modelled here; the",
      "effect-site concentration is the PD driver (covariate CEFFECT)."
    ),
    regions = "Korea (single centre)",
    notes = paste(
      "Prospective single-centre study, enrolment July-September 2017",
      "(IRB Ref. 2017-05-018; registered with the WHO International Clinical",
      "Trials Registry Platform). ASA I/II split 19/11; sex M/F 15/15.",
      "Depth of sedation scored with the five-point OAA/S scale (5 = responds",
      "readily to name in normal tone; 4 = lethargic response to name in",
      "normal tone; 3 = responds only after name called loudly or",
      "repeatedly; 2 = responds only after mild prodding or shaking; 1 = does",
      "not respond to mild prodding or shaking). As OAA/S decreased 5 -> 1",
      "the median (25th-75th percentile) phase-lag entropy fell from 85",
      "(79-89) to 59.5 (54-65) and the bispectral index from 88 (83-93) to",
      "60.5 (54-63). The therapeutic index for sedation, Ce50(OAA/S <= 1) /",
      "Ce50(OAA/S <= 3) = 2.69 / 1.96 = 1.37, indicates a narrow therapeutic",
      "range (Jun 2019 Discussion)."
    )
  )

  ini({
    # Fixed-effect estimates from Jun 2019 Table 2 ('Pharmacodynamic Model
    # Parameters for Each OAA/S Score'). The cumulative sigmoid for each
    # OAA/S threshold i is
    #     P(OAA/S <= i) = Ce^gamma / (Ce50_i^gamma + Ce^gamma),
    # an ASCENDING sigmoid in the propofol effect-site concentration Ce:
    # deeper sedation (a lower OAA/S score) becomes more probable as Ce
    # rises. The four Ce50_i are stored on the canonical log scale. The
    # ordering Ce50_1 > Ce50_2 > Ce50_3 > Ce50_4 (2.69 > 2.22 > 1.96 > 1.67)
    # guarantees the cumulative probabilities are monotone
    # (P(<=1) <= P(<=2) <= P(<=3) <= P(<=4)) so every per-score probability
    # is non-negative. P(OAA/S <= 5) is identically 1 and carries no Ce50.

    lec50_oaas_le1 <- log(2.69)
    label("Log of effect-site propofol Ce50 for P(OAA/S <= 1), loss of consciousness (ug/mL)")
    # Jun 2019 Table 2 Ce50_OAA/S score of 1 = 2.69 ug/mL (4.24% RSE).

    lec50_oaas_le2 <- log(2.22)
    label("Log of effect-site propofol Ce50 for P(OAA/S <= 2) (ug/mL)")
    # Jun 2019 Table 2 Ce50_OAA/S score of 2 = 2.22 ug/mL (3.35% RSE).

    lec50_oaas_le3 <- log(1.96)
    label("Log of effect-site propofol Ce50 for P(OAA/S <= 3) (ug/mL)")
    # Jun 2019 Table 2 Ce50_OAA/S score of 3 = 1.96 ug/mL (3.27% RSE).

    lec50_oaas_le4 <- log(1.67)
    label("Log of effect-site propofol Ce50 for P(OAA/S <= 4) (ug/mL)")
    # Jun 2019 Table 2 Ce50_OAA/S score of 4 = 1.67 ug/mL (2.76% RSE).

    hill <- 9.56
    label("Shared Hill slope of the propofol Ce versus sedation-probability curves (unitless)")
    # Jun 2019 Table 2 gamma = 9.56 (no RSE reported). Common to all four
    # thresholds. Estimated on its natural scale (bare canonical 'hill').
    # Between-subject variability of Ce50 was fixed at zero in the source
    # model (Methods: 'IIV of the Ce50 was fixed at zero'), so no IIV is
    # encoded on any parameter -- this is a typical-value PD model.

    # Residual-error placeholder. Jun 2019 fit a Bernoulli likelihood
    # ('LIKELIHOOD LAPLACE METHOD = conditional' in NONMEM VII; Methods).
    # nlmixr2 / rxode2 do not natively express a Bernoulli observation for a
    # probability output in ini() / model(); the Koo_2012_propofol.R and
    # Zhou_2018_remimazolam_moaas.R extractions expose the typical-value
    # probability with a placeholder additive residual the user can tune at
    # fit time. Following that precedent here. See vignette 'Assumptions and
    # deviations'.
    addSd_prob_oaas_le1 <- 0.05
    label("Placeholder additive residual error on the typical-value cumulative probability P(OAA/S <= 1); NOT from Jun 2019 (unitless)")
  })

  model({
    # 1. Per-record effect-site propofol concentration (ug/mL) from the
    #    canonical CEFFECT covariate column.
    conc <- CEFFECT

    # 2. Per-threshold effect-site Ce50 (ug/mL), back-transformed from the
    #    log-scale typical values. No IIV (Ce50 BSV fixed at zero in the
    #    source model).
    ec50_le1 <- exp(lec50_oaas_le1)
    ec50_le2 <- exp(lec50_oaas_le2)
    ec50_le3 <- exp(lec50_oaas_le3)
    ec50_le4 <- exp(lec50_oaas_le4)

    # 3. Cumulative probability of sedation at or below each OAA/S threshold,
    #    the ascending Hill sigmoid P(OAA/S <= i) = Ce^gamma /
    #    (Ce50_i^gamma + Ce^gamma) (Jun 2019 Methods equation and Fig. 2).
    #    At Ce = 0 every curve is 0; each crosses 0.5 at its own Ce50.
    prob_oaas_le1 <- conc^hill / (ec50_le1^hill + conc^hill)
    prob_oaas_le2 <- conc^hill / (ec50_le2^hill + conc^hill)
    prob_oaas_le3 <- conc^hill / (ec50_le3^hill + conc^hill)
    prob_oaas_le4 <- conc^hill / (ec50_le4^hill + conc^hill)

    # 4. Per-score probabilities by differencing adjacent cumulative curves.
    #    prob_oaas5 is the complement; all are non-negative because the Ce50
    #    ordering keeps the cumulative curves nested.
    prob_oaas1 <- prob_oaas_le1
    prob_oaas2 <- prob_oaas_le2 - prob_oaas_le1
    prob_oaas3 <- prob_oaas_le3 - prob_oaas_le2
    prob_oaas4 <- prob_oaas_le4 - prob_oaas_le3
    prob_oaas5 <- 1 - prob_oaas_le4

    # 5. Expected (probability-weighted mean) OAA/S score, a convenience
    #    output for the typical Ce-response relationship.
    oaas_expected <- 1 * prob_oaas1 + 2 * prob_oaas2 + 3 * prob_oaas3 +
      4 * prob_oaas4 + 5 * prob_oaas5

    # 6. Observation. Placeholder additive residual on the typical-value
    #    cumulative probability of loss of consciousness (OAA/S <= 1); see
    #    ini() block comment and vignette 'Assumptions and deviations' for
    #    the deviation rationale relative to the source Bernoulli likelihood.
    prob_oaas_le1 ~ add(addSd_prob_oaas_le1)
  })
}
