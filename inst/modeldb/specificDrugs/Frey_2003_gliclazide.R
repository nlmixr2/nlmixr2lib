Frey_2003_gliclazide <- function() {
  description <- paste(
    "Population PKPD model for the long-term effect of once-daily modified-release",
    "gliclazide on fasting plasma glucose (FPG) in adults with type 2 diabetes",
    "(Frey 2003). Baseline FPG estimated per previous antidiabetic treatment",
    "(diet alone, one or two classes of oral hypoglycaemic agent); a linear",
    "disease-progression term; and, in responders only, an Emax drug effect",
    "(maximum expressed as a fraction of the individual baseline) driven through",
    "an effect compartment by the daily gliclazide AUC (dose / apparent",
    "clearance), supplied as the AUC_GLICLAZIDE covariate. A two-class",
    "responder / nonresponder mixture (MIX_NONRESPONDER) switches the drug effect",
    "off and selects the class-specific additive residual error. No PK",
    "compartments and no dosing events."
  )
  reference <- paste(
    "Frey N, Laveille C, Paraire M, Francillard M, Holford NHG, Jochemsen R.",
    "Population PKPD modelling of the long-term hypoglycaemic effect of",
    "gliclazide given as a once-a-day modified release (MR) formulation.",
    "Br J Clin Pharmacol. 2003;55(2):147-157.",
    "doi:10.1046/j.1365-2125.2003.01751.x"
  )
  vignette <- "Frey_2003_gliclazide"
  units <- list(
    time = "day",
    dosing = "mg (once-daily gliclazide MR dose; enters the model only through the AUC_GLICLAZIDE covariate, so there are no dosing events)",
    concentration = "fasting plasma glucose in mmol/L (not a drug concentration)"
  )

  covariateData <- list(
    AUC_GLICLAZIDE = list(
      description = "Daily gliclazide exposure: area under the plasma concentration-time curve over a 24 h dosing interval at steady state, computed as the daily dose divided by the individual apparent clearance (CL/F).",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: changes at every dose change and is 0 before the first",
        "dose and for placebo. Frey 2003 Methods 'PKPD modelling': 'individual",
        "AUCs were calculated by dividing the daily dose by the total apparent",
        "clearances estimated in the PK analysis'. The PK model itself is not",
        "published (Methods 'PK modelling': 'Details of this PK analysis will be",
        "published elsewhere'); Results 'Pharmacokinetic results' gives a",
        "typical CL/F of 0.90 L/h for an 80 kg patient with 41% intersubject",
        "variability, so a typical 30 mg dose gives AUC = 30 / 0.90 = 33.3",
        "ug*h/mL."
      ),
      source_name = "AUC"
    ),
    PRIOR_OHA_1 = list(
      description = "Previous antidiabetic treatment with one class of oral hypoglycaemic agent (OHA) before study entry",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (diet alone when PRIOR_OHA_2 is also 0)",
      notes = "Selects the baseline FPG lrbase_prior_oha_1. Table 1 'Previous treatment: 1 OHA class' = 420 of 634 patients.",
      source_name = "Previous treatment (1 OHA class)"
    ),
    PRIOR_OHA_2 = list(
      description = "Previous antidiabetic treatment with two classes of oral hypoglycaemic agent (OHA) before study entry",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (diet alone when PRIOR_OHA_1 is also 0)",
      notes = "Selects the baseline FPG lrbase_prior_oha_2. Table 1 'Previous treatment: 2 OHA classes' = 89 of 634 patients; diet alone (both indicators 0) = 125.",
      source_name = "Previous treatment (2 OHA classes)"
    ),
    MIX_NONRESPONDER = list(
      description = "Latent mixture class: 1 = nonresponder (no drug effect), 0 = responder",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (responder)",
      notes = paste(
        "Per-subject latent class of the NONMEM mixture model (Methods 'Mixture",
        "model'). Nonresponders follow FPG = Base + S(t); responders follow",
        "FPG = Base + S(t) - E(t). The class also selects the additive residual",
        "SD (0.8 mmol/L responders, 1.7 mmol/L nonresponders). Probability of",
        "MIX_NONRESPONDER = 1 depends on the previous treatment (Table 2",
        "'Percentage of nonresponders'): 0.12 after diet alone, 0.24 after one",
        "OHA class, 0.50 after two OHA classes. For population simulation draw",
        "MIX_NONRESPONDER ~ Bernoulli(p) per subject with p chosen by",
        "PRIOR_OHA_1 / PRIOR_OHA_2."
      ),
      source_name = "mixture subpopulation"
    )
  )

  covariatesDataExcluded <- list(
    T_DIAG_DIAB = list(
      description = "Known duration of type 2 diabetes",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant on baseline FPG when tested alone, but the effect disappeared once the number of previous OHA classes was in the model (Results 'Covariate analysis'); not retained.",
      source_name = "Diabetes duration"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "The GAM suggested a rate of disease progression increasing with BMI, but no covariate other than the number of previous OHA classes was significant in NONMEM (Results 'Covariate analysis'); not retained.",
      source_name = "BMI"
    )
  )

  compartmentData <- list(
    effect = list(
      analyte = "gliclazide",
      units = "ug*h/mL (AUC-equivalent effect-site exposure)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 634L,
    n_observations = 5258L,
    n_studies = 4L,
    studies = "Two phase II (8-week parallel dose-ranging, n = 176; 8-week dose escalation, n = 50) and two 1-year phase III comparative trials (study A, n = 242; study B, n = 166); Table 1.",
    age_mean_sd = "61 (10) years (Table 1)",
    weight_mean_sd = "80 (12) kg (Table 1)",
    sex_female_pct = 42.4,
    race_ethnicity = c(Caucasian = 96.2, Other = 3.8),
    disease_state = "Type 2 diabetes mellitus (WHO criteria). Baseline HbA1c 8.1 (1.3) %, FPG 11.0 (2.3) mmol/L, known diabetes duration 6.3 (6.2) years (Table 1).",
    prior_treatment = "Diet alone 125, one class of oral hypoglycaemic agent 420, two classes 89 (Table 1).",
    dose_range = "Gliclazide MR 15-135 mg once daily (phase II); 30 mg titrated every 4 weeks by 30 mg steps to at most 120 mg once daily (phase III). Placebo arms in phase II.",
    regions = "19 countries (phase III).",
    notes = "Demographics from Table 1 (PKPD database). 269 women and 365 men; 610 Caucasian, 24 other. 373 patients who received gliclazide MR only in the 2-month phase III follow-up period were excluded from the PKPD database."
  )

  ini({
    # Baseline FPG, estimated per previous antidiabetic treatment (Table 2)
    lrbase_prior_oha_0 <- log(9.6); label("Baseline FPG after diet alone (mmol/L)") # Table 2 'Baseline FPG: Diet alone' = 9.6 (SE 0.2)
    lrbase_prior_oha_1 <- log(10.9); label("Baseline FPG after one class of oral hypoglycaemic agent (mmol/L)") # Table 2 'Baseline FPG: 1 OHA class' = 10.9 (SE 0.1)
    lrbase_prior_oha_2 <- log(12.2); label("Baseline FPG after two classes of oral hypoglycaemic agent (mmol/L)") # Table 2 'Baseline FPG: 2 OHA classes' = 12.2 (SE 0.2)

    # Drug effect (responders only)
    lemax <- log(0.29); label("Maximum FPG reduction as a fraction of the individual baseline FPG (fraction)") # Table 2 'Emax (% of baseline FPG)' = 29 (SE 1)
    lauc50 <- log(20); label("Daily gliclazide AUC giving half the maximum effect (ug*h/mL)") # Table 2 'Gliclazide AUC50 (ug.h ml-1)' = 20 (SE 3)
    lke0 <- log(0.033); label("Effect-compartment equilibration rate constant keq (1/day)") # Table 2 'Rate constant of equilibration keq (day-1)' = 0.033 (SE 0.005); half-life 21 days

    # Disease progression
    slope_progression <- 0.84; label("Linear rate of disease progression in FPG (mmol/L/year)") # Table 2 'Constant rate of disease progression in FPG (mmol l-1 year-1)' = 0.84 (SE 0.12)

    # Intersubject variability: Table 2 'Intersubject variability Estimate (%)',
    # read as omega = CV (omega^2 = CV^2).
    etalrbase ~ 0.0289 # Table 2 baseline FPG IIV 17%: 0.17^2
    etalemax ~ 0.09 # Table 2 Emax IIV 30%: 0.30^2
    etalauc50 ~ 0.36 # Table 2 AUC50 IIV 60%: 0.60^2
    etalke0 ~ 0.7056 # Table 2 keq IIV 84%: 0.84^2
    etaslope_progression ~ 2.0449 # Table 2 disease-progression IIV 143%: 1.43^2, proportional normal slope*(1 + eta)

    # Additive residual error per mixture class
    addSd_fpg_mix1 <- 0.8; label("Additive residual SD, responders (mmol/L)") # Table 2 'Additive residual error: Responders' = 0.8 (SE 0.03)
    addSd_fpg_mix2 <- 1.7; label("Additive residual SD, nonresponders (mmol/L)") # Table 2 'Additive residual error: Nonresponders' = 1.7 (SE 0.06)
  })

  model({
    # Baseline FPG selected by the previous antidiabetic treatment
    rbase_typ <- exp(lrbase_prior_oha_0) * (1 - PRIOR_OHA_1 - PRIOR_OHA_2) +
      exp(lrbase_prior_oha_1) * PRIOR_OHA_1 +
      exp(lrbase_prior_oha_2) * PRIOR_OHA_2
    rbase <- rbase_typ * exp(etalrbase)

    # Individual PD parameters. Emax is a fraction of the individual baseline
    # (Results: 'expressed as a percentage of this value').
    emax <- exp(lemax + etalemax)
    auc50 <- exp(lauc50 + etalauc50)
    ke0 <- exp(lke0 + etalke0)
    # The disease-progression slope can take either sign, so its IIV is the
    # proportional-normal form the Methods describe ('variance estimated using a
    # proportional error model').
    slope_i <- slope_progression * (1 + etaslope_progression)

    # Effect compartment: for a constant AUC from time 0 this gives
    # effect = AUC * (1 - exp(-keq * t)), the term in the printed Emax equation.
    d / dt(effect) <- ke0 * (AUC_GLICLAZIDE - effect)

    # Responders: FPG = Base + S(t) - E(t); nonresponders: FPG = Base + S(t)
    drug_effect <- (1 - MIX_NONRESPONDER) * emax * rbase * effect / (effect + auc50)
    progression <- slope_i * time / 365.25

    fpg <- rbase + progression - drug_effect

    addSd_fpg <- addSd_fpg_mix1 * (1 - MIX_NONRESPONDER) + addSd_fpg_mix2 * MIX_NONRESPONDER
    fpg ~ add(addSd_fpg)
  })
}
