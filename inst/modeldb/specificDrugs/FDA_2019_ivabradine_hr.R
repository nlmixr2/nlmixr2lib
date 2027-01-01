FDA_2019_ivabradine_hr <- function() {
  description <- paste(
    "Population PK/PD model of resting heart rate reduction by ivabradine and",
    "its equipotent active N-demethylated metabolite S18982, developed by the",
    "sponsor (Servier) in adult phase 2/3 studies and applied without",
    "re-estimation to children with dilated cardiomyopathy (Study CL2-090),",
    "as reprinted in the FDA Pediatric Clinical Pharmacology Review of NDA",
    "209964. Parent and metabolite plasma concentrations are supplied as",
    "time-varying covariates and each drives its own effect compartment",
    "(ke0); the two effect-site concentrations act competitively in one Emax",
    "term, drug effect = Emax * NUM / (1 + NUM) with NUM = Ce / EC50 + Ce_m",
    "/ EC50_m, which reduces the resting baseline heart rate",
    "multiplicatively. Baseline depends on sex and age. Only the resting",
    "layer is encoded: the exercise shift and slope terms of the source model",
    "and its residual error are not printed in full in the review."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. NDA 209964 ORIG-1 (Corlanor,",
    "ivabradine oral solution; Amgen, developed by Les Laboratoires Servier),",
    "Pediatric Clinical Pharmacology Review (BPCA), signed 2019-04-12 (Martina",
    "D. Sahre, Eliford N. Kitabi, Chao Liu, Sudharshan Hariharan, Mehul U.",
    "Mehta), approved 2019-04-22. Section 3.2.1: Equation 1 'Exposure-versus-",
    "heart rate relationship for ivabradine and its active metabolite'",
    "(printed p. 10) and Figure 3 'Parameter estimates of the population",
    "PK/PD model from adult phase 2/3 clinical studies' (printed p. 12;",
    "sponsor clinical study report NP32761, NDA 206143). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/209964%20ivabradine%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2019_ivabradine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CONC_IVABRADINE_NGML = list(
      description = "Ivabradine (S16257) plasma concentration driving the parent effect compartment",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. The review does not reprint the adult PK model",
        "(NDA 206143) that supplied individual concentrations; supply observed",
        "or simulated parent plasma concentrations, e.g. the Cc output of",
        "FDA_2019_ivabradine_pk, on a grid fine enough for the effect",
        "compartment (ke0 = 0.24 1/h)."
      ),
      source_name = "ivabradine"
    ),
    CONC_S18982_NGML = list(
      description = "S18982 (N-demethylated ivabradine) plasma concentration driving the metabolite effect compartment",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; e.g. the Cc_s18982 output of FDA_2019_ivabradine_pk."
      ),
      source_name = "metabolite"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Baseline heart rate 71 bpm in men and 76 bpm in women (Figure 3 'Base').",
      source_name = "sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on baseline heart rate, exp(-0.0024 * (AGE -",
        "60)). The review prints the coefficient (Figure 3 'Age on Base') but",
        "its footnote, which would give the form and the centring age, is",
        "cut off; the exponential form centred at 60 years is assumed (see",
        "vignette Assumptions and deviations)."
      ),
      source_name = "AGE"
    ),
    OCC = list(
      description = "Occasion index for the interoccasion variability on baseline heart rate",
      units = "(categorical)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_lrbase ~ ... | OCC',",
        "not by a model() expression. The review does not define an",
        "occasion; rxode2 draws the occasion effects only when a subject has",
        "two or more OCC levels. Units: integer."
      ),
      source_name = "occasion"
    )
  )

  compartmentData <- list(
    effect = list(analyte = "ivabradine", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    effect_s18982 = list(
      analyte = "S18982 (N-demethylated ivabradine)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    studies = "Adult phase 2/3 ivabradine studies (sponsor clinical study report NP32761, NDA 206143); applied without re-estimation to pediatric Study CL2-090",
    age_range = "adults (summary not printed); external application in children 6 months to 18 years",
    weight_range = "not printed",
    disease_state = "Adults in the phase 2/3 ivabradine programme, including heart failure patients (review Figure 2); children with heart failure due to dilated cardiomyopathy",
    dose_range = "Adults 2.5-20 mg twice daily (review Figure 2); children 0.02-0.30 mg/kg or 2.5-15 mg twice daily (review Table 2)",
    regions = "not reported",
    notes = paste(
      "The review prints neither the number of adult subjects nor their",
      "demographics. None of sex, age, weight, BMI, BSA, serum creatinine,",
      "creatinine clearance, diabetes or concomitant treatments had a major",
      "influence on the PD parameters (review p. 10). The pediatric heart",
      "rate data were predicted adequately by the adult parameters (review",
      "Figure 5), so no pediatric re-estimation was done."
    )
  )

  ini({
    # Resting baseline heart rate (Figure 3)
    lrbase <- log(71); label("Baseline resting heart rate, male, age 60 years (beats/min)") # Figure 3 'Base (bpm) Male' = 71 (RSE 0.53%)
    lrbase_female <- log(76); label("Baseline resting heart rate, female, age 60 years (beats/min)") # Figure 3 'Base (bpm) Female' = 76 (RSE 1.3%)
    cov_age_rbase <- -0.0024; label("Age effect on baseline heart rate (1/year)") # Figure 3 'Age on Base' = -0.0024 (RSE 22%); form and centring assumed

    # Effect compartments (Figure 3)
    lke0 <- log(0.24); label("Ivabradine effect-compartment equilibration rate constant ke0D (1/h)") # Figure 3 'ke0D (1/h)' = 0.24 (RSE 15%)
    lke0_s18982 <- log(0.048); label("S18982 effect-compartment equilibration rate constant ke0M (1/h)") # Figure 3 'ke0M (1/h)' = 0.048 (RSE 30%)

    # Drug effect (Equation 1, Figure 3)
    lemax <- log(0.42); label("Maximum fractional heart rate reduction Emax (fraction)") # Figure 3 'Emax (%)' = 42 (RSE 7.6%); p. 10 text 'maximum heart rate reduction ... 42%'
    lec50 <- log(41); label("Ivabradine effect-site concentration at half Emax EC50D (ng/mL)") # Figure 3 'EC50D (ng/mL)' = 41 (RSE 18%)
    lec50_s18982 <- log(29); label("S18982 effect-site concentration at half Emax EC50M (ng/mL)") # Figure 3 'EC50M (ng/mL)' = 29 (RSE 24%)

    # IIV and IOV (Figure 3 variances; printed IIV % = 100 * sqrt(variance))
    etalrbase ~ 0.017 # Figure 3 IIV 'Base' estimate 0.017 (13%)
    etalemax ~ 0.070 # Figure 3 IIV 'Emax' estimate 0.070 (26%)
    etalke0 ~ 2.1 # Figure 3 IIV 'ke0D' estimate 2.1 (146%)
    etaiov_lrbase ~ 0.0070 | OCC # Figure 3 IOV 'Base' estimate 0.0070 (8.3%)

    # Residual error: Figure 3 section 'Magnitude of residual variability' has no printed row
    addSd <- fixed(0); label("Additive residual SD on heart rate; not printed in the review (beats/min)") # Figure 3: residual-variability rows cut off
  })
  model({
    rbase <- exp(lrbase * (1 - SEXF) + lrbase_female * SEXF + etalrbase + etaiov_lrbase) *
      exp(cov_age_rbase * (AGE - 60))

    ke0 <- exp(lke0 + etalke0)
    ke0_s18982 <- exp(lke0_s18982)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    ec50_s18982 <- exp(lec50_s18982)

    d/dt(effect) <- ke0 * (CONC_IVABRADINE_NGML - effect)
    d/dt(effect_s18982) <- ke0_s18982 * (CONC_S18982_NGML - effect_s18982)

    # Equation 1: competitive combination of the two active moieties
    num <- effect / ec50 + effect_s18982 / ec50_s18982
    drug_effect <- emax * num / (1 + num)

    hr <- rbase * (1 - drug_effect)
    hr ~ add(addSd)
  })
}
