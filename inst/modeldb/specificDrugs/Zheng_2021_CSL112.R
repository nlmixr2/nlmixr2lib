Zheng_2021_CSL112 <- function() {
  description <- paste(
    "Two-compartment population PK model for total plasma apolipoprotein A-I",
    "(apoA-I) after intravenous CSL112 (apoA-I [human]) in healthy subjects,",
    "subjects with renal impairment, patients with stable atherosclerosis and",
    "patients after acute myocardial infarction (Zheng 2021). Observed apoA-I is",
    "an endogenous baseline (with weekly inter-occasion variability) plus the",
    "CSL112-derived amount in the central compartment. Two direct exposure-response",
    "outputs are driven by the individual apoA-I concentration: ABCA1-dependent",
    "cholesterol efflux capacity (sigmoid Emax) and total cholesterol efflux",
    "capacity (the same sigmoid Emax plus a linear term and an intercept)."
  )
  reference <- paste(
    "Zheng B, Duffy D, Tricoci P, Kastrissios H, Pfister M, Wright SD, Gille A,",
    "Tortorici MA. Pharmacometric analyses to characterize the effect of CSL112",
    "on apolipoprotein A-I and cholesterol efflux capacity in acute myocardial",
    "infarction patients. Br J Clin Pharmacol. 2021;87(6):2558-2571.",
    "doi:10.1111/bcp.14666"
  )
  vignette <- "Zheng_2021_CSL112"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    cec_abca1 = "%efflux/4 h (ABCA1-dependent cholesterol efflux capacity)",
    cec_total = "%efflux/4 h (total cholesterol efflux capacity)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on CL (exponent 1.28), Vc (0.53) and the apoA-I baseline",
        "(-0.12), and on EC50 of the exposure-response model (-0.18), each",
        "normalised to 84 kg. 84 kg is printed in the PK covariate equations",
        "under Table 2 and is the weight of the typical subject in the",
        "Supplementary Methods simulations for both the PK and the",
        "exposure-response models; the paper does not print the EC50",
        "normalisation separately."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Multiplies the apoA-I baseline by 1.08^SEXF and EC50 by 1.09^SEXF.",
        "Table 2 footnote: 'Sex = 1 for female subjects'. Table 3 labels the",
        "EC50 effect only 'Sex on EC50'; the Results text ('post-AMI, high body",
        "weight or male subjects have lower potency parameter, EC50') fixes the",
        "same female = 1 coding."
      ),
      source_name = "Sex"
    ),
    RACE_JAPANESE = list(
      description = "Japanese race, 1 = Japanese, 0 = non-Japanese",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplies the apoA-I baseline by 1.12^RACE_JAPANESE (Table 2 footnote 'Jp = 1 for Japanese subjects'). All Japanese subjects were in study CSL112_1002.",
      source_name = "Jp"
    ),
    DIS_ACS = list(
      description = "1 = patient after an acute myocardial infarction (AMI), 0 = healthy subject, subject with renal impairment only, or patient with stable atherosclerotic disease",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "The paper's AMI flag (Table 2 footnote 'AMI = 1 for post-AMI",
        "subjects'). Every acute-coronary-syndrome subject in the source pool",
        "had an acute myocardial infarction (AEGIS-I and CSL112_2001), so set",
        "DIS_ACS = 1 only for post-AMI patients; the effects were not estimated",
        "in unstable angina. Multiplies CL by 0.92, EC50 by 0.83, the Hill",
        "coefficient by 0.67 and the linear slope of total CEC by 0.90."
      ),
      source_name = "AMI"
    ),
    DOSE_HIGH = list(
      description = "1 = CSL112 dose of 6 g or more, 0 = lower dose",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "The paper's Doseflag (Table 2 footnote 'Doseflag = 1 for total dose",
        ">=6 g'), multiplying Vc by 0.82. Read here as the amount given per",
        "infusion (6 and 6.8 g fixed doses, and weight-based doses of 6 g or",
        "more in study CSLCT-HDL-09-63): the Discussion attributes the lower Vc",
        "to slowed remodelling of CSL112 at high doses, a per-infusion",
        "mechanism, and the Supplementary Methods typical subject is 'dose <",
        "6 g'. The paper does not say whether the 4-dose cumulative amount was",
        "meant instead."
      ),
      source_name = "Doseflag"
    ),
    STUDY_CSL112_1001 = list(
      description = "1 = subject in study CSL112_1001 (healthy subjects and subjects with moderate renal impairment), 0 = any other study",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplies the apoA-I baseline by 1.16^STUDY_CSL112_1001 (Table 2 footnote 'Studyflag = 1 for study_1001'); the Results attribute it to unknown inter-study variation. Set to 0 for simulation of new subjects.",
      source_name = "Studyflag"
    ),
    STUDY_AEGIS1 = list(
      description = "1 = record from the phase 2b AEGIS-I study (NCT02108262), 0 = any other study",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Selects the apoA-I proportional residual error: 7.9% for AEGIS-I, 5.5% for the other six studies (Table 2 'Proportional: AEGIS-I study' / 'Proportional: other studies'). Affects only the residual error.",
      source_name = "study"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability on the apoA-I baseline: 1-4 = study weeks 1-4 after the baseline measurement, 5 = week 5 and later",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplementary Methods: 'An occasion was characterized as each 1-week",
        "period from the time of baseline measurement. The 5th week and the",
        "time after the 5th week was treated as one occasion', five occasions",
        "in total. Decomposed inside model() into indicators that select one of",
        "five IOV etas on log-baseline; occasion 1 carries the estimated",
        "variance and occasions 2-5 are fixed to the same value, the NONMEM",
        "SAME pattern. Any OCC >= 5 is occasion 5. Required in every event",
        "table, also for zeroRe() runs."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    central = list(analyte = "CSL112-derived apolipoprotein A-I", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(
      analyte = "CSL112-derived apolipoprotein A-I",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1536L,
    n_studies = 7L,
    age_range = "18-89 years (study medians 22-73 years)",
    age_median = "57 years",
    weight_range = "49-183 kg",
    weight_median = "84 kg (pooled mean 83 kg)",
    sex_female_pct = 23.8,
    race_ethnicity = c(Caucasian = 94.3, Japanese = 2.2, Other = 3.5),
    disease_state = paste(
      "Pooled phase 1-2b CSL112 programme: healthy subjects (studies",
      "CSLCT-HDL-09-63, CSLCT-HDL-10-68, CSL112_1002), healthy subjects and",
      "subjects with moderate renal impairment (CSL112_1001), patients with",
      "stable atherosclerotic disease (CSLCT-HDL-12-70), patients with acute",
      "myocardial infarction and moderate renal impairment (CSL112_2001) and",
      "patients with acute myocardial infarction (AEGIS-I, 1235 of 1536",
      "subjects)."
    ),
    dose_range = paste(
      "Placebo or CSL112 as a 2-h intravenous infusion: single doses of",
      "1.7-6.8 g or 5-135 mg/kg, or 2-6.8 g once weekly for 4 weeks",
      "(3.4 g twice weekly for 4 weeks in CSLCT-HDL-10-68)."
    ),
    regions = "Multinational (AEGIS-I); Australia, Europe and North America for the phase 1 studies",
    notes = paste(
      "Table 1 of Zheng 2021. PK dataset: 10108 apoA-I concentrations from",
      "1536 subjects, 488 on placebo. Exposure-response dataset: 6522 total",
      "and 6409 ABCA1-dependent CEC measurements from 1395 subjects in",
      "studies CSL112_1001, CSL112_1002, CSL112_2001 and AEGIS-I (doses up",
      "to 6 g). Race percentages and the female percentage are computed from",
      "the per-study counts of Table 1."
    )
  )

  ini({
    # apoA-I population PK (Table 2; typical subject 84 kg, non-AMI,
    # dose < 6 g, male, non-Japanese, not study CSL112_1001)
    lcl <- log(0.11); label("Clearance of apoA-I (L/h)") # Table 2 'CL (L h-1)' = 0.11 (RSE 5.2%)
    lvc <- log(4.84); label("Central volume of distribution (L)") # covariate equation under Table 2 'Vc = 4.84 * ...'; Table 2 prints 4.48 (bootstrap median 4.86, 95% CI 4.65-5.09)
    lq <- log(0.25); label("Intercompartmental clearance (L/h)") # Table 2 'Q (L h-1)' = 0.25 (RSE 7.9%)
    lvp <- log(2.47); label("Peripheral volume of distribution (L)") # Table 2 'Vp (L)' = 2.47 (RSE 6.6%)
    lrbase <- log(1219); label("Endogenous (baseline) apoA-I plasma concentration (mg/L)") # Table 2 'BL (mg L-1)' = 1219 (RSE 0.01%)

    cov_wt_cl <- 1.28; label("Power exponent of body weight (WT/84) on CL (unitless)") # Table 2 'WT on CL' = 1.28 (RSE 12.9%)
    cov_dis_acs_cl <- 0.92; label("Multiplicative factor on CL for post-AMI patients (unitless)") # Table 2 'AMI on CL' = 0.92 (RSE 10.8%)
    cov_wt_vc <- 0.53; label("Power exponent of body weight (WT/84) on Vc (unitless)") # Table 2 'WT on Vc' = 0.53 (RSE 12.2%)
    cov_dose_high_vc <- 0.82; label("Multiplicative factor on Vc for a CSL112 dose of 6 g or more (unitless)") # Table 2 'Total dose >= 6 g on Vc' = 0.82 (RSE 2.5%)
    cov_wt_rbase <- -0.12; label("Power exponent of body weight (WT/84) on the apoA-I baseline (unitless)") # Table 2 'WT on BL' = -0.12 (RSE 19.6%)
    cov_sexf_rbase <- 1.08; label("Multiplicative factor on the apoA-I baseline for females (unitless)") # Table 2 'Female on BL' = 1.08 (RSE 1.2%)
    cov_race_japanese_rbase <- 1.12; label("Multiplicative factor on the apoA-I baseline for Japanese subjects (unitless)") # Table 2 'Japanese on BL' = 1.12 (RSE 2.3%)
    cov_study_csl112_1001_rbase <- 1.16; label("Multiplicative factor on the apoA-I baseline for study CSL112_1001 (unitless)") # Table 2 'Study 1001 on BL' = 1.16 (RSE 2.3%)

    # Exponential IIV, omega^2 = log(CV^2 + 1). Table 2: no IIV on Q or Vp
    # and no correlations among the PK etas.
    etalcl ~ 0.3155 # Table 2 'IIV on CL (%)' = 60.9; log(1 + 0.609^2)
    etalvc ~ 0.07655 # Table 2 'IIV on Vc (%)' = 28.2; log(1 + 0.282^2)
    etalrbase ~ 0.02109 # Table 2 'IIV on BL (%)' = 14.6; log(1 + 0.146^2)
    # IOV on log-baseline over five weekly occasions, one shared variance
    etaiov_lrbase_1 ~ 0.01269 # Table 2 'IOV on BL (%)' = 11.3; log(1 + 0.113^2)
    etaiov_lrbase_2 ~ fixed(0.01269) # same variance as occasion 1
    etaiov_lrbase_3 ~ fixed(0.01269) # same variance as occasion 1
    etaiov_lrbase_4 ~ fixed(0.01269) # same variance as occasion 1
    etaiov_lrbase_5 ~ fixed(0.01269) # same variance as occasion 1

    propSd_aegis1 <- 0.079; label("Proportional residual error of apoA-I, AEGIS-I study (fraction)") # Table 2 'Proportional: AEGIS-I study' = 7.9% (RSE 4.5%)
    propSd_other <- 0.055; label("Proportional residual error of apoA-I, other six studies (fraction)") # Table 2 'Proportional: other studies' = 5.5% (RSE 3.9%)

    # Exposure-response (Table 3; equations 1 and 2)
    lemax <- log(11.25); label("Maximum ABCA1-dependent cholesterol efflux capacity, as % efflux per 4 h (%)") # Table 3 'E max (%efflux/4 h)' = 11.25 (RSE 6.3%)
    lec50 <- log(2023); label("apoA-I concentration at half-maximal ABCA1-dependent CEC (mg/L)") # Table 3 'EC50 (mg L-1)' = 2023 (RSE 1.1%)
    hill <- 6.2; label("Hill coefficient of the sigmoid Emax function (unitless)") # Table 3 'Gamma' = 6.2 (RSE 7.9%)
    lslope_drug <- log(0.0049); label("Linear slope of total CEC on apoA-I concentration, as % efflux per 4 h per mg/L (%/(mg/L))") # Table 3 'Slope (%efflux/4 h/(mg L-1))' = 0.0049 (RSE 2.6%)
    le0 <- log(0.52); label("Intercept of total CEC, as % efflux per 4 h (%)") # Table 3 'Intercept (%efflux/4 h)' = 0.52 (RSE 18.8%)
    boxcox_emax <- -1.61; label("Box-Cox shape parameter of the Emax IIV (unitless)") # Table 3 'Box-cox parameter for IIV of E max' = -1.61 (RSE 27.5%)
    boxcox_hill <- -2.02; label("Box-Cox shape parameter of the Hill-coefficient IIV (unitless)") # Table 3 'Box-cox parameter for IIV of Gamma' = -2.02 (RSE 17.8%)

    cov_dis_acs_ec50 <- 0.83; label("Multiplicative factor on EC50 for post-AMI patients (unitless)") # Table 3 'AMI on EC50' = 0.83
    cov_wt_ec50 <- -0.18; label("Power exponent of body weight (WT/84) on EC50 (unitless)") # Table 3 'WT on EC50' = -0.18
    cov_sexf_ec50 <- 1.09; label("Multiplicative factor on EC50 for females (unitless)") # Table 3 'Sex on EC50' = 1.09
    cov_dis_acs_hill <- 0.67; label("Multiplicative factor on the Hill coefficient for post-AMI patients (unitless)") # Table 3 'AMI on Gamma' = 0.67
    cov_dis_acs_slope_drug <- 0.90; label("Multiplicative factor on the total-CEC slope for post-AMI patients (unitless)") # Table 3 'AMI on slope' = 0.90

    # Supplementary Methods: log-normal IIV on EC50 and slope, Box-Cox on
    # Emax and Gamma; no IIV on the intercept. omega^2 = log(CV^2 + 1).
    etalemax ~ 0.04852 # Table 3 'IIV on E max (%)' = 22.3; log(1 + 0.223^2)
    etalec50 ~ 0.02344 # Table 3 'IIV on EC50 (%)' = 15.4; log(1 + 0.154^2)
    etahill ~ 0.1129 # Table 3 'IIV on Gamma (%)' = 34.6; log(1 + 0.346^2)
    etalslope_drug ~ 0.01941 # Table 3 'IIV on slope (%)' = 14.0; log(1 + 0.140^2)

    addSd_cec_abca1 <- 0.63; label("Additive residual error of ABCA1-dependent CEC, as % efflux per 4 h (%)") # Table 3 'Additive (%efflux/4 h): ABCA1-dependent efflux' = 0.63
    propSd_cec_abca1 <- 0.331; label("Proportional residual error of ABCA1-dependent CEC (fraction)") # Table 3 'Proportional (%): ABCA1-dependent efflux' = 33.1
    propSd_cec_total <- 0.167; label("Proportional residual error of total CEC (fraction)") # Table 3 'Proportional (%): total efflux' = 16.7
  })

  model({
    # Weekly occasions for the IOV on the endogenous baseline
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC >= 5)
    iov_rbase <- oc1 * etaiov_lrbase_1 + oc2 * etaiov_lrbase_2 +
      oc3 * etaiov_lrbase_3 + oc4 * etaiov_lrbase_4 + oc5 * etaiov_lrbase_5

    # Individual PK parameters (covariate equations under Table 2)
    cl <- exp(lcl + etalcl) * (WT / 84)^cov_wt_cl * cov_dis_acs_cl^DIS_ACS
    vc <- exp(lvc + etalvc) * (WT / 84)^cov_wt_vc * cov_dose_high_vc^DOSE_HIGH
    q <- exp(lq)
    vp <- exp(lvp)
    rbase <- exp(lrbase + etalrbase + iov_rbase) * (WT / 84)^cov_wt_rbase *
      cov_study_csl112_1001_rbase^STUDY_CSL112_1001 *
      cov_race_japanese_rbase^RACE_JAPANESE * cov_sexf_rbase^SEXF

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # CSL112-derived apoA-I; the endogenous apoA-I is the constant baseline
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total (endogenous + exogenous) apoA-I, the PK model IPRED
    Cc <- rbase + central / vc

    # Exposure-response parameters. Box-Cox eta transform (Supplementary
    # Methods equation 5): ((exp(eta))^lambda - 1) / lambda, added on the
    # log scale of the parameter.
    etabc_emax <- (exp(boxcox_emax * etalemax) - 1) / boxcox_emax
    etabc_hill <- (exp(boxcox_hill * etahill) - 1) / boxcox_hill
    emax <- exp(lemax + etabc_emax)
    ec50 <- exp(lec50 + etalec50) * (WT / 84)^cov_wt_ec50 *
      cov_dis_acs_ec50^DIS_ACS * cov_sexf_ec50^SEXF
    hill_i <- hill * exp(etabc_hill) * cov_dis_acs_hill^DIS_ACS
    slope_drug <- exp(lslope_drug + etalslope_drug) * cov_dis_acs_slope_drug^DIS_ACS
    e0 <- exp(le0)

    # Equation 1, written as emax / (1 + (ec50 / Cc)^hill), which equals
    # emax * Cc^hill / (ec50^hill + Cc^hill) for Cc > 0
    cec_abca1 <- emax / (1 + (ec50 / Cc)^hill_i)
    # Equation 2: the ABCA1-dependent part plus the ABCA1-independent linear part
    cec_total <- cec_abca1 + slope_drug * Cc + e0

    propSd_pk <- propSd_other + (propSd_aegis1 - propSd_other) * STUDY_AEGIS1
    Cc ~ prop(propSd_pk)
    cec_abca1 ~ add(addSd_cec_abca1) + prop(propSd_cec_abca1)
    cec_total ~ prop(propSd_cec_total)
  })
}
