Schmith_2019_buprenorphine_QT <- function() {
  description <- paste(
    "Population concentration-QT model for buprenorphine in adults with",
    "opioid use disorder receiving the monthly subcutaneous buprenorphine",
    "depot BUP-XR (RBP-6000, SUBLOCADE), pooled from five studies (Schmith",
    "2019). The uncorrected QT interval (ms) is the QTc in the absence of",
    "buprenorphine (QTcAbs) plus a linear buprenorphine-concentration term,",
    "scaled by (RR / 1000)^alpha; alpha is the Fridericia exponent 0.333",
    "plus a linear effect of the Clinical Opioid Withdrawal Scale score.",
    "QTcAbs is 400 ms multiplied by fractional effects of female sex,",
    "central ECG reading, Holter ECG extraction and concomitant hydroxyzine,",
    "methadone, codeine, oxycodone, phencyclidine, barbiturates and cocaine,",
    "plus an uncentred linear age effect. Additive IIV on QTcAbs and on the",
    "concentration slope; additive residual error. PD-only: the",
    "buprenorphine plasma concentration CP_BPN_NGML and the RR interval are",
    "time-varying covariates.",
    sep = " "
  )

  reference <- paste(
    "Schmith VD, Curd L, Lohmer LRL, Laffont CM, Andorn A, Young MA.",
    "Evaluation of the Effects of a Monthly Buprenorphine Depot Subcutaneous",
    "Injection on QT Interval During Treatment for Opioid Use Disorder.",
    "Clin Pharmacol Ther. 2019;106(3):576-584. doi:10.1002/cpt.1406.",
    "PMC6766787.",
    sep = " "
  )

  vignette <- "Schmith_2019_buprenorphine_QT"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by the buprenorphine plasma-concentration covariate CP_BPN_NGML)",
    concentration = "(observation qt is the uncorrected QT interval in ms; driving covariates CP_BPN_NGML in ng/mL and RR in ms)"
  )

  covariateData <- list(
    CP_BPN_NGML = list(
      description = "Buprenorphine plasma concentration time-matched to each ECG record, supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Schmith 2019 Equation 3 (Cbup). Paired concentration-ECG records only (Methods 'Concentration-QT dataset');",
        "concentrations below the limit of quantification, screening records with a negative drug screen, and placebo",
        "records from day 14 onward were set to 0. The effect is direct (no hysteresis; Results 'Exploratory analysis').",
        "Jones_2021_buprenorphine.R is a BUP-XR population PK model that can supply a simulated concentration trajectory."
      ),
      source_name = "Cbup"
    ),
    RR = list(
      description = "Time-matched ECG RR interval of the record.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as (RR / 1000)^alpha (Equations 1 and 3), so QTcAbs is the QTc at RR = 1000 ms (60 beats/min)."
      ),
      source_name = "RR"
    ),
    SCORE_COWS = list(
      description = "Clinical Opioid Withdrawal Scale total score at the ECG record (0-48 points; higher = more severe withdrawal).",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Linear additive effect on the QT-RR exponent alpha, uncentred:",
        "alpha = 0.333 + 0.00151 * COWS, giving 0.341 at COWS 5 (mild) and 0.363 at COWS 20 (moderate) (Results 'Model development').",
        "Average study-level COWS before BUP-XR was 2-7 (Results 'Demographics and patient covariates')."
      ),
      source_name = "COWS"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Equation 2: QTcAbs = THETA(1) * (1 + SLPsex * SEX) with SEX = 0 for men and 1 for women; the paper's coding equals SEXF.",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age of the subject.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Uncentred linear additive effect on QTcAbs (0.324 ms/year, Table 2): +16.8 ms at 70 versus 18 years (Results).",
        "Removing age raised QTcAbs in men from 400 to 411 ms (Table S2), i.e. 400 + 0.324 * 36 (median age), which shows the age term is not centred."
      ),
      source_name = "Age"
    ),
    READ_SITE = list(
      description = "ECG reading source: 1 = read at the clinical site (non-central), 0 = read centrally.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (central read)",
      notes = paste(
        "Schmith 2019 codes the opposite orientation (central = 1); the model applies Table 2's",
        "'Central vs. noncentral reading' fraction -0.021 to (1 - READ_SITE), so QTcAbs = 400 ms is the non-central",
        "(site) reference. Only the ECGs of phase III study RB-US-13-0001 were centrally read (Methods)."
      ),
      source_name = "central vs. noncentral reading"
    ),
    ECG_HOLTER = list(
      description = "ECG acquisition modality: 1 = 12-lead ECG extracted from a continuous Holter recording, 0 = standard (computerized, non-Holter) 12-lead ECG.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard non-Holter 12-lead ECG)",
      notes = paste(
        "Table 2 'Holter vs. computerized on QTcAbs' = -0.00423 (-1.7 ms). Holter extractions were taken in",
        "triplicate on dosing days of study RB-US-13-0001 (about 40% of that study's ECGs; Table 1, Results)."
      ),
      source_name = "Holter vs. computerized (Table 2); Holter vs non-Holter (Table S2)"
    ),
    CONMED_HYDROXYZINE = list(
      description = "Concomitant hydroxyzine at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no hydroxyzine)",
      notes = "Time-varying; from concomitant-medication records, urine drug screens and self report (Methods). Used by 20.9% of subjects (Table S1).",
      source_name = "Hydroxyzine"
    ),
    CONMED_METHADONE = list(
      description = "Concomitant methadone at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no methadone)",
      notes = "Time-varying; pooled across methadone doses 20-100 mg (Discussion). Used by 13.7% of subjects (Table S1).",
      source_name = "Methadone"
    ),
    CONMED_CODEINE = list(
      description = "Concomitant codeine at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no codeine)",
      notes = "Time-varying; from concomitant-medication records, urine drug screens and self report. Used by 46.5% of subjects (Table S1).",
      source_name = "Codeine"
    ),
    CONMED_OXYCODONE = list(
      description = "Concomitant oxycodone at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no oxycodone)",
      notes = "Time-varying; from concomitant-medication records, urine drug screens and self report. Used by 24.4% of subjects (Table S1).",
      source_name = "Oxycodone"
    ),
    CONMED_PHENCYCLIDINE = list(
      description = "Phencyclidine use at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no phencyclidine)",
      notes = "Time-varying illicit-drug indicator from urine drug screens and self report. Used by 3.95% of subjects (Table S1).",
      source_name = "Phencyclidine"
    ),
    CONMED_BARBITURATE = list(
      description = "Barbiturate use at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no barbiturate)",
      notes = "Time-varying class indicator from concomitant-medication records, urine drug screens and self report. Used by 2.51% of subjects (Table S1).",
      source_name = "Barbiturates"
    ),
    CONMED_COCAINE = list(
      description = "Cocaine use at the ECG record (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cocaine)",
      notes = "Time-varying illicit-drug indicator from urine drug screens and self report. Used by 40.8% of subjects (Table S1).",
      source_name = "Cocaine"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1114L,
    n_studies = 5L,
    n_observations = 11925L,
    age_range = "19-65 years (median 36)",
    sex_female_pct = 30,
    race_ethnicity = NA_character_,
    disease_state = "Adults with opioid use disorder (opioid-dependent or treatment-seeking), most after a sublingual buprenorphine induction/run-in.",
    dose_range = paste(
      "BUP-XR subcutaneous injection 20-300 mg: single doses of 20, 50, 100, 200 or 300 mg (phase I),",
      "repeated 50-300 mg every 28 days (RB-US-12-0005), and the phase III regimens 300 mg x 6 or",
      "300 mg x 2 then 100 mg x 4 every 28 days, or volume-matched placebo (RB-US-13-0001)."
    ),
    regions = "USA",
    notes = paste(
      "Four phase I studies (RB-US-10-0011, RB-US-11-0020, RB-US-12-0005, RB-US-13-0006) and the phase III study",
      "RB-US-13-0001 (Table 1). 11,925 paired concentration-QT records; a reduced drug-free dataset of 2,210 records",
      "from 1,099 subjects was used to select covariates on alpha. 70% men (Results). 98 subjects were excluded",
      "for medications with an uncharacterized QT/HR effect or protocol noncompliance (Methods). Comedication use",
      "by study in Table S1."
    )
  )

  ini({
    e0 <- 400
    label("QTc in the absence of buprenorphine (QTcAbs) for a male, non-central, non-Holter record without comedication, before the age term (ms)")
    # Table 2 'QTcAbs (ms)' = 400 (RSE 0.2%; bootstrap median 400, 95% CI 396-403)

    lqt_rr_exponent <- fixed(log(0.333))
    label("Log QT-RR correction exponent alpha at COWS = 0 (unitless)")
    # Table 2 'Alpha' = 0.333 (Fixed; Fridericia) and Methods Equation 1

    cov_score_cows_qt_rr_exponent <- 0.00151
    label("Additive change in alpha per COWS score point (unitless)")
    # Table 2 'COWS on alpha (slope)' = 0.00151 (RSE 52.1%)

    cov_sexf_e0 <- 0.0189
    label("Fractional change in QTcAbs for females (unitless)")
    # Table 2 'Sex on QTcAbs' = 0.0189 (RSE 13.7%); +7.6 ms (Results)

    cov_age_e0 <- 0.324
    label("Additive change in QTcAbs per year of age, uncentred (ms/year)")
    # Table 2 'Age on QTcAbs (ms/year)' = 0.324 (RSE 7.0%)

    cov_read_central_e0 <- -0.021
    label("Fractional change in QTcAbs for a centrally read ECG (unitless)")
    # Table 2 'Central vs. noncentral reading on QTcAbs' = -0.021 (RSE 11.5%); -8.4 ms (Results)

    cov_ecg_holter_e0 <- -0.00423
    label("Fractional change in QTcAbs for a Holter-extracted ECG (unitless)")
    # Table 2 'Holter vs. computerized on QTcAbs' = -0.00423 (RSE 24.6%); -1.7 ms (Results)

    cov_conmed_hydroxyzine_e0 <- 0.00423
    label("Fractional change in QTcAbs with hydroxyzine (unitless)")
    # Table 2 'Hydroxyzine on QTcAbs' = 0.00423 (RSE 35.7%); +1.7 ms (Results)

    cov_conmed_methadone_e0 <- 0.0153
    label("Fractional change in QTcAbs with methadone (unitless)")
    # Table 2 'Methadone on QTcAbs' = 0.0153 (RSE 18.4%); +6.1 ms (Results)

    cov_conmed_codeine_e0 <- 0.00327
    label("Fractional change in QTcAbs with codeine (unitless)")
    # Table 2 'Codeine on QTcAbs' = 0.00327 (RSE 35.2%); +1.3 ms (Results)

    cov_conmed_oxycodone_e0 <- -0.00378
    label("Fractional change in QTcAbs with oxycodone (unitless)")
    # Table 2 'Oxycodone on QTcAbs' = -0.00378 (RSE 43.4%); -1.5 ms (Results)

    cov_conmed_phencyclidine_e0 <- 0.00861
    label("Fractional change in QTcAbs with phencyclidine (unitless)")
    # Table 2 'Phencyclidine on QTcAbs' = 0.00861 (RSE 44.1%); +3.4 ms (Results)

    cov_conmed_barbiturate_e0 <- 0.0124
    label("Fractional change in QTcAbs with barbiturates (unitless)")
    # Table 2 'Barbiturates on QTcAbs' = 0.0124 (RSE 38.9%); +5 ms (Results)

    cov_conmed_cocaine_e0 <- 0.00428
    label("Fractional change in QTcAbs with cocaine (unitless)")
    # Table 2 'Cocaine on QTcAbs' = 0.00428 (RSE 28.0%); +1.7 ms (Results)

    slope <- -0.0507
    label("Linear slope of QTc on buprenorphine plasma concentration (ms/(ng/mL))")
    # Table 2 'Concentration-related slope (ms/ng/mL)' = -0.0507 (RSE 168.8%; bootstrap 95% CI -0.225 to 0.110)

    etae0 ~ 204.49
    # Table 2 'IIV on QTcAbs (ms)' = 14.3 (SD, '+/- msec' in Table S2); variance = 14.3^2

    etaslope ~ 0.588289
    # Table 2 'IIV on concentration-related slope (ms/ng/mL)' = 0.767 (SD, Table S2); variance = 0.767^2

    addSd <- 10.6
    label("Additive residual error SD on qt (ms)")
    # Table 2 'RE (ms)' = 10.6 (RSE 3.3%)
  })

  model({
    # Equation 2 extended to every retained covariate: each fractional effect
    # multiplies THETA(1); age adds 0.324 ms per year outside the product.
    e0_cov <- e0 *
      (1 + cov_sexf_e0 * SEXF) *
      (1 + cov_read_central_e0 * (1 - READ_SITE)) *
      (1 + cov_ecg_holter_e0 * ECG_HOLTER) *
      (1 + cov_conmed_hydroxyzine_e0 * CONMED_HYDROXYZINE) *
      (1 + cov_conmed_methadone_e0 * CONMED_METHADONE) *
      (1 + cov_conmed_codeine_e0 * CONMED_CODEINE) *
      (1 + cov_conmed_oxycodone_e0 * CONMED_OXYCODONE) *
      (1 + cov_conmed_phencyclidine_e0 * CONMED_PHENCYCLIDINE) *
      (1 + cov_conmed_barbiturate_e0 * CONMED_BARBITURATE) *
      (1 + cov_conmed_cocaine_e0 * CONMED_COCAINE)
    qtc_abs <- e0_cov + cov_age_e0 * AGE + etae0

    slope_i <- slope + etaslope
    # alpha is additive in COWS on the linear scale (0.341 at COWS 5, 0.363 at 20).
    alpha <- exp(lqt_rr_exponent) + cov_score_cows_qt_rr_exponent * SCORE_COWS

    # Equation 3: QT = [QTcAbs + Cbup * SLPbup] * (RR / 1000)^alpha
    qtc <- qtc_abs + slope_i * CP_BPN_NGML
    qt <- qtc * (RR / 1000)^alpha
    qt ~ add(addSd)
  })
}
