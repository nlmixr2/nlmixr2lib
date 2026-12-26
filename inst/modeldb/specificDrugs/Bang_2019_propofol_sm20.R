Bang_2019_propofol_sm20 <- function() {
  description <- paste(
    "Pharmacodynamic sigmoid Emax (logistic) model for the probability of a",
    ">= 20% decline in peak systolic lateral mitral annular velocity (Sm,",
    "transesophageal tissue Doppler) from its value at the first propofol",
    "effect-site concentration step, versus propofol effect-site",
    "concentration (Ce, ug/mL), in 33 adults undergoing elective mitral",
    "valve surgery under propofol-remifentanil target-controlled infusion",
    "(Bang 2019). Prob = Ce^gamma / (Ce50^gamma + Ce^gamma) with",
    "log-normal inter-individual variability on Ce50 and gamma. Propofol",
    "PK is not fit; the effect-site concentration is supplied as the",
    "time-varying covariate CEFFECT (Schnider TCI controller in the source",
    "study). The source likelihood is Bernoulli; a placeholder additive",
    "residual error lets nlmixr2 accept the probability output.",
    sep = " "
  )
  reference <- paste(
    "Bang JY, Kim S, Choi BM, Kim TY. (2019). Pharmacodynamic Analysis of the Influence of Propofol",
    "on Left Ventricular Long-Axis Systolic Performance in Cardiac Surgical",
    "Patients. Journal of Korean Medical Science 34(16):e132.",
    "doi:10.3346/jkms.2019.34.e132.",
    sep = " "
  )
  vignette <- "Bang_2019_propofol"
  units <- list(
    time = "min",
    dosing = "(not applicable; effect-site propofol concentration is supplied as the time-varying covariate CEFFECT)",
    concentration = "prob_sm_decr20 (probability of a >= 20% decline in Sm from its Ce1 value, 0-1)"
  )

  covariateData <- list(
    CEFFECT = list(
      description = "Time-varying propofol effect-site concentration (ug/mL), the PD driver of the sigmoid Emax probability of a >= 20% Sm decline",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "In the source study CEFFECT is the propofol Ce displayed by the",
        "Schnider-model TCI pump (Orchestra, Fresenius Kabi). Each patient",
        "contributed three Ce levels: Ce1 titrated to BIS 40-60 under a",
        "fixed remifentanil concentration of 20 ng/mL, then Ce2 = 2 x Ce1",
        "and Ce3 = 3 x Ce1 at 10-minute intervals. Cohort means +/- SD were",
        "0.8 +/- 0.1, 1.6 +/- 0.2 and 2.4 +/- 0.3 ug/mL (Bang 2019",
        "Table 2). The response is defined relative to Sm at Ce1, so the",
        "model is only meaningful for Ce at or above the subject's Ce1."
      ),
      source_name = "Ce"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_range = "mean +/- SD 50.3 +/- 13.2 years (Bang 2019 Table 1)",
    weight_range = "mean +/- SD 65.6 +/- 9.6 kg (Bang 2019 Table 1)",
    sex_female_pct = 100 * 7 / 33,
    race_ethnicity = "Korean (single-centre study in Seoul; race not tabulated)",
    disease_state = paste(
      "Adults undergoing elective mitral valve surgery for mitral",
      "regurgitation (21, 63.6%) or mitral and tricuspid regurgitation",
      "(12, 36.4%); preoperative LVEF 61.7 +/- 8.9%. Exclusion criteria",
      "included atrial fibrillation, pacemaker, ischemic heart disease,",
      "regional wall motion abnormality and LVEF < 50% (Bang 2019",
      "Methods, Table 1)."
    ),
    dose_range = paste(
      "Propofol effect-site TCI (Schnider model) with remifentanil plasma",
      "TCI (Minto model) at 20 ng/mL. After sternotomy, Ce1 maintained BIS",
      "40-60; Ce was then doubled (Ce2) and tripled (Ce3) at 10-minute",
      "intervals. Mean Ce1 / Ce2 / Ce3 = 0.8 / 1.6 / 2.4 ug/mL (Bang 2019",
      "Table 2)."
    ),
    regions = "Korea (Asan Medical Center, Seoul)",
    notes = paste(
      "Prospective study (ClinicalTrials.gov NCT01826149). 38 patients",
      "recruited, 5 excluded, 33 analysed. Sm (cm/s) mean (95% CI) was",
      "9.7 (9.3-10.2), 8.2 (7.5-9.1) and 7.5 (7.1-8.0) at Ce1, Ce2 and",
      "Ce3 (Bang 2019 Table 2). Logistic regression fitted in NONMEM 7.3",
      "with LIKELIHOOD LAPLACE METHOD=conditional, diagonal log-normal",
      "IIV. Sibling model Bang_2019_propofol_sm10 describes the >= 10%",
      "decline endpoint, fitted separately to the same data."
    )
  )

  ini({
    lec50 <- log(2.14)
    label("Propofol effect-site concentration with a 50% probability of a >= 20% Sm decline (ug/mL)")
    # Fig. 3B caption and panel label: Ce50-20% = 2.14 ug/mL (RSE 12.5%); Results rounds to 2.1.

    lhill <- log(4.3)
    label("Steepness (Hill coefficient) gamma of the Ce-response relation for a >= 20% Sm decline (unitless)")
    # Results and Fig. 3B caption: gamma = 4.3 (Results RSE 46.8%; caption prints 36.8%).

    # Log-normal IIV (Methods); omega^2 = log(1 + CV^2).
    etalec50 ~ 0.1675 # Fig. 3B caption: IIV of Ce50-20% = 42.7% CV; log(1 + 0.427^2) = 0.1675
    # Results: IIV of gamma = 36.1% CV; log(1 + 0.361^2) = 0.1225. The Fig. 3B caption prints 12.5%, the Ce50 RSE repeated; see vignette Assumptions and deviations.
    etalhill ~ 0.1225

    addSd_prob_sm_decr20 <- fixed(0.001)
    label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli; no source residual (fraction)")
    # not from source; see vignette Assumptions and deviations
  })

  model({
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill + etalhill)

    # Methods equation: Prob = Ce^gamma / (Ce50^gamma + Ce^gamma).
    prob_sm_decr20 <- CEFFECT^hill / (ec50^hill + CEFFECT^hill)
    prob_sm_decr20 ~ add(addSd_prob_sm_decr20)
  })
}
