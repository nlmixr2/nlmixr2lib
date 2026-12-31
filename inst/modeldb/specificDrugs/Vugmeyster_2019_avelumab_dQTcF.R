Vugmeyster_2019_avelumab_dQTcF <- function() {
  description <- paste(
    "Concentration-DeltaQTcF linear mixed-effects PD model for avelumab",
    "(anti-PD-L1 human IgG1 monoclonal antibody) in 670 adults with",
    "advanced solid tumors (including metastatic Merkel cell carcinoma and",
    "gastric cancer) pooled from three phase 1/2 avelumab monotherapy",
    "studies, 1-20 mg/kg IV every 2 weeks. The endpoint is the change from",
    "baseline in the Fridericia-corrected QT interval QTcF = QT / RR^(1/3)",
    "(DeltaQTcF, ms), the secondary endpoint of the paper. Final",
    "model (Model 3 of the paper): DeltaQTcF = e0 + slope *",
    "CP_AVELUMAB_UGML + cov_conmed_diphenhydramine_e0 *",
    "CONMED_DIPHENHYDRAMINE, with a random intercept and a random slope per",
    "patient. The slope (0.005 ms per ug/mL) is not significantly different",
    "from zero (P = 0.123); diphenhydramine premedication adds 3.610 ms.",
    "The intercept e0 is not printed and is back-solved from the paper's",
    "Table 4 model predictions. PD-only model: avelumab serum concentration",
    "is supplied as a time-varying covariate. Companion file",
    "Vugmeyster_2019_avelumab_dQTcP.R (project-specific correction, the",
    "primary endpoint).",
    sep = " "
  )

  reference <- paste(
    "Vugmeyster Y, Guzel G, Hennessy M, Loos AH, Dai H. (2019).",
    "Evaluation of the potential for QTc prolongation with avelumab.",
    "Cancer Chemother Pharmacol 84(5):1017-1026.",
    "doi:10.1007/s00280-019-03925-z.",
    sep = " "
  )

  vignette <- "Vugmeyster_2019_avelumab"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external avelumab serum-concentration covariate)",
    concentration = "(observation QTcF is DeltaQTcF, the change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_AVELUMAB_UGML is in ug/mL)"
  )

  covariateData <- list(
    CP_AVELUMAB_UGML = list(
      description = "Instantaneous avelumab serum concentration at the time of each ECG, supplied as a time-varying covariate from observed serum samples or an external PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaQTcF through the linear term slope * CP_AVELUMAB_UGML.",
        "Vugmeyster 2019 paired each ECG with an avelumab serum concentration",
        "measured within 2 h of it, before the infusion (trough) and within",
        "0-2 h after the end of the infusion (2119 pairs from 670 patients).",
        "Largest geometric-mean end-of-infusion Cmax across visits in",
        "JAVELIN Solid Tumor (Table 4): 307 ug/mL at 10 mg/kg and 505 ug/mL",
        "at 20 mg/kg. A mechanistic trajectory can be generated with",
        "Wilkins_2019_avelumab.R."
      ),
      source_name = "C (serum concentration of avelumab)"
    ),
    CONMED_DIPHENHYDRAMINE = list(
      description = "Diphenhydramine premedication indicator, 1 = diphenhydramine given before the avelumab infusion the ECG belongs to, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no diphenhydramine premedication",
      notes = paste(
        "Vugmeyster 2019 Methods: premedication with an antihistamine such",
        "as diphenhydramine (25-50 mg) 30-60 min before each avelumab",
        "infusion; about 66-80% of patients on 10 mg/kg received",
        "diphenhydramine. The model term beta2 * PM_ijk is indexed by",
        "patient, study day and nominal time, so the indicator is applied",
        "per ECG record; the paper does not state whether pre-infusion ECGs",
        "taken after the premedication were coded 1."
      ),
      source_name = "PM (premedication)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 670L,
    n_studies = 3L,
    age_range = "adults (not reported for the exposure-QTc subset)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; JAVELIN Solid Tumor JPN enrolled Japanese patients",
    disease_state = paste(
      "Metastatic or locally advanced solid tumors (JAVELIN Solid Tumor),",
      "Japanese patients with solid tumors / gastric or gastroesophageal",
      "junction cancer (JAVELIN Solid Tumor JPN), and chemotherapy-pretreated",
      "metastatic Merkel cell carcinoma (JAVELIN Merkel 200). Patients with",
      "clinically significant cardiovascular disease were excluded."
    ),
    dose_range = "Avelumab 1, 3, 10 or 20 mg/kg IV every 2 weeks (most patients 10 mg/kg)",
    regions = "Multinational (JAVELIN Solid Tumor, JAVELIN Merkel 200) and Japan (JAVELIN Solid Tumor JPN)",
    notes = paste(
      "Exposure-QTc dataset: 2119 time-matched pairs of locally read",
      "singlet 12-lead ECGs and serum concentrations from 670 patients with",
      "a baseline ECG (NCT01772004, NCT01943461, NCT02155647). The wider ECG",
      "summary analysis covered 22,000 ECGs from 1818 patients (1769 at",
      "10 mg/kg, 27 at 20 mg/kg, 18 at 3 mg/kg, 4 at 1 mg/kg). QTcP was the",
      "primary endpoint because it was uncorrelated with RR at baseline",
      "(r = -0.0049), unlike QTcF (r = 0.1941)."
    )
  )

  ini({
    # Vugmeyster 2019 Table 3, row 'DeltaQTcF, Model 3, Serum concentration
    # slope': 0.005 +/- 0.003 ms/(ug/mL), P = 0.123, 90% CI 0.000 to 0.010.
    slope <- 0.005
    label("Linear concentration-DeltaQTcF slope (ms/(ug/mL))")

    # Not printed. Back-solved from Table 4 rows 'DeltaQTcF 10 mg/kg' (3.650 ms
    # at 307 ug/mL) and 'DeltaQTcF 20 mg/kg' (4.650 ms at 505 ug/mL), both for
    # diphenhydramine-premedicated patients: e0 = prediction - 3.610 - 0.005 * C
    # gives -1.495 and -1.485; -1.490 is the centre, reproducing both rows
    # within 0.005 ms. The two rows are matched exactly by the unrounded slope
    # 0.005051 (which rounds to the printed 0.005) with e0 = -1.511.
    e0 <- -1.490
    label("Typical DeltaQTcF intercept without premedication at zero concentration (ms)")

    # Table 3, row 'DeltaQTcF, Model 3, Premedication intercept': 3.610 +/-
    # 0.968 ms, P < 0.001, 90% CI 2.017 to 5.204.
    cov_conmed_diphenhydramine_e0 <- 3.610
    label("Additive diphenhydramine-premedication effect on DeltaQTcF (ms)")

    # Methods equation: random intercept alpha_0i and random slope alpha_1i per
    # patient; their variances are not reported, so both are fixed to zero
    # (typical-value model).
    etae0 ~ fixed(0)
    etaslope ~ fixed(0)

    # Residual error epsilon_ijk is in the model equation but not reported.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaQTcF; not reported in source (ms)")
  })

  model({
    # Vugmeyster 2019 Methods 'PK assessment and exposure-QTc analysis':
    # Y_ijk = beta0 + beta1 * C_ijk + beta2 * PM_ijk + alpha0_i + alpha1_i *
    # C_ijk + eps_ijk, with Y = DeltaQTcF (Model 3, the final model by AIC
    # and BIC). Purely algebraic in the concentration column; no ODE states.
    e0i <- e0 + etae0
    slopei <- slope + etaslope
    QTcF <- e0i + slopei * CP_AVELUMAB_UGML +
      cov_conmed_diphenhydramine_e0 * CONMED_DIPHENHYDRAMINE
    QTcF ~ add(addSd)
  })
}
