McCallum_2022_tb_bacillaryelimination <- function() {
  description <- "Linear mixed-effects model for the decline in sputum mycobacterial load, measured as MGIT time to positivity (TTP, days), over the 8-week intensive phase of standard first-line treatment (rifampicin, isoniazid, pyrazinamide and ethambutol fixed-dose combination) in Malawian adults with drug-sensitive pulmonary tuberculosis. The paper models log10(1/TTP) as a straight line in time; this file carries the identical model on log10(TTP) (the sign is flipped, so the intercept and the bacillary elimination rate are positive numbers). The intercept depends linearly on the baseline chest radiograph (Ralph) score normalised by its cohort mean of 33.4; exponential between-subject variability sits on the intercept (including the radiograph term) and on the slope, with an additive residual error on the log10 scale and TTP beyond the 42-day MGIT limit treated as censored. The final model has no drug-exposure term. A $PRED regression on time since the start of treatment with no differential equations and no dosing events."
  reference <- paste(
    "McCallum AD, Pertinez HE, Chirambo AP, Sheha I, Chasweka M, Malamba R,",
    "Shani D, Chitani A, Mallewa JE, Meghji JZ, Ghany JF, Corbett EL,",
    "Gordon SB, Davies GR, Khoo SH, Sloan DJ, Mwandumba HC. High",
    "Intrapulmonary Rifampicin and Isoniazid Concentrations Are Associated",
    "With Rapid Sputum Bacillary Clearance in Patients With Pulmonary",
    "Tuberculosis. Clin Infect Dis. 2022;75(9):1520-1528.",
    "doi:10.1093/cid/ciac228.",
    "Parameter values from Supplementary Table 1 ('Parameter estimates for",
    "bacillary elimination rate model'); structure from the Results",
    "('Evaluation of Bacillary Elimination').",
    sep = " "
  )
  vignette <- "McCallum_2022_tb_bacillaryelimination"
  units <- list(
    time = "day",
    dosing = "none (no dosing events; standard weight-banded first-line TB treatment is implicit)",
    concentration = "log10 day (log_ttp, the log10 of sputum MGIT time to positivity in days); no drug concentration"
  )

  # No d/dt() states: log_ttp is an algebraic prediction, declared
  # paper-specific as in Koele_2024_rifampicin_bacterialload (there in log10 h,
  # here in log10 day).
  paper_specific_compartments <- c("log_ttp")
  paper_specific_parameters <- c("lslope_ttp", "cov_cxr_e0_ttp")

  covariateData <- list(
    SCORE_CHEST_XRAY_RALPH = list(
      description = "Baseline chest radiograph severity score of Ralph 2010 (Thorax 65:863-9): percentage of lung affected by any pathology (0-100) plus 40 points if cavitation is present, range 0-140.",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters the log10 TTP intercept additively as cov_cxr_e0_ttp * SCORE_CHEST_XRAY_RALPH / 33.4 (33.4 = cohort mean score; Results 'CXR score was normalized to the population mean score of 33.4'). Cohort median 22 (IQR 8-60), Table 2.",
      source_name = "CXR"
    )
  )

  covariatesDataExcluded <- list(
    AUC_RIF_ELF = list(
      description = "Individual post hoc rifampicin epithelial-lining-fluid AUC (from the intrapulmonary popPK model of McCallum 2021, Clin Infect Dis 73:e3365).",
      units = "mg*h/L",
      type = "continuous",
      notes = "Tested as BER = thetaBER + thetaPK * (log(AUC) / mean(log(AUC))) in the 42-participant intrapulmonary subset: Table 1 dBER -0.0035 (log10(1/TTP) per day), dOFV -6.014, significant. Not encoded: the paper did not carry it into a final model and does not print the sub-model's own thetaBER or the normalising mean log AUC. See the vignette."
    ),
    CMAX_RIF_ELF = list(
      description = "Individual post hoc rifampicin epithelial-lining-fluid Cmax (McCallum 2021 intrapulmonary popPK model).",
      units = "mg/L",
      type = "continuous",
      notes = "Table 1 dBER -0.0020, dOFV -5.009, significant in the 42-participant intrapulmonary subset. Not encoded, for the same reasons as AUC_RIF_ELF."
    ),
    AUC_INH_ELF = list(
      description = "Individual post hoc isoniazid epithelial-lining-fluid AUC (McCallum 2021 intrapulmonary popPK model).",
      units = "mg*h/L",
      type = "continuous",
      notes = "Table 1 dBER -0.0262, dOFV -5.248, significant in the 42-participant intrapulmonary subset. Not encoded, for the same reasons as AUC_RIF_ELF."
    ),
    CMAX_INH_ELF = list(
      description = "Individual post hoc isoniazid epithelial-lining-fluid Cmax (McCallum 2021 intrapulmonary popPK model).",
      units = "mg/L",
      type = "continuous",
      notes = "Table 1 dBER -0.0145, dOFV -4.741, significant in the 42-participant intrapulmonary subset. Not encoded, for the same reasons as AUC_RIF_ELF. Plasma and alveolar-cell AUC and Cmax of all four drugs, pyrazinamide and ethambutol ELF exposure, and every AUC/MIC and Cmax/MIC index were tested and were not significant (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 125L,
    n_studies = 1L,
    age_range = "16-65 years eligible; median 34 years (IQR 28-39)",
    sex_female_pct = 24,
    disease_state = "Adults with sputum smear- or Xpert MTB/RIF-positive, drug-sensitive pulmonary tuberculosis; 58% of the 157 enrolled (54% of the 125 modelled) HIV-coinfected, on antiretroviral therapy per national guidelines.",
    dose_range = "Daily WHO weight-banded fixed-dose combination rifampicin, isoniazid, pyrazinamide and ethambutol for 8 weeks (rifampicin about 10 mg/kg), then rifampicin and isoniazid for 16 weeks.",
    sampling = "Twelve-hour overnight sputum in two staggered blocks (Block 1 days 0, 7, 21, 35, 49; Block 2 days 0, 14, 28, 42, 56), cultured in MGIT 960 liquid culture; TTP in days, negative at 42 days.",
    n_observations = "511 TTP results (uncontaminated, days 0-56) from 125 participants with at least 2 TTP measurements; negative cultures handled as censored at log10(1/42 days) = -1.623 (partial likelihood).",
    regions = "Malawi (Queen Elizabeth Central Hospital, Blantyre), 2016-2018",
    notes = "McCallum 2022 Methods 'Study Participants' and Results 'Participants and Samples' / 'Evaluation of Bacillary Elimination'. Of 157 enrolled, 125 contributed to the model. Baseline CXR score median 22 (IQR 8-60), cohort mean 33.4; body mass index median 18 kg/m^2 (Table 2). Sex percentage from the 125 modelled participants (95 male, Table 2)."
  )

  ini({
    # -----------------------------------------------------------------------
    # Fixed effects: McCallum 2022 Supplementary Table 1. The paper's
    # dependent variable is log10(1/TTP) = -log10(TTP), so the printed
    # intercept (-0.979) and slope (-0.016) are negative; here both signs are
    # flipped onto log10(TTP), an exact reparameterisation (see model()).
    # -----------------------------------------------------------------------
    le0_ttp <- log(0.979); label("Intercept: typical baseline time to positivity at a chest radiograph score of 0 (log10 day)") # Supplementary Table 1 'Intercept (a) -0.979' on log10(1/TTP); Results 'baseline TTP of 9.5 days (transformed TTP -.979)'
    lslope_ttp <- log(0.016); label("Slope: bacillary elimination rate, the daily increase in log10 TTP (log10 day/day)") # Supplementary Table 1 'Slope (b) -0.016' on log10(1/TTP); Results 'increase in TTP of 1.04 per day' = 10^0.016
    cov_cxr_e0_ttp <- 0.013; label("Effect of the mean-normalised baseline chest radiograph score on the log10(1/TTP) intercept (log10 day^-1)") # Supplementary Table 1 'CXR 0.013'; Results equation '(a + (CXR/33.4))'

    # -----------------------------------------------------------------------
    # Between-subject variability, exponential (Results: 'Exponential
    # interindividual variability was supported on slope (a) and CXR score,
    # and on bacillary elimination rate (b)'). Supplementary Table 1 prints
    # 0.104 and 0.288 without stating the scale; they are read as NONMEM
    # OMEGA variances (SD 0.322 and 0.537). Simulated on the study design, the
    # SD reading spreads the individual slope estimates half as widely as
    # Figures 1 and 2A show and puts the non-converters' modelled conversion
    # day (Results: median 61) about 13 days early; the variance reading is
    # close on both. See the vignette.
    # -----------------------------------------------------------------------
    etale0_ttp ~ 0.104 # Supplementary Table 1 random effect 'Intercept + CXR (a + CXR/33.4) 0.104'
    etalslope_ttp ~ 0.288 # Supplementary Table 1 random effect 'Slope (b) 0.288'

    # -----------------------------------------------------------------------
    # Residual error, additive on the log10 scale. Supplementary Table 1
    # 'Sigma -0.293', footnote 'Sigma represents the parameterised standard
    # deviation on the residual error': an SD coded as a THETA, whose sign is
    # unidentifiable because only its square enters the likelihood. The
    # magnitude 0.293 is used.
    # -----------------------------------------------------------------------
    addSd_log_ttp <- 0.293; label("Additive residual error on time to positivity (log10 day)") # Supplementary Table 1 'Sigma -0.293', used as |sigma|
  })

  model({
    # 1. Individual intercept and slope on log10(TTP). The paper's model is
    #    log10(1/TTP) = (a + theta_CXR * CXR/33.4) * exp(eta_a) + b * exp(eta_b) * t
    #    with a = -0.979 and b = -0.016; negating both sides gives the
    #    log10(TTP) form below with positive le0_ttp and lslope_ttp, and the
    #    radiograph term enters with a minus sign (a higher score means a
    #    larger bacillary load and a SHORTER baseline TTP).
    base_ttp <- (exp(le0_ttp) - cov_cxr_e0_ttp * SCORE_CHEST_XRAY_RALPH / 33.4) * exp(etale0_ttp)
    ber_ttp <- exp(lslope_ttp + etalslope_ttp)

    # 2. Linear decline in bacillary load (rise in TTP); time is days since
    #    the start of treatment, fitted over days 0-56.
    log_ttp <- base_ttp + ber_ttp * time

    # TTP beyond the 42-day MGIT limit (log_ttp > log10(42) = 1.623) is
    # right-censored in data: DV = log10(42) with CENS = -1.
    log_ttp ~ add(addSd_log_ttp)
  })
}
