Lensker_2026_imatinib <- function() {
  description <- paste0(
    "Statistical (linear mixed model) trough-concentration model for oral ",
    "imatinib in children and adolescents with chronic myeloid leukaemia ",
    "from routine therapeutic drug monitoring in the CML-PAED-II study and ",
    "registry (Lensker 2026; 72 patients, 269 samples). The natural-log 24 h ",
    "trough concentration is linear in the log of the once-daily dose per ",
    "body-surface area (mg/m^2), with a patient random intercept and a ",
    "log-scale residual. A sample taken T_LASTDOSE hours after the last ",
    "intake is related to the 24 h trough by the paper's mono-exponential ",
    "correction factor, whose weight-scaled elimination constant ",
    "ke = 0.11 * WT^-0.25 (1/h) the paper takes from Menon-Andersen 2009 ",
    "(CL/F 10.8 L/h and V/F 284 L at 70 kg). Algebraic; no dose records."
  )
  reference <- paste(
    "Lensker P, Gottschalk A, Zerjatke T, Roeder I, Fromm MF, Dorje F,",
    "Suttorp M, Rauh M, Glauche I, Metzler M. Therapeutic Drug Monitoring",
    "of Imatinib in Paediatric Chronic Myeloid Leukaemia: Towards Practical",
    "Implementation and Interpretation of Measured Plasma Concentrations.",
    "Clin Pharmacokinet. 2026. doi:10.1007/s40262-026-01644-2.",
    "Linear mixed model from Supplementary Table S2 (model a, final model);",
    "elimination constant and correction factor from Eqs. 1 and 3 and",
    "Figure 2a, which take CL/F and V/F from Menon-Andersen D et al.",
    "Cancer Chemother Pharmacol. 2009;63:229-238. doi:10.1007/s00280-008-0730-x.",
    sep = " "
  )
  vignette <- "Lensker_2026_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_IMATINIB_MGM2 = list(
      description = "Once-daily oral imatinib dose normalised to body-surface area at the time of the sample.",
      units = "mg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters uncentred as log(DOSE_IMATINIB_MGM2) (Supplementary Table S2 model a, log(dose(t))). Table 1: median 269.6 (range 127.6-501.3) mg/m^2 at the first sample. The paper computed it from the absolute dose and the Mosteller BSA (Supplementary Methods 1.1).",
      source_name = "dose(t)"
    ),
    WT = list(
      description = "Total body weight at the time of the sample.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the trough-correction elimination constant, ke = 10.8 (WT/70)^0.75 / (284 WT/70) = 0.11 WT^-0.25 (Eq. 1). Not a covariate of the trough linear mixed model itself.",
      source_name = "BW(t)"
    ),
    T_LASTDOSE = list(
      description = "Time from the last imatinib intake to the plasma sample.",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Delta t of Eq. 3. Set T_LASTDOSE = 24 to obtain the 24 h trough itself (correction factor 1). The paper defines a real trough as 24 +/- 0.5 h after intake and recommends the correction only within 24 +/- 10 h (Results; Supplementary Table S1). The measured times ranged 7.7-39 h (median 21 h).",
      source_name = "Delta t"
    )
  )

  # The log-trough intercept of this paper's own regression; no other model
  # uses a trough-concentration intercept.
  paper_specific_parameters <- c("lctrough")

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_observations = 269L,
    n_studies = 1L,
    age_range = "0-17 years at diagnosis",
    age_median = "13.5 years at diagnosis",
    weight_range = "not reported (BSA 0.4-2.1 m^2 at the first sample)",
    bsa_median = "1.6 m^2 at the first sample",
    sex_female_pct = 44.4,
    disease_state = "Philadelphia-chromosome-positive chronic myeloid leukaemia (95.8% chronic phase at diagnosis) on first-line imatinib.",
    dose_range = "Imatinib 127.6-501.3 mg/m^2 once daily at the first sample (median 269.6 mg/m^2).",
    regions = "Germany (multicentre CML-PAED-II study, EudraCT 2007-001339-69 / NCT00445822, and its follow-on registry, 2006-2024).",
    notes = "Lensker 2026 Table 1 and Results. 3 (1-13) samples per patient; 57 real troughs (24 +/- 0.5 h after intake) and 212 samples extrapolated to 24 h with Eq. 3 before fitting."
  )

  ini({
    # Supplementary Table S2, model a (final model):
    # log(c_trough24) ~ log(dose(t)) + (1 | patient); natural logs, ng/mL and mg/m^2.
    lctrough <- 1.8646; label("Intercept of the natural-log 24 h trough concentration at 1 mg/m^2; exp() gives the trough (ng/mL)") # Table S2 model a 'intercept' 1.8646 (SE 0.9099)
    cov_dose_ctrough <- 0.9111; label("Slope of log trough concentration on log dose per BSA (unitless)") # Table S2 model a 'log(dose)' 0.9111 (SE 0.1614); Results beta = 0.911 (0.595, 1.227)

    # Trough-correction elimination constant, Eq. 1 (constants from Menon-Andersen 2009).
    lcl <- fixed(log(10.8)); label("Imatinib CL/F at 70 kg used for the correction factor (L/h)") # Eq. 1 numerator 10.8 (BW/70)^0.75
    lvc <- fixed(log(284)); label("Imatinib V/F at 70 kg used for the correction factor (L)") # Eq. 1 denominator 284 (BW/70)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL/F in the correction factor (unitless)") # Eq. 1 exponent 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V/F in the correction factor (unitless)") # Eq. 1 denominator linear in BW/70

    # The 'patients' and 'residual' rows of Table S2 are standard deviations: with
    # them as SDs, the printed conditional (0.503) and marginal (0.139) R^2 imply a
    # random-intercept to residual variance ratio of 0.732, against 0.3255^2/0.3802^2 = 0.733.
    etalctrough ~ 0.10595025 # Table S2 model a 'patients' SD 0.3255, variance 0.3255^2
    expSd <- 0.3802; label("Residual SD of the natural-log trough concentration (unitless)") # Table S2 model a 'residual' 0.3802
  })

  model({
    # Natural-log 24 h trough concentration (ng/mL), Table S2 model a.
    ctrough24 <- exp(lctrough + etalctrough + cov_dose_ctrough * log(DOSE_IMATINIB_MGM2))

    # Eq. 1: ke(t) = CL/V, both allometrically scaled on WT/70.
    cl <- exp(lcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # Eq. 3 / Figure 2a: c_pred24 = c_meas * corr_factor, so the expected
    # concentration T_LASTDOSE hours after intake is c_trough24 / corr_factor.
    corr_factor <- exp(-kel * (24 - T_LASTDOSE))
    Cc <- ctrough24 / corr_factor
    Cc ~ lnorm(expSd)
  })
}
