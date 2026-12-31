Zhang_2024_frunexian_FXIC <- function() {
  description <- paste(
    "Direct-effect sigmoid Imax (Hill) model of the factor XI clotting",
    "activity (FXI:C) ratio to baseline as a function of plasma",
    "frunexian (EP-7041, HSK36273; small-molecule factor XIa inhibitor)",
    "concentration in healthy Chinese adults receiving 5-day continuous",
    "intravenous infusions of 0.3-2.25 mg/kg/h (Zhang 2024). The baseline",
    "ratio is fixed to 1. PD-only: the source characterised frunexian PK by",
    "noncompartmental analysis, so the plasma concentration Cc (ng/mL) is an",
    "input supplied per record (observed, or from an external PK model).",
    "Fitted separately from the aPTT model of the same paper",
    "(Zhang_2024_frunexian_aPTT)."
  )
  reference <- paste(
    "Zhang JY, Ruan ZR, Jiang B, Yang DD, Wang JY, Hu Y, Wang YR, Wang YM,",
    "Lin YF, Wang LL, Lou HG.",
    "Pharmacokinetics, pharmacodynamics, and safety of frunexian in healthy",
    "Chinese volunteer adults: A randomized dose-escalation phase I study.",
    "Clin Transl Sci. 2024;17(4):e13787. doi:10.1111/cts.13787.",
    sep = " "
  )
  vignette <- "Zhang_2024_frunexian"

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL", FXIC_ratio = "ratio to baseline (unitless)")

  # The source PD model is a static function of the frunexian plasma
  # concentration; no PK model was published (PK was analysed by NCA in
  # Phoenix WinNonlin). Cc is the frunexian plasma concentration (ng/mL)
  # supplied on every record (0 before the first dose and in placebo).
  depends <- c("Cc")
  dosing <- character(0)

  # The FXI clotting activity ratio-to-baseline output is specific to this
  # paper; the register has no factor XI activity output.
  paper_specific_compartments <- c("FXIC_ratio")

  covariateData <- list()

  covariatesDataExcluded <- list()

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = "18-45 years (inclusion criterion); frunexian arms mean 30.5 (SD 6.03) years",
    weight_range = "frunexian arms mean 61.81 (SD 8.386) kg",
    bmi_range = "18-28 kg/m^2 (inclusion criterion); frunexian arms mean 22.75 (SD 1.833) kg/m^2",
    sex_female_pct = 47.5,
    race_ethnicity = "Chinese; Han 97.5%, Yi 2.5% (frunexian arms, Table 1)",
    disease_state = "Healthy adult volunteers",
    dose_range = "Continuous intravenous infusion of frunexian 0.3, 0.6, 1.0, 1.5 or 2.25 mg/kg/h for 5 days (120 h); 8 subjects per dose panel",
    regions = "China (Second Affiliated Hospital of Zhejiang University School of Medicine; NCT05742126)",
    notes = paste(
      "Demographics from Table 1 (frunexian column, N = 40). The study also",
      "randomised 10 placebo and 4 heparin sodium (8 IU/kg/h) subjects; the",
      "Results state that all 54 dosed subjects entered the PD analysis, but",
      "the number of subjects and observations used in the NONMEM PK/PD fit is",
      "not reported. PD samples (aPTT, PT, ACT, FXI:C) were taken pre-dose and",
      "at 0.083-144 h. Fitted in NONMEM 7.4.0 with PsN 4.8.1 and Pirana 2.9.4."
    )
  )

  ini({
    # Zhang 2024 Methods 'PK/PD modeling and model evaluation':
    #   FXI:C/baseline = BSLN - C^gamma * Emax / (EC50^gamma + C^gamma)
    # with BSLN fixed to 1. Values from Table 3 'Model for FXI:C/baseline'.
    # The paper's Emax is the maximal DECREASE, hence the canonical imax.
    lrbase <- fixed(log(1)); label("Baseline FXI:C ratio to baseline, BSLN (unitless)") # Table 3 'BSLN' = 1 (Fix); Methods 'BSLN was fixed to 1'
    limax <- log(1.03); label("Maximum decrease in the FXI:C ratio to baseline, Emax (unitless)") # Table 3 'Emax' = 1.03 (RSE 2%)
    lec50 <- log(1300); label("Frunexian plasma concentration giving half the maximal FXI:C decrease, EC50 (ng/mL)") # Table 3 'EC50 (ng/mL)' = 1300 (RSE 6%)
    lhill <- log(1.4); label("Hill coefficient of the concentration-FXI:C relationship, gamma (unitless)") # Table 3 'gamma' = 1.4 (RSE 9%)

    # Table 3 reports IIV as CV% (BSLN, Emax and gamma: 0). Log-normal
    # (exponential) random effect assumed, so omega^2 = log(1 + CV^2).
    etalec50 ~ log(1 + 0.346^2) # Table 3 'IIV (CV%)' on EC50 = 34.6

    propSd <- 0.377; label("Proportional residual error on the FXI:C ratio to baseline (fraction)") # Table 3 'Sigmaprop (%)' = 37.7; no additive component ('Sigmaadd' = '-')
  })

  model({
    rbase <- exp(lrbase)
    imax <- exp(limax)
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)

    # imax = 1.03 > 1, so the prediction crosses zero (and turns slightly
    # negative) once Cc exceeds about 12.2 * ec50 (about 15900 ng/mL for the
    # typical subject), as published; the highest observed concentrations
    # were near 11000 ng/mL (Figure 4).
    FXIC_ratio <- rbase - imax * Cc^hill / (ec50^hill + Cc^hill)
    FXIC_ratio ~ prop(propSd)
  })
}
