Zhang_2024_frunexian_aPTT <- function() {
  description <- paste(
    "Direct-effect sigmoid Emax (Hill) model of the activated partial",
    "thromboplastin time (aPTT) ratio to baseline as a function of plasma",
    "frunexian (EP-7041, HSK36273; small-molecule factor XIa inhibitor)",
    "concentration in healthy Chinese adults receiving 5-day continuous",
    "intravenous infusions of 0.3-2.25 mg/kg/h (Zhang 2024). The baseline",
    "ratio is fixed to 1. PD-only: the source characterised frunexian PK by",
    "noncompartmental analysis, so the plasma concentration Cc (ng/mL) is an",
    "input supplied per record (observed, or from an external PK model).",
    "Fitted separately from the FXI clotting activity model of the same",
    "paper (Zhang_2024_frunexian_FXIC)."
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

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL", aPTT_ratio = "ratio to baseline (unitless)")

  # The source PD model is a static function of the frunexian plasma
  # concentration; no PK model was published (PK was analysed by NCA in
  # Phoenix WinNonlin). Cc is the frunexian plasma concentration (ng/mL)
  # supplied on every record (0 before the first dose and in placebo).
  depends <- c("Cc")
  dosing <- character(0)

  # The ratio-to-baseline aPTT output is specific to this paper; the register
  # carries the absolute clotting time `aPTT` (seconds), which this is not.
  paper_specific_compartments <- c("aPTT_ratio")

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
    #   aPTT/baseline = BSLN + C^gamma * Emax / (EC50^gamma + C^gamma)
    # with BSLN fixed to 1. Values from Table 3 'Model for aPTT/baseline'.
    lrbase <- fixed(log(1)); label("Baseline aPTT ratio to baseline, BSLN (unitless)") # Table 3 'BSLN' = 1 (Fix); Methods 'BSLN was fixed to 1'
    lemax <- log(1.68); label("Maximum increase in the aPTT ratio to baseline, Emax (unitless)") # Table 3 'Emax' = 1.68 (RSE 15%)
    lec50 <- log(8940); label("Frunexian plasma concentration giving half the maximal aPTT effect, EC50 (ng/mL)") # Table 3 'EC50 (ng/mL)' = 8940 (RSE 37%)
    lhill <- log(0.804); label("Hill coefficient of the concentration-aPTT relationship, gamma (unitless)") # Table 3 'gamma' = 0.804 (RSE 9%)

    # Table 3 reports IIV as CV% (BSLN and EC50: 0). Log-normal (exponential)
    # random effects assumed, so omega^2 = log(1 + CV^2).
    etalemax ~ log(1 + 0.084^2) # Table 3 'IIV (CV%)' on Emax = 8.4
    etalhill ~ log(1 + 0.232^2) # Table 3 'IIV (CV%)' on gamma = 23.2

    propSd <- 0.061; label("Proportional residual error on the aPTT ratio to baseline (fraction)") # Table 3 'Sigmaprop (%)' = 6.1; no additive component ('Sigmaadd' = '-')
  })

  model({
    rbase <- exp(lrbase)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill + etalhill)

    aPTT_ratio <- rbase + emax * Cc^hill / (ec50^hill + Cc^hill)
    aPTT_ratio ~ prop(propSd)
  })
}
