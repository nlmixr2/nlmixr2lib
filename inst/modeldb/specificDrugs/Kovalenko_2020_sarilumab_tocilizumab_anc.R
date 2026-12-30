Kovalenko_2020_sarilumab_tocilizumab_anc <- function() {
  description <- paste(
    "Margination-tolerance (MT) population PD model of absolute neutrophil",
    "count (ANC) after the interleukin-6 receptor inhibitors sarilumab (SC)",
    "and tocilizumab (IV or SC) in adults with rheumatoid arthritis",
    "(Kovalenko 2020, final covariate model). Circulating neutrophils",
    "exchange with a non-circulating marginated pool; drug concentration",
    "raises the margination rate and lowers the demargination rate by the",
    "same Emax factor, which is scaled by a two-compartment tolerance chain",
    "driven by the circulating ANC. PD-only: the drug concentration Cc",
    "(mg/L) is an input supplied by an upstream PK model."
  )
  reference <- paste(
    "Kovalenko P, Paccaly A, Boyapati A, Xu C, St John G, Nivens MC,",
    "Davis JD, Rippley R, DiCioccio AT. Population Pharmacodynamic Model of",
    "Neutrophil Margination and Tolerance to Describe Effect of Sarilumab on",
    "Absolute Neutrophil Count in Patients with Rheumatoid Arthritis.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(7):405-416.",
    "doi:10.1002/psp4.12534. Parameter values are the final covariate MT",
    "model of Table 2; the equations and the covariate reference value come",
    "from Supplementary Section S3 and the NONMEM control stream of",
    "Supplementary Data S2 ('MT COVARIATE MODEL').",
    sep = " "
  )
  vignette <- "Kovalenko_2020_sarilumab_tocilizumab_anc"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L", ANC = "10^9/L")

  # The source fitted this PD model sequentially: each patient's individual
  # PK parameters were read from the dataset and fixed, so the drug
  # concentration is an input to the PD model, not a state of it. Cc is the
  # serum sarilumab or tocilizumab concentration (mg/L) for the drug the
  # subject received, supplied per record (0 before the first dose).
  depends <- c("Cc")
  dosing <- character(0)

  # The non-circulating marginated neutrophil pool is specific to this model.
  paper_specific_compartments <- c("marginated")

  covariateData <- list(
    NEUT = list(
      description = "Observed absolute neutrophil count before the first dose (baseline ANC, time-fixed)",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Source 'ANCB' (Table 2) / data column 'ANC' in the control stream. Enters as power functions centred on 4.75 x 10^9/L (control stream: DLOG(ANC/4.75)) on the typical baseline ANC0 (exponent 0.887) and on Emax (exponent 0.549). Mean (SD) in the analysis dataset 5.13 (2.33) x 10^9/L.",
      source_name = "ANC"
    ),
    TOCILIZUMAB = list(
      description = "Drug indicator: 1 = the subject received tocilizumab, 0 = the subject received sarilumab",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sarilumab)",
      notes = "Control stream: INDI = DRUG - 1, so DRUG = 2 is tocilizumab. EC50 = EC50_sarilumab * exp(2.56 * TOCILIZUMAB), giving 0.137 mg/L for sarilumab and 1.78 mg/L for tocilizumab (Table 2).",
      source_name = "DRUG"
    )
  )

  compartmentData <- list(
    circ = list(analyte = "neutrophils", units = "10^9/L", specimen = "whole blood", verified = TRUE),
    marginated = list(analyte = "neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    moderator1 = list(analyte = "neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE),
    moderator2 = list(analyte = "neutrophils", units = "10^9/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 322L,
    n_studies = 3L,
    n_observations = 4592L,
    age_mean_sd = "53.4 (12.3) years",
    sex_female_pct = 81.4,
    baseline_anc = "mean 5.13 (SD 2.33) x 10^9/L",
    disease_state = "Adults with rheumatoid arthritis",
    dose_range = paste(
      "Single dose of SC sarilumab 150 or 200 mg, IV tocilizumab 4 or 8 mg/kg",
      "(study 1309, NCT02097524; 101 patients) or SC sarilumab 150 mg / SC",
      "tocilizumab 162 mg (PDY14191, NCT02404558; 30 Japanese patients);",
      "multiple doses of SC sarilumab 150 or 200 mg q2w or IV tocilizumab 4",
      "escalating to 8 mg/kg q4w for 24 weeks (ASCERTAIN, NCT01768572; 191",
      "patients)."
    ),
    notes = paste(
      "Demographics from the Results 'Patient population' paragraph:",
      "4592 ANC observations from 322 patients (1883 samples in study 1309,",
      "409 in PDY14191, 2300 in ASCERTAIN). Age, sex and baseline ANC are",
      "the only demographics the source reports for the analysis dataset."
    )
  )

  paper_specific_parameters <- c("lkmarg")

  ini({
    # Final covariate MT model, Kovalenko 2020 Table 2 (reference subject:
    # sarilumab, baseline ANC 4.75 x 10^9/L).
    lrbase <- log(4.57); label("Typical baseline ANC, ANC0 (10^9/L)") # Table 2 'ANC0, x10^9/L' = 4.57
    lkmarg <- log(1.31); label("Margination rate = demargination rate, k (1/day)") # Table 2 'k, 1/day' = 1.31
    lemax <- log(1.75); label("Maximum drug effect on margination / demargination rates, Emax (unitless)") # Table 2 'Emax, unitless' = 1.75
    lec50 <- log(0.137); label("Sarilumab concentration giving half-maximal effect, EC50 (mg/L)") # Table 2 'EC50, mg/L: sarilumab' = 0.137
    lktol <- log(0.281); label("Tolerance rate constant, ktol (1/day)") # Table 2 'k tol, 1/day' = 0.281
    # Table 2 prints the estimate column as 0.887 and the bootstrap column as
    # 0.877; Table 1, Tables S1-S2 and the control stream (KOUT = 0.877) all
    # use 0.877, which is ln(2) / 19 h expressed per day.
    lkout <- fixed(log(0.877)); label("Neutrophil elimination rate constant, kout (1/day)") # Table 1 / control stream 'KOUT = 0.877' (Table 2 estimate column '0.887' is a misprint)

    cov_neut_rbase <- 0.887; label("Power exponent of baseline ANC / 4.75 on ANC0 (unitless)") # Table 2 'beta, ANCB on ANC0' = 0.887
    cov_neut_emax <- 0.549; label("Power exponent of baseline ANC / 4.75 on Emax (unitless)") # Table 2 'beta, ANCB on Emax' = 0.549
    cov_tocilizumab_ec50 <- 2.56; label("Exponential effect of tocilizumab (vs sarilumab) on EC50 (unitless)") # Table 2 'beta, drug on EC50' = 2.56

    # Table 2 reports omega as the between-subject SD of the log-normal
    # random effect; the variance is its square.
    etalrbase ~ 0.010404 # Table 2 'omega, ANC0' = 0.102 (SD; 0.102^2)
    etalemax ~ 0.644809 # Table 2 'omega, Emax' = 0.803 (SD; 0.803^2)

    # Log-normally distributed residual error on ANC (control stream:
    # DV01 = (log(DV) - log(IPRE)) / SIG).
    expSd <- 0.249; label("Residual SD of log(ANC); log scale (unitless)") # Table 2 'sigma exponential' = 0.249
  })

  model({
    rbase <- exp(lrbase + etalrbase) * (NEUT / 4.75)^cov_neut_rbase
    emax <- exp(lemax + etalemax) * (NEUT / 4.75)^cov_neut_emax
    ec50 <- exp(lec50) * exp(cov_tocilizumab_ec50 * TOCILIZUMAB)
    kmarg <- exp(lkmarg)
    ktol <- exp(lktol)
    kout <- exp(lkout)

    # Production balances elimination from both pools at baseline
    # (Supplementary Section S3; control stream KIN with D980 = D890).
    kin <- rbase * kout * (2 * kmarg + kout) / (kmarg + kout)

    # The drug effect multiplies the margination rate and divides the
    # demargination rate; the tolerance state (relative to baseline) scales
    # the multiplier, so a fall in circulating ANC weakens it with a delay.
    mt_mult <- (1 + emax * Cc / (ec50 + Cc)) * moderator2 / rbase

    circ(0) <- rbase
    marginated(0) <- rbase * kmarg / (kmarg + kout)
    moderator1(0) <- rbase
    moderator2(0) <- rbase

    d/dt(circ) <- -kmarg * mt_mult * circ + kmarg / mt_mult * marginated + kin - kout * circ
    d/dt(marginated) <- kmarg * mt_mult * circ - kmarg / mt_mult * marginated - kout * marginated
    d/dt(moderator1) <- ktol * (circ - moderator1)
    d/dt(moderator2) <- ktol * (moderator1 - moderator2)

    ANC <- circ
    ANC ~ lnorm(expSd)
  })
}
