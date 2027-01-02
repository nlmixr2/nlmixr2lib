Huh_2020_PF05251749_QTcF_nlme <- function() {
  description <- paste(
    "Nonlinear mixed-effects concentration-QTc model of the absolute",
    "Fridericia-corrected QT interval (QTcF, ms) for the casein kinase 1",
    "delta/epsilon inhibitor PF-05251749 in healthy adults of the",
    "single- and multiple-ascending-dose phase I studies B8001001 and",
    "B8001002 (Huh 2020, final NLME model 1 of Table 2). The drug-free",
    "baseline carries a two-harmonic (24 h and 12 h) cosine circadian",
    "rhythm on the 24-hour clock time: QTcF = (QTcF0 + SEXF + P1002) *",
    "exp(eta) * (1 + A1 * cos(2 * pi * (t - phi1) / 24) + A2 *",
    "cos(2 * pi * (t - phi2) / 12)) + (slope + eta) * C + eps, with",
    "log-normal IIV on the baseline, additive IIV on the slope and an",
    "additive residual error. Slope 0.00121 ms per ng/mL. PD-only: the",
    "PF-05251749 plasma concentration is the time-varying covariate",
    "CP_PF05251749_NGML (0 on placebo records). The drug effects on the",
    "circadian phase and period that the paper tested (models 2-5) were",
    "not retained and are not encoded. The companion file",
    "Huh_2020_PF05251749_QTcF_lme is the paper's linear mixed-effects",
    "model with nominal-time fixed effects.",
    sep = " "
  )
  reference <- paste(
    "Huh Y, Chen D, Riley S, Chang C, Nicholas T. (2020). Evaluation of QT",
    "liability for PF-05251749 in the presence of potential circadian",
    "rhythm modification. CPT Pharmacometrics Syst Pharmacol 9(1):60-69.",
    "doi:10.1002/psp4.12483.",
    "Parameter estimates from Table 2 (model 1); model form from the",
    "Supplementary NONMEM model codes 1 and 2 and the R simulation scripts.",
    sep = " "
  )
  vignette <- "Huh_2020_PF05251749_QTc"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external PF-05251749 plasma-concentration covariate)",
    concentration = "(observation QTcF is the absolute Fridericia-corrected QT interval, ms; the driving covariate CP_PF05251749_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_PF05251749_NGML = list(
      description = "PF-05251749 plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as (slope + etaslope) * CP_PF05251749_NGML; the slope is",
        "reported in ms/ng/mL, so no in-model rescaling. Huh 2020 used the",
        "observed concentration around the time of each ECG (Methods 'LME",
        "model development'); placebo records carry 0. The supratherapeutic",
        "750 mg once-daily steady-state mean Cmax is 4292 ng/mL (Supplementary",
        "R simulation scripts, 'SS750Cmax')."
      ),
      source_name = "CON1 (conc in the Methods equations)"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Source column SEX (1 = male, 2 = female); Model code 1 sets",
        "SEXF = 1 when SEX = 2. Adds 16.5 ms to the typical baseline inside",
        "the multiplicative random effect and circadian factor."
      ),
      source_name = "SEX"
    ),
    STUDY_B8001002 = list(
      description = "Indicator that a record belongs to the multiple-ascending-dose study B8001002 (1) rather than the single-ascending-dose study B8001001 (0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (study B8001001)",
      notes = paste(
        "Source column PROT (1001 or 1002); Model code 1 sets PROT2 = 1 when",
        "PROT = 1002. Shifts the typical baseline by -17.7 ms (P1002)."
      ),
      source_name = "PROT"
    ),
    TCLOCK = list(
      description = "24-hour clock time of each ECG (hours after midnight).",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The argument t of the circadian function (Methods 'NLME model",
        "development': 't is a 24-hour clock time'); the TIME column of the",
        "Supplementary data sets runs from 5.63 to 23.53 h. Both harmonics",
        "are periodic in 24 h, so a clock time beyond 24 h gives the same",
        "value as its remainder modulo 24."
      ),
      no_reference = "Clock time is the argument of a 24-hour periodic function; the rhythm has phases, not a reference value.",
      source_name = "TIME"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_studies = 2L,
    sex_female_pct = 11.6,
    disease_state = "Healthy adults.",
    dose_range = paste(
      "Study B8001001: single oral doses of 3, 10, 30, 100, 250, 500 and",
      "1000 mg or placebo (crossover; one fed group; a 500 mg",
      "cerebrospinal-fluid cohort and a 500 mg milled/unmilled",
      "bioavailability cohort). Study B8001002: 50, 100, 200, 400, 500 and",
      "750 mg once daily for 14 days or placebo, dosed in the morning (Part",
      "A) or the evening (Part B)."
    ),
    regions = "Not reported (Pfizer phase I studies).",
    notes = paste(
      "Pooled concentration-QTc data of the phase I studies B8001001 (N = 32)",
      "and B8001002 (N = 96) (Table S1). Triplicate 12-lead ECGs (a single",
      "ECG in part B of B8001001) matched to PK samples at pre-dose, 0.5,",
      "1.5, 2.5, 4, 8, 12, 24 and 48 h (B8001001) and at pre-dose, 0.5, 1.5,",
      "3, 5 and 24 h on days 1, 7 and 14 plus 1.5 h on days 4 and 10 and",
      "48 h after the day-14 dose (B8001002). Age, weight and race are not",
      "reported. The female percentage is that of the Supplementary data",
      "set 1, which carries the analysis design (15 of 129 subjects female,",
      "all in B8001002)."
    )
  )

  ini({
    # Table 2, model 1 (final NLME model). Model code 1 gives the structure:
    # BL = EXP(LOG(THETA(1) + SEXF*THETA(2) + PROT2*THETA(8)) + ETA(1)).
    le0 <- log(410)
    label("Typical baseline QTcF0 of a male in study B8001001 at the circadian mesor (ms)") # Table 2 model 1 'QTcF0, millisecond' = 410 (RSE 0.686%)
    cov_sexf_e0 <- 16.5
    label("Additive shift of the baseline in females, SEXF (ms)") # Table 2 model 1 'SEXF, millisecond' = 16.5 (RSE 26.8%)
    cov_study_b8001002_e0 <- -17.7
    label("Additive shift of the baseline in study B8001002, P1002 (ms)") # Table 2 model 1 'P1002, millisecond' = -17.7 (RSE 18.5%)

    # Circadian function circ = 1 + A1*cos(2*pi*(t - phi1)/24) + A2*cos(4*pi*(t - phi2)/24)
    e0_circ_famp1 <- 0.00732
    label("Fractional amplitude A1 of the 24-h cosine (fraction)") # Table 2 model 1 'A1' = 0.00732 (RSE 17.5%)
    tacro1 <- 25.1
    label("Phase phi1 of the 24-h cosine, clock hours (h)") # Table 2 model 1 'phi1, hour' = 25.1 (RSE 1.96%)
    e0_circ_famp2 <- 0.00899
    label("Fractional amplitude A2 of the 12-h cosine (fraction)") # Table 2 model 1 'A2' = 0.00899 (RSE 7.48%)
    tacro2 <- 12.9
    label("Phase phi2 of the 12-h cosine, clock hours (h)") # Table 2 model 1 'phi2, hour' = 12.9 (RSE 1.66%)

    slope <- 0.00121
    label("Linear PF-05251749 concentration-QTcF slope (ms/(ng/mL))") # Table 2 model 1 'Slope, millisecond/ng/mL' = 0.00121 (RSE 28.4%)

    # Table 2 prints the IIV as SDs (RSEs footnoted as computed on the
    # variance); Model code 1 $OMEGA carries 0.00146 for BL, i.e. 0.0382^2.
    etale0 ~ 0.00145924 # Table 2 model 1 'omega int' = 0.0382 (log-scale SD) -> 0.0382^2
    etaslope ~ 3.1684e-06 # Table 2 model 1 'omega slope, millisecond' = 0.00178 ms/(ng/mL) SD -> 0.00178^2

    addSd <- 6.79
    label("Additive residual error SD on QTcF (ms)") # Table 2 model 1 'sigma, millisecond' = 6.79 (RSE 1.52%)
  })

  model({
    # Individual baseline (Model code 1 MU_1 / BL): the sex and study shifts
    # sit inside the multiplicative random effect and the circadian factor.
    e0_i <- (exp(le0) + cov_sexf_e0 * SEXF + cov_study_b8001002_e0 * STUDY_B8001002) * exp(etale0)

    # Two-harmonic circadian rhythm on the 24-hour clock time (Model code 1
    # uses 0.2617994 = 2*pi/24 and 0.5235988 = 2*pi/12).
    circ <- 1 + e0_circ_famp1 * cos(2 * pi * (TCLOCK - tacro1) / 24) +
      e0_circ_famp2 * cos(2 * pi * (TCLOCK - tacro2) / 12)

    slope_i <- slope + etaslope

    QTcF <- e0_i * circ + slope_i * CP_PF05251749_NGML
    QTcF ~ add(addSd)
  })
}
