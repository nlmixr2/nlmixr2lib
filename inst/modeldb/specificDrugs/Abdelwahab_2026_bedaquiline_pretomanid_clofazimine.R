Abdelwahab_2026_bedaquiline_pretomanid_clofazimine <- function() {
  description <- paste(
    "Joint exposure-QTcF competitive-interaction pharmacodynamic model for",
    "bedaquiline, pretomanid and clofazimine in adults with",
    "drug-susceptible pulmonary tuberculosis (Abdelwahab 2026). PD-only: the",
    "Fridericia-corrected QT interval (QTcF, ms) is predicted from the",
    "instantaneous plasma concentrations of the bedaquiline N-desmethyl",
    "metabolite M2 (BDQM2), clofazimine and pretomanid, each supplied as a",
    "time-varying covariate; no PK is solved here. Baseline QTcF (393 ms,",
    "shifted +0.472 ms/year of age from 37.5 years) is multiplied by a",
    "three-harmonic diurnal cosine (24-h, 12-h and 6-h rhythms driven by the",
    "wall-clock hour TCLOCK), with an additive exponential secular trend that",
    "rises to 6.33 ms with a 1.04-week half-life over the treatment course.",
    "The three drugs add a shared-Emax (44.5 ms) competitive-interaction",
    "term in which each companion drug right-shifts the others' potency",
    "(EC50 0.57, 0.903 and 26.9 mg/L for BDQM2, clofazimine and pretomanid).",
    "Between-subject variability on baseline, on the secular-trend asymptote",
    "and on the BDQM2 and clofazimine EC50s, plus log-normal variability on",
    "an additive residual SD of 8.59 ms."
  )
  reference <- paste(
    "Abdelwahab MT, Svensson EM, Diacon A, Conradie A, Olugbosi M, Dawson R,",
    "Maartens G, Denti P (2026). Exposure-QTc modeling of bedaquiline,",
    "pretomanid, and clofazimine in adults with tuberculosis. Antimicrob",
    "Agents Chemother 70(4):e01399-25. doi:10.1128/aac.01399-25"
  )
  vignette <- "Abdelwahab_2026_bedaquiline_pretomanid_clofazimine"
  # eta_re_add scales the additive residual SD per subject; its typical-value
  # parameter is the structural residual SD addSd, not a 1-to-1 lX ini theta.
  paper_specific_etas <- c("eta_re_add")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by time on treatment and time-varying exposure covariates)",
    concentration = "(observation QTcF is in ms; the drug drivers are plasma concentrations in mg/L)"
  )

  covariateData <- list(
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Shifts the baseline QTcF linearly,",
        "cov_age_rbase * (AGE - 37.5) ms, centred at 37.5 years (Table 2",
        "footnote c). The only covariate retained after backward elimination",
        "(potassium was significant in forward selection but dropped)."
      ),
      source_name = "AGE"
    ),
    TCLOCK = list(
      description = "Wall-clock time of day at each ECG, hours since midnight",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      reference_category = NULL,
      notes = paste(
        "Drives the three-harmonic diurnal cosine on the QTcF baseline",
        "(Supplement Fig. 2, QT vs time since midnight). Enters as",
        "cos(2*pi*(TCLOCK - tacro_k)/period_k) for the 24-h, 12-h and 6-h",
        "harmonics; the acrophases tacro1..3 are hours since midnight. Supply",
        "the local clock hour of each observation on a 0-24 scale."
      ),
      source_name = "TOD"
    ),
    CP_BEDAQUILINE_M2_MGL = list(
      description = "Instantaneous plasma concentration of the bedaquiline N-desmethyl metabolite M2 (BDQM2)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying driver of the bedaquiline arm of the competitive",
        "interaction. Bedaquiline's QT effect is attributed to BDQM2 rather",
        "than the parent (Methods; ref 8). Supply from an upstream bedaquiline",
        "/ M2 population PK model (e.g. the Svensson bedaquiline family); set",
        "to 0 outside bedaquiline exposure. EC50 0.57 mg/L."
      ),
      source_name = "CM2"
    ),
    CP_CLOFAZIMINE_MGL = list(
      description = "Instantaneous clofazimine plasma concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying driver of the clofazimine arm of the competitive",
        "interaction (parent molecule, not a metabolite). Supply from an",
        "upstream clofazimine population PK model (e.g.",
        "Abdelwahab_2020_clofazimine.R); set to 0 outside clofazimine",
        "exposure. EC50 0.903 mg/L."
      ),
      source_name = "CCFZ"
    ),
    CP_PRETOMANID_MGL = list(
      description = "Instantaneous pretomanid plasma concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying driver of the pretomanid arm of the competitive",
        "interaction (parent molecule). The pretomanid exposure-QT effect was",
        "linear over the observed range; it was folded into the shared-Emax",
        "competitive model through an informative prior on its EC50 (26.9",
        "mg/L; prior 25.3 mg/L, ~30% uncertainty, Table 2 footnote d). Supply",
        "from an upstream pretomanid population PK model; set to 0 outside",
        "pretomanid exposure."
      ),
      source_name = "CPA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 105L,
    n_studies = 1L,
    n_observations = 2062L,
    age_range = "median 30 years (IQR 23-40)",
    weight_range = "median total body weight 53.8 kg (IQR 46.9-60.4); FFM median 42.7 kg",
    sex_female_pct = 38.1,
    race_ethnicity = "Not tabulated; South African cohort. Race (black vs non-black ancestry) explored in simulation as a surrogate for bedaquiline-clearance differences.",
    disease_state = paste(
      "Treatment-naive adults with drug-susceptible pulmonary tuberculosis;",
      "12 of 105 (11.4%) living with HIV-1. Enrolled in a 14-day phase 2A",
      "early-bactericidal-activity study."
    ),
    dose_range = paste(
      "Bedaquiline 400 mg day 1, 300 mg day 2, 200 mg days 3-14; clofazimine",
      "300 mg days 1-3 then 100 mg to day 14; pretomanid 200 mg daily for 14",
      "days; alone or in combination, with pyrazinamide-only and HRZE control",
      "arms. Triplicate 12-lead ECGs on the pre-treatment day and days 1, 2,",
      "3, 8, 14 and 28 at pre-dose and 5 and 10 h post-dose."
    ),
    regions = "South Africa",
    notes = paste(
      "2062 QTcF observations from 105 patients; 1089 had time-matched",
      "bedaquiline / BDQM2, clofazimine and pretomanid plasma concentrations,",
      "the remaining 973 being pre-treatment and non-QT-prolonging (PZA, HRZE)",
      "arm data used to characterise baseline and diurnal variation. NONMEM",
      "7.5.1 FOCE-I; diurnal parameters stabilised with weakly informative",
      "$PRIOR (ref 21); 95% CIs by sampling importance resampling. Absolute",
      "QTcF was the dependent variable. Simulations in the paper used a",
      "typical 56 kg (43 kg FFM) patient; those regimen-level dQTcF>30 ms",
      "tables require the companion bedaquiline, clofazimine and pretomanid",
      "popPK models and are out of scope for this PD-only model."
    )
  )

  ini({
    # Baseline QTcF and its covariate (Table 2). BSV reported as approximate
    # %CV (Table 2 footnote e): omega^2 = (CV/100)^2, the convention the paper
    # group uses (Abdelwahab_2020_clofazimine.R) and the one that reproduces
    # the paper's own simulated dQTcF rates (Supplement Table 1, Table 3).
    lrbase <- log(393)
    label("Typical baseline QTcF at age 37.5 years (ms)") # Table 2 'QTcF base (ms)' 393 (390-396)
    cov_age_rbase <- 0.472
    label("Additive effect of age on baseline QTcF, per year from 37.5 (ms/year)") # Table 2 'Age-effect (ms per year)' 0.472 (0.27-0.685); centred at 37.5 (footnote c)

    # Three-harmonic diurnal cosine on the baseline (Table 2 'Diurnal model
    # parameters'). Amplitudes are fractions of the baseline (printed as %).
    rbase_circ_famp1 <- 0.0113
    label("Fractional amplitude of the 24-h diurnal cosine on baseline QTcF (unitless)") # Table 2 '24-h cycle amplitude (%)' 1.13 (0.714-1.6)
    rbase_circ_famp2 <- 0.00586
    label("Fractional amplitude of the 12-h diurnal cosine on baseline QTcF (unitless)") # Table 2 '12-h cycle amplitude (%)' 0.586 (0.317-0.851)
    rbase_circ_famp3 <- 0.00289
    label("Fractional amplitude of the 6-h diurnal cosine on baseline QTcF (unitless)") # Table 2 '6-h cycle amplitude (%)' 0.289 (0.174-0.457)
    tacro1 <- 3.32
    label("Acrophase of the 24-h diurnal cosine, hours since midnight (h)") # Table 2 '24-h cycle acrophase (h)' 3.32 (2.63-4.01)
    tacro2 <- 3.54
    label("Acrophase of the 12-h diurnal cosine, hours since midnight (h)") # Table 2 '12-h cycle acrophase (h)' 3.54 (2.6-4.54)
    tacro3 <- 5.14
    label("Acrophase of the 6-h diurnal cosine, hours since midnight (h)") # Table 2 '6-h cycle acrophase (h)' 5.14 (3.93-5.84)

    # Secular trend: QTcss * (1 - exp(-log(2)/T1/2 * t_weeks)), additive in ms.
    lrbase_exp_emax <- log(6.33)
    label("Secular-trend asymptotic QTcF increase QTcss (ms)") # Table 2 'QTcss (ms)' 6.33 (4.34-8.79)
    lrbase_exp_thalf <- log(1.04)
    label("Secular-trend half-life T1/2 (week)") # Table 2 'T1/2 (weeks)' 1.04 (0.58-2.29)

    # Competitive-interaction drug effect (Eq. 2; Table 2 'Drug-effect
    # parameters'). Shared Emax; one EC50 per drug.
    lemax <- log(44.5)
    label("Shared maximal QTcF effect across the three drugs Emax (ms)") # Table 2 'Emax (ms)' 44.5 (38.3-53.5)
    lec50_m2 <- log(0.57)
    label("EC50 of the bedaquiline metabolite M2 (BDQM2) for QTcF prolongation (mg/L)") # Table 2 'EC50 BDQM2 (mg/L)' 0.57 (0.28-1.26)
    lec50_clofazimine <- log(0.903)
    label("EC50 of clofazimine for QTcF prolongation (mg/L)") # Table 2 'EC50 CFZ (mg/L)' 0.903 (0.563-1.61)
    lec50_pretomanid <- log(26.9)
    label("EC50 of pretomanid for QTcF prolongation (mg/L)") # Table 2 'EC50 Pa (mg/L)' 26.9 (15.2-51.2); prior 25.3, ~30% (footnote d)

    # Between-subject variability (Table 2 'Between-subject variability (%)').
    # Log-normal, approximate %CV -> omega^2 = (CV/100)^2 (footnote e).
    etalrbase ~ 0.001156 # Table 2 'QTcF base (%CV)' 3.4 (2.99-3.92); 0.034^2
    etalrbase_exp_emax ~ 0.664225 # Table 2 'QTcss' 81.5 (55.5-108); 0.815^2
    etalec50_clofazimine ~ 0.8464 # Table 2 'CFZ EC50' 92 (53.5-133); 0.92^2
    etalec50_m2 ~ 2.8224 # Table 2 'BDQM2 EC50' 168 (129-223); 1.68^2 (exact log-normal would give 1.3409; footnote e says approximate %CV)

    # Residual error: additive SD with log-normal between-subject variability.
    eta_re_add ~ 0.096721 # Table 2 'Residual variability' 31.1 (25.9-37.1); 0.311^2
    addSd <- 8.59
    label("Additive residual error SD on QTcF (ms)") # Table 2 'Additive error (ms)' 8.59 (8.06-9.17)
  })

  model({
    # Baseline QTcF with the age shift, centred at 37.5 years (Table 2
    # footnote c), then multiplied by the three-harmonic diurnal cosine.
    base_age <- exp(lrbase + etalrbase) + cov_age_rbase * (AGE - 37.5)
    circ <- rbase_circ_famp1 * cos(2 * pi * (TCLOCK - tacro1) / 24) +
      rbase_circ_famp2 * cos(2 * pi * (TCLOCK - tacro2) / 12) +
      rbase_circ_famp3 * cos(2 * pi * (TCLOCK - tacro3) / 6)
    qtc_base <- base_age * (1 + circ)

    # Secular trend over the treatment course. Model time t is in hours;
    # the trend is parameterised in weeks.
    qtcss <- exp(lrbase_exp_emax + etalrbase_exp_emax)
    thalf_weeks <- exp(lrbase_exp_thalf)
    t_weeks <- t / (24 * 7)
    secular <- qtcss * (1 - exp(-log(2) / thalf_weeks * t_weeks))

    # Competitive-interaction drug effect (Eq. 2). Each drug's potency is
    # right-shifted by the presence of the companion drugs; the shared Emax is
    # distributed across the three terms, which are summed.
    emax <- exp(lemax)
    ec50_m2 <- exp(lec50_m2 + etalec50_m2)
    ec50_clofazimine <- exp(lec50_clofazimine + etalec50_clofazimine)
    ec50_pretomanid <- exp(lec50_pretomanid)
    r_m2 <- CP_BEDAQUILINE_M2_MGL / ec50_m2
    r_cfz <- CP_CLOFAZIMINE_MGL / ec50_clofazimine
    r_pa <- CP_PRETOMANID_MGL / ec50_pretomanid
    de_m2 <- emax * r_m2 / ((1 + r_cfz) * (1 + r_pa) + r_m2)
    de_cfz <- emax * r_cfz / ((1 + r_m2) * (1 + r_pa) + r_cfz)
    de_pa <- emax * r_pa / ((1 + r_m2) * (1 + r_cfz) + r_pa)
    drug_effect <- de_m2 + de_cfz + de_pa

    QTcF <- qtc_base + secular + drug_effect

    # Additive residual SD with log-normal between-subject variability.
    sd_qtc <- addSd * exp(eta_re_add)
    QTcF ~ add(sd_qtc)
  })
}
