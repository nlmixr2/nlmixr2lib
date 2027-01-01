AyounAlsoud_2023_rifampicin_ttp <- function() {
  description <- "Combined quantitative tuberculosis biomarker model for rifampicin, time-to-positivity (TTP) arm: the liquid-culture (mycobacterial growth indicator tube, MGIT) sub-model that converts a sputum sample's transferred bacterial load into a time to a positive signal. A single bacterial liquid-culture compartment is initialised at the total fast- plus slow- plus non-multiplying bacterial load transferred from the MTP model at the sampling occasion (covariate SPUTUM_BACT_ML, in 1/mL), grows by a Gompertz function toward a liquid-culture carrying capacity, and drives a hazard of a positive MGIT signal equal to the total liquid-culture bacteria times a hazard scaler; the survival function exp(-cumulative hazard) gives the probability of not yet observing a positive signal, right-censored at 42 days. The time axis is time since inoculation in liquid medium (days), independent of the treatment time axis of the companion CFU model AyounAlsoud_2023_rifampicin. The model includes no drug killing: sputum processing removes antibiotic before inoculation. All three liquid-culture parameters are estimated; there is no between-subject variability."
  reference <- paste(
    "Ayoun Alsoud R, Svensson RJ, Svensson EM, Gillespie SH, Boeree MJ,",
    "Diacon AH, Dawson R, Aarnoutse RE, Simonsson USH. (2023).",
    "Combined quantitative tuberculosis biomarker model for",
    "time-to-positivity and colony forming unit to support tuberculosis",
    "drug development. Front Pharmacol 14:1067295.",
    "doi:10.3389/fphar.2023.1067295.",
    "TTP time-to-event structure based on Svensson RJ et al. (2018)",
    "Antimicrob Agents Chemother 62(3):e01911-17 doi:10.1128/AAC.01911-17.",
    sep = " "
  )
  vignette <- "AyounAlsoud_2023_rifampicin"
  units <- list(
    time = "day",
    dosing = "not applicable (no dosing; the model is initialised from a covariate)",
    concentration = "1/mL for the liquid-culture bacteria; sur is a probability (survival of not yet observing a positive MGIT signal)"
  )

  # `blc` is a paper-mechanistic compartment (one-population bacterial liquid
  # culture) not in the canonical register; `cumhaz` is the canonical
  # cumulative-hazard state.
  paper_specific_compartments <- c("blc")
  paper_specific_parameters <- c("lbmaxlc", "lhscaler")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    blc = list(
      analyte = "Mycobacterium tuberculosis (total liquid-culture population)",
      units = "1/mL",
      specimen = "culture medium",
      verified = FALSE
    ),
    cumhaz = list(
      analyte = "Cumulative hazard of a positive MGIT signal",
      units = "unitless",
      specimen = "not applicable",
      verified = FALSE
    )
  )

  covariateData <- list(
    SPUTUM_BACT_ML = list(
      description = "Total sputum mycobacterial load (fast + slow + non-multiplying sub-states) transferred from the MTP model into the MGIT liquid culture at inoculation time (t_lc = 0); the initial condition of the liquid-culture compartment.",
      units = "1/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear-scale total mycobacterial concentration per mL of sputum.",
        "In the Ayoun Alsoud 2023 combined model this is the sum of all three",
        "MTP sub-states (F + S + N) at the sampling occasion, supplied by the",
        "companion model AyounAlsoud_2023_rifampicin; the typical pre-treatment",
        "value is about 4.9e4 /mL and it falls during treatment. Distinct from",
        "SPUTUM_BL_LOG10CFU (baseline sputum load on the log10 CFU/mL scale,",
        "pre-treatment only, and counting only culturable bacteria) and from",
        "INOC_LOG10CFU (the log10 starting inoculum of an in-vitro time-kill",
        "experiment); this column is a linear per-mL count transferred at any",
        "sampling time, including the non-culturable sub-state."
      ),
      source_name = "F+S+N"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    age_range = "18-59 years (Supplementary Table S2 overall range; median 31 years)",
    weight_range = "40.2-84.2 kg (Supplementary Table S2 overall range; median 53.9 kg)",
    sex_female_pct = NA_real_,
    race_ethnicity = "South African 'Coloured' (54.2%) and 'Black' (45.8%) (Supplementary Table S2)",
    disease_state = "Newly diagnosed drug-susceptible pulmonary tuberculosis (PanACEA HIGHRIF1).",
    dose_range = "No dosing in this sub-model; the liquid culture receives no antibiotic (removed during sputum processing).",
    regions = "South Africa (PanACEA HIGHRIF1 trial sites).",
    notes = paste(
      "The TTP sub-model was fitted jointly with the CFU sub-model to 727 TTP",
      "observations (Ayoun Alsoud 2023 Methods 2.1; Supplementary Table S1).",
      "TTP observations are right-censored at 42 days. The liquid-culture",
      "bacterial population is initialised from the total MTP bacterial load",
      "(covariate SPUTUM_BACT_ML); a correction factor scaling down the",
      "non-multiplying fraction was evaluated and not supported, so the full",
      "F + S + N sum is transferred. See the shared vignette and its Errata."
    )
  )

  ini({
    # =========================================================================
    # Liquid-culture (MGIT) growth and hazard parameters (Ayoun Alsoud 2023
    # Table 1 'TTP model' block). All estimated; time unit DAYS (time since
    # inoculation in liquid medium). No between-subject variability was
    # supported on the liquid-culture parameters.
    # =========================================================================
    lbmaxlc <- log(1.62e6); label("Liquid-culture system carrying capacity Bmax,lc; estimated (1/mL)") # Table 1 Bmax,lc = 1.62e6 (RSE 7.61%)
    lkgrow_liquid_culture <- log(0.22); label("Liquid-culture Gompertz growth rate kG,lc; estimated (1/day)") # Table 1 kG,lc = 0.22 (RSE 4.34%)
    lhscaler <- log(1.49e-6); label("Hazard scaler HS; multiplies the liquid-culture bacterial load to give the hazard; estimated (mL/day)") # Table 1 HS = 1.49e-6 (RSE 6.99%)

    # Placeholder residual on the survival output so the nlmixr2 likelihood
    # machinery accepts this forward-simulation time-to-event model (same
    # convention as the `sur` founding models, e.g. Hansson_2013_sunitinib_os).
    # Not a source-reported quantity.
    addSd_sur <- 0.001; label("Placeholder additive residual error on the survival-probability output; not from the source (unitless)")
  })

  model({
    bmaxlc <- exp(lbmaxlc)
    kgrow_liquid_culture <- exp(lkgrow_liquid_culture)
    hscaler <- exp(lhscaler)

    # Gompertz growth of the single liquid-culture bacterial population
    # (Ayoun Alsoud 2023 Eqs. 9-10). The culture starts at the transferred
    # total MTP bacterial load (covariate SPUTUM_BACT_ML) and grows toward
    # the liquid-culture carrying capacity bmaxlc.
    growthlc <- kgrow_liquid_culture * log(bmaxlc / blc)
    d/dt(blc) <- growthlc * blc
    blc(0) <- SPUTUM_BACT_ML

    # Hazard of a positive MGIT signal = total liquid-culture bacteria times
    # the hazard scaler (Eq. 6); cumulative hazard is its integral (Eq. 7);
    # the survival (probability of not yet observing a positive signal) is
    # exp(-cumulative hazard) (Eq. 8). TTP is read off the survival curve
    # (e.g. the median is where sur crosses 0.5), right-censored at 42 days.
    hazard <- blc * hscaler
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)

    sur ~ add(addSd_sur)
  })
}
