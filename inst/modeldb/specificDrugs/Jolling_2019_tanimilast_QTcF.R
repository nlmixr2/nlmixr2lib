Jolling_2019_tanimilast_QTcF <- function() {
  description <- paste(
    "Oscillatory (three-harmonic cosine) concentration-QTc model for the",
    "inhaled phosphodiesterase-4 inhibitor tanimilast (CHF6001) in 122",
    "healthy adults from the pooled single- and multiple-ascending-dose",
    "parts of two phase I studies (first-in-human CCD-1006-PR-0048 and",
    "Extension CCD-06001AA1-08). The endpoint is the observed",
    "Fridericia-corrected QT interval (QTcF, ms): QTcF = rbase * (1 +",
    "cov_male_rbase * (1 - SEXF)) * (1 + cov_study_chf6001_ext_sad_rbase *",
    "STUDY_CHF6001_EXT_SAD) * (1 + sum of 24-, 12- and 6-h cosines with",
    "fractional amplitudes rbase_circ_famp1..3 and acrophases tacro1..3)",
    "+ slope * CP_TANIMILAST_NGML, with a 24-h mean baseline of 409 ms,",
    "males 3.33% shorter than females, the Extension single-ascending-dose",
    "part 3.83% longer, and a non-significant slope of 0.191 ms per ng/mL.",
    "Log-normal IIV on the baseline and on the first two amplitudes;",
    "additive residual SD 5.65 ms. PD-only model: the tanimilast plasma",
    "concentration is supplied as the time-varying covariate",
    "CP_TANIMILAST_NGML and the cosine clock is the time since the most",
    "recent dose, T_LASTDOSE. The companion prespecified linear",
    "mixed-effects DeltaQTcF model is Jolling_2019_tanimilast_dQTcF.R.",
    sep = " "
  )

  reference <- paste(
    "Jolling K, Abelo A, Luyckx N, Nandeuil MA, Govoni M, Cella M,",
    "Lindauer A. Concentration-QT Modeling Following Inhalation of the",
    "Novel Inhaled Phosphodiesterase-4 Inhibitor CHF6001 in Healthy",
    "Volunteers Shows an Absence of QT Prolongation. CPT Pharmacometrics",
    "Syst Pharmacol. 2019;8(7):460-468. doi:10.1002/psp4.12405.",
    sep = " "
  )

  vignette <- "Jolling_2019_tanimilast_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external tanimilast plasma-concentration covariate)",
    concentration = "(observation QTcF is the Fridericia-corrected QT interval in ms; driving covariate CP_TANIMILAST_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_TANIMILAST_NGML = list(
      description = "Instantaneous total tanimilast (CHF6001, parent) plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source. 0 in placebo periods.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Jolling 2019 reports concentrations and the slope per pg/mL; the model is written per ng/mL, so the Table 2 slope '0.191 x 10^-3 ms/pg/mL' becomes 0.191 ms/(ng/mL) with no change of digits.",
        "Observed concentration of the PK sample drawn just after each triplicate ECG extraction (Methods 'ECG collection'); highest observed 12.77 ng/mL."
      ),
      source_name = "CONC (pg/mL)"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = paste(
        "Code S2: 'IF(SEX.EQ.1) BASESEX=THETA(10)' with THETA(10) the fractional change in BASE for males (Table 2 '% difference in BASE for males' = -3.33), so the source SEX = 1 is male and SEXF = 1 - SEX.",
        "The model applies the male shift as (1 + cov_male_rbase * (1 - SEXF)); females (SEXF = 1) carry the reference baseline.",
        "All 74 first-in-human subjects were male; 12 of 48 Extension subjects were female (Table S1)."
      ),
      source_name = "SEX (1 = male)"
    ),
    STUDY_CHF6001_EXT_SAD = list(
      description = "Study-part indicator: 1 = record from the single-ascending-dose part of the Extension study CCD-06001AA1-08 (STU = 8 and PART = 1 in Code S2), 0 = any other study part.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (first-in-human study, or the Extension multiple-ascending-dose part)",
      notes = paste(
        "Captures the higher baseline QTcF of the Extension single-ascending-dose cohort (Table S1 mean 422.61 ms versus 398.6-408.7 ms in the other three parts).",
        "Results: 'estimating a 3.8% higher baseline QT interval in that study part'. Code S2 writes the factor as (1 - THETA(11)); the reported +3.83% is the shift in the direction the Results and Table S1 describe, so the model uses (1 + 0.0383) (see the vignette)."
      ),
      source_name = "STU = 8 and PART = 1"
    ),
    T_LASTDOSE = list(
      description = "Time since the most recent tanimilast or placebo dose (h); the clock of the three cosine harmonics.",
      units = "h",
      type = "continuous",
      no_reference = "An elapsed time since a dosing event, measured from zero; it has no reference level.",
      reference_category = NULL,
      notes = paste(
        "Code S2 evaluates the cosines on its $INPUT column TIME. The $INPUT names are positional, and the ninth column of the Data S1 excerpt is TSLD (time since last dose), so the code's TIME is the time since the last dose; this agrees with the Results ('time shift parameters relative to time after dose (TAD)') and with the 'Time since last dose' axis of Figure 2.",
        "In Data S1 it is the ACTUAL elapsed time (e.g. 0.52 h for the 0.5 h slot) and is negative on pre-dose records of the first dose of a period (e.g. -0.63 h). With twice-daily dosing it resets at the evening dose.",
        "Supplied as a column because the model carries no dosing records for rxode2's tad() to key off."
      ),
      source_name = "TIME in Code S2 = TSLD in Data S1"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Tested as a covariate and not retained ('did not improve the model fit significantly', Results 'Cosine model results'); no estimate reported."
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Tested as a covariate and not retained ('did not improve the model fit significantly', Results 'Cosine model results'); no estimate reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 122L,
    n_studies = 2L,
    n_observations = 1808L,
    age_range = "19-55 years (median 33.5)",
    weight_range = "52.4-118.0 kg (median 82.0)",
    sex_female_pct = 9.8,
    race_ethnicity = "not reported",
    disease_state = "Healthy volunteers.",
    dose_range = paste(
      "Inhaled tanimilast (CHF6001) dry powder: single doses 0.02-4.8 mg or",
      "placebo in crossover periods; multiple doses of 0.1-1.6 mg once daily",
      "for 7 days (first-in-human) or 1.2, 2 or 2.4 mg twice daily for 14",
      "days (Extension), or placebo, in parallel cohorts."
    ),
    regions = "not reported",
    notes = paste(
      "See Jolling_2019_tanimilast_dQTcF.R for the study description.",
      "The three-harmonic baseline was selected on the placebo data only; the drug effect was then added (linear slope retained although it improved the OFV by only 2.5 units).",
      "Fitted with NONMEM 7.3 (FOCE-I)."
    )
  )

  ini({
    # Jolling 2019 Results 'Cosine model results' equations and Code S2
    # (final COS model). All values are the Table 2 final estimates; Code S2
    # carries initial estimates only.

    lrbase <- log(409)
    label("24-h average baseline QTcF BASE in a female outside the Extension SAD part (ms)")
    # Table 2 'BASE (ms)' = 409 (SE 3.28)

    rbase_circ_famp1 <- 0.00401
    label("Fractional amplitude AMP of the 24-h cosine on the baseline (fraction)")
    # Table 2 'AMP' = 0.00401 (SE 0.00106)

    tacro1 <- fixed(0)
    label("Acrophase PIK of the 24-h cosine, hours after the most recent dose (h)")
    # Table 2 'PIK (h)' = 0 (fixed); Results 'estimated to be close to zero and was therefore fixed to zero'

    rbase_circ_famp2 <- 0.0137
    label("Fractional amplitude AMP2 of the 12-h cosine on the baseline (fraction)")
    # Table 2 'AMP2' = 0.0137 (SE 0.00591)

    tacro2 <- 10.6
    label("Acrophase PIK2 of the 12-h cosine, hours after the most recent dose (h)")
    # Table 2 'PIK2 (h)' = 10.6 (SE 0.273)

    rbase_circ_famp3 <- 0.00641
    label("Fractional amplitude AMP3 of the 6-h cosine on the baseline (fraction)")
    # Table 2 'AMP3' = 0.00641 (SE 0.00588)

    tacro3 <- 21.3
    label("Acrophase PIK3 of the 6-h cosine, hours after the most recent dose (h)")
    # Table 2 'PIK3 (h)' = 21.3 (SE 0.0976)

    slope <- 0.191
    label("Linear concentration-QTcF slope SL (ms/(ng/mL))")
    # Table 2 'Slope (10-3 ms/pg/mL)' = 0.191 (SE 0.228) = 0.191 ms per ng/mL

    cov_male_rbase <- -0.0333
    label("Fractional change in BASE for males, ThetaSEX (fraction)")
    # Table 2 '% difference in BASE for males' = -3.33 (SE 0.848)

    cov_study_chf6001_ext_sad_rbase <- 0.0383
    label("Fractional change in BASE in the Extension single-ascending-dose part, ThetaSTUPART (fraction)")
    # Table 2 '% difference in BASE for SAD in Extension' = 3.83 (SE 1.12)

    # Log-normal IIV. Table 2 footnote c: CV = 100 * sqrt(exp(variance) - 1),
    # so variance = log(1 + (CV/100)^2).
    etalrbase ~ 0.00107526 # Table 2 'IIV BASE (CV%)' = 3.28 -> log(1 + 0.0328^2)
    etarbase_circ_famp1 ~ 0.47621 # Table 2 'IIV AMP (CV%)' = 78.1 -> log(1 + 0.781^2)
    etarbase_circ_famp2 ~ 0.0403825 # Table 2 'IIV AMP2 (CV%)' = 20.3 -> log(1 + 0.203^2)

    addSd <- 5.65
    label("Additive residual error SD on QTcF (ms)")
    # Table 2 'Residual error, SD (ms)' = 5.65 (SE 0.149)
  })

  model({
    # Individual baseline with the multiplicative covariate factors
    # (Results equation; Code S2 BASECOV).
    rbase <- exp(lrbase + etalrbase) *
      (1 + cov_male_rbase * (1 - SEXF)) *
      (1 + cov_study_chf6001_ext_sad_rbase * STUDY_CHF6001_EXT_SAD)

    famp1 <- rbase_circ_famp1 * exp(etarbase_circ_famp1)
    famp2 <- rbase_circ_famp2 * exp(etarbase_circ_famp2)
    famp3 <- rbase_circ_famp3

    # Three-harmonic diurnal baseline with periods 24, 12 and 6 h on the
    # time since the most recent dose (Code S2 TIME = Data S1 TSLD).
    circ <- famp1 * cos(2 * pi * (T_LASTDOSE - tacro1) / 24) +
      famp2 * cos(2 * pi * (T_LASTDOSE - tacro2) / 12) +
      famp3 * cos(2 * pi * (T_LASTDOSE - tacro3) / 6)
    qtcf_base <- rbase * (1 + circ)

    # Observed QTcF (ms) with a linear drug effect
    QTcF <- qtcf_base + slope * CP_TANIMILAST_NGML
    QTcF ~ add(addSd)
  })
}
