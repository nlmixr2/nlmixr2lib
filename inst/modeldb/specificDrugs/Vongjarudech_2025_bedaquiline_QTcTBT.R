Vongjarudech_2025_bedaquiline_QTcTBT <- function() {
  description <- "Population exposure-QTc pharmacodynamic model of the TB-specific time-varying heart-rate-corrected QT interval (QTcTBT, ms) during bedaquiline treatment in 429 adults with multidrug-resistant tuberculosis (TMC207-C208 and C209 phase IIb trials). This is the selected model: a time-on-treatment (secular) effect with individual variability but no systematic shift (the asymptotic magnitude is fixed to 0 with additive IIV), an Emax effect of the bedaquiline metabolite M2 plasma concentration, a two-harmonic (24 h and 12 h) additive circadian rhythm, and additive covariate effects on the QTc baseline (time-varying clofazimine and moxifloxacin coadministration, baseline serum calcium and potassium, female sex, Black race and age). No PK: individual M2 concentrations are supplied as a time-varying covariate from the Svensson 2016 bedaquiline/M2 population PK model. Log-normal IIV on the baseline and EC50, additive IIV on the time effect, and Box-Cox-transformed log-normal IIV on each of two additive residual-error components (a per-timepoint error and a per-ECG-replicate error)."
  reference <- paste(
    "Vongjarudech T, Dosne A-G, Remmerie B, Karlsson MO, Svensson EM.",
    "Establishing the Exposure-QT Relationship During Bedaquiline Treatment",
    "Using a Time-Varying Tuberculosis-Specific Correction Factor (QTcTBT).",
    "CPT Pharmacometrics Syst Pharmacol. 2025. doi:10.1002/psp4.70047.",
    sep = " "
  )
  vignette <- "Vongjarudech_2025_bedaquiline_QTc"
  paper_specific_etas <- c("eta_rbase_exp_max", "eta_re_add", "eta_re_repl")
  paper_specific_residual_sds <- c("addSdRepl")
  paper_specific_parameters <- c("addSdRepl")
  units <- list(
    time = "h",
    dosing = "(none; PD-only model driven by time after the start of treatment, clock time, and a per-record M2 concentration covariate)",
    concentration = "(observation QTcTBT is in ms; the exposure covariate CP_BEDAQUILINE_M2_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_BEDAQUILINE_M2_NGML = list(
      description = "Plasma concentration of the bedaquiline N-desmethyl metabolite M2 at the time of the ECG",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Vongjarudech 2025 supplied the individual M2 concentration predicted at each ECG time by the Svensson 2016 bedaquiline/M2 population PK model (Methods; reference 21), available here as modellib('Svensson_2016_bedaquiline') whose Cc_m2 output is in mg/L (multiply by 1000 for ng/mL). Drives the Emax M2 effect emax * CP_BEDAQUILINE_M2_NGML / (ec50 + CP_BEDAQUILINE_M2_NGML). Supplement S1 sets a missing value (-99) to 0, which is also the value for placebo-arm records.",
      source_name = "CONCM2"
    ),
    TCLOCK = list(
      description = "Clock time of day at the ECG, 0-24 h",
      units = "hour",
      type = "continuous",
      no_reference = paste(
        "Clock time sets the phase of a circadian cosine, which is periodic rather than a shift",
        "away from a reference level, so no value of the clock leaves the effect at one."
      ),
      reference_category = NULL,
      notes = "Time-varying per record. Drives the additive two-harmonic circadian term amp1 * cos(2*pi*(TCLOCK - tacro1)/24) + amp2 * cos(2*pi*(TCLOCK - tacro2)/12) (Vongjarudech 2025 Equation 2; Supplement S1 'CTIME'). Single ECGs up to an hour before the 8 AM dose, triplicate ECGs at 8 AM and 5 h after dose.",
      source_name = "CTIME"
    ),
    CONMED_CLOFAZIMINE = list(
      description = "Concomitant clofazimine coadministration indicator at the ECG time, 1 = used, 0 = not used",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying. Adds cov_conmed_clofazimine_rbase ms to the QTc baseline while clofazimine is coadministered (Vongjarudech 2025 Equation 4; Supplement S1 'CLOFA'). 24 of 429 subjects (C209) used clofazimine at some point.",
      source_name = "CLOFA"
    ),
    CONMED_MOXIFLOXACIN = list(
      description = "Concomitant moxifloxacin coadministration indicator at the ECG time, 1 = used, 0 = not used",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-varying. Adds cov_conmed_moxifloxacin_rbase ms to the QTc baseline while moxifloxacin is coadministered (Vongjarudech 2025 Equation 4; Supplement S1 'MOXI'). 9 of 429 subjects used moxifloxacin at some point.",
      source_name = "MOXI"
    ),
    CALCIUM = list(
      description = "Baseline serum calcium concentration",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters the QTc baseline linearly as cov_calcium_rbase * (CALCIUM - 2.440), centred at the 2.440 mmol/L modelling-dataset median (Vongjarudech 2025 Equation 4; Supplement S1 'CACOR2 - 2.440', with a missing value imputed to 2.440). Table 1 reports the overall median as 2.48 mmol/L and labels the units 'IU/L', which is a misprint for mmol/L.",
      source_name = "CACOR"
    ),
    POT = list(
      description = "Baseline serum potassium concentration",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters the QTc baseline linearly as cov_pot_rbase * (POT - 4.200), centred at the 4.200 mmol/L modelling-dataset median (Vongjarudech 2025 Equation 4; Supplement S1 'K2 - 4.200', with a missing value imputed to 4.200). Table 1 reports the overall median as 4.3 mmol/L.",
      source_name = "K"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Male is the reference. Vongjarudech 2025 Supplement S1 codes SEX 0 = male, 1 = female, which is SEXF directly. Adds cov_sexf_rbase ms to the QTc baseline for women (Equation 4).",
      source_name = "SEX"
    ),
    RACE_BLACK = list(
      description = "Black-race indicator, 1 = Black, 0 = non-Black",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Non-Black is the reference. Adds cov_race_black_rbase ms to the QTc baseline for Black subjects (Vongjarudech 2025 Equation 4). Supplement S1 derives it as 'IF(RACE.EQ.2) BLACK=1'; supply the canonical 0/1-coded RACE_BLACK column directly. 153 of 429 subjects are Black.",
      source_name = "RACE"
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Enters the QTc baseline linearly as cov_age_rbase * (AGE - 33), centred at the 33-year median (Vongjarudech 2025 Equation 4; Supplement S1 'AGE2 - 33', with a missing value imputed to 33).",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 429L,
    n_studies = 2L,
    n_observations = 18306L,
    age_range = "18-68 years",
    age_median = "33 years",
    weight_range = "30-113 kg",
    weight_median = "55 kg",
    sex_female_pct = 35,
    race_ethnicity = c(
      Black = 36,
      Asian = 24,
      "Caucasian or White" = 18,
      Other = 16,
      Hispanic = 7
    ),
    disease_state = "Adults with multidrug-resistant pulmonary tuberculosis (MDR-TB, pre-XDR-TB or XDR-TB) in the TMC207-C208 (two-stage, randomised, double-blind, placebo-controlled) and C209 (single-arm, open-label) phase IIb trials. Background anti-TB regimens largely excluded other QT-prolonging drugs.",
    dose_range = "Bedaquiline 400 mg once daily for 2 weeks (loading), then 200 mg three times weekly, or placebo, for 24 weeks (8 weeks in C208 stage 1), on top of an individualised MDR-TB background regimen.",
    regions = "Multicentre international (C208, C209); NCT00449644 and NCT00910871",
    notes = "Vongjarudech 2025 analysed 18,306 QT records from 429 subjects, the same data as the earlier exposure-QTcF analysis (Tanneau 2021, reference 17), from which this model structure was adapted. Single ECGs up to an hour before the 8 AM dose; triplicate ECGs at 8 AM and 5 h after dose (plus 36 h and 48 h post-dose at some C208 visits). QTcTBT = QT / RR^CF(t), CF(t) = 0.4081 - 0.0781 * (1 - exp(-log(2) * t / 7.74)), t in weeks after the start of treatment. NONMEM 7.5 FOCE-I; precision by sampling importance resampling. This is the selected QTcTBT model (time-on-treatment effect without systematic shift, Emax M2 effect)."
  )

  ini({
    # Vongjarudech 2025 Supplement S1 ($PRED) gives the structure; final
    # estimates are Table 2 column 'Time-on treatment effect without systematic
    # shift / QTcTBT'. (The $THETA block printed in Supplement S1 is the QTcTBT
    # systematic-shift variant and is used for structure only.)

    lrbase <- log(408)
    label("Typical QTcTBT baseline for a 33-year-old non-Black man at the median calcium and potassium (ms)") # Table 2 'QT baseline' QTcTBT no-shift = 408 (RSE 0.3%); Supplement S1 THETA(1)
    emax <- 23.9
    label("Maximal M2 effect on QTcTBT (ms)") # Table 2 'Emax M2' QTcTBT no-shift = 23.9 (RSE 16.9%); Supplement S1 THETA(2) 'Emax M2'
    lec50 <- log(789)
    label("M2 concentration giving half the maximal effect (ng/mL)") # Table 2 'EC50 M2' QTcTBT no-shift = 789 (RSE 28.1%); Supplement S1 THETA(3) 'EC50 M2'

    # Time-on-treatment (secular) effect: TEt = rbase_exp_max*(1-exp(-log(2)/thalf*weeks)).
    # In the selected QTcTBT model the asymptotic magnitude is fixed to 0 and
    # carries only additive IIV (no systematic shift).
    rbase_exp_max <- fixed(0)
    label("Asymptotic magnitude of the time-on-treatment QTcTBT shift, no systematic shift (ms)") # Table 2 'QTmax' QTcTBT no-shift = 0 FIX; Supplement S1 THETA(4)
    lrbase_exp_thalf <- log(18)
    label("Half-life of the time-on-treatment QTcTBT shift (week)") # Table 2 'Half-life QTmax' QTcTBT no-shift = 18 (RSE 48.1%); Supplement S1 THETA(5)

    # Additive two-harmonic circadian rhythm on QTcTBT (Equation 2).
    amp1 <- 1.73
    label("Amplitude of the 24 h circadian harmonic of QTcTBT (ms)") # Table 2 'A 24' QTcTBT no-shift = 1.73 (RSE 55.3%); Supplement S1 THETA(6) 'AMPLI24'
    tacro1 <- 5.68
    label("Acrophase of the 24 h circadian harmonic of QTcTBT (h)") # Table 2 'phi 24' QTcTBT no-shift = 5.68 (RSE 41.9%); Supplement S1 THETA(7) 'PEAK24'
    amp2 <- 1.18
    label("Amplitude of the 12 h circadian harmonic of QTcTBT (ms)") # Table 2 'A 12' QTcTBT no-shift = 1.18 (RSE 36.9%); Supplement S1 THETA(8) 'AMPLI12'
    tacro2 <- 4.1
    label("Acrophase of the 12 h circadian harmonic of QTcTBT (h)") # Table 2 'phi 12' QTcTBT no-shift = 4.1 (RSE 28.5%); Supplement S1 THETA(9) 'PEAK12'

    # Additive covariate effects on the QTc baseline (Equation 4).
    cov_conmed_clofazimine_rbase <- 10.2
    label("Additive effect of concomitant clofazimine on the QTcTBT baseline (ms)") # Table 2 'Clofazimine comedication use' QTcTBT no-shift = 10.2 (RSE 18.1%); Supplement S1 THETA(10)
    cov_conmed_moxifloxacin_rbase <- 2.06
    label("Additive effect of concomitant moxifloxacin on the QTcTBT baseline (ms)") # Table 2 'Moxifloxacin comedication use' QTcTBT no-shift = 2.06 (RSE 118%); Supplement S1 THETA(11)
    cov_calcium_rbase <- -4.79
    label("Additive effect of baseline serum calcium on the QTcTBT baseline, per mmol/L from 2.440 (ms/(mmol/L))") # Table 2 'Serum calcium' QTcTBT no-shift = -4.79 (RSE 49.7%); Supplement S1 THETA(12) 'CALCIUM'
    cov_pot_rbase <- -1.46
    label("Additive effect of baseline serum potassium on the QTcTBT baseline, per mmol/L from 4.200 (ms/(mmol/L))") # Table 2 'Serum potassium' QTcTBT no-shift = -1.46 (RSE 32.6%); Supplement S1 THETA(13) 'POTASSIUM'
    cov_sexf_rbase <- 8.52
    label("Additive effect of female sex on the QTcTBT baseline (ms)") # Table 2 'Sex (female vs. male)' QTcTBT no-shift = 8.52 (RSE 17.7%); Supplement S1 THETA(14) 'SEX'
    cov_race_black_rbase <- -6.51
    label("Additive effect of Black race on the QTcTBT baseline (ms)") # Table 2 'Race (black vs. non-black)' QTcTBT no-shift = -6.51 (RSE 22.9%); Supplement S1 THETA(15) 'BLACK'
    cov_age_rbase <- 0.346
    label("Additive effect of age on the QTcTBT baseline, per year from 33 (ms/year)") # Table 2 'Age' QTcTBT no-shift = 0.346 (RSE 17.6%); Supplement S1 THETA(18) 'AGE'

    # Box-Cox shape parameters of the two residual-error interindividual
    # random effects (Petersson 2009 form). Supplement S1 THETA(16)/THETA(17).
    boxcox_eta_re_add <- 4.1
    label("Box-Cox shape of the per-timepoint residual-error IIV (unitless)") # Table 2 'Box-Cox transformation of IIV RUV' QTcTBT no-shift = 4.1 (RSE 25.4%); Supplement S1 THETA(16)
    boxcox_eta_re_repl <- 0.789
    label("Box-Cox shape of the per-replicate residual-error IIV (unitless)") # Table 2 'Box-Cox transformation of IIV RUV replicates' QTcTBT no-shift = 0.789 (RSE 43.3%); Supplement S1 THETA(17)

    # IIV. Supplement S1 $OMEGA with Table 2 QTcTBT no-shift %CV / SD readouts.
    etalrbase ~ 0.0011553 # Table 2 'QT baseline' = 3.4% CV; log(1 + 0.034^2) = 0.0011553
    eta_rbase_exp_max ~ 265.1 # additive IIV on rbase_exp_max; Table 2 'QTmax' additive SD = 16.28 ms, 16.28^2 = 265.1
    etalec50 ~ 1.6397 # Supplement S1 $OMEGA 3 (log-normal on ec50); Table 2 'EC50 M2' = 203.8% CV = sqrt(exp(1.6397) - 1)
    eta_re_add ~ 0.043557 # log-normal IIV on the per-timepoint residual SD; Table 2 'RUV' = 21.1% CV
    eta_re_repl ~ 0.055547 # log-normal IIV on the per-replicate residual SD; Table 2 'RUV triplicates' = 23.9% CV

    addSd <- 8.02
    label("Per-timepoint additive residual error SD (ms)") # Table 2 'RUV additive' QTcTBT no-shift = 8.02 (RSE 1.9%); Supplement S1 $SIGMA 1 = 64.2486 -> sqrt = 8.02
    addSdRepl <- 7.38
    label("Per-replicate additive residual error SD (ms)") # Table 2 'RUV triplicates additive' QTcTBT no-shift = 7.38 (RSE 1.5%); Supplement S1 $SIGMA 2 = 54.3998 -> sqrt = 7.38
  })

  model({
    # Covariate reference (centring) values, Supplement S1.
    calcium_ref <- 2.440
    pot_ref <- 4.200
    age_ref <- 33

    # Baseline: TVBASEL = THETA(1) + covariate effects, then * exp(ETA(1)).
    # Covariate effects are inside the log-normal multiplier, per Supplement S1.
    tvbasel <- exp(lrbase) +
      cov_conmed_clofazimine_rbase * CONMED_CLOFAZIMINE +
      cov_conmed_moxifloxacin_rbase * CONMED_MOXIFLOXACIN +
      cov_calcium_rbase * (CALCIUM - calcium_ref) +
      cov_pot_rbase * (POT - pot_ref) +
      cov_sexf_rbase * SEXF +
      cov_race_black_rbase * RACE_BLACK +
      cov_age_rbase * (AGE - age_ref)
    basel <- tvbasel * exp(etalrbase)

    # Emax M2 effect (Equation 3). CP_BEDAQUILINE_M2_NGML = 0 for placebo.
    ec50 <- exp(lec50 + etalec50)
    m2eff <- emax * CP_BEDAQUILINE_M2_NGML / (ec50 + CP_BEDAQUILINE_M2_NGML)

    # Time-on-treatment effect (Equation 1). weeks on treatment = t (hours) / 168.
    # rbase_exp_max is fixed to 0 but carries additive IIV (no systematic shift).
    timw <- t / (24 * 7)
    thalf <- exp(lrbase_exp_thalf)
    timeff <- (rbase_exp_max + eta_rbase_exp_max) * (1 - exp(-log(2) / thalf * timw))

    # Additive two-harmonic circadian rhythm (Equation 2), driven by clock time.
    circ <- amp1 * cos(2 * pi * (TCLOCK - tacro1) / 24) +
      amp2 * cos(2 * pi * (TCLOCK - tacro2) / 12)

    # Full model (Equation 5).
    QTcTBT <- basel + m2eff + timeff + circ

    # Two additive residual components, each scaled by a Box-Cox-transformed
    # subject random effect (Supplement S1: Y = IPRED + EPS1*exp(ETAB3) +
    # EPS2*exp(ETAB4)). The per-timepoint error EPS1 is shared across the
    # triplicate readings of one timepoint in NONMEM; that within-timepoint
    # correlation is not represented here.
    phi_re_add <- (exp(eta_re_add)^boxcox_eta_re_add - 1) / boxcox_eta_re_add
    phi_re_repl <- (exp(eta_re_repl)^boxcox_eta_re_repl - 1) / boxcox_eta_re_repl
    sd_qtc <- sqrt((addSd * exp(phi_re_add))^2 + (addSdRepl * exp(phi_re_repl))^2)
    QTcTBT ~ add(sd_qtc)
  })
}
