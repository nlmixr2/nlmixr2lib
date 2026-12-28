Vongjarudech_2025_bedaquiline_QTcF <- function() {
  description <- "Population exposure-QTc pharmacodynamic model of the Fridericia-corrected QT interval (QTcF, ms) during bedaquiline treatment in 429 adults with multidrug-resistant tuberculosis (TMC207-C208 and C209 phase IIb trials). This is the recommended QTcF comparator: a time-on-treatment (secular) effect with a systematic shift and individual variability, an Emax effect of the bedaquiline metabolite M2 plasma concentration, a two-harmonic (24 h and 12 h) additive circadian rhythm, and additive covariate effects on the QTc baseline (time-varying clofazimine and moxifloxacin coadministration, baseline serum calcium and potassium, female sex, Black race and age). Because QTcF does not remove the heart-rate-driven secular trend, a systematic time-on-treatment shift is needed, unlike the companion QTcTBT model. No PK: individual M2 concentrations are supplied as a time-varying covariate from the Svensson 2016 bedaquiline/M2 population PK model. Log-normal IIV on the baseline and EC50, additive IIV on the time effect, and Box-Cox-transformed log-normal IIV on each of two additive residual-error components (a per-timepoint error and a per-ECG-replicate error)."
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
    concentration = "(observation QTcF is in ms; the exposure covariate CP_BEDAQUILINE_M2_NGML is in ng/mL)"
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
    notes = "Vongjarudech 2025 analysed 18,306 QT records from 429 subjects, the same data as the earlier exposure-QTcF analysis (Tanneau 2021, reference 17), from which this model structure was adapted. Single ECGs up to an hour before the 8 AM dose; triplicate ECGs at 8 AM and 5 h after dose (plus 36 h and 48 h post-dose at some C208 visits). QTcF = QT / RR^(1/3). NONMEM 7.5 FOCE-I; precision by sampling importance resampling. This is the QTcF model with a time-on-treatment effect and a systematic shift (Emax M2 effect), the recommended QTcF form when QTcTBT cannot be used."
  )

  ini({
    # Vongjarudech 2025 Supplement S1 ($PRED) gives the structure; final
    # estimates are Table 2 column 'Time-on treatment effect with systematic
    # shift / QTcF'.

    lrbase <- log(401)
    label("Typical QTcF baseline for a 33-year-old non-Black man at the median calcium and potassium (ms)") # Table 2 'QT baseline' QTcF with-shift = 401 (RSE 0.3%); Supplement S1 THETA(1)
    emax <- 27.6
    label("Maximal M2 effect on QTcF (ms)") # Table 2 'Emax M2' QTcF with-shift = 27.6 (RSE 15.2%); Supplement S1 THETA(2) 'Emax M2'
    lec50 <- log(799)
    label("M2 concentration giving half the maximal effect (ng/mL)") # Table 2 'EC50 M2' QTcF with-shift = 799 (RSE 26.8%); Supplement S1 THETA(3) 'EC50 M2'

    # Time-on-treatment (secular) effect with a systematic shift:
    # TEt = rbase_exp_max*(1-exp(-log(2)/thalf*weeks)).
    rbase_exp_max <- 6.65
    label("Asymptotic magnitude of the time-on-treatment QTcF shift (ms)") # Table 2 'QTmax' QTcF with-shift = 6.65 (RSE 11.6%); Supplement S1 THETA(4)
    lrbase_exp_thalf <- log(7.35)
    label("Half-life of the time-on-treatment QTcF shift (week)") # Table 2 'Half-life QTmax' QTcF with-shift = 7.35 (RSE 20.1%); Supplement S1 THETA(5)

    # Additive two-harmonic circadian rhythm on QTcF (Equation 2).
    amp1 <- 2.78
    label("Amplitude of the 24 h circadian harmonic of QTcF (ms)") # Table 2 'A 24' QTcF with-shift = 2.78 (RSE 42.8%); Supplement S1 THETA(6) 'AMPLI24'
    tacro1 <- 4.88
    label("Acrophase of the 24 h circadian harmonic of QTcF (h)") # Table 2 'phi 24' QTcF with-shift = 4.88 (RSE 25.6%); Supplement S1 THETA(7) 'PEAK24'
    amp2 <- 1.45
    label("Amplitude of the 12 h circadian harmonic of QTcF (ms)") # Table 2 'A 12' QTcF with-shift = 1.45 (RSE 26.8%); Supplement S1 THETA(8) 'AMPLI12'
    tacro2 <- 4.49
    label("Acrophase of the 12 h circadian harmonic of QTcF (h)") # Table 2 'phi 12' QTcF with-shift = 4.49 (RSE 23.2%); Supplement S1 THETA(9) 'PEAK12'

    # Additive covariate effects on the QTc baseline (Equation 4).
    cov_conmed_clofazimine_rbase <- 10.8
    label("Additive effect of concomitant clofazimine on the QTcF baseline (ms)") # Table 2 'Clofazimine comedication use' QTcF with-shift = 10.8 (RSE 17.1%); Supplement S1 THETA(10)
    cov_conmed_moxifloxacin_rbase <- 3.06
    label("Additive effect of concomitant moxifloxacin on the QTcF baseline (ms)") # Table 2 'Moxifloxacin comedication use' QTcF with-shift = 3.06 (RSE 79.4%); Supplement S1 THETA(11)
    cov_calcium_rbase <- -9.37
    label("Additive effect of baseline serum calcium on the QTcF baseline, per mmol/L from 2.440 (ms/(mmol/L))") # Table 2 'Serum calcium' QTcF with-shift = -9.37 (RSE 25.9%); Supplement S1 THETA(12) 'CALCIUM'
    cov_pot_rbase <- -1.27
    label("Additive effect of baseline serum potassium on the QTcF baseline, per mmol/L from 4.200 (ms/(mmol/L))") # Table 2 'Serum potassium' QTcF with-shift = -1.27 (RSE 37.6%); Supplement S1 THETA(13) 'POTASSIUM'
    cov_sexf_rbase <- 6.81
    label("Additive effect of female sex on the QTcF baseline (ms)") # Table 2 'Sex (female vs. male)' QTcF with-shift = 6.81 (RSE 22.6%); Supplement S1 THETA(14) 'SEX'
    cov_race_black_rbase <- -7.25
    label("Additive effect of Black race on the QTcF baseline (ms)") # Table 2 'Race (black vs. non-black)' QTcF with-shift = -7.25 (RSE 21.1%); Supplement S1 THETA(15) 'BLACK'
    cov_age_rbase <- 0.335
    label("Additive effect of age on the QTcF baseline, per year from 33 (ms/year)") # Table 2 'Age' QTcF with-shift = 0.335 (RSE 18.6%); Supplement S1 THETA(18) 'AGE'

    # Box-Cox shape parameters of the two residual-error interindividual
    # random effects (Petersson 2009 form). Supplement S1 THETA(16)/THETA(17).
    boxcox_eta_re_add <- 3.98
    label("Box-Cox shape of the per-timepoint residual-error IIV (unitless)") # Table 2 'Box-Cox transformation of IIV RUV' QTcF with-shift = 3.98 (RSE 24.0%); Supplement S1 THETA(16)
    boxcox_eta_re_repl <- 0.824
    label("Box-Cox shape of the per-replicate residual-error IIV (unitless)") # Table 2 'Box-Cox transformation of IIV RUV replicates' QTcF with-shift = 0.824 (RSE 40.5%); Supplement S1 THETA(17)

    # IIV. Supplement S1 $OMEGA with Table 2 QTcF with-shift %CV / SD readouts.
    etalrbase ~ 0.0012952 # Table 2 'QT baseline' = 3.6% CV = sqrt(exp(0.0012952) - 1)
    eta_rbase_exp_max ~ 98.4064 # additive IIV on rbase_exp_max; Table 2 'QTmax' additive SD = 9.92 ms, 9.92^2 = 98.4064
    etalec50 ~ 1.5299 # log-normal on ec50; Table 2 'EC50 M2' = 190.2% CV = sqrt(exp(1.5299) - 1)
    eta_re_add ~ 0.046013 # log-normal IIV on the per-timepoint residual SD; Table 2 'RUV' = 21.7% CV
    eta_re_repl ~ 0.057369 # log-normal IIV on the per-replicate residual SD; Table 2 'RUV triplicates' = 24.3% CV

    addSd <- 8.25
    label("Per-timepoint additive residual error SD (ms)") # Table 2 'RUV additive' QTcF with-shift = 8.25 (RSE 1.8%)
    addSdRepl <- 6.87
    label("Per-replicate additive residual error SD (ms)") # Table 2 'RUV triplicates additive' QTcF with-shift = 6.87 (RSE 1.5%)
  })

  model({
    # Covariate reference (centring) values, Supplement S1.
    calcium_ref <- 2.440
    pot_ref <- 4.200
    age_ref <- 33

    # Baseline: TVBASEL = THETA(1) + covariate effects, then * exp(ETA(1)).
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
    timw <- t / (24 * 7)
    thalf <- exp(lrbase_exp_thalf)
    timeff <- (rbase_exp_max + eta_rbase_exp_max) * (1 - exp(-log(2) / thalf * timw))

    # Additive two-harmonic circadian rhythm (Equation 2), driven by clock time.
    circ <- amp1 * cos(2 * pi * (TCLOCK - tacro1) / 24) +
      amp2 * cos(2 * pi * (TCLOCK - tacro2) / 12)

    # Full model (Equation 5).
    QTcF <- basel + m2eff + timeff + circ

    # Two additive residual components, each scaled by a Box-Cox-transformed
    # subject random effect (Supplement S1: Y = IPRED + EPS1*exp(ETAB3) +
    # EPS2*exp(ETAB4)). The per-timepoint error EPS1 is shared across the
    # triplicate readings of one timepoint in NONMEM; that within-timepoint
    # correlation is not represented here.
    phi_re_add <- (exp(eta_re_add)^boxcox_eta_re_add - 1) / boxcox_eta_re_add
    phi_re_repl <- (exp(eta_re_repl)^boxcox_eta_re_repl - 1) / boxcox_eta_re_repl
    sd_qtc <- sqrt((addSd * exp(phi_re_add))^2 + (addSdRepl * exp(phi_re_repl))^2)
    QTcF ~ add(sd_qtc)
  })
}
