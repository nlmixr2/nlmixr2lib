vanBeek_2022_bedaquiline_QTcF <- function() {
  description <- paste(
    "Semi-mechanistic concentration-QTcF model for the M2 metabolite of",
    "bedaquiline in 170 adults treated for rifampicin-resistant tuberculosis",
    "in the prospective observational PROBeX cohort (South Africa).",
    "van Beek 2022 re-estimated, with the original estimates as informative",
    "priors, the QTcF model structure first developed by Tanneau 2021",
    "(reference 5 in the paper). The absolute Fridericia-corrected QT interval",
    "(QTcF, ms) is the sum of a typical baseline, a saturating effect of time",
    "on bedaquiline treatment, a two-harmonic (24 h + 12 h) circadian",
    "oscillation, an Emax effect of the M2 plasma concentration, and additive",
    "shifts for concomitant clofazimine and moxifloxacin:",
    "QTcF = QTcF0_i + QTmax_i*(1 - exp(-ln2/T0.5 * TIMW))",
    "+ A24*cos(2*pi*(CTIME - phi24)/24) + A12*cos(2*pi*(CTIME - phi12)/12)",
    "+ Emax*C_M2/(EC50_i + C_M2),",
    "where the baseline QTcF0_i carries additive covariate deviations for",
    "serum calcium, serum potassium, age, female sex and Black race.",
    "This is a PD-only model: the M2 plasma concentration enters as the",
    "time-varying covariate CP_BEDAQUILINE_M2_NGML (ng/mL), because the",
    "paper fixes the bedaquiline/M2 population PK from a previously published",
    "model (Svensson 2016, reference 13) and only computes individual",
    "predicted M2 concentrations from it. Users wishing to drive the PD model",
    "from a simulated PK source must supply their own M2 concentration",
    "trajectory. Interindividual variability sits on the baseline QTcF, on",
    "EC50 (very large, 288% CV) and on the time effect QTmax. Model time is",
    "weeks on bedaquiline treatment.",
    sep = " "
  )

  reference <- paste(
    "van Beek SW, Tanneau L, Meintjes G, Wasserman S, Gandhi NR, Campbell A,",
    "Viljoen CA, Wiesner L, Aarnoutse R, Maartens G, Brust JCM, Svensson EM.",
    "Model-Predicted Impact of ECG Monitoring Strategies During Bedaquiline",
    "Treatment. Open Forum Infect Dis. 2022;9(9):ofac372.",
    "doi:10.1093/ofid/ofac372.",
    "QTcF model structure from Tanneau L et al., CPT Pharmacometrics Syst",
    "Pharmacol 2021;10:1538-49 (doi:10.1002/psp4.12722); bedaquiline/M2",
    "population PK driving the concentration covariate from Svensson EM et",
    "al., CPT Pharmacometrics Syst Pharmacol 2016;5:682-91",
    "(doi:10.1002/psp4.12147).",
    sep = " "
  )

  vignette <- "vanBeek_2022_bedaquiline_QTcF"

  units <- list(
    time = "weeks (time on bedaquiline treatment; drives the saturating time effect)",
    dosing = "(none; PD-only model fed by an external M2 plasma-concentration covariate)",
    concentration = paste(
      "observation QTcF is the absolute Fridericia-corrected QT interval (ms);",
      "driving covariate CP_BEDAQUILINE_M2_NGML is in ng/mL"
    )
  )

  covariateData <- list(
    CP_BEDAQUILINE_M2_NGML = list(
      description = paste(
        "Instantaneous plasma concentration of the M2 metabolite of",
        "bedaquiline at the time of each QTcF observation, supplied as a",
        "time-varying covariate from an upstream bedaquiline/M2 population-PK",
        "source. Drives the Emax concentration-QTcF term",
        "Emax * CP_BEDAQUILINE_M2_NGML / (EC50 + CP_BEDAQUILINE_M2_NGML)."
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. In van Beek 2022 the M2 concentration was",
        "the individual model-predicted M2 plasma concentration from the",
        "Svensson 2016 bedaquiline/M2 population-PK model (paper reference 13),",
        "estimated with the NONMEM MAXEVAL=0 POSTHOC option against the PROBeX",
        "PK data; no new PK was fitted in this analysis.",
        "The EC50 is reported in ng/mL (van Beek 2022 Table 2), so the covariate",
        "is supplied in ng/mL with no in-model rescaling.",
        "Reference values observed: the predicted median M2 concentration at",
        "ECG time points for PROBeX participants not receiving lopinavir/ritonavir",
        "was 142 ng/mL (van Beek 2022 Results), well below the typical EC50 of",
        "844 ng/mL; the two phase-II studies behind the original model had a",
        "median of 224 ng/mL.",
        "Set to 0 outside the drug-exposure window (the Emax term then collapses",
        "to 0)."
      ),
      source_name = "model-predicted M2 plasma concentration (Conc_M2 in Tanneau 2021 Eq. 10)"
    ),
    TCLOCK = list(
      description = paste(
        "Wall-clock time of day at each QTcF record, in decimal hours (0-24).",
        "Feeds the two-harmonic circadian oscillation of the QTcF baseline."
      ),
      units = "h",
      type = "continuous",
      no_reference = "Clock time of day inside the argument of a cosine rhythm; a circadian phase, not a covariate relative to a reference.",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. The circadian term is",
        "A24*cos(2*pi*(TCLOCK - phi24)/24) + A12*cos(2*pi*(TCLOCK - phi12)/12)",
        "(Tanneau 2021 Eq. 9), with acrophases phi24 and phi12 estimated as",
        "clock hours. Supply the local clock hour of each record; the periodic",
        "functions make TCLOCK and TCLOCK modulo 24 interchangeable.",
        "Distinct from the model time axis, which is weeks on treatment."
      ),
      source_name = "CTIME (clock time; Tanneau 2021 Eq. 9)"
    ),
    CALCIUM = list(
      description = "Serum (or plasma) calcium concentration at the QTcF record.",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the baseline QTcF as an additive deviation from the median,",
        "cov_calcium_rbase * (CALCIUM - 2.4), with cov_calcium_rbase FIXED at",
        "-8.74 ms per mmol/L (van Beek 2022 Table 2, 'Calcium, ms per mmol/L',",
        "fixed from the Tanneau 2021 prior). Lower calcium lengthens QTcF.",
        "Calcium was NOT measured in the PROBeX study; van Beek 2022 simulated",
        "it from a lognormal distribution based on the data used to build the",
        "original QTcF model. The centring median is not printed in either",
        "on-disk source (it lives in the Tanneau 2021 supplement), so the",
        "rounded physiological standard 2.4 mmol/L (normal total serum calcium)",
        "is used; the deviation term is 0 at the median, so the typical-value",
        "prediction does not depend on it. See the model-file comment and the",
        "vignette Assumptions section."
      ),
      source_name = "Calcium (Ca in Tanneau 2021 Eq. 11)"
    ),
    POT = list(
      description = "Serum (or plasma) potassium concentration at the QTcF record.",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the baseline QTcF as an additive deviation from the median,",
        "cov_pot_rbase * (POT - 4.3), with cov_pot_rbase = -1.49 ms per mmol/L",
        "(van Beek 2022 Table 2, 'Potassium, ms per mmol/L'). Lower potassium",
        "lengthens QTcF. Centring median 4.3 mmol/L is the PROBeX baseline",
        "median (van Beek 2022 Table 1)."
      ),
      source_name = "Potassium (K in Tanneau 2021 Eq. 11)"
    ),
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the baseline QTcF as an additive deviation from the median,",
        "cov_age_rbase * (AGE - 33), with cov_age_rbase = 0.388 ms per year",
        "(van Beek 2022 Table 2, 'Age, ms per year'). Older age lengthens QTcF.",
        "Centring median 33 years is the PROBeX baseline median",
        "(van Beek 2022 Table 1)."
      ),
      source_name = "Age (Tanneau 2021 Eq. 11)"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Additive shift on the baseline QTcF, cov_sexf_rbase * SEXF, with",
        "cov_sexf_rbase = 7.16 ms (van Beek 2022 Table 2, 'Female, ms'). Female",
        "sex lengthens QTcF."
      ),
      source_name = "Female (SexFemale in Tanneau 2021 Eq. 11)"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator (1 = Black, 0 = other).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = paste(
        "Additive shift on the baseline QTcF, cov_race_black_rbase * RACE_BLACK,",
        "with cov_race_black_rbase = -5.2 ms (van Beek 2022 Table 2, 'Black race,",
        "ms'). Black race shortens QTcF. 82% of the PROBeX cohort was Black",
        "(van Beek 2022 Table 1)."
      ),
      source_name = "Black race (RaceBlack in Tanneau 2021 Eq. 11)"
    ),
    CONMED_CLOFAZIMINE = list(
      description = "Concomitant clofazimine indicator (1 = receiving clofazimine, 0 = not).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant clofazimine)",
      notes = paste(
        "Additive shift on the baseline QTcF,",
        "cov_conmed_clofazimine_rbase * CONMED_CLOFAZIMINE, with",
        "cov_conmed_clofazimine_rbase = 11.4 ms (van Beek 2022 Table 2,",
        "'Clofazimine, ms'), modelled as a step function (Tanneau 2021). 98% of",
        "the PROBeX cohort received clofazimine. The paper notes this effect is",
        "smaller than expected because clofazimine accumulation over time was",
        "not separable from the time-on-treatment effect."
      ),
      source_name = "Clofazimine (CLOFA step function; Tanneau 2021 Eq. 8)"
    ),
    CONMED_MOXIFLOXACIN = list(
      description = "Concomitant moxifloxacin indicator (1 = receiving moxifloxacin, 0 = not).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant moxifloxacin)",
      notes = paste(
        "Additive shift on the baseline QTcF,",
        "cov_conmed_moxifloxacin_rbase * CONMED_MOXIFLOXACIN, with",
        "cov_conmed_moxifloxacin_rbase = 3.06 ms (van Beek 2022 Table 2,",
        "'Moxifloxacin, ms'), modelled as a step function (Tanneau 2021). In",
        "PROBeX, moxifloxacin was present at about one quarter of ECG times,",
        "only at pre-treatment measurements; participants were switched to",
        "levofloxacin per standard of care."
      ),
      source_name = "Moxifloxacin (MOXI step function; Tanneau 2021 Eq. 8)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 170L,
    n_studies = 1L,
    age_range = "median 33 years (IQR 28-41)",
    weight_range = "median baseline total body weight 56 kg (IQR 49-63)",
    sex_female_pct = 54,
    race_ethnicity = c(Black = 82, Mixed = 16, White = 1),
    disease_state = paste(
      "Adults starting bedaquiline-containing regimens for rifampicin-resistant",
      "(multidrug- and extensively drug-resistant) tuberculosis in the",
      "prospective observational PROBeX cohort, Western Cape, South Africa",
      "(2016-2020). 62% were living with HIV and received nevirapine- or",
      "lopinavir/ritonavir-based antiretroviral therapy. Individuals with a",
      "baseline QTcF > 450 ms were excluded from PROBeX."
    ),
    dose_range = paste(
      "Bedaquiline 400 mg once daily for 2 weeks, then 200 mg three times",
      "weekly for 22 weeks (6-month bedaquiline course); typically combined",
      "with linezolid, clofazimine, levofloxacin, ethionamide, terizidone and",
      "pyrazinamide."
    ),
    regions = "South Africa",
    notes = paste(
      "170 of 195 PROBeX participants met the modelling-inclusion criteria",
      "(available bedaquiline and M2 concentrations, known bedaquiline start",
      "day, ECG results), providing 1131 bedaquiline/M2 plasma concentrations",
      "and 1702 QTcF measurements (van Beek 2022 Table 1).",
      "ECGs were recorded before treatment and at months 1, 2 and 6, in",
      "triplicate (>= 5 min apart); QT was measured manually by one cardiologist",
      "and corrected by Fridericia's formula (QTcF = QT / RR^(1/3)).",
      "The QTcF model parameters were estimated in NONMEM 7.4 by FOCE-I using",
      "the PRIOR subroutine, with the Tanneau 2021 final estimates as",
      "informative priors for all fixed and random parameters except the",
      "residual errors (van Beek 2022 Table 2 reports both the estimated and",
      "the prior values; this model uses the estimated column).",
      "Baseline covariate medians used for centring: potassium 4.3 mmol/L and",
      "age 33 years (PROBeX Table 1 medians); serum calcium was not measured in",
      "PROBeX and was simulated from a lognormal distribution, so its centring",
      "median is taken as the rounded physiological standard 2.4 mmol/L",
      "(documented in the vignette Assumptions)."
    )
  )

  ini({
    # ================================================================
    # QTcF model structure from Tanneau 2021 (van Beek 2022 reference
    # 5), re-estimated by van Beek 2022 with the Tanneau estimates as
    # informative priors. All values below are from van Beek 2022
    # Table 2, 'Estimated Value (RSE%)' column (NOT the 'Prior Value'
    # column). Full QTcF equation (Tanneau 2021 Eq. 8):
    #   QTcF = QTcF0_i + TE + CIRC + DE
    #   TE   = QTmax_i * (1 - exp(-ln2/T0.5 * TIMW))          (Eq. 5)
    #   CIRC = A24*cos(2pi(CTIME-phi24)/24)
    #        + A12*cos(2pi(CTIME-phi12)/12)                   (Eq. 9)
    #   DE   = Emax * C_M2 / (EC50_i + C_M2)                  (Eq. 10)
    #   QTcF0_i = QTcF0 + theta_Ca*(Ca - Ca_med)
    #           + theta_K*(K - K_med) + theta_Age*(Age - Age_med)
    #           + theta_Female*SexF + theta_Black*RaceBlack
    #           + CLOFA + MOXI                                (Eq. 11 + 8)
    # ================================================================

    # ---- Baseline QTcF (log scale; exponential IIV) ----
    lrbase <- log(400)
    label("Typical baseline QTcF interval QTcF0 (ms)")
    # van Beek 2022 Table 2, Baseline 'QTcF0, ms' = 400 (RSE 0.6%).

    # ---- M2 drug effect (Emax) ----
    lemax <- log(28.5)
    label("Maximum M2 effect on QTcF Emax (ms)")
    # van Beek 2022 Table 2, M2 effect 'Emax, ms' = 28.5 (RSE 14.8%).
    lec50 <- log(844)
    label("M2 concentration giving half of Emax EC50 (ng/mL)")
    # van Beek 2022 Table 2, M2 effect 'EC50, ng/mL' = 844 (RSE 29%).

    # ---- Time-on-treatment effect (saturating; negative exponential) ----
    # QTmax is carried on the LINEAR scale because its IIV is PROPORTIONAL,
    # not exponential (van Beek 2022 Table 2 footnote a), and the proportional
    # SD (1.679) exceeds the typical value so individual time effects can be
    # negative -- a log-normal eta cannot represent that. Same reasoning as the
    # linear-scale slope in Mukker_2026_tuvusertib_QTcF.R.
    qtmax <- 7.6
    label("Maximum effect of time on treatment on QTcF QTmax (ms)")
    # van Beek 2022 Table 2, Time effect 'QTmax, ms' = 7.6 (RSE 9.3%).
    lthalf_qt <- log(6.87)
    label("Time to reach half of the maximum time effect T0.5 (week)")
    # van Beek 2022 Table 2, Time effect 'T1/2, wk' = 6.87 (RSE 13.9%);
    # footnote: time at which half of the maximum time effect is reached.

    # ---- Circadian oscillation (two harmonics, absolute amplitudes) ----
    lamp1 <- log(3.05)
    label("Amplitude of the 24 h circadian oscillation on QTcF A24 (ms)")
    # van Beek 2022 Table 2, Circadian 'Amplitude24, ms' = 3.05 (RSE 51.5%).
    ltacro1 <- log(4.61)
    label("Acrophase of the 24 h circadian oscillation phi24; clock time (h)")
    # van Beek 2022 Table 2, Circadian 'Acrophase24, h' = 4.61 (RSE 42.7%).
    lamp2 <- log(1.71)
    label("Amplitude of the 12 h circadian oscillation A12 (ms)")
    # van Beek 2022 Table 2, Circadian 'Amplitude12, ms' = 1.71 (RSE 24.7%).
    ltacro2 <- log(4.29)
    label("Acrophase of the 12 h circadian oscillation phi12; clock time (h)")
    # van Beek 2022 Table 2, Circadian 'Acrophase12, h' = 4.29 (RSE 29.6%).

    # ---- Comedication step effects on baseline QTcF (additive, ms) ----
    cov_conmed_clofazimine_rbase <- 11.4
    label("Additive effect of concomitant clofazimine on baseline QTcF (ms)")
    # van Beek 2022 Table 2, Comedication 'Clofazimine, ms' = 11.4 (RSE 11.5%).
    cov_conmed_moxifloxacin_rbase <- 3.06
    label("Additive effect of concomitant moxifloxacin on baseline QTcF (ms)")
    # van Beek 2022 Table 2, Comedication 'Moxifloxacin, ms' = 3.06 (RSE 63.7%).

    # ---- Covariate effects on baseline QTcF (additive, deviation from median) ----
    cov_calcium_rbase <- fixed(-8.74)
    label("Additive effect of serum calcium on baseline QTcF, per mmol/L deviation (ms/(mmol/L))")
    # van Beek 2022 Table 2, Covariate effects 'Calcium, ms per mmol/L' =
    # -8.74 FIXED (prior RSE 28.3%); per unit deviation from the median.
    cov_pot_rbase <- -1.49
    label("Additive effect of serum potassium on baseline QTcF, per mmol/L deviation (ms/(mmol/L))")
    # van Beek 2022 Table 2, Covariate effects 'Potassium, ms per mmol/L' =
    # -1.49 (RSE 29.5%); per unit deviation from the median.
    cov_sexf_rbase <- 7.16
    label("Additive effect of female sex on baseline QTcF (ms)")
    # van Beek 2022 Table 2, Covariate effects 'Female, ms' = 7.16 (RSE 18.2%).
    cov_race_black_rbase <- -5.2
    label("Additive effect of Black race on baseline QTcF (ms)")
    # van Beek 2022 Table 2, Covariate effects 'Black race, ms' = -5.2 (RSE 26%).
    cov_age_rbase <- 0.388
    label("Additive effect of age on baseline QTcF, per year deviation (ms/year)")
    # van Beek 2022 Table 2, Covariate effects 'Age, ms per year' = 0.388
    # (RSE 13.9%); per unit deviation from the median.

    # ---- Interindividual variability ----
    etalrbase ~ 0.001444
    # van Beek 2022 Table 2, Baseline QTcF0 'IIV CV% (RSE%)' = 3.8 (5.3);
    # exponential eta, omega = 0.038, var = 0.038^2 = 0.001444.
    etalec50 ~ 2.229001
    # van Beek 2022 Table 2, EC50 'IIV CV% (RSE%)' = 149.3 (7.1); this column
    # reports the omega SD, so the true log-normal CV is
    # sqrt(exp(0.038... )) -> 288% as stated in the Results text. Here
    # omega = 1.493, var = 1.493^2 = 2.229001.
    etaqtmax ~ 2.819041
    # van Beek 2022 Table 2, QTmax 'IIV CV% (RSE%)' = 167.9 (6.4), footnote a:
    # 'coded with a proportional model as opposed to an exponential model', so
    # QTmax_i = QTmax*(1 + eta) with SD(eta) = 1.679, var = 1.679^2 = 2.819041.

    # ---- Residual error ----
    addSd <- 12.3
    label("Additive residual error standard deviation on QTcF (ms)")
    # van Beek 2022 Table 2, Residual errors 'Additive error, ms' = 12.3 (7).
    # The paper's additional 'replicate' error (5.9 ms) and the Box-Cox
    # between-individual variability on both residual components are Tanneau
    # 2021 refinements of the triplicate-ECG measurement model that are not
    # encoded in this single-observation PD model; see the vignette Assumptions.
  })

  model({
    # Individual structural parameters.
    rbase_i <- exp(lrbase + etalrbase)
    ec50_i <- exp(lec50 + etalec50)
    emax <- exp(lemax)
    qtmax_i <- qtmax * (1 + etaqtmax)
    thalf_qt <- exp(lthalf_qt)
    amp1 <- exp(lamp1)
    acro1 <- exp(ltacro1)
    amp2 <- exp(lamp2)
    acro2 <- exp(ltacro2)

    # Baseline QTcF with additive covariate deviations from the median
    # (serum calcium 2.4 mmol/L, potassium 4.3 mmol/L, age 33 years) plus the
    # sex, race and comedication shifts (Tanneau 2021 Eqs. 8 and 11).
    qtcf0_i <-
      rbase_i +
      cov_calcium_rbase * (CALCIUM - 2.4) +
      cov_pot_rbase * (POT - 4.3) +
      cov_age_rbase * (AGE - 33) +
      cov_sexf_rbase * SEXF +
      cov_race_black_rbase * RACE_BLACK +
      cov_conmed_clofazimine_rbase * CONMED_CLOFAZIMINE +
      cov_conmed_moxifloxacin_rbase * CONMED_MOXIFLOXACIN

    # Saturating effect of time on bedaquiline treatment (model time = weeks).
    te <- qtmax_i * (1 - exp(-log(2) / thalf_qt * time))

    # Two-harmonic circadian oscillation of the baseline (clock time, hours).
    circ <-
      amp1 * cos(2 * pi * (TCLOCK - acro1) / 24) +
      amp2 * cos(2 * pi * (TCLOCK - acro2) / 12)

    # Emax effect of the M2 plasma concentration.
    de <- emax * CP_BEDAQUILINE_M2_NGML / (ec50_i + CP_BEDAQUILINE_M2_NGML)

    QTcF <- qtcf0_i + te + circ + de
    QTcF ~ add(addSd)
  })
}
