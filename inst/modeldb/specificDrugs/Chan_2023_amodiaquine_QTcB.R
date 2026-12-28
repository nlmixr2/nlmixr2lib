# Linear mixed-effects concentration-effect model of the QT interval with
# the Bazett correction QTcB = QT / RR^(1/2), RR in s (ms); output named QTc
# per the register alias rule for QTcB, driven by the total plasma
# concentration of amodiaquine plus its active metabolite
# desethylamodiaquine (Chan 2023, Br J Clin Pharmacol 89(3):1176;
# doi:10.1111/bcp.15569). Model: Supporting Information
# 'Concentration-Effect Analyses'; estimates: Table 3, 'QTcB - Bazett
# correction (ms)', multivariable analyses.

Chan_2023_amodiaquine_QTcB <- function() {
  description <- paste(
    "Linear mixed-effects concentration-effect model of the QT interval",
    "with the Bazett correction QTcB = QT / RR^(1/2), RR in s (ms); output",
    "named QTc per the register alias rule for QTcB in Kenyan adults with",
    "uncomplicated falciparum malaria treated with artesunate-amodiaquine",
    "(Chan 2023, Table 3). The driver is the total predicted plasma",
    "concentration of amodiaquine plus desethylamodiaquine (nmol/L) from",
    "the embedded population PK model (modellib('Chan_2023_amodiaquine'));",
    "slope 10.26 ms per 750 nmol/L, adjusted for change in body",
    "temperature, sex, age, change in RR interval. The source prints",
    "neither the intercept nor the random-intercept and residual variances,",
    "so the intercept e0 is held at 0 and the output is the difference from",
    "the unreported reference-level mean (no drug, no temperature or RR",
    "change, female, 24 years); simulations are typical-value in the PD",
    "layer, with variability from the PK model only.",
    sep = " "
  )
  reference <- paste(
    "Chan XHS, Chotsiri P, Capel RA, Pike J, Hanboonkunupakarn B, Lee SJ,",
    "Hanafiah M, Win YN, Cremer MA, Kiechel J-R, Ogutu B, Taylor WRJ,",
    "Burton R-AB, Tarning J, White NJ (2023). Cardiovascular",
    "concentration-effect relationships of amodiaquine and its metabolite",
    "desethylamodiaquine: Clinical and preclinical studies. British Journal",
    "of Clinical Pharmacology 89(3):1176. doi:10.1111/bcp.15569.",
    "Embedded PK parameters from Supporting Information Table I.",
    sep = " "
  )
  vignette <- "Chan_2023_amodiaquine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "(the output QTc is the QT interval with the Bazett correction QTcB = QT / RR^(1/2), RR in s (ms); output named QTc per the register alias rule for QTcB, relative to the unreported reference-level intercept; the driving total plasma concentration Ctot = Cc + Cc_deaq is in nmol/L)"
  )

  compartmentData <- list(
    depot = list(analyte = "amodiaquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amodiaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amodiaquine", units = "mg", specimen = "tissue", verified = TRUE),
    central_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2_deaq = list(analyte = "desethylamodiaquine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the embedded PK model only: fixed allometric function on all",
        "clearances (exponent 0.75) and volumes (exponent 1), scaled by",
        "48.0 kg (Supporting Information, 'Pharmacokinetic Modelling')."
      ),
      source_name = "body weight"
    ),
    BODYTEMP_CFB = list(
      description = "Change in axillary body temperature from the pre-treatment baseline",
      units = "degC",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 = no change from baseline. Axillary readings were",
        "standardised by adding 0.5 degC (Supporting Information, 'Body",
        "Temperature'). The source reports the effect 'per 1 degC increase'",
        "(Table 2, Table 3)."
      ),
      source_name = "body temperature change"
    ),
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female), the source reference level",
      notes = paste(
        "The source codes male versus a female reference; encoded as",
        "cov_male_e0 * (1 - SEXF), so no value transformation of the",
        "coefficient is needed."
      ),
      source_name = "sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Effect reported 'per 10-year increase' (Table 3, Supporting",
        "Information Table V); centred here on the cohort median of 24 years",
        "(Table 1). The source does not state a centring value; because the",
        "intercept is unreported the centring only moves the unreported",
        "intercept."
      ),
      source_name = "age"
    ),
    RR_CFB = list(
      description = "Change in the electrocardiographic RR interval from the pre-treatment baseline",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; 0 = no change from baseline. Adjusts for residual",
        "heart-rate dependency of the corrected interval (Results, 'ECG",
        "intervals'). The source reports the effect 'per 300 ms increase',",
        "300 ms being the rounded mean change in RR from baseline after the",
        "last dose (Table 3 footnote b)."
      ),
      source_name = "RR interval change"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    n_observations = paste(
      "363 post-dose venous plasma samples; amodiaquine measurable in 115",
      "(31.7%) and desethylamodiaquine in 352 (97.0%); concentrations below",
      "the 1 ng/mL LLOQ were omitted (Results, 'Pharmacokinetic analysis';",
      "Methods)"
    ),
    age_range = "18-60 years; median 24.0 (IQR 19.0-32.0) (Table 1)",
    weight_range = "median 59.0 kg (IQR 53.0-62.0) (Table 1)",
    sex_female_pct = 53.7,
    race_ethnicity = "Kenyan adults (not tabulated)",
    disease_state = paste(
      "Acute uncomplicated Plasmodium falciparum monoinfection",
      "(parasitaemia > 1000/uL, fever or history of fever); pregnant or",
      "lactating women and patients with significant comorbidities were",
      "excluded (Methods, 'Trial design')."
    ),
    dose_range = paste(
      "Oral amodiaquine once daily for 3 days, with artesunate: fixed-dose",
      "ASAQ (2 tablets of 100/270 mg daily; 1620 mg amodiaquine base in",
      "total) or loose artesunate + amodiaquine (4 x 153 mg amodiaquine",
      "daily; 1836 mg in total); fasted, directly observed, vomited doses",
      "re-administered (Methods, 'Drug regimen')."
    ),
    regions = "Chulaimbo Sub-District Hospital, Kisumu, Kenya",
    notes = paste(
      "Secondary analysis of an open-label randomized trial (2007-2008) of",
      "fixed versus non-fixed artesunate-amodiaquine (54 randomized, 53",
      "completed treatment). Sampling: day 0 predose, days 7/14/21/28, plus",
      "random subsets of 0.25-4 h post-dose on days 0 and 2. Fitted in",
      "NONMEM 7.4 (FOCE-I) on log-transformed molar concentrations with the",
      "Tarning 2012 pregnant-women P. vivax model (Antimicrob Agents",
      "Chemother 56:5764) as a $PRIOR. Concentration-effect models: R",
      "3.6.0 nlme linear mixed-effects regressions with a random intercept",
      "per patient on model-predicted total concentrations at the times of",
      "the vital-sign (362 observations) and ECG (356 observations)",
      "measurements; fixed effects chosen from directed acyclic graphs."
    )
  )

  ini({
    # EMBEDDED AMODIAQUINE / DESETHYLAMODIAQUINE PK -- identical to
    # modellib('Chan_2023_amodiaquine'). The PK residual error is absent:
    # the concentration-effect models were fitted to individually predicted
    # concentrations, so concentration is a latent driver here.
    # Typical values: Supporting Information Table I 'Population Estimates'
    # column, for a typical 48.0 kg adult with uncomplicated malaria.
    lka <- log(0.469)
    label("First-order absorption rate constant ka (1/h)") # Table I Ka = 0.469 1/h

    ltlag <- log(0.226)
    label("Absorption lag time (h)") # Table I 'Absorption lag time' = 0.226 h

    lcl <- log(2790)
    label("Apparent amodiaquine clearance CL/F at WT = 48 kg (L/h)") # Table I CL(AQ) = 2790 L/h

    lvc <- log(5840)
    label("Apparent amodiaquine central volume Vc/F at WT = 48 kg (L)") # Table I VC(AQ) = 5840 L

    lq <- log(2900)
    label("Apparent amodiaquine inter-compartmental clearance Q/F at WT = 48 kg (L/h)") # Table I Q(AQ) = 2900 L/h

    lvp <- log(34200)
    label("Apparent amodiaquine peripheral volume Vp/F at WT = 48 kg (L)") # Table I VP(AQ) = 34200 L

    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability of amodiaquine (unitless)") # Table I lists F with IIV only; typical value fixed to 1 (relative F)

    lcl_deaq <- log(35.2)
    label("Apparent desethylamodiaquine clearance CL/F at WT = 48 kg (L/h)") # Table I CL(DEAQ) = 35.2 L/h

    lvc_deaq <- log(213)
    label("Apparent desethylamodiaquine central volume Vc/F at WT = 48 kg (L)") # Table I VC(DEAQ) = 213 L

    lq_deaq <- log(181)
    label("Apparent desethylamodiaquine inter-compartmental clearance Q1/F at WT = 48 kg (L/h)") # Table I QP1(DEAQ) = 181 L/h

    lvp_deaq <- log(2760)
    label("Apparent desethylamodiaquine first peripheral volume Vp1/F at WT = 48 kg (L)") # Table I VP1(DEAQ) = 2760 L

    lq2_deaq <- log(30)
    label("Apparent desethylamodiaquine inter-compartmental clearance Q2/F at WT = 48 kg (L/h)") # Table I QP2(DEAQ) = 30 L/h

    lvp2_deaq <- log(6530)
    label("Apparent desethylamodiaquine second peripheral volume Vp2/F at WT = 48 kg (L)") # Table I VP2(DEAQ) = 6530 L

    cov_wt_cl <- fixed(0.75)
    label("Allometric WT exponent on all apparent clearances (unitless)") # Supporting Information 'Pharmacokinetic Modelling': power of 0.75

    cov_wt_vc <- fixed(1)
    label("Allometric WT exponent on all apparent volumes (unitless)") # Supporting Information 'Pharmacokinetic Modelling': power of 1

    # IIV variances (omega^2) from Table I 'Inter-Individual Variability'.
    # The printed %CV of the final estimates equals 100 * sqrt(omega^2)
    # (e.g. sqrt(0.0586) = 24.2%), not the footnote's exact log-normal form;
    # the omega^2 values are used as printed. ka, Q1 and Vp1 of
    # desethylamodiaquine carry no IIV in the table.
    etaltlag ~ 0.541 # Table I lag time 0.541 (73.6%)
    etalcl ~ 0.0586 # Table I CL(AQ) 0.0586 (24.2%)
    etalvc ~ 0.772 # Table I VC(AQ) 0.772 (87.9%)
    etalq ~ 2.94 # Table I Q(AQ) 2.94 (171%)
    etalvp ~ 0.0612 # Table I VP(AQ) 0.0612 (27.4% printed; sqrt gives 24.7%)
    etalfdepot ~ 0.0256 # Table I F 0.0256 (16.0%)
    etalcl_deaq ~ 0.0373 # Table I CL(DEAQ) 0.0373 (19.3%)
    etalvc_deaq ~ 0.691 # Table I VC(DEAQ) 0.691 (83.1%)
    etalvp2_deaq ~ 0.0211 # Table I VP2(DEAQ) 0.0211 (14.5%)

    # ==================================================================
    # Concentration-effect model (Table 3, 'QTcB - Bazett correction (ms)',
    # multivariable analyses):
    #   QTc = e0 + slope * Ctot / 750 + cov_bodytemp_cfb_e0 * BODYTEMP_CFB +
    #     cov_male_e0 * (1 - SEXF) + cov_age_e0 * (AGE - 24) / 10 + cov_rr_cfb_e0
    #     * RR_CFB / 300
    # Estimates are the 'Adjusted estimate (95% CI)' column. The intercept
    # and the (1 | patient) random-intercept and residual variances are not
    # printed anywhere in the source or its supplement.
    # ==================================================================
    e0 <- fixed(0)
    label("Intercept: reference-level mean of QTcB, unreported in the source (ms)") # not printed; held at 0 so the output is relative to the reference level

    slope <- 10.26
    label("Effect of the total amodiaquine + desethylamodiaquine concentration on QTcB (ms/(750 nmol/L))") # Table 3 adjusted estimate 10.26 (95% CI 5.71-14.81) per 750 nmol/L

    cov_bodytemp_cfb_e0 <- -3.90
    label("Effect of the change in body temperature from baseline on QTcB (ms/degC)") # Table 3 adjusted estimate -3.90 (95% CI -6.43 to -1.37)

    cov_male_e0 <- -21.05
    label("Effect of male sex versus female on QTcB (ms)") # Table 3 adjusted estimate -21.05 (95% CI -30.57 to -11.52)

    cov_age_e0 <- 3.87
    label("Effect of age on QTcB (ms/(10 year))") # Table 3 adjusted estimate 3.87 (95% CI -0.57 to 8.32)

    cov_rr_cfb_e0 <- -11.45
    label("Effect of the change in RR interval from baseline on QTcB (ms/(300 ms))") # Table 3 adjusted estimate -11.45 (95% CI -15.84 to -7.06)
  })

  model({
    # Molecular weights (g/mol) of the free bases, for the 100% in vivo
    # conversion of amodiaquine to desethylamodiaquine on a molar basis and
    # the nmol/L outputs (the same constants as the other amodiaquine models
    # in this library).
    mwAQ <- 355.85
    mwDEAQ <- 327.81
    molarFactor <- mwDEAQ / mwAQ

    ka <- exp(lka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl) * (WT / 48)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 48)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 48)^cov_wt_cl
    vp <- exp(lvp + etalvp) * (WT / 48)^cov_wt_vc

    cl_deaq <- exp(lcl_deaq + etalcl_deaq) * (WT / 48)^cov_wt_cl
    vc_deaq <- exp(lvc_deaq + etalvc_deaq) * (WT / 48)^cov_wt_vc
    q_deaq <- exp(lq_deaq) * (WT / 48)^cov_wt_cl
    vp_deaq <- exp(lvp_deaq) * (WT / 48)^cov_wt_vc
    q2_deaq <- exp(lq2_deaq) * (WT / 48)^cov_wt_cl
    vp2_deaq <- exp(lvp2_deaq + etalvp2_deaq) * (WT / 48)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_deaq <- cl_deaq / vc_deaq
    k12_deaq <- q_deaq / vc_deaq
    k21_deaq <- q_deaq / vp_deaq
    k13_deaq <- q2_deaq / vc_deaq
    k31_deaq <- q2_deaq / vp2_deaq

    # Supporting Information Figure I: CL(AQ) is the elimination of
    # amodiaquine from its central compartment to form desethylamodiaquine
    # in the metabolite's central compartment (complete conversion).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_deaq) <- molarFactor * kel * central - kel_deaq * central_deaq -
      k12_deaq * central_deaq + k21_deaq * peripheral1_deaq -
      k13_deaq * central_deaq + k31_deaq * peripheral2_deaq
    d/dt(peripheral1_deaq) <- k12_deaq * central_deaq - k21_deaq * peripheral1_deaq
    d/dt(peripheral2_deaq) <- k13_deaq * central_deaq - k31_deaq * peripheral2_deaq

    alag(depot) <- tlag
    fdepot <- exp(lfdepot + etalfdepot)
    f(depot) <- fdepot

    # mg / (g/mol) = mmol; mmol / L * 1e6 = nmol/L.
    Cc <- 1e6 * central / (mwAQ * vc)
    Cc_deaq <- 1e6 * central_deaq / (mwDEAQ * vc_deaq)

    # Total molar plasma concentration of amodiaquine plus
    # desethylamodiaquine, the drug term of every concentration-effect
    # model (Methods, 'Concentration-effect analyses').
    Ctot <- Cc + Cc_deaq

    # Table 3, 'QTcB - Bazett correction (ms)', multivariable analyses; the
    # slope is reported per 750 nmol/L, the rounded mean maximum total
    # concentration (Table 2 footnote a).
    QTc <- e0 +
      slope * Ctot / 750 +
      cov_bodytemp_cfb_e0 * BODYTEMP_CFB +
      cov_male_e0 * (1 - SEXF) +
      cov_age_e0 * (AGE - 24) / 10 +
      cov_rr_cfb_e0 * RR_CFB / 300
  })
}
