Kvitne_2023_midazolam <- function() {
  description <- "Catenary three-compartment population PK model for midazolam after semi-simultaneous oral (1.5 mg syrup) and intravenous (1.0 mg) dosing in healthy adults without obesity, parameterised to estimate individual absolute oral bioavailability. First-order absorption with a lag time from a gut compartment into the central compartment, first-order elimination from the central compartment, and a chain central <-> peripheral1 <-> peripheral2 of first-order transfer rate constants. No covariates. Estimated with the Pmetrics non-parametric adaptive grid (NPAG) using the Kvitne 2022 obesity / weight-loss model as Bayesian prior; the NPAG marginal mean and SD are carried here as typical values and log-normal (logit-normal for bioavailability) IIV. Kvitne 2023, n = 38 subjects, 134 profiles over four visits in eight weeks."
  reference <- paste(
    "Kvitne KE, Drevland OM, Haugli N, Skadberg E, Khiabani Zare H, Asberg A,",
    "Robertsen I. Intraindividual Variability in Absolute Bioavailability and",
    "Clearance of Midazolam in Healthy Individuals. Clin Pharmacokinet.",
    "2023;62(7):981-987. doi:10.1007/s40262-023-01257-z.",
    "Structural model and assay-error polynomial from Kvitne KE, Robertsen I,",
    "Skovlund E, et al. Short- and long-term effects of body weight loss",
    "following calorie restriction and gastric bypass on CYP3A-activity - a",
    "non-randomized three-armed controlled trial. Clin Transl Sci.",
    "2022;15(1):221-233. doi:10.1111/cts.13142 (Supplementary Material 2,",
    "Pmetrics model code).",
    sep = " "
  )
  vignette <- "Kvitne_2023_midazolam"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")
  dosing <- c("depot", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "midazolam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "midazolam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "midazolam", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "midazolam", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    n_samples = 1737L,
    n_profiles = 134L,
    age_mean = "28 +/- 8 years (mean +/- SD, n = 33 completing beyond week 0)",
    weight_mean = "69 +/- 9 kg (mean +/- SD); BMI 23 +/- 2.5 kg/m^2; eligibility BMI < 30 kg/m^2",
    sex_female_pct = 78.8,
    race_ethnicity = c(Caucasian = 97, Other = 3),
    disease_state = "Healthy adults (18 years or older) without obesity and without conditions or medications expected to affect midazolam disposition. Five heterozygous CYP3A5*1 carriers were studied at week 0 only and then excluded; of the remaining 33, two carried CYP3A4*1/*22.",
    dose_range = "1.5 mg oral midazolam syrup at 0 h followed by 1.0 mg intravenous midazolam at 2 h, repeated at weeks 0, 2, 4 and 8 (+/- 7 days); 6-h sampling (0, 0.25, 0.5, 1, 1.5, 2, 2.25, 2.5, 3, 3.5, 4, 5, 6 h).",
    regions = "Norway (Oslo University Hospital, Rikshospitalet)",
    notes = "Demographics are Kvitne 2023 Table 1 (n = 33 who continued past week 0; 26 female / 7 male; 32 Caucasian / 1 other). The model was fitted to all 38 enrolled individuals (1737 concentrations, 134 profiles), including the week-0 profiles of the five CYP3A5*1 carriers. Subjects fasted at least 2 h before dosing; a standardized meal was served within 30 min after the intravenous dose."
  )

  ini({
    # Structural parameters: Kvitne 2023 Supplementary Table S3, 'Parameter
    # values (mean +/- SD)' of the Pmetrics NPAG final model (n = 134
    # profiles). The mean of each non-parametric marginal distribution is
    # used as the typical value. Paper compartment numbering is gut = 1,
    # central = 2, peripheral 1 = 3, peripheral 2 = 4 (Kvitne 2022
    # Supplementary Figure S1), so K23 / K32 map to k12 / k21, K34 / K43 to
    # k_p1_p2 / k_p2_p1 and K20 to kel.
    lka <- log(1.9)
    label("First-order absorption rate constant Ka (1/h)") # Table S3: Ka 1.9 +/- 1.9 h-1
    lkel <- log(0.75)
    label("Elimination rate constant from the central compartment K20 (1/h)") # Table S3: K20 0.75 +/- 0.41 h-1
    lvc <- log(43.1)
    label("Central volume of distribution V1 (L)") # Table S3: V1 43.1 +/- 14.2 L
    lk12 <- log(1.7)
    label("Central-to-peripheral1 rate constant K23 (1/h)") # Table S3: K23 1.7 +/- 1.2 h-1
    lk21 <- log(18.5)
    label("Peripheral1-to-central rate constant K32 (1/h)") # Table S3: K32 18.5 +/- 11.2 h-1
    lk_peripheral1_peripheral2 <- log(23.6)
    label("Peripheral1-to-peripheral2 rate constant K34 (1/h)") # Table S3: K34 23.6 +/- 12.4 h-1
    lk_peripheral2_peripheral1 <- log(1.8)
    label("Peripheral2-to-peripheral1 rate constant K43 (1/h)") # Table S3: K43 1.8 +/- 1.7 h-1
    ltlag <- log(0.093)
    label("Absorption lag time Tlag (h)") # Table S3: Tlag 0.093 +/- 0.072 h
    logitfdepot <- 0
    label("Absolute oral bioavailability FA, logit scale (unitless)") # Table S3: FA 0.50 +/- 0.18; logit(0.50) = 0

    # Interindividual variability. NPAG estimates a discrete non-parametric
    # joint distribution, not an omega matrix; Table S3 summarises each
    # marginal by its mean and SD only (no correlations), so the etas are
    # diagonal and each variance is a parametric approximation:
    # log-normal omega^2 = log(1 + (SD/mean)^2), and for bioavailability a
    # logit-normal centred on logit(0.50) whose SD on the probability scale
    # is exactly 0.18 (solved numerically; omega = 0.82337).
    etalka ~ 0.693147 # Table S3 Ka CV 1.9/1.9 = 100.0%
    etalkel ~ 0.261475 # Table S3 K20 CV 0.41/0.75 = 54.7%
    etalvc ~ 0.103051 # Table S3 V1 CV 14.2/43.1 = 32.9%
    etalk12 ~ 0.404311 # Table S3 K23 CV 1.2/1.7 = 70.6%
    etalk21 ~ 0.312264 # Table S3 K32 CV 11.2/18.5 = 60.5%
    etalk_peripheral1_peripheral2 ~ 0.243785 # Table S3 K34 CV 12.4/23.6 = 52.5%
    etalk_peripheral2_peripheral1 ~ 0.637621 # Table S3 K43 CV 1.7/1.8 = 94.4%
    etaltlag ~ 0.469613 # Table S3 Tlag CV 0.072/0.093 = 77.4%
    etalogitfdepot ~ 0.677942 # Table S3 FA 0.50 +/- 0.18, logit-normal moment match

    # Residual error: the fixed assay-error polynomial of the Pmetrics model
    # code (Kvitne 2022 Supplementary Material 2, '#Err' block, coefficients
    # 4.445597e-01, 1.925945e-02, 4.570195e-05, 0; SD = C0 + C1*Y + C2*Y^2 in
    # ug/L). The C2 term is dropped (see vignette 'Assumptions and
    # deviations'). The additive lambda that Pmetrics estimates on top of
    # the polynomial is not reported in either paper and is taken as 0.
    addSd <- fixed(0.4445597)
    label("Additive assay-error SD, polynomial C0 (ug/L)") # Kvitne 2022 Supplementary Material 2 #Err C0
    propSd <- fixed(0.01925945)
    label("Proportional assay-error SD, polynomial C1 (fraction)") # Kvitne 2022 Supplementary Material 2 #Err C1
  })

  model({
    # Individual parameters
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_peripheral1_peripheral2 <- exp(lk_peripheral1_peripheral2 + etalk_peripheral1_peripheral2)
    k_peripheral2_peripheral1 <- exp(lk_peripheral2_peripheral1 + etalk_peripheral2_peripheral1)
    tlag <- exp(ltlag + etaltlag)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    # Catenary distribution: central <-> peripheral1 <-> peripheral2, with
    # elimination from central only (Kvitne 2022 Supplementary Material 2,
    # '#Dif' block XP(1)-XP(4)). Intravenous doses go into central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 + k_peripheral2_peripheral1 * peripheral2 - k_peripheral1_peripheral2 * peripheral1
    d/dt(peripheral2) <- k_peripheral1_peripheral2 * peripheral1 - k_peripheral2_peripheral1 * peripheral2

    # Bioavailability and lag apply to the oral dose only ('#F' FA(1) and
    # '#LAG' TLAG(1) act on input 1, the gut compartment).
    f(depot) <- fdepot
    alag(depot) <- tlag

    # Clearance as computed by the paper's Eq. 1 for a fully extrapolated
    # AUC is kel * V1 (dose / AUC0-inf of the central concentration).
    cl <- kel * vc

    # Output Y(1) = X(2)/V2; dose in mg and V in L gives mg/L, reported in ug/L.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
