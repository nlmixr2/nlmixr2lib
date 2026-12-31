Kvitne_2022_midazolam <- function() {
  description <- "Catenary three-compartment population PK model for midazolam after semi-simultaneous oral (1.5 mg syrup) and intravenous (1.0 mg, 4 h later) dosing in adults with severe obesity before and up to 2 years after Roux-en-Y gastric bypass or a calorie-restricted diet, and in normal-weight to overweight controls, parameterised to estimate individual absolute oral bioavailability. First-order absorption with a lag time from a gut compartment into the central compartment, first-order elimination from the central compartment, and a chain central <-> peripheral1 <-> peripheral2 of first-order transfer rate constants. No covariates. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); the NPAG marginal mean and SD are carried here as typical values and log-normal (logit-normal for bioavailability) IIV. Kvitne 2022, n = 98 subjects, 306 profiles."
  reference <- paste(
    "Kvitne KE, Robertsen I, Skovlund E, Christensen H, Krogstad V, Wegler C,",
    "Angeles PC, Wollmann BM, Hole K, Johnson LK, Sandbu R, Artursson P,",
    "Karlsson C, Andersson S, Andersson TB, Hjelmesaeth J, Jansson-Lofmark R,",
    "Asberg A. Short- and long-term effects of body weight loss following",
    "calorie restriction and gastric bypass on CYP3A-activity - a",
    "non-randomized three-armed controlled trial. Clin Transl Sci.",
    "2022;15(1):221-233. doi:10.1111/cts.13142.",
    sep = " "
  )
  vignette <- "Kvitne_2022_midazolam"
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
    n_subjects = 98L,
    n_studies = 1L,
    n_samples = 5414L,
    n_profiles = 306L,
    age_mean = "46 +/- 9 (RYGB), 49 +/- 10 (diet), 42 +/- 15 (control) years (mean +/- SD at baseline)",
    weight_mean = "132 +/- 24 kg (RYGB), 124 +/- 23 kg (diet), 71 +/- 11 kg (control) at baseline; BMI 44.5 +/- 6.2, 42.0 +/- 5.4 and 25.0 +/- 3.5 kg/m^2",
    sex_female_pct = 69,
    race_ethnicity = c(White = 98, Other = 2),
    disease_state = "Adults with severe obesity scheduled for Roux-en-Y gastric bypass (RYGB) or a calorie-restricted diet (3 weeks of a low-energy diet < 1200 kcal/day, then 6 weeks of a very-low-energy diet < 800 kcal/day or RYGB), studied at weeks 0, 3 and 9 and at year 2; plus a cross-sectional control group with BMI 18.5-30 kg/m^2 scheduled for cholecystectomy, studied once (week 0).",
    dose_range = "1.5 mg oral midazolam syrup at 0 h followed by 1.0 mg intravenous midazolam at 4 h at each 24-h investigation; sampling at 0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 4.25, 4.5, 5, 5.5, 6, 8, 10, 12, 23 and 24 h.",
    regions = "Norway (Vestfold Hospital Trust, COCKTAIL study, NCT02386917)",
    notes = "Demographics are Kvitne 2022 Table 1 (n = 41 RYGB, 41 diet, 18 control starting treatment; 31 male / 69 female; 98 White, 2 other). The model was fitted to 5414 concentrations from 306 24-h profiles in 98 patients (40 RYGB, 40 diet, 18 control). Patients fasted from 22:00 the evening before each investigation."
  )

  ini({
    # Structural parameters: Kvitne 2022 Supplementary Table S2, 'Parameter
    # values (mean +/- SD)' of the Pmetrics NPAG final model on the complete
    # dataset (n = 306 profiles). The mean of each non-parametric marginal
    # distribution is used as the typical value. Paper compartment numbering
    # is gut = 1, central = 2, peripheral 1 = 3, peripheral 2 = 4
    # (Supplementary Figure S1), so K23 / K32 map to k12 / k21, K34 / K43 to
    # k_peripheral1_peripheral2 / k_peripheral2_peripheral1 and K20 to kel.
    lka <- log(3.21)
    label("First-order absorption rate constant Ka (1/h)") # Table S2: Ka 3.21 +/- 2.55 h-1
    lkel <- log(2.02)
    label("Elimination rate constant from the central compartment K20 (1/h)") # Table S2: K20 2.02 +/- 1.69 h-1
    lvc <- log(21.1)
    label("Central volume of distribution V1 (L)") # Table S2: V1 21.1 +/- 16.3 L
    lk12 <- log(3.92)
    label("Central-to-peripheral1 rate constant K23 (1/h)") # Table S2: K23 3.92 +/- 2.60 h-1
    lk21 <- log(17.4)
    label("Peripheral1-to-central rate constant K32 (1/h)") # Table S2: K32 17.4 +/- 10.5 h-1
    lk_peripheral1_peripheral2 <- log(21.8)
    label("Peripheral1-to-peripheral2 rate constant K34 (1/h)") # Table S2: K34 21.8 +/- 12.8 h-1
    lk_peripheral2_peripheral1 <- log(1.92)
    label("Peripheral2-to-peripheral1 rate constant K43 (1/h)") # Table S2: K43 1.92 +/- 1.77 h-1
    ltlag <- log(0.18)
    label("Absorption lag time Tlag (h)") # Table S2: Tlag 0.18 +/- 0.11 h
    logitfdepot <- -1.3249254
    label("Absolute oral bioavailability FA, logit scale (unitless)") # Table S2: FA 0.21 +/- 0.12; logit(0.21) = -1.3249254

    # Interindividual variability. NPAG estimates a discrete non-parametric
    # joint distribution, not an omega matrix; Table S2 summarises each
    # marginal by its mean and SD only (no correlations), so the etas are
    # diagonal and each variance is a parametric approximation:
    # log-normal omega^2 = log(1 + (SD/mean)^2), and for bioavailability a
    # logit-normal centred on logit(0.21) whose SD on the probability scale
    # is exactly 0.12 (solved numerically; omega = 0.713831).
    etalka ~ 0.489230 # Table S2 Ka CV 2.55/3.21 = 79.4%
    etalkel ~ 0.530602 # Table S2 K20 CV 1.69/2.02 = 83.7%
    etalvc ~ 0.467986 # Table S2 V1 CV 16.3/21.1 = 77.3%
    etalk12 ~ 0.364588 # Table S2 K23 CV 2.60/3.92 = 66.3%
    etalk21 ~ 0.310531 # Table S2 K32 CV 10.5/17.4 = 60.3%
    etalk_peripheral1_peripheral2 ~ 0.296210 # Table S2 K34 CV 12.8/21.8 = 58.7%
    etalk_peripheral2_peripheral1 ~ 0.615106 # Table S2 K43 CV 1.77/1.92 = 92.2%
    etaltlag ~ 0.317331 # Table S2 Tlag CV 0.11/0.18 = 61.1%
    etalogitfdepot ~ 0.509555 # Table S2 FA 0.21 +/- 0.12, logit-normal SD match

    # Residual error: the fixed assay-error polynomial of the Pmetrics model
    # (Supplementary Material 1 'Midazolam model development and validation':
    # SD = 4.445597e-01 + 1.925945e-02*obs - 4.570195e-05*obs^2 in ug/L;
    # Supplementary Material 2 '#Err' block). The C2 term is dropped (see
    # vignette 'Assumptions and deviations'). The lambda that Pmetrics
    # estimates on top of the polynomial is not reported and is taken as 0.
    addSd <- fixed(0.4445597)
    label("Additive assay-error SD, polynomial C0 (ug/L)") # Supplementary Material 1, assay SD polynomial C0
    propSd <- fixed(0.01925945)
    label("Proportional assay-error SD, polynomial C1 (fraction)") # Supplementary Material 1, assay SD polynomial C1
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
    # elimination from central only (Supplementary Material 2, '#Dif' block
    # XP(1)-XP(4)). Intravenous doses go into central (RATEIV(1) in XP(2)).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 + k_peripheral2_peripheral1 * peripheral2 - k_peripheral1_peripheral2 * peripheral1
    d/dt(peripheral2) <- k_peripheral1_peripheral2 * peripheral1 - k_peripheral2_peripheral1 * peripheral2

    # Bioavailability and lag apply to the oral dose only ('#F' FA(1) and
    # '#LAG' TLAG(1) act on input 1, the gut compartment).
    f(depot) <- fdepot
    alag(depot) <- tlag

    # Clearance by the paper's Supplementary Eq. 1 for a fully extrapolated
    # AUC equals kel * V1 (dose / AUC0-inf of the central concentration).
    cl <- kel * vc
    # Volume of distribution, Supplementary Eq. 3.
    vd <- vc * (1 + k12 / k21 + k_peripheral1_peripheral2 / k_peripheral2_peripheral1)

    # Output Y(1) = X(2)/V2; dose in mg and V in L gives mg/L, reported in ug/L.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
