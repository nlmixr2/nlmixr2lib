Brookfield_2021_magnesiumSulfate <- function() {
  description <- "Two-compartment population PK model of magnesium sulfate (MgSO4-7H2O) in women with preeclampsia, fitted to the CHANGE FROM BASELINE in serum magnesium from pooled intramuscular (Pritchard regimen, Nigeria) and intravenous (Zuspan-type regimen, United States) data, with estimated first-order intramuscular absorption, fixed intramuscular bioavailability, allometric body-weight scaling on all four disposition parameters, a serum-creatinine power effect on clearance, and interoccasion variability on clearance gated by antepartum status (Brookfield 2021)."
  reference <- "Brookfield K, Galadanci H, Du L, Wenning L, Mohammed I, Suleiman M, Oladapo OT, Witjes H, Carvalho B. Magnesium sulfate pharmacokinetics after intramuscular dosing in women with preeclampsia. AJOG Glob Rep 2021;1(4):100018. doi:10.1016/j.xagr.2021.100018"
  vignette <- "Brookfield_2021_magnesiumSulfate"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "magnesium", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "magnesium", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "magnesium", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Maternal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power effect on all four disposition parameters, centred on 85 kg. Brookfield 2021 Table 2 fixes the exponent at 0.75 for CL and Q and at 1 for Vc and Vp. Brookfield 2021 does not print the reference weight; its Methods defer the model specification to Du 2019 (reference 12, J Clin Pharmacol 2019;59:374-385), whose final-model equations normalise by '85 kg', and the Figure 2 simulation grid (WT = 60, 85, 110 kg) is centred on the same value.",
      source_name = "WT"
    ),
    CREAT = list(
      description = "Maternal serum creatinine concentration (baseline value)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL only, (CREAT/0.8)^cov_creat_cl with cov_creat_cl = -0.73 from Brookfield 2021 Table 2. The 0.8 mg/dL reference is not printed by Brookfield 2021; it is the denominator of the Du 2019 final-model equation, to which Brookfield 2021 Methods defer, and the centre of the Figure 2 simulation grid (CREAT = 0.5, 0.8, 1.2 mg/dL). The Nigerian cohort's creatinine is tabulated in umol/L (Table 1); divide umol/L by 88.4 to obtain mg/dL. Brookfield 2021 notes only a single baseline creatinine was obtained per Nigerian woman.",
      source_name = "CREAT"
    ),
    PREG = list(
      description = "Antepartum (still pregnant) versus postpartum status of the sampling occasion; 1 = antepartum, 0 = postpartum",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (postpartum)",
      notes = "Time-varying within a subject: 45 of the 80 Nigerian samples were drawn antepartum and 35 postpartum. Brookfield 2021 states CL was 'further adjusted for ... antepartum or postpartum status', and Table 2 carries no fixed-effect coefficient for it; the only antepartum term is the 'IOV on CL: antepartum or postpartum' random effect. Following the Du 2019 final-model equation, exp(eta_CL,i + AP_ij * eta_IOV,i), the indicator switches the IOV deviation on for antepartum records and the postpartum occasion takes no deviation.",
      source_name = "antepartum/postpartum"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Maternal age",
      units = "years",
      type = "continuous",
      notes = "Results: 'The maternal and gestational ages were examined as covariates in model development but the effects were not statistically significant.' No point estimate reported. Nigerian cohort mean 28.4 +/- 6.0 (Group 1) and 26.9 +/- 6.7 (Group 2) years (Table 1)."
    ),
    EGA = list(
      description = "Gestational age",
      units = "weeks",
      type = "continuous",
      notes = "Screened and not retained (Results); no point estimate reported. Nigerian cohort mean 37.4 +/- 1.4 (Group 1) and 38.8 +/- 0.9 (Group 2) weeks (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 2L,
    age_range = "Nigerian IM cohort mean 28.4 +/- 6.0 and 26.9 +/- 6.7 years by sampling group; US IV cohort 19-44 years (mean 30.0, per Du 2019)",
    weight_range = "Nigerian IM cohort mean 83.5 +/- 6.1 and 79.0 +/- 6.8 kg by sampling group; US IV cohort 57-157 kg (mean 90.3, per Du 2019)",
    weight_median = "85 kg (the reference weight of the covariate model)",
    sex_female_pct = 100,
    race_ethnicity = "Nigerian women (IM cohort); US women, race not reported (IV cohort)",
    disease_state = "Severe preeclampsia (IM cohort) and preeclampsia (IV cohort), antepartum and postpartum",
    dose_range = "IM cohort: Pritchard regimen, MgSO4-7H2O 4 g IV over 20 min plus 10 g IM loading, then 5 g IM every 4 hours for 24 hours. IV cohort: 4 g IV over 20 min loading, then 2 g/h continuous IV infusion.",
    regions = "Nigeria (Aminu Kano Teaching Hospital, Bayero University, Kano) and United States (Stanford)",
    notes = "Pooled analysis of 19 evaluable Nigerian women from a 20-woman prospective cohort receiving the Pritchard regimen (participant 20 excluded for suspected sampling error; 80 samples, 45 antepartum and 35 postpartum, two sparse sampling groups of 5 draws each) and 92 preeclamptic women of the intravenous cohort of Brookfield KF et al., Am J Obstet Gynecol 2016, previously modelled by Du 2019. Nonlinear mixed-effects modelling of the change from baseline in serum magnesium, with the software, random-effect and covariate methods of Du 2019.\n\nUNITS AND THE BASELINE. Doses are MgSO4-7H2O (MW 246.47) while serum magnesium is elemental Mg (MW 24.305). As in the sibling models Du_2019_magnesiumSulfate, Salinger_2013_magnesiumSulfate and Easterling_2018_magnesium_sulfate, this file takes doses in mg of elemental Mg and concentrations in mg/L of elemental Mg: multiply grams of MgSO4-7H2O by 24.305/246.47 * 1000 = 98.6 mg Mg per g (4 g = 394.4 mg Mg; 5 g = 493.1 mg Mg; 10 g = 986.2 mg Mg). `Cc` is the CHANGE FROM BASELINE in mg/L, the fitted dependent variable. Figure 2 of the paper reports total serum magnesium in mmol/L, starting from 0.74 mmol/L at time zero, i.e. the Du 2019 simulation baseline of 0.74 mmol/L = 18 mg/L; that constant is supplied as the fixed parameter `lrbase` and the total is the derived variable `CcTotal`. Divide mg/L by 24.305 to obtain mmol/L."
  )

  ini({
    # Structural parameters from Brookfield 2021 Table 2 ('Pharmacokinetic
    # parameters of the updated model'). Reference subject: WT = 85 kg,
    # CREAT = 0.8 mg/dL (centring inherited from Du 2019; see covariateData).
    # Dose units: mg of elemental Mg (multiply g of MgSO4-7H2O by 98.6).
    # Concentration units: mg/L of elemental Mg, as CHANGE FROM BASELINE.
    lcl <- log(3.52); label("Clearance for the reference subject (L/h)") # Brookfield 2021 Table 2, CL (L/h) 3.52, 2.9% RSE
    lvc <- log(16.9); label("Central volume of distribution for the reference subject (L)") # Brookfield 2021 Table 2, Vc (L) 16.9, 2.8% RSE
    lq <- log(3.62); label("Intercompartmental clearance for the reference subject (L/h)") # Brookfield 2021 Table 2, Q (L/h) 3.62, 18.9% RSE
    lvp <- log(14.3); label("Peripheral volume of distribution for the reference subject (L)") # Brookfield 2021 Table 2, Vp (L) 14.3, 4.6% RSE
    lka <- log(0.451); label("Intramuscular first-order absorption rate constant (1/h)") # Brookfield 2021 Table 2, Ka (hr-1) 0.451, 21.1% RSE
    lfdepot <- fixed(log(0.91)); label("Intramuscular bioavailability (fraction)") # Brookfield 2021 Table 2, F 0.91 (fixed)

    # Endogenous magnesium baseline. Not a parameter of the fitted model (the
    # dependent variable is the change from baseline); Figure 2 starts every
    # profile at 0.74 mmol/L, the Du 2019 simulation baseline. 0.74 mmol/L *
    # 24.305 = 18 mg/L.
    lrbase <- fixed(log(18)); label("Assumed endogenous baseline serum magnesium (mg/L)") # Brookfield 2021 Figure 2, time-zero value 0.74 mmol/L; Du 2019 Model Simulations, '0.74 mmol/L (18 mg/L)'

    # Covariate effects, Brookfield 2021 Table 2. The weight exponents are
    # single values shared across two parameters each ('WT exponent for CL and
    # Q', 'WT exponent for Vc and Vp'), both fixed.
    cov_creat_cl <- -0.73; label("Power exponent of (CREAT/0.8) on CL (unitless)") # Brookfield 2021 Table 2, serum creatinine exponent for CL, theta -0.73, 15.5% RSE
    cov_wt_cl_q <- fixed(0.75); label("Allometric power exponent of (WT/85) on CL and Q (unitless)") # Brookfield 2021 Table 2, WT exponent for CL and Q 0.75 (fixed)
    cov_wt_vc_vp <- fixed(1.0); label("Allometric power exponent of (WT/85) on Vc and Vp (unitless)") # Brookfield 2021 Table 2, WT exponent for Vc and Vp 1 (fixed)

    # Random effects, Brookfield 2021 Table 2, reported as CV%. Converted to
    # log-scale variances with omega^2 = log(1 + CV^2), the inverse of the
    # CV = sqrt(exp(omega^2) - 1) definition of Du 2019 Methods (to which
    # Brookfield 2021 defers). No covariance terms are reported.
    etalcl ~ 0.08784 # Brookfield 2021 Table 2, IIV on CL 30.3 CV%: log(1 + 0.303^2)
    etalvc ~ 0.16821 # Brookfield 2021 Table 2, IIV on Vc 42.8 CV%: log(1 + 0.428^2)
    etalka ~ 0.38474 # Brookfield 2021 Table 2, IIV on Ka 68.5 CV%: log(1 + 0.685^2)

    # Interoccasion variability on CL, antepartum versus postpartum. One IOV
    # deviation per subject, switched on by the antepartum indicator PREG, as in
    # the Du 2019 final-model equation exp(eta_CL,i + AP_ij * eta_IOV,i).
    etaiov_cl_1 ~ 0.06015 # Brookfield 2021 Table 2, IOV on CL antepartum or postpartum 24.9 CV%: log(1 + 0.249^2)

    # Residual error, Brookfield 2021 Table 2: combined proportional + additive
    # on the change from baseline (combined form per Du 2019 Methods).
    propSd <- 0.32; label("Proportional residual error (fraction)") # Brookfield 2021 Table 2, Proportional (CV%) 32.0
    addSd <- 5.96; label("Additive residual error (mg/L)") # Brookfield 2021 Table 2, Additive (mg/L) 5.96
  })
  model({
    # Individual parameters. PREG (1 = antepartum, 0 = postpartum) enters only
    # as the switch on the IOV deviation; no antepartum fixed effect is reported.
    cl <- exp(lcl + etalcl + PREG * etaiov_cl_1) *
      (CREAT / 0.8)^cov_creat_cl *
      (WT / 85)^cov_wt_cl_q
    vc <- exp(lvc + etalvc) * (WT / 85)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 85)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 85)^cov_wt_vc_vp
    ka <- exp(lka + etalka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment disposition with first-order absorption from an
    # intramuscular depot and linear elimination from central. Intravenous
    # doses (loading infusion, maintenance infusion) go to central; IM doses to
    # depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # Cc: CHANGE FROM BASELINE in serum magnesium (mg/L elemental Mg), the
    # fitted dependent variable.
    Cc <- central / vc

    # Total serum magnesium as plotted in Figure 2: change from baseline plus a
    # population-average baseline (mg/L; divide by 24.305 for mmol/L).
    Cc_total <- Cc + exp(lrbase)

    Cc ~ prop(propSd) + add(addSd)
  })
}
