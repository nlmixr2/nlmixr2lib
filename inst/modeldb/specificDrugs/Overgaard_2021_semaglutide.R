Overgaard_2021_semaglutide <- function() {
  description <- "Two-compartment population PK model for oral semaglutide (co-formulated with SNAC) in healthy adults and adults with renal or hepatic impairment, with first-order oral absorption whose rate constant and bioavailability depend on the post-dose fasting time, a 240 mL water-volume effect and a body-weight effect on bioavailability, and dose-to-dose (inter-occasion) variability on bioavailability. The disposition model (CL, Vc, Q, Vp, weight and type 2 diabetes effects, and their IIV) is fixed to the subcutaneous/intravenous model of Overgaard 2019 (Overgaard 2021)."
  reference <- paste(
    "Overgaard RV, Navarria A, Ingwersen SH, Baekdal TA, Kildemoes RJ.",
    "Clinical Pharmacokinetics of Oral Semaglutide: Analyses of Data from",
    "Clinical Pharmacology Trials. Clin Pharmacokinet. 2021;60(10):1335-1348.",
    "doi:10.1007/s40262-021-01025-x.",
    "Parameter estimates are Electronic Supplementary Material Table 1; the",
    "fixed CL-Vc covariance is from Overgaard 2019 (Diabetes Ther.",
    "2019;10(2):649-662, doi:10.1007/s13300-019-0581-y) Table 4 footnote.",
    sep = " "
  )
  vignette <- "Overgaard_2021_semaglutide"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  compartmentData <- list(
    depot = list(analyte = "semaglutide", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "semaglutide", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "semaglutide", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects centred on 85 kg (Eq. 7, 8 and 10): exponent 1.01 on CL and Q, 0.923 on Vc and Vp (both fixed from the s.c./i.v. model) and 0.741 on oral bioavailability (estimated). Baseline value.",
      source_name = "weight"
    ),
    DIS_DIAB = list(
      description = "Type 2 diabetes status",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (without type 2 diabetes)",
      notes = "Multiplicative effect 1.09^DIS_DIAB on CL (Eq. 9; ESM Table 1, fixed from the s.c./i.v. model). 16 of the 376 subjects in the analysis had type 2 diabetes (Table 1). The separate re-estimation in 55 subjects with type 2 diabetes estimated a factor of 0.841 on bioavailability, which is not part of this model.",
      source_name = "T2D"
    ),
    DUR_POSTDOSE_FAST = list(
      description = "Post-dose fasting time: minutes from the oral dose to the first food or beverage",
      units = "min",
      type = "continuous",
      notes = paste(
        "Per-dose value. Enters ka as an exponential decay from ka at 30 min towards ka at long fasting (Eq. 1) and bioavailability as (1 - exp(-k * T)) / (1 - exp(-k * 30)) (Eq. 12). Studied values 15, 30, 60, 120, 240 and 300 min (Table 1). Must be strictly positive.",
        "Reference as the source reports it: 30 min (recommended dosing conditions)."
      ),
      source_name = "Tfasting"
    ),
    WATER_240ML = list(
      description = "Dose taken with 240 mL of water",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dose taken with up to 120 mL of water; 50 mL and 120 mL were not distinguished)",
      notes = "Per-dose value. Multiplicative effect 0.637^WATER_240ML on bioavailability (Eq. 11; ESM Table 1). The 50 mL vs 120 mL contrast was removed in backward elimination (Section 2.4).",
      source_name = "240 mL"
    ),
    OCC = list(
      description = "Dose occasion index for the inter-occasion variability on bioavailability",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the inter-occasion random effect",
      notes = "Every oral dose is its own occasion (Eq. 6, eta_F.j for dosing occasion j), so OCC increments with every dose; records between two doses carry the OCC of the dose that opened the interval. Consumed by the ini() nesting syntax 'etaiov_lfdepot ~ ... | OCC', not by a model() expression. rxode2 draws the occasion effect per subject and occasion only when at least one subject has two or more OCC levels; for single-dose tables add one evid = 2 record carrying a second OCC level.",
      source_name = "j (dosing occasion)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 376L, # Table 1, Total column
    n_studies = 6L, # Table 1 (six clinical pharmacology trials)
    n_observations = 14897L, # Section 3.1
    age_range = "19-74 years", # Table 1, Total column
    age_mean = "47.1 years (SD 13.1)", # Table 1
    weight_range = "51.1-122.0 kg", # Table 1
    weight_mean = "80.7 kg (SD 12.7)", # Table 1
    bmi_range = "18.5-40.0 kg/m^2", # Table 1
    sex_female_pct = 22.9, # 86 / 376, Table 1
    diabetes_pct = 4.3, # 16 / 376, Table 1
    renal_function = "330 normal, 46 mild-to-severe renal impairment (end-stage renal disease excluded)", # Table 1
    hepatic_function = "344 normal, 32 mild-to-severe hepatic impairment", # Table 1
    disease_state = "Healthy volunteers and subjects with renal or hepatic impairment (a few with type 2 diabetes)",
    dose_range = "Oral semaglutide 5 mg once daily for 5 days then 10 mg for 5 days (10 mg for 10 days in the dosing-conditions trial; a single 10 mg dose in the scintigraphy trial); all tablets co-formulated with 300 mg SNAC",
    dosing_conditions = "Post-dose fasting 15, 30, 60, 120, 240 or 300 min; 50, 120 or 240 mL of water (Table 1)",
    trials = c("NCT01572753", "NCT01619345", "NCT02014259", "NCT02016911", "NCT02249871", "NCT02172313"),
    notes = "Reference subject: 85 kg, without type 2 diabetes, dosed under the recommended conditions (30 min post-dose fasting, up to 120 mL of water). The disposition parameters and their between-subject variances are fixed from the s.c./i.v. model of Overgaard 2019. The reference bioavailability is the mean over dose occasions, so a zero-random-effect solve (dose-occasion effect 0) gives the median per-dose bioavailability, 0.795 % x exp(-1.060902 / 2) = 0.468 %; fdepot_mean returns the occasion-averaged value."
  )

  ini({
    # Oral absorption: estimated in this analysis (ESM Table 1).
    lka <- log(2.09); label("Oral absorption rate constant at 30 min post-dose fasting (1/h)") # ESM Table 1, ka = 2.09 1/h
    lka_postdosefast_inf <- log(1.35); label("Oral absorption rate constant at long post-dose fasting (1/h)") # ESM Table 1, 'Absorption rate at long-term fasting' = 1.35
    cov_postdosefast_ka <- 0.112; label("Exponential rate of the post-dose fasting time effect on ka (1/min)") # ESM Table 1, 'Fasting time exponent for ka' = 0.112
    lfdepot <- log(0.00795); label("Oral bioavailability at reference conditions, mean over dose occasions (fraction)") # ESM Table 1, F = 0.795 %
    cov_postdosefast_fdepot <- 0.0266; label("Exponential rate of the post-dose fasting time effect on bioavailability (1/min)") # ESM Table 1, 'Fasting time exponent on bioavailability' = 0.0266
    cov_water240_fdepot <- 0.637; label("Bioavailability factor for dosing with 240 mL of water (unitless)") # ESM Table 1, 'Water volume factor on bioavailability (240 mL)' = 0.637
    cov_wt_fdepot <- 0.741; label("Power exponent of body weight on bioavailability (unitless)") # ESM Table 1, 'Weight exponent on bioavailability' = 0.741

    # Disposition: fixed from the s.c./i.v. model (ESM Table 1, all 'fixed').
    lcl <- fixed(log(0.0348)); label("Clearance at 85 kg, without type 2 diabetes (L/h)") # ESM Table 1, CL = 0.0348 fixed
    lvc <- fixed(log(3.59)); label("Central volume at 85 kg (L)") # ESM Table 1, Vc = 3.59 fixed
    lq <- fixed(log(0.304)); label("Intercompartmental clearance at 85 kg (L/h)") # ESM Table 1, Q = 0.304 fixed
    lvp <- fixed(log(4.1)); label("Peripheral volume at 85 kg (L)") # ESM Table 1, Vp = 4.1 fixed
    cov_wt_cl <- fixed(1.01); label("Power exponent of body weight on CL and Q (unitless)") # ESM Table 1, 'Weight exponent on clearance' = 1.01 fixed
    cov_wt_vc <- fixed(0.923); label("Power exponent of body weight on Vc and Vp (unitless)") # ESM Table 1, 'Weight exponent on volume' = 0.923 fixed
    cov_diab_cl <- fixed(1.09); label("Type 2 diabetes factor on CL (unitless)") # ESM Table 1, 'Diabetes status factor on clearance' = 1.09 fixed

    # Between-subject variability, omega^2 = log(1 + CV^2).
    # CL and Vc block fixed from the s.c./i.v. model: CV 15.2 % and 15.4 % (ESM Table 1),
    # covariance 0.0172 (Overgaard 2019 Table 4 footnote). eta_CL also drives Q and eta_Vc drives Vp (Eq. 3, 5).
    etalcl + etalvc ~ fixed(0.022841, 0.0172, 0.023439) # ESM Table 1 IIV CL 15.2 %, Vc 15.4 %; Overgaard 2019 Table 4 covariance 0.0172
    etalka ~ 0.284785 # ESM Table 1, IIV ka 57.4 % CV: log(1 + 0.574^2)
    etalfdepot ~ 0.251712 # ESM Table 1, IIV F 53.5 % CV: log(1 + 0.535^2)
    etaiov_lfdepot ~ 1.060902 | OCC # ESM Table 1, IOV F 137.44 % CV: log(1 + 1.3744^2); one occasion per dose; mean-centred in model()

    # Residual error: additive on log-transformed concentrations (Section 2.4).
    expSd <- 0.124; label("Residual error SD on the log scale (unitless)") # ESM Table 1, 'Exponential error (SD)' = 0.124
  })

  model({
    # Disposition (Eq. 2-5, 7-9).
    cl <- exp(lcl + etalcl) * (WT / 85)^cov_wt_cl * cov_diab_cl^DIS_DIAB
    q <- exp(lq + etalcl) * (WT / 85)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 85)^cov_wt_vc
    vp <- exp(lvp + etalvc) * (WT / 85)^cov_wt_vc

    # Oral absorption rate constant (Eq. 1): exponential approach from ka at 30 min
    # post-dose fasting towards ka at long fasting.
    ka_ref <- exp(lka)
    ka_inf <- exp(lka_postdosefast_inf)
    ka <- ((ka_ref - ka_inf) * exp(-cov_postdosefast_ka * (DUR_POSTDOSE_FAST - 30)) + ka_inf) * exp(etalka)

    # Oral bioavailability (Eq. 6, 10-12), with subject (eta_F.i) and dose-occasion
    # (eta_F.j) random effects. F_ref is the MEAN over dose occasions (Section 4:
    # 'mean bioavailability ... 0.795%'; Fig. 2, 4, 5 and 6a), so the occasion
    # effect is centred by its log-normal mean: exp(eta_F.j - omega_IOV^2 / 2).
    # 1.060902 must equal the etaiov_lfdepot variance in ini().
    # fdepot_mean is the subject's bioavailability averaged over dose occasions.
    f_fast <- (1 - exp(-cov_postdosefast_fdepot * DUR_POSTDOSE_FAST)) / (1 - exp(-cov_postdosefast_fdepot * 30))
    fdepot_mean <- exp(lfdepot + etalfdepot) * (WT / 85)^cov_wt_fdepot *
      cov_water240_fdepot^WATER_240ML * f_fast
    fdepot <- fdepot_mean * exp(etaiov_lfdepot - 1.060902 / 2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot

    # Dose in nmol and vc in L give nmol/L (semaglutide 4113.58 g/mol: 1 mg = 243.1 nmol).
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
