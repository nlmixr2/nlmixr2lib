Teder_2021_acetylcysteine <- function() {
  description <- "Three-compartment population PK model for total N-acetylcysteine (NAC) after a 600 mg intravenous bolus and a 600 mg enteral dose in critically ill adults with pneumonia, isolated acute brain injury or abdominal sepsis (Teder 2021): first-order absorption without lag time, logit-normal oral bioavailability (typical 11.6%), exponential IIV on every parameter, multiplicative brain-injury-group factors on V, CL, ka, V2 and Q2, and route-specific combined additive and proportional residual error."
  reference <- "Teder K, Maddison L, Soeorg H, Meos A, Karjagin J. The Pharmacokinetic Profile and Bioavailability of Enteral N-Acetylcysteine in Intensive Care Unit. Medicina (Kaunas). 2021;57(11):1218. doi:10.3390/medicina57111218. PMID: 34833436; PMCID: PMC8620940."
  vignette <- "Teder_2021_acetylcysteine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "N-acetylcysteine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "N-acetylcysteine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "N-acetylcysteine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "N-acetylcysteine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DIS_TBI = list(
      description = "Patient belongs to the isolated acute brain injury group (1) or to the pneumonia or abdominal sepsis group (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pneumonia ('lung') group and abdominal sepsis ('gut') group pooled)",
      notes = "Subject-level, time-fixed. Teder 2021 Table 4 multiplies V, CL, KA, V2 and Q2 by Theta1-Theta5 'brain group'. The brain group was 'isolated acute brain injury of traumatic and non-traumatic origin': 18 of its 19 patients had a traumatic brain injury and one an ischaemic stroke (Section 3.3), so the group is mapped to DIS_TBI; set DIS_TBI = 1 for any patient of that group.",
      source_name = "brain group (Table 4, Theta1-Theta5)"
    ),
    ROUTE_ORAL = list(
      description = "Observation follows the enteral dose (1) or the intravenous dose (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous bolus)",
      notes = "Per-record indicator read by the residual-error model only: Teder 2021 Table 4 estimates separate proportional and additive residual errors for intravenous and oral data. The structural route branch is carried by the dose record's target compartment ('central' for the IV bolus, 'depot' for the enteral dose), so ROUTE_ORAL does not enter any structural equation. Set it on observation rows according to the route of the dose the observation follows.",
      source_name = "route of administration (Table 4 residual variability rows 'Intravenous' / 'Oral')"
    )
  )

  covariatesDataExcluded <- list(
    DIS_SEPSIS = list(
      description = "Patient belongs to the abdominal sepsis ('gut') group",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Each study group was tested as a covariate (Methods 2.5); only the brain group was retained (Table 4). Oral bioavailability did not differ among the groups (Results 3.5)."
    ),
    DIS_PNEUMONIA = list(
      description = "Patient belongs to the pneumonia ('lung') group",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Each study group was tested as a covariate (Methods 2.5); not retained (Table 4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    age_range = "group medians 61-71 years (IQR 50-78)",
    weight_range = "group medians 76-80 kg (IQR 66-96)",
    height_range = "group medians 169-175 cm (IQR 167-180)",
    sex_female_pct = 27.8,
    race_ethnicity = "Not reported (single centre in Estonia)",
    disease_state = "Critically ill adults in the intensive care unit receiving NAC as a mucolytic: established pneumonia (lung group, n = 18), isolated acute brain injury of traumatic or non-traumatic origin (brain group, n = 19), abdominal sepsis (gut group, n = 17)",
    dose_range = "600 mg IV bolus (in 10 mL saline) on study day 1, then 600 mg NAC powder dissolved in water by nasogastric tube or orally 24 h later",
    regions = "Estonia (2nd Intensive Care Unit, Tartu University Hospital)",
    notes = "Prospective study, September 2012 to January 2017. 59 patients enrolled, 54 analysed (Results 3.1); 39 male / 15 female (Table 1). APACHE II on admission group medians 19-22. Total plasma NAC by HPLC after reduction and derivatisation, LLOQ 0.13 mg/L; BLQ samples entered the fit as LLOQ/2."
  )

  ini({
    # Structural parameters: Teder 2021 Table 4 (final population PK model)
    lvc <- log(11.80); label("Central volume of distribution V0, non-brain-injury groups (L)") # Table 4 V0 = 11.80 L (SE 1.44)
    lcl <- log(3.57); label("Clearance CL0, non-brain-injury groups (L/h)") # Table 4 CL0 = 3.57 L/h (SE 0.20)
    lka <- log(0.33); label("First-order absorption rate constant KA0, non-brain-injury groups (1/h)") # Table 4 KA0 = 0.33 1/h (SE 0.09)
    logitfdepot <- -2.03; label("Logit of oral bioavailability (unitless)") # Table 4 F = -2.03 (SE 0.07); bioavailability = 1/(1+exp(2.03)) = 0.116 (Results 3.5: 11.6%)
    lvp <- log(12.0); label("First peripheral volume of distribution V20, non-brain-injury groups (L)") # Table 4 V20 = 12.0 L (SE 2.0)
    lq <- log(4.60); label("Intercompartmental clearance Q20 to the first peripheral compartment, non-brain-injury groups (L/h)") # Table 4 Q20 = 4.60 L/h (SE 0.73)
    lvp2 <- log(8.62); label("Second peripheral volume of distribution V3 (L)") # Table 4 V3 = 8.62 L (SE 0.98)
    lq2 <- log(43.8); label("Intercompartmental clearance Q3 to the second peripheral compartment (L/h)") # Table 4 Q3 = 43.8 L/h (SE 6.46)

    # Brain-injury-group multiplicative factors (Table 4, P = P0 * Theta^brain)
    cov_tbi_vc <- 1.59; label("Multiplicative factor on V for the brain injury group (unitless)") # Table 4 Theta1 = 1.59 (SE 0.29)
    cov_tbi_cl <- 1.99; label("Multiplicative factor on CL for the brain injury group (unitless)") # Table 4 Theta2 = 1.99 (SE 0.28)
    cov_tbi_ka <- 2.63; label("Multiplicative factor on KA for the brain injury group (unitless)") # Table 4 Theta3 = 2.63 (SE 0.98)
    cov_tbi_vp <- 2.07; label("Multiplicative factor on V2 for the brain injury group (unitless)") # Table 4 Theta4 = 2.07 (SE 0.47)
    cov_tbi_q <- 2.16; label("Multiplicative factor on Q2 for the brain injury group (unitless)") # Table 4 Theta5 = 2.16 (SE 0.49)

    # IIV: Table 4 footnote a reports SQRT(OMEGA) x 100, so omega^2 = (value/100)^2.
    # For F the same quantity is an SD on the logit scale (footnote a).
    etalvc ~ 0.316969 # Table 4 IIV V0 56.3 -> 0.563^2
    etalcl ~ 0.322624 # Table 4 IIV CL0 56.8 -> 0.568^2
    etalka ~ 1.21 # Table 4 IIV KA0 110 -> 1.10^2
    etalogitfdepot ~ 0.212521 # Table 4 IIV F 46.1 (logit-scale SD x 100) -> 0.461^2
    etalvp ~ 0.447561 # Table 4 IIV V20 66.9 -> 0.669^2
    etalq ~ 0.399424 # Table 4 IIV Q20 63.2 -> 0.632^2
    etalvp2 ~ 0.271441 # Table 4 IIV V3 52.1 -> 0.521^2
    etalq2 ~ 0.304704 # Table 4 IIV Q3 55.2 -> 0.552^2

    # Residual error: combined additive and proportional, separate for IV and
    # oral data (Results 3.5; Table 4 'Residual variability'), read as SDs.
    propSd_Cc_iv <- 0.034; label("Proportional residual error SD after IV dosing (fraction)") # Table 4 Intravenous, proportional 3.4% (SE 1.3)
    addSd_Cc_iv <- 0.3; label("Additive residual error SD after IV dosing (mg/L)") # Table 4 Intravenous, additive 0.3 mg/L (SE 0.1)
    propSd_Cc_oral <- 0.082; label("Proportional residual error SD after enteral dosing (fraction)") # Table 4 Oral, proportional 8.2% (SE 1.8)
    addSd_Cc_oral <- 0.07; label("Additive residual error SD after enteral dosing (mg/L)") # Table 4 Oral, additive 0.07 mg/L (SE 0.03)
  })

  model({
    vc <- exp(lvc + etalvc) * cov_tbi_vc^DIS_TBI
    cl <- exp(lcl + etalcl) * cov_tbi_cl^DIS_TBI
    ka <- exp(lka + etalka) * cov_tbi_ka^DIS_TBI
    vp <- exp(lvp + etalvp) * cov_tbi_vp^DIS_TBI
    q <- exp(lq + etalq) * cov_tbi_q^DIS_TBI
    vp2 <- exp(lvp2 + etalvp2)
    q2 <- exp(lq2 + etalq2)

    # Methods 2.5: bioavailability = 1/(1 + EXP(-(F + IIVF))) = expit(F + IIVF)
    logitfdepot_ind <- logitfdepot + etalogitfdepot
    fdepot <- expit(logitfdepot_ind)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # Route is selected by the dose record's cmt: 'central' for the IV bolus,
    # 'depot' for the enteral dose.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    f(depot) <- fdepot

    # Dose in mg, volume in L -> mg/L (Table 4 additive error unit)
    Cc <- central / vc

    propSd <- propSd_Cc_oral * ROUTE_ORAL + propSd_Cc_iv * (1 - ROUTE_ORAL)
    addSd <- addSd_Cc_oral * ROUTE_ORAL + addSd_Cc_iv * (1 - ROUTE_ORAL)
    Cc ~ add(addSd) + prop(propSd)
  })
}
