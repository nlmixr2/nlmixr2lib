Ketema_2021_benzathine_benzylpenicillin_g <- function() {
  description <- "One-compartment population PK model for benzylpenicillin released from an intramuscular depot of a powdered generic benzathine benzylpenicillin G preparation, with two sequential first-order absorption stages (t1/2,abs-1 fixed at 0.455 day, estimated t1/2,abs-2 = 12.0 day) and a fixed, allometrically scaled elimination rate constant, giving flip-flop kinetics. Fat-free mass scales the apparent volume of distribution and the elimination rate constant; unlike the Hand 2019 structural model it was adapted from, no BMI effect on absorption was retained. Fitted to 190 serum benzylpenicillin concentrations collected 7-28 days after one 4-weekly injection in 74 Ethiopian children and adults with rheumatic heart disease receiving secondary prophylaxis (Ketema 2021)."
  reference <- paste(
    "Ketema EB, Gishen NZ, Hailu A, Leul A, Hadgu A, Hagos K, Berhane S,",
    "Tsega T, Page-Sharp M, Davis TME, Moore B, Batty KT, Carapetis J,",
    "Salman S, Manning L. High risk of early sub-therapeutic penicillin",
    "concentrations after intramuscular benzathine penicillin G injections",
    "in Ethiopian children and adults with rheumatic heart disease.",
    "PLoS Negl Trop Dis. 2021;15(6):e0009399.",
    "doi:10.1371/journal.pntd.0009399.",
    "The structural model is that of Hand 2019,",
    "modellib('Hand_2019_benzathine_benzylpenicillin_g').",
    sep = " "
  )
  vignette <- "Ketema_2021_benzathine_benzylpenicillin_g"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  # Doses are milligrams of the benzathine benzylpenicillin G salt (Methods,
  # 'Administration of BPG': 900 mg (1.2 MU) for >27 kg, 450 mg (0.6 MU) for
  # <27 kg); the analyte is benzylpenicillin in serum (Methods, 'Blood
  # sampling' and 'Measurement of penicillin concentrations'). V is therefore
  # an apparent V/F absorbing the salt-to-penicillin mass ratio and the unknown
  # bioavailable fraction, as Table 1 labels it.
  compartmentData <- list(
    depot = list(
      analyte = "benzathine benzylpenicillin g",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "benzathine benzylpenicillin g",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "benzylpenicillin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass, the allometric size descriptor for the apparent volume of distribution and for the fixed elimination rate constant.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 70 kg: Table 1 reports kel as 'h-1.70kg-1' and V/F as",
        "'l.70kg-1'. Results: 'Gender and BMI are required to estimate",
        "individual fat free mass, a key component of the PK model'; Discussion:",
        "'we applied an accepted formula to estimate FFM which depends on gender,",
        "weight and height'. The paper prints no FFM equation; it reuses the",
        "Hand 2019 model (reference 16), which derived FFM from weight and BMI",
        "with the Anderson and Holford 2009 reparameterisation of the",
        "Janmahasatian equation: FFM = WHSmax * WT / (WHS50 + BMI), with",
        "WHSmax = 42.92, WHS50 = 30.93 (male) and WHSmax = 37.99,",
        "WHS50 = 35.98 (female). Both V/F (exponent 1) and kel (exponent -1/4)",
        "are scaled by FFM as in Hand 2019, so CL = kel * V scales with",
        "FFM^(3/4). Absorption parameters are not size-scaled.",
        "Assumed time-fixed at baseline.",
        sep = " "
      ),
      source_name = "FFM"
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index; the Hand 2019 effect of BMI >= 25 kg/m^2 on t1/2,abs-2 was re-tested and not retained.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods: 'The influence of body mass index (BMI) using a reported",
        "cut-off of 25 kg/m2 and each unit between 20-30 kg/m2, on absorption",
        "profile was re-evaluated'. Results: 'there was no significant effect of",
        "an elevated BMI on absorption when evaluated across units between 20",
        "and 30 kg/m2'; only three participants had BMI > 25 kg/m^2. Table 1",
        "lists the BMI effect as N/A for the Ethiopian model. BMI still enters",
        "the fat-free-mass derivation (see FFM).",
        sep = " "
      ),
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 74L,
    n_studies = 1L,
    n_observations = 190L,
    age_median = "21 years (IQR 17-30)",
    weight_median = "47 kg (IQR 37.5-53)",
    bmi_median = "18 kg/m^2 (IQR 16-20); 3 participants above 25, none above 30",
    sex_female_pct = 67.6,
    race_ethnicity = "Ethiopian",
    disease_state = "children and adults with acute rheumatic fever or rheumatic heart disease receiving 4-weekly intramuscular benzathine benzylpenicillin G secondary prophylaxis for at least 3 months",
    dose_range = "900 mg (1.2 MU) benzathine benzylpenicillin G intramuscularly for weight > 27 kg (65 participants) or 450 mg (0.6 MU) for weight < 27 kg (9 participants), every 28 days (one participant every 21 days); powdered generic preparation (Ethiopian Pharmaceuticals Manufacturing Factory) reconstituted in sterile water",
    regions = "Ethiopia (Ayder Comprehensive Specialized Hospital, Mekelle, Tigray)",
    notes = paste(
      "Prospective cohort, February-October 2018. 106 enrolled (40 children,",
      "66 adults); 32 excluded from the PK analysis for missing data (27 without",
      "BMI, 2 without sex, needed for fat-free mass) or implausible profiles",
      "(2 with Day 21 above Day 14). One 4-weekly injection cycle was sampled",
      "per participant: Day 14, 21 and 28 (pre-dose), with Day 7 added during",
      "the study where possible. Serum benzylpenicillin by LC-MS (LOQ 1 ng/mL,",
      "LOD 0.5 ng/mL). Creatinine was not measured. NONMEM 7.2.0, FOCE-INTER,",
      "natural-log concentrations. Demographics: Results text and S1 Table.",
      "Final estimates and bootstrap: Table 1. VPC: Figure 2. Individual time",
      "above 20 and 10 ng/mL: Figure 3.",
      sep = " "
    )
  )

  ini({
    # ==========================================================================
    # Disposition
    # ==========================================================================
    # Table 1 'kel (h-1.70kg-1)' = 1.32 [FIX]; Methods: 'fixing the elimination
    # constant from the central compartment (kel) to 1.32 h-1.70kg-1 as in
    # previous studies'. Converted to 1/day because every absorption parameter
    # is expressed in days.
    lkel <- fixed(log(1.32 * 24))
    label("Elimination rate constant at 70 kg fat-free mass (1/day)") # Table 1: kel = 1.32 h-1.70kg-1 [FIX] -> 31.68 1/day

    lvc <- log(54.8)
    label("Apparent volume of distribution V/F at 70 kg fat-free mass (L)") # Table 1: V/F = 54.8 l.70kg-1 (bootstrap 53.8, 95% CI 43.9-66.3)

    # Allometric exponents carried a priori from the Hand 2019 structural model
    # (Methods: 'This model incorporated allometric scaling (to standard weight
    # of 70kg)'); not estimated.
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F; applied a priori (unitless)") # Hand 2019 structural model: exponent 1 on V
    cov_ffm_kel <- fixed(-0.25)
    label("Allometric exponent of fat-free mass on kel; applied a priori (unitless)") # Hand 2019 structural model: exponent -1/4 on kel

    # ==========================================================================
    # Absorption: two sequential first-order stages, parameterised by half-life
    # ==========================================================================
    # Methods: 'Because no concentration data until 7 days after the dose were
    # available, the faster absorption half-life (t1/2, abs-1) was fixed to the
    # value determined in the prior model.'
    lthalf_abs1 <- fixed(log(0.455))
    label("Fast absorption half-life from the injection depot, t1/2,abs-1 (day)") # Table 1: t1/2,abs-1 = 0.455 days [FIX]
    lthalf_abs2 <- log(12.0)
    label("Slow absorption half-life into the central compartment, t1/2,abs-2 (day)") # Table 1: t1/2,abs-2 = 12.0 days (bootstrap 11.7, 95% CI 8.75-17.7)

    # ==========================================================================
    # Inter-individual variability
    # ==========================================================================
    # Table 1 prints IIV as a percentage without a footnote. The same modelling
    # group's tables for this structural model (Hand 2019 Table 3; Kado 2023
    # Table 2) state 'IIV ... presented as 100% x sqrt(variability estimate)',
    # so omega^2 = (percentage / 100)^2:
    #   var(t1/2,abs-1) = 1.05^2 = 1.1025   (Table 1: IIV 105%)
    #   var(t1/2,abs-2) = 0.73^2 = 0.5329   (Table 1: IIV 73%)
    #   var(V/F)        = 0.48^2 = 0.2304   (Table 1: IIV 48%)
    # Correlations: r(t1/2,abs-1, t1/2,abs-2) = -1 [FIX] and
    # r(t1/2,abs-2, V/F) = -0.18 (Table 1). With r12 = -1 the two absorption etas
    # are collinear, which forces r(t1/2,abs-1, V/F) = +0.18. A correlation of
    # exactly -1 makes the block singular, so every off-diagonal is scaled by
    # 0.99 (the convention used for Hand 2019); the variances are unchanged:
    #   cov(abs-1, abs-2) = 0.99 * (-1.00) * 1.05 * 0.73 = -0.758835
    #   cov(abs-1, V/F)   = 0.99 * (+0.18) * 1.05 * 0.48 = +0.0898128
    #   cov(abs-2, V/F)   = 0.99 * (-0.18) * 0.73 * 0.48 = -0.06244416
    etalthalf_abs1 + etalthalf_abs2 + etalvc ~ c(
      1.1025,
      -0.758835, 0.5329,
      0.0898128, -0.06244416, 0.2304
    )

    # ==========================================================================
    # Residual variability
    # ==========================================================================
    # Natural-log concentrations were modelled (Methods), so the additive
    # log-scale residual is proportional on the linear scale.
    propSd <- 0.37
    label("Proportional residual error (fraction)") # Table 1: RV = 37% (bootstrap 36, 95% CI 28-42)
  })

  model({
    ffmRef <- 70 # kg -- Table 1 reports kel and V/F per 70 kg

    vc <- exp(lvc + etalvc) * (FFM / ffmRef)^cov_ffm_vc
    kel <- exp(lkel) * (FFM / ffmRef)^cov_ffm_kel

    thalf_abs1 <- exp(lthalf_abs1 + etalthalf_abs1)
    thalf_abs2 <- exp(lthalf_abs2 + etalthalf_abs2)
    ka1 <- log(2) / thalf_abs1
    ka2 <- log(2) / thalf_abs2

    # depot --ka1--> transit1 --ka2--> central (V/F) --kel-->
    d/dt(depot) <- -ka1 * depot
    d/dt(transit1) <- ka1 * depot - ka2 * transit1
    d/dt(central) <- ka2 * transit1 - kel * central

    # mg/L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
