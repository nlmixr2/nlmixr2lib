Piersanti_2024_insulin <- function() {
  description <- paste(
    "Linear C-peptide and insulin kinetic model used to separate the endogenous and",
    "exogenous contributions to plasma insulin during a standardized meal test in 21",
    "healthy adults, with and without prior inhalation of Technosphere human insulin.",
    "The insulin secretion rate (equal to the C-peptide secretion rate, since the two are",
    "co-secreted equimolarly) is an error-free forcing input that drives a two-compartment",
    "C-peptide model (Eaton / Van Cauter kinetics) and a one-compartment endogenous",
    "insulin model. Exogenous insulin is dosed into a separate central compartment that",
    "shares the endogenous insulin volume and elimination rate constant; this is the",
    "intravenous-equivalent disposition the paper uses to compute absolute bioavailability.",
    "Pulmonary absorption of the inhaled insulin is not modelled. Typical values are the",
    "means across subjects of the individual estimates.",
    sep = " "
  )
  reference <- paste(
    "Piersanti A, Pacini G, Tura A, D'Argenio DZ, Morettini M. (2024). An in-silico",
    "modeling approach to separate exogenous and endogenous plasma insulin appearance,",
    "with application to inhaled insulin. Sci Rep 14:10936. doi:10.1038/s41598-024-61293-y.",
    sep = " "
  )
  vignette <- "Piersanti_2024_insulin"

  units <- list(
    time = "min",
    dosing = "pmol",
    concentration = "pmol/L"
  )

  covariateData <- list(
    INSULIN_SECRETION_RATE = list(
      description = paste(
        "Pancreatic insulin secretion rate, equal to the C-peptide secretion rate because",
        "insulin and C-peptide are co-secreted equimolarly from proinsulin"
      ),
      units = "pmol/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying error-free forcing input supplied at every record and linearly",
        "interpolated between records (declared linear() in model()). Piersanti 2024",
        "obtains it per subject by deconvolving plasma C-peptide with the two-compartment",
        "C-peptide model, as a piecewise linear function with break points at the sampling",
        "times (0, 7, 15, 30, 60, 120, 240, 300, 360 min); linear interpolation between",
        "records at those times reproduces that function exactly. The value at the first",
        "record also sets the basal steady state of every secretion-driven state.",
        sep = " "
      ),
      source_name = "CPSR(t)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "insulin (exogenous, inhaled human insulin)",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    insulin = list(analyte = "insulin (endogenous)", units = "pmol", specimen = "plasma", verified = TRUE),
    central_cpeptide = list(analyte = "C-peptide", units = "pmol", specimen = "plasma", verified = TRUE),
    peripheral1_cpeptide = list(analyte = "C-peptide", units = "pmol", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 21,
    n_studies = 1,
    age_range = "28.5 +/- 8.6 years (mean +/- SD)",
    weight_range = "76.8 +/- 13.5 kg (mean +/- SD); BMI 26.5 +/- 3.0 kg/m^2",
    sex_female_pct = 100 * 11 / 21,
    race_ethnicity = "14 Caucasian, 3 Asian, 2 African American, 1 Hispanic, 1 American Indian",
    disease_state = "healthy volunteers",
    dose_range = "single inhaled dose of 20 or 22 U Technosphere insulin (Gen2B inhaler) before a standardized ~600 kcal meal",
    regions = "not reported",
    notes = paste(
      "Phase 1, single-centre, open-label, randomized crossover study MKC-TI-141 (Table 1).",
      "Each subject had two standardized meal tests on separate days, one preceded by",
      "inhaled insulin, with plasma glucose, insulin and C-peptide sampled at 0, 7, 15, 30,",
      "60, 120, 240, 300 and 360 min. Fasting values: glucose 89.0 +/- 6.7 mg/dL, insulin",
      "7.9 +/- 4.8 uU/mL, C-peptide 1.3 +/- 0.6 ng/mL.",
      sep = " "
    )
  )

  ini({
    # ---- Insulin kinetics (Piersanti 2024 Eq. 3; Table 2 'Estimated parameters_Step 2a') ----
    # Individual maximum-likelihood estimates (ADAPT 5) from the meal test without inhaled
    # insulin; the table reports their mean +/- SD across the 21 subjects. The SDs (V_I 5.740 L,
    # n 0.050 1/min) describe the spread of individual estimates, not a population variance,
    # so no interindividual variability is encoded.
    lvc <- log(15.680) ; label("Insulin distribution volume V_I (L)") # Table 2 Step 2a: V_I = 15.680 +/- 5.740 L
    lkel <- log(0.120) ; label("Insulin elimination rate constant n (1/min)") # Table 2 Step 2a: n = 0.120 +/- 0.050 min^-1

    # ---- C-peptide kinetics (Table 2 'Calculated parameters_Step 1') ----
    # Calculated per subject from body surface area, age and sex by the Van Cauter 1992
    # method, not estimated, hence fixed(). The paper's rate constants use the Eaton /
    # Van Cauter (Cobelli) index convention, k_ij = transfer from compartment j to
    # compartment i, so the paper's k21 (central -> peripheral) is the canonical lk12 and
    # the paper's k12 (peripheral -> central) is the canonical lk21. See the vignette for
    # the check of this mapping against the Van Cauter macro-constant conversion.
    lvc_cpeptide <- fixed(log(4.223)) ; label("C-peptide central distribution volume V_CP1 (L)") # Table 2 Step 1: V_CP1 = 4.223 +/- 0.350 L
    lk12_cpeptide <- fixed(log(0.052)) ; label("C-peptide transfer rate constant central -> peripheral, paper k21 (1/min)") # Table 2 Step 1: k21 = 0.052 +/- 0.001 min^-1
    lk21_cpeptide <- fixed(log(0.050)) ; label("C-peptide transfer rate constant peripheral -> central, paper k12 (1/min)") # Table 2 Step 1: k12 = 0.050 +/- 0.001 min^-1
    lkel_cpeptide <- fixed(log(0.059)) ; label("C-peptide elimination rate constant from the central compartment, paper k01 (1/min)") # Table 2 Step 1: k01 = 0.059 +/- 0.001 min^-1

    # ---- Residual error ----
    # Not reported: ADAPT maximum-likelihood fits whose variance model is not given (the
    # paper reports Studentized residuals only). Fixed to zero; the assay CVs reported in
    # the Experimental protocol (insulin ECLIA 4-5%, C-peptide 8-9%) are the natural
    # replacements if the model is refitted.
    propSd_Cinsulin <- fixed(0) ; label("Proportional residual SD on total plasma insulin; not reported (fraction)") # Not reported; fixed to 0
    propSd_cpeptide <- fixed(0) ; label("Proportional residual SD on plasma C-peptide; not reported (fraction)") # Not reported; fixed to 0
  })

  model({
    # Piecewise linear secretion rate between records (Model implementation section).
    linear(INSULIN_SECRETION_RATE)

    vc <- exp(lvc)
    kel <- exp(lkel)
    vc_cpeptide <- exp(lvc_cpeptide)
    k12_cpeptide <- exp(lk12_cpeptide)
    k21_cpeptide <- exp(lk21_cpeptide)
    kel_cpeptide <- exp(lkel_cpeptide)

    # ---- C-peptide: two-compartment model of Eaton et al. (Step 1) ----
    # Amounts in pmol; secretion enters the central (plasma) compartment. Started at the
    # basal steady state implied by the first secretion value.
    d/dt(central_cpeptide) <- -(kel_cpeptide + k12_cpeptide) * central_cpeptide +
      k21_cpeptide * peripheral1_cpeptide + INSULIN_SECRETION_RATE
    d/dt(peripheral1_cpeptide) <- k12_cpeptide * central_cpeptide - k21_cpeptide * peripheral1_cpeptide
    central_cpeptide(0) <- INSULIN_SECRETION_RATE / kel_cpeptide
    peripheral1_cpeptide(0) <- INSULIN_SECRETION_RATE / kel_cpeptide * k12_cpeptide / k21_cpeptide

    # ---- Endogenous insulin: one-compartment model (Eq. 3, Step 2) ----
    # d/dt A_Iendo = -n * A_Iendo + CPSR(t),  A_Iendo(0) = CPSR(0) / n
    d/dt(insulin) <- -kel * insulin + INSULIN_SECRETION_RATE
    insulin(0) <- INSULIN_SECRETION_RATE / kel

    # ---- Exogenous insulin: intravenous-equivalent disposition (Eqs. 12-13) ----
    # The paper assumes exogenous insulin reaching plasma has the same V_I and n as
    # endogenous insulin. A dose into central gives the profile whose area is
    # AUC_IV = Dose / (V_I * n); dosing F * Dose gives the profile for a bioavailability F.
    d/dt(central) <- -kel * central

    # ---- Outputs (pmol/L) ----
    Cendo <- insulin / vc # Iendo(t) = A_Iendo(t) / V_I
    Cc <- central / vc # exogenous insulin contribution Iexo(t)
    Cinsulin <- Cendo + Cc # total plasma insulin I(t) = Iendo(t) + Iexo(t)  (Eq. 4)
    Cc_cpeptide <- central_cpeptide / vc_cpeptide

    Cinsulin ~ prop(propSd_Cinsulin)
    Cc_cpeptide ~ prop(propSd_cpeptide)
  })
}
