Le_2014_vancomycin <- function() {
  description <- "One-compartment IV population PK model for vancomycin in hospitalized children aged 3 months to 21 years (Le 2014). Clearance scales allometrically with raw body weight (exponent 0.75, no reference-weight divisor), inversely as a power function of serum creatinine (reference 0.4 mg/dL, exponent 0.431), and as a power function of log postnatal age in days normalized to 7.7 (exponent 0.808); volume of distribution scales linearly with body weight (0.644 L/kg). Log-normal inter-individual variability on clearance (41%) and volume (12%) and proportional residual error (32%)."
  reference <- "Le J, Ngu B, Bradley JS, Murray W, Nguyen A, Nguyen L, Romanowski GL, Vo T, Capparelli EV. Vancomycin monitoring in children using Bayesian estimation. Ther Drug Monit. 2014;36(4):510-518. doi:10.1097/FTD.0000000000000039"
  vignette <- "Le_2014_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Vancomycin was administered by intermittent IV infusion (1-1.5 h; Results),
  # so the dose enters `central` directly. Serum vancomycin concentrations were
  # assayed throughout the study (Abstract, Methods, Results).
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales raw kg with no reference-weight divisor: WT^0.75 on CL and WT on Vd (Le 2014 Table 2). Cohort median 22.2 kg (IQR 13.2-37.9 kg; Table 1).",
      source_name = "Wt"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying in the source dataset (Methods: baseline and subsequent SCr values during therapy). Enters CL as (0.4 / CREAT)^0.431 (Le 2014 Table 2). Baseline median 0.37 mg/dL (IQR 0.30-0.50 mg/dL; Table 1).",
      source_name = "SCr"
    ),
    AGE = list(
      description = "Subject chronological age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 reports age in years (median 6.1 years, IQR 2.2-12.2 years; eligibility 3 months to 21 years), whereas Table 2 uses age in days inside [ln(Age)/7.7]^0.808 (Table 2 footnote: 'Age in days'; exp(7.7) ~= 2208 days ~= 6.05 years). Inside model(), AGE in years is converted to days via age_days = AGE * 365.25. Valid for the studied non-neonatal pediatric domain (age >= 3 months, i.e., AGE >= 0.25 years).",
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 138L,
    n_studies = 1L,
    n_sites = 2L,
    n_concentrations = 712L,
    age_range = "3 months to 21 years (eligibility)",
    age_median = "6.1 years (IQR 2.2-12.2); 22% 3 months-<2 years, 51% 2-<12 years, 27% >=12 years",
    weight_median = "22.2 kg (IQR 13.2-37.9); 17% overweight or obese",
    sex_female_pct = 47.8,
    race_ethnicity = c(Hispanic = 42, Caucasian = 28, AfricanAmerican = 6, Asian = 2, OtherUnknown = 22),
    disease_state = "Hospitalized pediatric patients (3 months to 21 years) receiving IV vancomycin for >=48 h with >=3 serum vancomycin concentrations (49% ICU stay, 49% concurrent nephrotoxic medications, 9% concurrent chemotherapeutic agents). Excluded: hemodialysis, cystic fibrosis, or concurrent tacrolimus, cyclosporine, sirolimus, or amphotericin B.",
    dose_range = "Initial vancomycin dose median 44 mg/kg/day (IQR 39-47 mg/kg/day) as 1-1.5 h IV infusions; 12% every 6 h, 72% every 8 h, 10% every 12 h",
    regions = "United States (Miller Children's Hospital, Long Beach, CA; Rady Children's Hospital, San Diego, CA)",
    renal_function = "Baseline serum creatinine median 0.37 mg/dL (IQR 0.30-0.50 mg/dL)",
    notes = "Two-center retrospective cohort study (September 1993 to June 2011; Le 2014 Table 1). Of 1604 pediatric subjects initiated on vancomycin, 138 subjects with 712 serum concentrations met inclusion criteria. Sampling times after end of infusion: <=1 h 3% (27), 1.1-2 h 29% (209), 2.1-3 h 9% (64), 3.1-4 h 4% (29), 4.1-5 h 5% (38), >5 h 49% (345). Fit in NONMEM 7.2 (FOCE with interaction); Table 2 reports the Rich Sample (RS) final population PK model."
  )

  ini({
    # Structural parameters (Le 2014 Table 2, Rich Sample final model).
    # Raw body weight in kg is scaled without a reference-weight divisor:
    #   CL (L/h) = 0.258 * WT^0.75 * (0.4 / CREAT)^0.431 * [log(AGE * 365.25) / 7.7]^0.808
    #   Vd (L)   = 0.644 * WT
    lcl <- log(0.258); label("Clearance coefficient at SCr = 0.4 mg/dL and age = exp(7.7) days (L/h/kg^0.75)") # Le 2014 Table 2: CL (L/hr) = 0.258 * Wt^0.75 * (0.4/SCr)^0.431 * [ln(Age)/7.7]^0.808
    lvc <- log(0.644); label("Volume of distribution coefficient, Vd = exp(lvc) * WT (L/kg)") # Le 2014 Table 2: Vd (L) = 0.644 * Wt

    # Allometric (CL) and isometric (Vd) body-weight exponents.
    cov_wt_cl <- fixed(0.75); label("Allometric body-weight exponent on CL (unitless)") # Le 2014 Results and Table 2: allometric weight Wt^0.75 on CL
    cov_wt_vc <- fixed(1); label("Isometric body-weight exponent on Vd (unitless)") # Le 2014 Results and Table 2: linear weight Wt on Vd

    # Covariate effects on CL (Le 2014 Table 2).
    cov_creat_cl <- 0.431; label("Power exponent on (0.4 / CREAT) for CL (unitless)") # Le 2014 Table 2: (0.4/SCr)^0.431
    cov_age_cl <- 0.808; label("Power exponent on (log(age in days) / 7.7) for CL (unitless)") # Le 2014 Table 2: [ln(Age)/7.7]^0.808

    # Inter-individual variability (Le 2014 Table 2, 'Intersubject Variability').
    # Translated from CV% to log-normal variance via omega^2 = log(1 + CV^2).
    etalcl ~ 0.1553775 # Le 2014 Table 2, CL 'Intersubject Variability' = 41%; omega^2 = log(1 + 0.41^2)
    etalvc ~ 0.0142973 # Le 2014 Table 2, Vd 'Intersubject Variability' = 12%; omega^2 = log(1 + 0.12^2)

    # Residual error (Le 2014 Table 2, 'Residual Error' = 32%; Methods: FOCE with interaction).
    propSd <- 0.32; label("Proportional residual error (fraction)") # Le 2014 Table 2, 'Residual Error' = 32%
  })

  model({
    # 1. Derived covariate terms (Le 2014 Table 2 footnote: Age in days, SCr in mg/dL)
    age_days <- AGE * 365.25
    scr_cl <- (0.4 / CREAT)^cov_creat_cl
    age_cl <- (log(age_days) / 7.7)^cov_age_cl

    # 2. Individual PK parameters (Le 2014 Table 2)
    cl <- exp(lcl + etalcl) * WT^cov_wt_cl * scr_cl * age_cl
    vc <- exp(lvc + etalvc) * WT^cov_wt_vc

    # 3. Micro-constant and one-compartment IV ODE
    kel <- cl / vc
    d/dt(central) <- -kel * central

    # 4. Observation and residual error (dose in mg, vc in L -> mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
