Cui_2024_envafolimab <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and linear clearance that declines over time by an Emax function of time since first dose, for envafolimab (subcutaneous anti-PD-L1 single-domain antibody Fc fusion) in adults with advanced solid tumours; Cockcroft-Gault creatinine clearance and country (China reference, USA, Japan) on CL/F"
  reference <- "Cui C, Wang J, Wang C, Xu T, Qin L, Xiao S, Gong J, Song L, Liu D. Model-informed drug development of envafolimab, a subcutaneously injectable PD-L1 antibody, in patients with advanced solid tumors. Oncologist. 2024;29(9):e1189-e1200. doi:10.1093/oncolo/oyae102"
  vignette <- "Cui_2024_envafolimab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cui 2024 labels the column CRCLCG (Supplementary Table S2: median 95.1, range 36.6-282 mL/min).",
        "Enters CL/F as a power function normalised to 95.14 mL/min (Cui 2024 Eqs. 5-7).",
        "Baseline value; the paper does not say whether it was time-varying."
      ),
      source_name = "CRCLCG"
    ),
    REGION_USA = list(
      description = "Enrolled in the United States (KN035-US-001), 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Cui 2024 country covariate: American (including White and Black) patients vs the Chinese reference (Eq. 6).",
        "Three-country cohort (China 120, USA 28, Japan 34; Supplementary Table S2), so China is",
        "REGION_USA = 0 and REGION_JAPAN = 0; the two indicators are mutually exclusive."
      ),
      source_name = "Country"
    ),
    REGION_JAPAN = list(
      description = "Enrolled in Japan (KN035-JP-001), 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Cui 2024 country covariate: Japanese patients vs the Chinese reference (Eq. 7). See REGION_USA for the three-country coding.",
      source_name = "Country"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Not retained by the stepwise covariate search. Cui 2024 also reports a weight-incorporated",
        "sensitivity model (Eqs. 8-11: (WT/63)^0.623 on V/F, (WT/63)^0.155 on CL/F, with re-estimated",
        "CRCL and country effects) but prints only those covariate coefficients, not its typical values,",
        "IIV or residual error, so it is not packaged."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "envafolimab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "envafolimab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 182L,
    n_studies = 4L,
    n_observations = 1810L,
    age_range = "22-79 years",
    age_median = "55 years",
    weight_range = "39.5-120 kg",
    weight_median = "63.0 kg",
    sex_female_pct = 36.8,
    regions = "China 65.9%, USA 15.4%, Japan 18.7%",
    renal_function = "CRCL (Cockcroft-Gault) median 95.1 mL/min (36.6-282); normal 58.8%, mild impairment 33.0%, moderate impairment 8.2%",
    disease_state = "Locally advanced or metastatic solid tumours (colon cancer 35.7%), including advanced dMMR/MSI-H colorectal and other solid tumours",
    dose_range = "Subcutaneous: 0.01-10 mg/kg QW, 2.5 or 5 mg/kg Q2W, 150 mg QW, 300 mg Q4W",
    ada_positive_pct = 58.8,
    notes = "Pooled KN035-US-001 (NCT02827968), KN035-CN-001 (NCT03101488), KN035-JP-001 (NCT03248843) and KN035-CN-006 (NCT03667170); Cui 2024 Supplementary Tables S1-S2."
  )

  ini({
    # Structural parameters, typical values for a Chinese patient with
    # CRCL = 95.14 mL/min at the first dose (time-varying factor = 1).
    lka <- log(0.0147); label("Absorption rate constant (1/h)") # Table 1: Ka = 0.0147 1/hr (RSE 8.4%)
    lcl <- log(0.0478); label("Apparent clearance CL/F at the start of treatment (L/h)") # Table 1: CL = 0.0478 L/hr (RSE 7.9%)
    lvc <- log(15.5); label("Apparent central volume of distribution V/F (L)") # Table 1: V = 15.5 L (RSE 7.5%)

    # Time-varying clearance: CL/F is multiplied by
    # exp(Emax * TIME / (T50 + TIME)) (Eqs. 2 and 5-7). Emax is the asymptotic
    # change in log CL/F; T50 is printed in days and converted to hours here
    # because the model keeps time in hours.
    cl_time_max <- -0.439; label("Asymptotic change in log CL/F over time, Emax (unitless)") # Table 1: Emax = -0.439 (RSE 14.1%)
    cl_t50 <- 34.0 * 24; label("Time for the change in CL/F to reach half of Emax, T50 (h)") # Table 1: T50 = 34.0 day (RSE 36.5%)

    # Covariate effects on CL/F (Eqs. 5-7)
    cov_crcl_cl <- 0.475; label("Power exponent of CRCL/95.14 on CL/F (unitless)") # Table 1: CL-CRCL = 0.475 (RSE 19.3%)
    cov_region_usa_cl <- 0.891; label("Multiplier on CL/F for US vs Chinese patients (unitless)") # Table 1: CL-AMERICAN = 0.891 (RSE 6.5%)
    cov_region_japan_cl <- 0.740; label("Multiplier on CL/F for Japanese vs Chinese patients (unitless)") # Table 1: CL-JAPANESE = 0.740 (RSE 8.0%)

    # Inter-individual variability (exponential, Eq. 3). Table 1 prints IIV as
    # percent; the paper does not state its CV formula, so the exact log-normal
    # conversion omega^2 = log(1 + CV^2) is used. Emax and T50 have no IIV
    # (Table 1: 0 FIX).
    etalka ~ log(1 + 0.609^2) # Table 1: IIV Ka = 60.9%
    etalcl ~ log(1 + 0.306^2) # Table 1: IIV CL = 30.6%
    etalvc ~ log(1 + 0.558^2) # Table 1: IIV V = 55.8%

    # Residual error, proportional (Eq. 4). Table 1 'Epsilon' = 0.0501 is the
    # NONMEM SIGMA variance; see the article's Assumptions section for why.
    propSd <- sqrt(0.0501); label("Proportional residual error (fraction)") # Table 1: Epsilon = 0.0501 (RSE 1.8%)
  })
  model({
    # Covariate terms on CL/F (Eqs. 5-7); China is the reference country
    crcl_cl <- (CRCL / 95.14)^cov_crcl_cl
    region_cl <- cov_region_usa_cl^REGION_USA * cov_region_japan_cl^REGION_JAPAN

    # Emax function of time since the first dose (Eq. 2)
    time_cl <- exp(cl_time_max * t / (cl_t50 + t))

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * crcl_cl * region_cl * time_cl
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
