Hong_2025_cyclophosphamide <- function() {
  description <- "One-compartment population PK model for intravenous cyclophosphamide with concentration-dependent enzyme-turnover autoinduction and downstream 4-hydroxycyclophosphamide (HCY) and carboxy-ethyl phosphoramide mustard (CEPM) metabolite compartments in pediatric patients undergoing haploidentical hematopoietic stem cell transplantation with myeloablative busulfan conditioning and post-transplantation cyclophosphamide (Hong 2025). Cyclophosphamide clearance is decomposed into a weight-proportional inducible metabolic arm forming HCY and a weight-independent non-inducible arm; cyclophosphamide volume and both metabolite volumes scale linearly with body weight. Parent cyclophosphamide disposition, inducible and non-inducible clearances, enzyme degradation rate, between-subject variability, and combined residual error were estimated in 15 pediatric HSCT patients, while autoinduction potency (EC50, Emax) and downstream HCY and CEPM disposition parameters were carried from Qiu et al. (2004)."
  reference <- paste(
    "Hong KT, Bae S, Sunwoo Y, Lee J, Park HJ, Kim BK, Choi JY, Cho JY, Yu KS, Oh J, Kang HJ.",
    "Pharmacokinetics of post-transplant cyclophosphamide and its associations with clinical outcomes",
    "in pediatric haploidentical hematopoietic stem cell transplantation.",
    "Biomark Res. 2025;13:48. doi:10.1186/s40364-025-00749-3.",
    "Correction (co-corresponding author attribution only; no model or parameter changes):",
    "Biomark Res. 2025;13:66. doi:10.1186/s40364-025-00781-3.",
    "Autoinduction EC50/Emax and HCY/CEPM metabolite disposition parameters adopted from",
    "Qiu R, Yao A, Vicini P, McDonald GB, Batchelder AL, Bouvier ME, Cole SL, Slattery JT.",
    "Clin Pharmacol Ther. 2004;76(3):270-280. doi:10.1016/j.clpt.2004.05.006.",
    sep = " "
  )
  vignette <- "Hong_2025_cyclophosphamide"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear proportionality (per-kg parameterization, exponent 1) on cyclophosphamide volume (0.636 L/kg), baseline inducible clearance CLIND (0.0346 L/h/kg), HCY volume (0.013 L/kg), and CEPM volume (0.013 L/kg); non-inducible clearance CLNON (0.715 L/h) is not scaled by weight (Hong 2025 Results 'Population PK analysis result' and Table 6). Study cohort median 29.9 kg (range 10.1-73.0 kg; Table 1).",
      source_name = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at hematopoietic stem cell transplantation",
      units = "years",
      type = "continuous",
      notes = "Screened in covariate analysis (dOFV >= 3.84 criterion) but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 9.6 years (range 1.6-16.8; Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 132.0 cm (range 79.2-168.6; Table 1)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 1.1 m^2 (range 0.5-1.8; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort 60.0% female (9/15; Table 1)."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 10.0 mg/dL (range 6.0-14.0; Table 1)."
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 25.0 IU/L (range 13.0-41.0; Table 1)."
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 22.0 IU/L (range 7.0-55.0; Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 0.7 mg/dL (range 0.4-1.0; Table 1)."
    ),
    FERRITIN_BL = list(
      description = "Pre-HSCT serum ferritin",
      units = "ng/mL",
      type = "continuous",
      notes = "Screened in covariate analysis but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Cohort median 1,414 ng/mL (range 10-6,834; Table 1)."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened in covariate analysis (source name eGFR) but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). All 15 patients had normal pre-HSCT renal function (creatinine median 0.44 mg/dL, range 0.32-0.64; cystatin C median 0.69 mg/L, range 0.42-0.89; Table 1)."
    ),
    AUC_BUSULFAN_COURSE = list(
      description = "Cumulative conditioning busulfan exposure (AUC)",
      units = "mg*h/L",
      type = "continuous",
      notes = "Screened in covariate analysis (source name 'busulfan exposure') but not retained in the final model (Hong 2025 Methods 'Population PK analysis'). Targeted to 74-76 mg*h/L; observed median 75.8 mg*h/L (range 73.4-79.1; Table 1)."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "cyclophosphamide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    enzyme = list(
      analyte = "cyclophosphamide-inducible metabolizing enzyme (relative amount)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_4ohctx = list(
      analyte = "4-hydroxycyclophosphamide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_cepm = list(
      analyte = "carboxy-ethyl phosphoramide mustard",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = "14 blood samples per patient (210 total): 2, 3, 6, and 24 h from start of 2-h IV infusion on days -3 and +3; 2, 3, and 6 h on days -2 and +4",
    age_range = "1.6-16.8 years",
    age_median = "9.6 years",
    weight_range = "10.1-73.0 kg",
    weight_median = "29.9 kg",
    height_range = "79.2-168.6 cm",
    height_median = "132.0 cm",
    bsa_range = "0.5-1.8 m^2",
    bsa_median = "1.1 m^2",
    sex_female_pct = 60,
    disease_state = "Pediatric patients (<19 years) undergoing haploidentical peripheral blood HSCT with myeloablative busulfan conditioning and PTCy (AML n = 7, ALL n = 4, MDS n = 1, relapsed/refractory Ewing sarcoma n = 1, chronic granulomatous disease n = 2)",
    dose_range = "Pre-HSCT conditioning: cyclophosphamide 14.5 mg/kg IV over 2 h once daily on days -3 and -2; GVHD prophylaxis (PTCy): cyclophosphamide 50 mg/kg IV over 2 h once daily on days +3 and +4",
    regions = "South Korea (Seoul National University Children's Hospital, single center)",
    co_medication = "PK-targeted IV busulfan (days -9 to -6, median cumulative AUC 75.8 mg*h/L, range 73.4-79.1), IV fludarabine 40 mg/m^2/day (days -8 to -4), tacrolimus (IV days +5 to +20, oral days +21 to +240), oral mycophenolate mofetil (days +5 to +35)",
    renal_function = "Normal pre-HSCT renal function: median BUN 10.0 mg/dL (range 6.0-14.0), creatinine 0.44 mg/dL (range 0.32-0.64), cystatin C 0.69 mg/L (range 0.42-0.89)",
    hepatic_function = "Normal pre-HSCT hepatic function: median AST 25.0 IU/L (range 13.0-41.0), ALT 22.0 IU/L (range 7.0-55.0), total bilirubin 0.7 mg/dL (range 0.4-1.0)",
    notes = "Baseline demographics from Hong 2025 Table 1; individual patient demographics and mean NCA parameters in Supplementary Table 2. Note that Table 1 lists minimum age as 1.6 years while Supplementary Table 2 lists patient 15 as 1.4 years."
  )

  ini({
    # ---- Estimated parent cyclophosphamide PK and enzyme turnover (Hong 2025 Table 6) ----
    lvc <- log(0.636); label("Weight-normalized central volume of distribution of cyclophosphamide (L/kg)") # Hong 2025 Table 6 'Volume of distribution for cyclophosphamide (L/kg)' = 0.636 (RSE 4%)
    lcl_met <- log(0.0346); label("Weight-normalized baseline inducible metabolic clearance of cyclophosphamide to HCY (L/h/kg)") # Hong 2025 Table 6 'CLIND (L/h/kg)' = 0.0346 (RSE 10%)
    lcl_nonmet <- log(0.715); label("Non-inducible clearance of cyclophosphamide (L/h)") # Hong 2025 Table 6 'CLNON (L/h)' = 0.715 (RSE 20%)
    lkdeg <- log(0.0572); label("First-order degradation rate constant of the autoinduction enzyme pool (1/h)") # Hong 2025 Table 6 'Enzyme degradation rate (KENZ, h-1)' = 0.0572 (RSE 12%)

    # ---- Downstream HCY and CEPM metabolite disposition and autoinduction potency (Hong 2025 Table 6, from Qiu 2004) ----
    lvc_4ohctx <- fixed(log(0.013)); label("Weight-normalized volume of distribution of 4-hydroxycyclophosphamide, from Qiu 2004 (L/kg)") # Hong 2025 Table 6 'Volume of distribution for HCY (L/kg)*' = Fixed at 0.013
    lkel_4ohctx <- fixed(log(147)); label("Elimination rate constant of 4-hydroxycyclophosphamide, from Qiu 2004 (1/h)") # Hong 2025 Table 6 'HCY elimination rate (KHCY, h-1)*' = Fixed at 147
    lkmet_cepm <- fixed(log(2.23)); label("First-order formation rate constant of CEPM from 4-hydroxycyclophosphamide, from Qiu 2004 (1/h)") # Hong 2025 Table 6 'CEPM formation rate from HCY (K34, h-1)*' = Fixed at 2.23
    lvc_cepm <- fixed(log(0.013)); label("Weight-normalized volume of distribution of CEPM, from Qiu 2004 (L/kg)") # Hong 2025 Table 6 'Volume of distribution for CEPM (L/kg)*' = Fixed at 0.013
    lkel_cepm <- fixed(log(0.948)); label("Elimination rate constant of CEPM, from Qiu 2004 (1/h)") # Hong 2025 Table 6 'CEPM elimination rate (KCEPM, h-1)*' = Fixed at 0.948
    lec50 <- fixed(log(0.6)); label("Cyclophosphamide concentration for half-maximal enzyme induction, from Qiu 2004 (umol/L)") # Hong 2025 Table 6 'Cyclophosphamide concentration of half maximal induction (EC50, umol/L)*' = Fixed at 0.6
    lemax <- fixed(log(5)); label("Maximum fold-increase in enzyme synthesis rate above baseline, from Qiu 2004 (unitless)") # Hong 2025 Table 6 'Maximum induction (EMAX)*' = Fixed at 5

    # ---- Inter-individual variability (Hong 2025 Table 6; omega^2 = log(1 + CV^2)) ----
    etalcl_met ~ log(1 + 0.398^2) # Hong 2025 Table 6 IIV 'CLIND (%)' = 39.8% (RSE 22%, shrinkage 7%); omega^2 = 0.1470
    etalcl_nonmet ~ log(1 + 0.824^2) # Hong 2025 Table 6 IIV 'CLNON (%)' = 82.4% (RSE 26%, shrinkage 25%); omega^2 = 0.5182
    etalvc ~ log(1 + 0.12^2) # Hong 2025 Table 6 IIV 'Volume of distribution for cyclophosphamide (%)' = 12% (RSE 17%, shrinkage 8%); omega^2 = 0.01430

    # ---- Residual error on parent cyclophosphamide plasma concentration (Hong 2025 Table 6) ----
    propSd <- 0.0853; label("Proportional residual error on cyclophosphamide plasma concentration (fraction)") # Hong 2025 Table 6 'Proportional residual error' = 0.0853 (RSE 28%)
    addSd <- 5.17; label("Additive residual error on cyclophosphamide plasma concentration (umol/L)") # Hong 2025 Table 6 'Additive residual error' = 5.17 (RSE 29%); umol/L per Supplementary Fig 2
  })

  model({
    # 1. Individual structural parameters (Hong 2025 Table 6).
    #    Parent V, inducible clearance CLIND (cl_met), and both metabolite
    #    volumes scale linearly with total body weight WT (kg). Non-inducible
    #    clearance CLNON (cl_nonmet) is weight-independent.
    vc <- exp(lvc + etalvc) * WT
    cl_met <- exp(lcl_met + etalcl_met) * WT
    cl_nonmet <- exp(lcl_nonmet + etalcl_nonmet)
    kdeg <- exp(lkdeg)

    # Fixed autoinduction potency and downstream metabolite disposition (Qiu 2004)
    vc_4ohctx <- exp(lvc_4ohctx) * WT
    kel_4ohctx <- exp(lkel_4ohctx)
    kmet_cepm <- exp(lkmet_cepm)
    vc_cepm <- exp(lvc_cepm) * WT
    kel_cepm <- exp(lkel_cepm)
    ec50 <- exp(lec50)
    emax <- exp(lemax)

    # 2. Molar concentrations (umol/L; all compartment amounts in umol)
    Cc <- central / vc
    Cc_4ohctx <- central_4ohctx / vc_4ohctx
    Cc_cepm <- central_cepm / vc_cepm

    # 3. ODE system (Hong 2025 Supplementary Fig 1; Qiu 2004).
    #    Enzyme pool starts at relative baseline 1; baseline zero-order
    #    production equals kdeg so enzyme remains 1 in the absence of drug
    #    and increases up to (1 + emax) = 6-fold at saturating Cc.
    d/dt(central) <- -(cl_nonmet + cl_met * enzyme) * Cc
    d/dt(enzyme) <- kdeg * (1 + emax * Cc / (ec50 + Cc)) - kdeg * enzyme
    d/dt(central_4ohctx) <- cl_met * enzyme * Cc - (kel_4ohctx + kmet_cepm) * central_4ohctx
    d/dt(central_cepm) <- kmet_cepm * central_4ohctx - kel_cepm * central_cepm

    enzyme(0) <- 1

    # 4. Observation and residual error model.
    #    Only parent cyclophosphamide concentrations were fitted in Hong 2025;
    #    Cc_4ohctx and Cc_cepm are derived outputs for forward simulation.
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
