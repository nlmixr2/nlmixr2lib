Scott_2023_emtricitabine <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for plasma",
    "emtricitabine (FTC) after oral tenofovir disoproxil fumarate / emtricitabine",
    "pre-exposure prophylaxis in HIV-negative cisgender women, pooling intensive",
    "steady-state data from non-pregnant women (Coleman et al.) with sparse data from",
    "non-pregnant and pregnant women in the Partners Demonstration Project (Kenya and",
    "Uganda). Pregnancy (all trimesters combined) increases apparent clearance by",
    "63.1%. The residual error is study-specific: proportional for the Coleman study",
    "and combined proportional + additive for the Partners Demonstration Project.",
    "Doses are emtricitabine amounts in mg. Companion tenofovir model:",
    "Scott_2023_tenofovir.",
    sep = " "
  )
  reference <- paste(
    "Scott RK, Yu Y, Marzinke MA, Coleman JS, Hendrix CW, Bies R. Clinical trial",
    "simulation to evaluate tenofovir disoproxil fumarate/emtricitabine HIV",
    "pre-exposure prophylaxis dosing during pregnancy. Front Reprod Health.",
    "2023;5:1224580. doi:10.3389/frph.2023.1224580.",
    "Parameter estimates from Table 3; residual-error model from the Methods",
    "equation in 'Model development'.",
    sep = " "
  )
  vignette <- "Scott_2023_tenofovir_emtricitabine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    PREG = list(
      description = "Pregnancy status: 1 = pregnant (any trimester), 0 = non-pregnant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-pregnant)",
      notes = paste(
        "Pregnancy was tested as a four-level trimester category; because the",
        "estimated clearance change in each trimester was commensurate with the",
        "change for all trimesters combined, the final FTC model uses a single",
        "pregnant-vs-non-pregnant effect (Results 'FTC model'). Postpartum records",
        "were not modelled separately and take PREG = 0.",
        sep = " "
      ),
      source_name = "pregnancy status (trimesters combined)"
    ),
    STUDY_PARTNERSDEMO = list(
      description = "Study indicator: 1 = Partners Demonstration Project, 0 = Coleman et al. study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Coleman et al. intensive steady-state study under directly observed therapy)",
      notes = paste(
        "Selects the study-specific residual error only: proportional SD 29.3% for",
        "the Coleman study (paper STUDY = 1) versus proportional SD 85.4% plus",
        "additive SD 12.5 ng/mL for the Partners Demonstration Project (paper",
        "STUDY = 2). Equivalent to the paper's STUDY - 1. Study was tested as a",
        "covariate on the structural parameters but not retained.",
        sep = " "
      ),
      source_name = "STUDY (1 = Coleman et al., 2 = Partners Demonstration Project)"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a covariate on the FTC parameters (Methods 'Covariate evaluation') but not retained in the final model (Discussion, limitations paragraph).",
      source_name = "baseline creatinine clearance"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "emtricitabine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "emtricitabine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "emtricitabine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_studies = 2L,
    sex_female_pct = 100,
    age_range = "Partners Demonstration Project mean (SD) 30.6 (7.4) years non-pregnant and 25.1 (4.8) years pregnant; Coleman study median (IQR) 34 (28-37) years",
    weight_range = "Coleman study median (IQR) 90 (78-101) kg; not reported for the Partners Demonstration Project (BMI mean 24.5 non-pregnant, 24.6 pregnant)",
    race_ethnicity = "Partners Demonstration Project: East African (Kenya, Uganda); Coleman study: 9 Black, 2 White, 1 Asian (1 Hispanic)",
    disease_state = paste(
      "HIV-negative cisgender women taking daily oral TDF/FTC pre-exposure",
      "prophylaxis: 12 non-pregnant pre-menopausal women in the Coleman et al.",
      "intensive steady-state study under directly observed therapy (Baltimore,",
      "USA), and 116 women in the Partners Demonstration Project (Kenya and",
      "Uganda) with MEMS-recorded dosing, of whom 33 contributed pregnancy samples",
      "(29, 24 and 23 women in the 1st, 2nd and 3rd trimesters).",
      sep = " "
    ),
    dose_range = "TDF 300 mg / FTC 200 mg orally once daily",
    regions = "Kenya, Uganda, USA",
    renal_function = "CrCl mean (SD) 101.8 (18.4) mL/min non-pregnant and 111.7 (27.5) mL/min pregnant (Partners); median (IQR) 139 (115-172) mL/min (Coleman)",
    notes = paste(
      "Demographics from Scott 2023 Table 1. 465 FTC concentrations (12 implausible",
      "values removed before the final fit); pregnancy contributed 37 (9 BLQ),",
      "55 (15 BLQ) and 55 (22 BLQ) samples in the 1st, 2nd and 3rd trimesters.",
      "BLQ concentrations (LLOQ 0.31 ng/mL) were handled with Beal's M3 method.",
      sep = " "
    )
  )

  ini({
    lka <- log(0.616); label("Absorption rate constant KA (1/h)") # Table 3 'KA (/h)' 0.616 (RSE 56%)
    lcl <- log(16.7); label("Apparent clearance CL/F, non-pregnant (L/h)") # Table 3 'CL/F (L/h)' 16.7 (RSE 9%)
    lvc <- log(58.8); label("Apparent central volume V2/F (L)") # Table 3 'V2/F (L)' 58.8 (RSE 62%)
    lq <- log(13.8); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 3 'Q/F (L/h)' 13.8 (RSE 22%)
    lvp <- log(190); label("Apparent peripheral volume V3/F (L)") # Table 3 'V3/F (L/h)' 190 (RSE 18%); the 'L/h' unit is a misprint for L

    cov_preg_cl <- 0.631; label("Fractional increase in CL/F during pregnancy (fraction)") # Table 3 'CL/F increment during pregnancy (%)' 63.1% (RSE 23)

    # Exponential BSV on KA, CL/F, Q/F and V3/F only (Methods 'Model
    # development'; no BSV on V2/F). Table 3 reports %CV, converted with
    # omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.506^2) # Table 3 'BSV on CL/F' 50.6% (RSE 9)
    etalq ~ log(1 + 0.625^2) # Table 3 'BSV on Q/F' 62.5% (RSE 43)
    etalvp ~ log(1 + 0.416^2) # Table 3 'BSV on V3/F' 41.6% (RSE 60)
    etalka ~ log(1 + 0.205^2) # Table 3 'BSV on KA' 20.5% (RSE 26)

    propSd_Cc_study1 <- 0.293; label("Proportional residual SD, Coleman et al. study (fraction)") # Table 3 'sigma1 (prop; Coleman study)' 29.3% (RSE 8)
    propSd_Cc_study2 <- 0.854; label("Proportional residual SD, Partners Demonstration Project (fraction)") # Table 3 'sigma2 (prop; partner demonstration project)' 85.4% (RSE 6)
    addSd_Cc_study2 <- 12.5; label("Additive residual SD, Partners Demonstration Project (ng/mL)") # Table 3 'sigma2 (add; partner demonstration project) (ng/ml)' 12.5 (RSE 31)
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (1 + cov_preg_cl * PREG)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volumes in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc

    # Paper Methods: C = IPRED * (1 + eps1 * (2 - STUDY) + eps2 * (STUDY - 1))
    # + eps3 * (STUDY - 1), with independent epsilons, i.e. a proportional error
    # for the Coleman study and a combined (variances-add) error for the Partners
    # Demonstration Project.
    propSd <- propSd_Cc_study1 * (1 - STUDY_PARTNERSDEMO) + propSd_Cc_study2 * STUDY_PARTNERSDEMO
    addSd <- addSd_Cc_study2 * STUDY_PARTNERSDEMO
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
