Scott_2023_tenofovir <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for plasma",
    "tenofovir (TFV) after oral tenofovir disoproxil fumarate (TDF) / emtricitabine",
    "pre-exposure prophylaxis in HIV-negative cisgender women, pooling intensive",
    "steady-state data from non-pregnant women (Coleman et al.) with sparse data from",
    "non-pregnant and pregnant women in the Partners Demonstration Project (Kenya and",
    "Uganda). Apparent clearance rises with each trimester of pregnancy (21.4%, 33.9%",
    "and 63.9% above the non-pregnant value in the 1st, 2nd and 3rd trimesters),",
    "derived here from maternal gestational age. The residual error is",
    "study-specific: proportional for the Coleman study and combined proportional +",
    "additive for the Partners Demonstration Project. Doses are tenofovir amounts in",
    "mg (TDF 300 mg = 136 mg tenofovir). Companion emtricitabine model:",
    "Scott_2023_emtricitabine.",
    sep = " "
  )
  reference <- paste(
    "Scott RK, Yu Y, Marzinke MA, Coleman JS, Hendrix CW, Bies R. Clinical trial",
    "simulation to evaluate tenofovir disoproxil fumarate/emtricitabine HIV",
    "pre-exposure prophylaxis dosing during pregnancy. Front Reprod Health.",
    "2023;5:1224580. doi:10.3389/frph.2023.1224580.",
    "Parameter estimates from Table 2; residual-error model from the Methods",
    "equation in 'Model development'.",
    sep = " "
  )
  vignette <- "Scott_2023_tenofovir_emtricitabine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    EGA = list(
      description = "Estimated gestational age of the mother",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to derive the paper's trimester categories (pregnancy status",
        "coded 0 = non-pregnant, 1-3 = trimester; Methods 'Covariate evaluation');",
        "the model has no continuous gestational-age effect. Per the EGA register",
        "entry, a paper that reports trimesters rather than weeks records the week",
        "boundaries here rather than introducing a trimester-indicator canonical.",
        "Scott 2023 does not print its trimester cut-offs; the standard obstetric",
        "boundaries are used: 1st trimester 0 < EGA < 14 weeks, 2nd trimester",
        "14 <= EGA < 28 weeks, 3rd trimester EGA >= 28 weeks. Set EGA = 0 for",
        "non-pregnant women. Postpartum records were not modelled separately in the",
        "paper and take the non-pregnant value (EGA = 0).",
        sep = " "
      ),
      source_name = "pregnancy status (0 = non-pregnant, 1/2/3 = trimester)"
    ),
    STUDY_PARTNERSDEMO = list(
      description = "Study indicator: 1 = Partners Demonstration Project, 0 = Coleman et al. study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Coleman et al. intensive steady-state study under directly observed therapy)",
      notes = paste(
        "Selects the study-specific residual error only: proportional SD 21.2% for",
        "the Coleman study (paper STUDY = 1) versus proportional SD 71.2% plus",
        "additive SD 0.109 ng/mL for the Partners Demonstration Project (paper",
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
      notes = "Tested as a covariate on the TFV parameters (Methods 'Covariate evaluation') but not retained in the final model (Discussion, limitations paragraph).",
      source_name = "baseline creatinine clearance"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tenofovir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tenofovir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tenofovir", units = "mg", specimen = "plasma", verified = TRUE)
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
      "Demographics from Scott 2023 Table 1. 487 TFV concentrations (4 implausible",
      "values removed before the final fit); pregnancy contributed 39 (6 BLQ),",
      "59 (14 BLQ) and 62 (20 BLQ) samples in the 1st, 2nd and 3rd trimesters.",
      "BLQ concentrations (LLOQ 0.31 ng/mL) were handled with Beal's M3 method.",
      sep = " "
    )
  )

  ini({
    lka <- log(2.56); label("Absorption rate constant KA (1/h)") # Table 2 'KA (/h)' 2.56 (RSE 91%)
    lcl <- log(52.4); label("Apparent clearance CL/F, non-pregnant (L/h)") # Table 2 'CL/F (L/h)' 52.4 (RSE 7%)
    lvc <- log(252); label("Apparent central volume V2/F (L)") # Table 2 'V2/F (L)' 252 (RSE 57%)
    lq <- log(295); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'Q/F (L/h)' 295 (RSE 18%)
    lvp <- log(1120); label("Apparent peripheral volume V3/F (L)") # Table 2 'V3/F (L/h)' 1120 (RSE 18%); the 'L/h' unit is a misprint for L

    cov_tri1_cl <- 0.214; label("Fractional increase in CL/F during the 1st trimester (fraction)") # Table 2 'CL/F increment during 1st trimester (%)' 21.4% (RSE 55); Results 'TFV model' 1.214-fold
    cov_tri2_cl <- 0.339; label("Fractional increase in CL/F during the 2nd trimester (fraction)") # Table 2 'CL/F increment during 2nd trimester (%)' 33.9% (RSE 34); Results 'TFV model' 1.339-fold
    cov_tri3_cl <- 0.639; label("Fractional increase in CL/F during the 3rd trimester (fraction)") # Table 2 'CL/F increment during 3rd trimester (%)' 63.9% (RSE 29); Results 'TFV model' 1.639-fold

    # Exponential BSV (Methods 'Model development'); Table 2 reports %CV,
    # converted with omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.359^2) # Table 2 'BSV on CL/F' 35.9% (RSE 13)
    etalvc ~ log(1 + 0.414^2) # Table 2 'BSV on V2/F' 41.4% (RSE 145)
    etalq ~ log(1 + 0.676^2) # Table 2 'BSV on Q/F' 67.6% (RSE 29)
    etalvp ~ log(1 + 0.567^2) # Table 2 'BSV on V3/F' 56.7% (RSE 28)
    etalka ~ log(1 + 0.564^2) # Table 2 'BSV on KA' 56.4% (RSE 87)

    propSd_Cc_study1 <- 0.212; label("Proportional residual SD, Coleman et al. study (fraction)") # Table 2 'sigma1 (prop; Coleman study)' 21.2% (RSE 6)
    propSd_Cc_study2 <- 0.712; label("Proportional residual SD, Partners Demonstration Project (fraction)") # Table 2 'sigma2 (prop; partner demonstration project)' 71.2% (RSE 5)
    addSd_Cc_study2 <- 0.109; label("Additive residual SD, Partners Demonstration Project (ng/mL)") # Table 2 'sigma2 (add; partner demonstration project) (ng/ml)' 0.109 (RSE 253)
  })

  model({
    # Trimester indicators from maternal gestational age (weeks); EGA = 0 is
    # non-pregnant. Boundaries are the standard obstetric ones (see covariateData).
    TRI1 <- ifelse(EGA > 0 & EGA < 14, 1, 0)
    TRI2 <- ifelse(EGA >= 14 & EGA < 28, 1, 0)
    TRI3 <- ifelse(EGA >= 28, 1, 0)

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (1 + cov_tri1_cl * TRI1 + cov_tri2_cl * TRI2 + cov_tri3_cl * TRI3)
    vc <- exp(lvc + etalvc)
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
