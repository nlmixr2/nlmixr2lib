Hadjibabaie_2011_busulfan <- function() {
  description <- "One-compartment population PK model for oral high-dose busulfan in Iranian adolescents and adults (15-43 years) undergoing hematopoietic stem cell transplantation, with first-order absorption (ka fixed at 1.5 1/h), a non-malignant-disease effect on apparent clearance and a linear body-weight effect on apparent volume (Hadjibabaie 2011)."
  reference <- paste(
    "Hadjibabaie M, Rahimian S, Jahangard-Rafsanjani Z, Amini M, Alimoghaddam K,",
    "Iravani M, Ghavamzadeh A, Sadrai S. Population pharmacokinetics of oral",
    "high-dose busulfan in adult patients undergoing hematopoietic stem cell",
    "transplantation. Daru. 2011;19(3):216-223. PMID: 22615660; PMCID: PMC3232103.",
    sep = " "
  )
  vignette <- "Hadjibabaie_2011_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline actual body weight. Enters V/F linearly centred on the",
        "cohort mean 63.9 kg: Vd = 42.6 * [1 + 0.010 * (Weight - 63.9)]",
        "(Abstract and Results 'Final population pharmacokinetic model';",
        "Table 1 mean 63.9 kg, range 22-80 kg)."
      ),
      source_name = "Weight"
    ),
    DIS_HEME_MALIG = list(
      description = "Hematologic malignancy indicator (1 = AML, CML or ALL; 0 = non-malignant disease)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 = hematologic malignancy (the paper's reference group, CL/F = 13.4 L/h)",
      notes = paste(
        "The paper's covariate 'Disease' enters CL/F as",
        "CL = 13.4 * [1 + 0.141 * Disease] and the text states that 'patients",
        "with malignant diseases have lower CL/F than others', so Disease = 1",
        "for the non-malignant group (thalassemia, Fanconi anemia; 5 of 30",
        "patients) and 0 for the malignant group (AML 6, CML 4, ALL 15).",
        "Every malignancy in the cohort is hematologic, so",
        "Disease = 1 - DIS_HEME_MALIG and the model applies the effect on",
        "(1 - DIS_HEME_MALIG), keeping the published malignant-reference",
        "typical value."
      ),
      source_name = "Disease"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained ('In this limited study, the age (15-43 years) had no significant effect'; Abstract and Results)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened (Methods 'Final pharmacokinetic model') and not retained."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Gender was screened and not retained (Results 'PK parameters were not found to be correlated to other covariates such as age, gender, BSA, BMI, and AST level')."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened and not retained (Results)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened and not retained (Results)."
    ),
    AST = list(
      description = "Serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened and not retained (Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "busulfan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "15-43 years",
    age_mean = "26.2 years (SD 8.1)",
    weight_range = "22-80 kg",
    weight_mean = "63.9 kg (SD 11.8)",
    sex_female_pct = 30,
    race_ethnicity = c(Iranian = 100),
    disease_state = paste(
      "Patients undergoing hematopoietic stem cell transplantation for acute",
      "myelogenous leukemia (6), chronic myelogenous leukemia (4), acute",
      "lymphocytic leukemia (15) or non-malignant disorders (5; thalassemia,",
      "Fanconi anemia), conditioned with oral busulfan plus cyclophosphamide",
      "and/or other agents (melphalan, thiotepa, etoposide, fludarabine)."
    ),
    dose_range = paste(
      "Oral busulfan three times daily for 4 days: 4 mg/kg/day for hematologic",
      "malignancies, 3.5 mg/kg/day for thalassemia, 1 mg/kg/day for Fanconi",
      "anemia (daily dose 14-296 mg, mean 233.8 mg/day)."
    ),
    regions = "Iran (single centre: Shariati Hospital, Tehran University of Medical Sciences)",
    co_medication = "Oral phenytoin 5 mg/kg/day for seven days from the day before busulfan, in every patient.",
    notes = paste(
      "Source: Hadjibabaie 2011 Table 1 and Patients and methods. 21 male / 9",
      "female; enrolled December 2007 - July 2008. Samples at 1, 3, 5, 24, 48,",
      "72 and 75 h after the first dose; busulfan by HPLC with fluorescence",
      "detection (LOQ 40 ng/mL). 180 samples are analysed per the Abstract",
      "(Table 1 lists 240). Fitted in MONOLIX 3.1."
    )
  )

  ini({
    # Absorption: ka could not be estimated ('Due to the lack of enough data in
    # the absorption phase, absorption constant ka was fixed to 1.5 1/hr').
    lka <- fixed(log(1.5)); label("Absorption rate constant (1/h)") # Results 'Base population pharmacokinetic model'

    # Apparent clearance and volume (oral; F not estimated). lcl is the
    # typical CL/F of the malignant (reference) group; lvc is V/F at 63.9 kg.
    lcl <- log(13.4); label("Apparent clearance CL/F, hematologic malignancy reference (L/h)") # Table 3 final model 'CL (l/hr)' 13.40; Abstract equation CL = 13.4[1 + 0.141 x Disease]
    lvc <- log(42.6); label("Apparent volume V/F at 63.9 kg (L)") # Table 3 final model 'Vd (l)' 42.60; Abstract equation Vd = 42.6[1 + 0.010 x (Weight - 63.9)]

    # Covariate effects (Table 3 rounds them to 0.14 and 0.01; the printed
    # final-model equations carry 0.141 and 0.010).
    cov_nonmalig_cl <- 0.141; label("Fractional increase in CL/F for non-malignant disease (fraction)") # Abstract and Results equation CL = 13.4[1 + (0.141 x Disease)]; Table 3 'CL thetaDIS' 0.14
    cov_wt_vc <- 0.010; label("Linear body-weight coefficient on V/F, centred at 63.9 kg (1/kg)") # Abstract and Results equation Vd = 42.6[1 + 0.010 x (Weight - 63.9)]; Table 3 'Vd thetaWT' 0.01

    # IIV: Table 3 final-model omega 18.2% (CL) and 15.8% (Vd). MONOLIX
    # reports omega as the standard deviation of the random effect, so the
    # variances are 0.182^2 and 0.158^2.
    etalcl ~ 0.033124 # Table 3 final model 'omega CL (%)' 18.2 -> 0.182^2
    etalvc ~ 0.024964 # Table 3 final model 'omega Vd (%)' 15.8 -> 0.158^2

    # Residual error: Table 3 final model 'sigma2 (%)' 32.1, read as a
    # proportional CV (see the vignette for why the Methods' 'additive'
    # wording is not followed).
    propSd <- 0.321; label("Proportional residual error (fraction)") # Table 3 final model 'sigma2 (%)' 32.1
  })

  model({
    # Individual parameters. The non-malignant indicator of the paper is
    # Disease = 1 - DIS_HEME_MALIG.
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (1 + cov_nonmalig_cl * (1 - DIS_HEME_MALIG))
    vc <- exp(lvc + etalvc) * (1 + cov_wt_vc * (WT - 63.9))

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
