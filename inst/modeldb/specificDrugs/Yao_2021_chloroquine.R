Yao_2021_chloroquine <- function() {
  description <- paste(
    "Two-compartment population PK model of oral chloroquine with",
    "first-order absorption after an absorption lag and first-order",
    "elimination, fitted by population model-based meta-analysis to sparse",
    "plasma data from 50 adults with COVID-19 (chloroquine phosphate 500 mg",
    "= 300 mg base twice daily for 7 days) pooled with 18 aggregate mean",
    "plasma profiles digitised from 12 published chloroquine PK studies",
    "(Yao 2021). Body weight scales CL/F and V2/F allometrically with fixed",
    "exponents 0.75 and 1 around 65.5 kg; doses are in mg chloroquine base.",
    sep = " "
  )
  reference <- paste(
    "Yao X, Yan X, Wang X, Cai T, Zhang S, Cui C, Wang X, Hou Z, Liu Q,",
    "Li H, Lin J, Xiong Z, Liu D.",
    "Population-based meta-analysis of chloroquine: informing chloroquine",
    "pharmacokinetics in COVID-19 patients.",
    "Eur J Clin Pharmacol. 2021;77(4):583-593.",
    "doi:10.1007/s00228-020-03032-6.",
    sep = " "
  )
  vignette <- "Yao_2021_chloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # The model is a NONMEM ADVAN4/TRANS4 model (supplement, 'NONMEN code for
  # final model'): A1 depot, A2 central, A3 peripheral, all holding mg of
  # chloroquine base, observed in plasma (Methods, 'Clinical pharmacokinetic
  # study of COVID-19 patients': EDTA plasma, HPLC-MS/MS).
  compartmentData <- list(
    depot = list(analyte = "chloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "chloroquine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "chloroquine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of CL/F (exponent 0.75, fixed) and V2/F",
        "(exponent 1, fixed) normalised to 65.5 kg, the reference weight in",
        "the supplementary NONMEM code ('(WEIGHT/65.50)**THETA(7)'). Q/F,",
        "V3/F and ka are not weight-scaled. Body weight was entered on",
        "prior-knowledge grounds (Results: 'Since body weight has been",
        "identified as a significant covariate for CQ PK [12] ...'; OFV",
        "drop 14.1)."
      ),
      source_name = "WEIGHT"
    )
  )

  # Screened on CL/F and V2/F in the COVID-19 patients only (supplement
  # Table S1) but none was retained in the final model (Results: 'no
  # demographic or laboratory examination baseline variates were identified
  # to have a significant effect on CQ PK'). Documentation only.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    BMI = list(
      description = "Body-mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase at baseline",
      units = "IU/L",
      type = "continuous",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    AST = list(
      description = "Aspartate transaminase at baseline",
      units = "IU/L",
      type = "continuous",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    CRCL = list(
      description = paste(
        "Cockcroft-Gault creatinine clearance in raw mL/min (not",
        "BSA-normalised; Table 2 footnote gives the sex-specific equation)"
      ),
      units = "mL/min",
      type = "continuous",
      notes = "Screened on CL/F and V2/F (Table S1); not retained."
    ),
    TRIG = list(
      description = "Triglyceride at baseline",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened on CL/F only (Table S1); not retained."
    ),
    CONMED_LOPINAVIR = list(
      description = "Concomitant lopinavir/ritonavir (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and V2/F (Table S1, 'Combined use of Lopina Velitotavir'); not retained."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton-pump inhibitor (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and V2/F (Table S1, 'Combined use of Prazole'); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 13L,
    age_mean_sd = "53.46 (15.46) years (COVID-19 patients, Table 2)",
    weight_mean_sd = "64.17 (10.91) kg (COVID-19 patients, Table 2)",
    sex_female_pct = 62,
    race_ethnicity = "Chinese (single-centre study in Ningbo, China)",
    disease_state = paste(
      "Adults (>= 18 years) hospitalised with confirmed COVID-19, pooled with",
      "aggregate literature data from healthy adults, healthy and",
      "kwashiorkor children, pregnant women and patients with acute",
      "P. vivax malaria."
    ),
    dose_range = paste(
      "COVID-19 patients: chloroquine phosphate 500 mg (300 mg base) twice",
      "daily for 7 days. Literature profiles: 50-600 mg chloroquine base,",
      "single and multiple doses (daily or weekly) (Table 3)."
    ),
    regions = "China (Ningbo Hwamei Hospital) plus published studies from multiple countries",
    notes = paste(
      "Individual data: 50 COVID-19 patients (19 male, 31 female), 315",
      "plasma concentrations, 15 below the 2.00 ng/mL LLOQ (Results, Table",
      "2). Aggregate data: 18 mean plasma profiles (220 points, about 250",
      "subjects in total) from 12 published studies, each entered as one",
      "meta-individual (Table 3). Proportional residual error was estimated",
      "separately for the two data types; the aggregate-data error",
      "(59.7% CV, weighted by 1/sqrt(N contributing subjects)) is a",
      "fitting device for mean profiles and is not part of this",
      "individual-level simulation model. Covariate screening used the",
      "COVID-19 patients only."
    )
  )

  ini({
    # Structural parameters: Table 4 'Final estimate' column (reference body
    # weight 65.5 kg from the supplementary NONMEM $PK block).
    lcl <- log(33.3); label("Apparent clearance CL/F (L/h)") # Table 4 'CL/F (l/h) 33.3'
    lvc <- log(3630); label("Apparent central volume V2/F (L)") # Table 4 'V2/F (l) 3630'
    lq <- log(58.7); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 4 'Q/F (l/h) 58.7'
    lvp <- log(5120); label("Apparent peripheral volume V3/F (L)") # Table 4 'V3/F (l) 5120'
    lka <- log(0.559); label("First-order absorption rate constant ka (1/h)") # Table 4 'ka (h-1) 0.559'
    ltlag <- log(0.149); label("Absorption lag time ALAG1 (h)") # Table 4 'ALAG1 (h) 0.149'

    # Allometric exponents, fixed (Table 4; supplement $THETA 'FIX').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 4 'Weight on CL/F 0.75 FIX'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V2/F (unitless)") # Table 4 'Weight on V2/F 1 FIX'

    # IIV: Table 4 reports omega^2 'expressed as coefficients of variation
    # (%)' with no further definition; converted with the log-normal
    # identity omega^2 = log(1 + CV^2). Diagonal $OMEGA in the supplement.
    # No IIV on ALAG1.
    etalcl ~ log(1 + 0.488^2) # Table 4 'omega2 for CL/F 48.8' (CV%)
    etalvc ~ log(1 + 0.677^2) # Table 4 'omega2 for V2/F 67.7' (CV%)
    etalq ~ log(1 + 0.484^2) # Table 4 'omega2 for Q/F 48.4' (CV%)
    etalvp ~ log(1 + 0.482^2) # Table 4 'omega2 for V3/F 48.2' (CV%)
    etalka ~ log(1 + 1.11^2) # Table 4 'omega2 for ka 111' (CV%)

    # Residual error for individual-patient data. The supplement $ERROR is
    # Y = IPRED + IPRED*EPS(1)*IND + IPRED*EPS(2)*(1-IND)*W, i.e. a
    # proportional error; for a proportional EPS the CV equals the SD.
    propSd <- 0.247; label("Proportional residual error, individual data (fraction)") # Table 4 'sigma2 for individual data 24.7' (CV%)
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 65.5)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 65.5)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(depot) <- tlag

    # Dose mg base / volume L = mg/L; x 1000 gives ng/mL (supplement S2 = V2/1000).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
