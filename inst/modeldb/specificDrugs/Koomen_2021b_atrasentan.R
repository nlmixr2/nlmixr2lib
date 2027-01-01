Koomen_2021b_atrasentan <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and ",
    "linear elimination for oral atrasentan 0.75 mg once daily in adults ",
    "with type 2 diabetes and chronic kidney disease (SONAR trial, ",
    "Koomen 2021). Allometric scaling of CL/F and V/F on time-varying body ",
    "weight with fixed exponents, a power effect of serum creatinine and a ",
    "proportional female-sex effect on CL/F, proportional Asian- and ",
    "Caucasian-race effects on V/F, correlated IIV on CL/F and V/F, ",
    "inter-occasion variability on CL/F, and proportional residual error. ",
    "The absorption rate constant was fixed. Its individual steady-state ",
    "AUC (1000 x daily dose / CL/F) drives the companion Emax ",
    "exposure-response models Koomen_2021b_atrasentan_uacr.R and ",
    "Koomen_2021b_atrasentan_bnp.R."
  )
  reference <- paste0(
    "Koomen JV, Stevens J, Bakris G, Correa-Rotter R, Hou FF, Kitzman DW, ",
    "Kohan D, Makino H, McMurray JJV, Parving HH, Perkovic V, Tobe SW, ",
    "de Zeeuw D, Heerspink HJL. Inter-individual variability in atrasentan ",
    "exposure partly explains variability in kidney protection and fluid ",
    "retention responses: A post hoc analysis of the SONAR trial. Diabetes ",
    "Obes Metab. 2021;23(2):561-568. doi:10.1111/dom.14252. Final estimates: ",
    "Table 2; model structure: Supporting Information Appendix S1."
  )
  vignette <- "Koomen_2021b_atrasentan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  compartmentData <- list(
    depot = list(analyte = "atrasentan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "atrasentan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight (time-varying)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Allometric scaling with fixed exponents 0.75 on CL/F and 1 on V/F ",
        "(Appendix S1: 'allometric scaling with fixed allometric scaling ",
        "components'; time-varying weight preferred over baseline weight, ",
        "dOFV -354 vs -348). The paper prints neither the exponents nor the ",
        "reference weight. The exponents are the standard 0.75 / 1. The ",
        "reference is taken as 84 kg, the cohort median implied by Table 1 ",
        "(mean 85.8 kg, SD 19.7 kg) under the paper's median normalisation ",
        "of continuous covariates; a 70 kg reference overpredicts the ",
        "reported median individual V/F (2051 L) by about 20% (see the ",
        "vignette)."
      ),
      source_name = "body weight"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Power effect on CL/F with median-normalised covariate values ",
        "(Appendix S1). Neither the cohort median nor the unit is printed. ",
        "The reference 1.6 mg/dL (141 umol/L) is the serum creatinine that ",
        "the CKD-EPI 2009 equation inverts to at the cohort mean eGFR of ",
        "41.75 mL/min/1.73 m^2 and mean age 64 years (1.70 mg/dL in men, ",
        "1.34 mg/dL in women; 26.9% women), rounded. With an exponent of ",
        "0.11 a 10% error in the reference moves CL/F by about 1%. Supply ",
        "CREAT in mg/dL; divide umol/L by 88.4."
      ),
      source_name = "serum creatinine"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste0(
        "Proportional effect on CL/F: CL/F x (1 - 0.07) in women (Table 2 ",
        "'Female sex on CL/F' = -0.07; Appendix S1 'discrete covariates were ",
        "estimated proportionally'). The Results state that women had a ",
        "6.7% higher AUC; 1 / (1 - 0.07) = 1.075, consistent with a ",
        "rounded table value."
      ),
      source_name = "sex"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Black or Other race)",
      notes = paste0(
        "Proportional effect on V/F, V/F x (1 + 0.37) (Table 2). The ",
        "reference group for the two race effects is Black and Other race ",
        "combined; RACE_ASIAN and RACE_WHITE are mutually exclusive."
      ),
      source_name = "race (Asian)"
    ),
    RACE_WHITE = list(
      description = "White (Caucasian) race indicator, 1 = White",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Black or Other race)",
      notes = "Proportional effect on V/F, V/F x (1 + 0.23) (Table 2 'Caucasian race on V/F').",
      source_name = "race (Caucasian)"
    ),
    OCC = list(
      description = "Occasion index (1-6) for the inter-occasion variability on CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste0(
        "The paper estimates IOV on CL/F (Table 2, 42.9% CV) but does not ",
        "define an occasion or state how many there were (SONAR sampled ",
        "about four trough concentrations per patient across the enrichment ",
        "and double-blind periods; Appendix S1). Six occasion slots are ",
        "provided, each with its own draw at the shared variance. Records ",
        "with OCC outside 1-6 carry no IOV."
      ),
      source_name = "occasion (not named in the source)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested in the forward selection (Appendix S1) and not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested in the forward selection (Appendix S1) and not retained."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Tested in the forward selection (Appendix S1) and not retained."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnicity tested in the forward selection (Appendix S1) and not retained."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested in the forward selection (Appendix S1) and not retained (Discussion: 'eGFR could not be identified as a significant covariate')."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4775L,
    n_observations = 19720L,
    n_studies = 1L,
    age_mean = "64.3 years (SD 8.8)",
    weight_mean = "85.8 kg (SD 19.7)",
    sex_female_pct = 26.9,
    race_ethnicity = c(Asian = 31.5, Black = 6.7, Caucasian = 58.1, Other = 3.6, HispanicOrLatino = 23.5),
    disease_state = paste0(
      "Type 2 diabetes with chronic kidney disease: eGFR 25-75 mL/min/1.73 ",
      "m^2 (mean 41.75), UACR 300-5000 mg/g (median 829 mg/g), BNP <= 200 ",
      "pg/mL, on a stable ACE inhibitor or ARB."
    ),
    dose_range = "Atrasentan 0.75 mg orally once daily (6-week open-label enrichment, then randomised double-blind period).",
    regions = "Multinational (SONAR trial)",
    notes = paste0(
      "Demographics are for the 4775 enrichment patients with evaluable ",
      "concentrations (Table 1). 29480 samples from 4801 patients were ",
      "collected; after excluding BLQ samples (6.9% of on-treatment samples), ",
      "placebo-period samples and others, 19720 observations from 4775 ",
      "patients were modelled (Appendix S1). Sampling was mainly at trough. ",
      "Insulin use 62.8%, diuretic use 81.0%."
    )
  )

  ini({
    lka <- fixed(log(0.4)); label("Absorption rate constant (1/h)") # Table 2 'First-order absorption rate constant' = 0.4 h-1, N/E; Appendix S1: fixed to 0.4 h-1 from phase 1 data (range 0.15-0.75)
    lcl <- log(16.3); label("Apparent clearance CL/F at the reference covariates (L/h)") # Table 2 'Apparent clearance from central compartment' = 16.3 L/h (RSE 1.1%)
    lvc <- log(1670); label("Apparent central volume V/F at the reference covariates (L)") # Table 2 'Apparent volume of distribution for central compartment' = 1670.0 L (RSE 8.1%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Appendix S1: fixed allometric scaling components; value not printed, standard 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Appendix S1: fixed allometric scaling components; value not printed, standard 1
    cov_creat_cl <- 0.11; label("Power exponent of serum creatinine on CL/F (unitless)") # Table 2 'Serum creatinine on CL/F' = 0.11 (RSE 23.4%)
    cov_sexf_cl <- -0.07; label("Proportional change in CL/F in women (fraction)") # Table 2 'Female sex on CL/F' = -0.07 (RSE 25.3%)
    cov_race_asian_vc <- 0.37; label("Proportional change in V/F in Asian patients (fraction)") # Table 2 'Asian race on V/F' = 0.37 (RSE 33.3%)
    cov_race_white_vc <- 0.23; label("Proportional change in V/F in Caucasian patients (fraction)") # Table 2 'Caucasian race on V/F' = 0.23 (RSE 43.9%)

    # IIV CV% converted with omega^2 = log(CV^2 + 1); covariance from r = 0.23
    etalcl + etalvc ~ c(0.229574, 0.0920135, 0.697147) # Table 2 IIV CL/F 50.8% CV, V/F 100.4% CV, correlation r = 0.23

    # IOV on CL/F, one draw per occasion at the shared variance
    etaiov_cl_1 ~ 0.168933 # Table 2 IOV CL/F 42.9% CV -> log(1 + 0.429^2)
    etaiov_cl_2 ~ fixed(0.168933) # same variance as occasion 1
    etaiov_cl_3 ~ fixed(0.168933) # same variance as occasion 1
    etaiov_cl_4 ~ fixed(0.168933) # same variance as occasion 1
    etaiov_cl_5 ~ fixed(0.168933) # same variance as occasion 1
    etaiov_cl_6 ~ fixed(0.168933) # same variance as occasion 1

    propSd <- 0.081; label("Proportional residual error (fraction)") # Table 2 'Proportional (%)' = 8.1 (RSE 17.0%)
  })
  model({
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)
    occ4 <- (OCC == 4)
    occ5 <- (OCC == 5)
    occ6 <- (OCC == 6)
    iov_cl <- occ1 * etaiov_cl_1 + occ2 * etaiov_cl_2 + occ3 * etaiov_cl_3 +
      occ4 * etaiov_cl_4 + occ5 * etaiov_cl_5 + occ6 * etaiov_cl_6

    ka <- exp(lka)
    cl <- exp(lcl + etalcl + iov_cl) * (WT / 84)^cov_wt_cl *
      (CREAT / 1.6)^cov_creat_cl * (1 + cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc) * (WT / 84)^cov_wt_vc *
      (1 + cov_race_asian_vc * RACE_ASIAN + cov_race_white_vc * RACE_WHITE)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # dose in mg and V/F in L give mg/L; x 1000 for ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
