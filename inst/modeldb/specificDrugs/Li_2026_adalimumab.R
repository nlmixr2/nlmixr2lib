Li_2026_adalimumab <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "linear elimination for subcutaneous adalimumab, pooling the biosimilar",
    "SCT630 and the reference product Humira, in 146 healthy Chinese male",
    "participants (single 40 mg dose, phase I SCT630PS01) and 364 Chinese",
    "patients with moderate to severe plaque psoriasis (80 mg then 40 mg",
    "every 2 weeks, phase III SCT630PS03) (Li 2026). Apparent clearance",
    "carries power effects of body weight and total bilirubin and",
    "categorical effects of ADA-negative status and healthy-participant",
    "status; apparent volume carries power effects of body weight and ALT",
    "and a categorical effect of the reference product (Humira). Diagonal",
    "IIV on CL/F, V/F and ka; combined additive plus proportional residual",
    "error.",
    sep = " "
  )
  reference <- paste(
    "Li D, Jiao Y, Wu K, Ma H, Hong Q, Xie L.",
    "Population pharmacokinetic modeling of adalimumab biosimilar SCT630 and",
    "Humira in healthy participants and patients with moderate to severe",
    "plaque psoriasis to establish PK similarity.",
    "Curr Ther Res Clin Exp. 2026:100848. doi:10.1016/j.curtheres.2026.100848.",
    "Parameter estimates from Table 2; covariate model forms from the",
    "Methods ('Population model analysis and evaluation'); reference",
    "covariate set from Results ('Effect of significant covariates');",
    "residual-error form from Supplementary Table S2 footnote b.",
    sep = " "
  )
  vignette <- "Li_2026_adalimumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F and V/F normalised to 69.9 kg, the median of the pooled analysis population (Li 2026 Table 1 'All' column; Results 'Effect of significant covariates' defines the typical individual at 69.9 kg).",
      source_name = "BW"
    ),
    TBILI = list(
      description = "Baseline total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F normalised to 12.7 umol/L, the median of the pooled analysis population (Table 1; Results 'Effect of significant covariates').",
      source_name = "TBIL"
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V/F normalised to 21.0 U/L, the median of the pooled analysis population (Table 1; Results 'Effect of significant covariates').",
      source_name = "ALT"
    ),
    ADA_POS = list(
      description = "Anti-drug-antibody status (1 = ADA-positive at any post-dose timepoint, 0 = ADA-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (ADA-positive). NOTE: this model's typical individual is ADA-POSITIVE; ADA-negative subjects get a CL/F factor of (1 - 0.358).",
      notes = "Time-fixed per subject: Li 2026 classified a participant as ADA-positive if ADA was detected at any post-dose timepoint ('PK and immunogenicity sample analysis'; Table 1 note) and entered ADA as a binary covariate, not a time-varying one (Discussion). The paper's categorical form is P = PTV if covariate = 1 and P = PTV * (1 + theta) if covariate = 0, with the typical individual ADA-positive (Results 'Effect of significant covariates'; Figure 4 caption 'ADA-positive is taken as control'), so the ADA-negative factor is formed in model() as (1 - ADA_POS). 87.5% of the analysis population was ADA-positive (Table 1).",
      source_name = "ADA"
    ),
    DIS_HEALTHY = list(
      description = "Participant type (1 = healthy participant, 0 = patient with moderate to severe plaque psoriasis)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient with plaque psoriasis)",
      notes = "Time-fixed. The typical individual is a patient (Results 'Effect of significant covariates'; Figure 4 caption 'patients are taken as control for participant type'); healthy participants have CL/F * (1 + 0.317), i.e. 31.7% higher (Discussion). In this data set the healthy participants are exactly the phase I SCT630PS01 cohort and the patients the phase III SCT630PS03 cohort.",
      source_name = "TYPE"
    ),
    TRT_SCT630 = list(
      description = "Study drug (1 = SCT630 biosimilar, 0 = Humira reference product)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (SCT630). NOTE: the typical individual received SCT630; Humira subjects get a V/F factor of (1 + 0.185).",
      notes = "Time-fixed randomised-treatment indicator. The typical individual was treated with SCT630 (Results 'Effect of significant covariates'; Figure 4 caption 'SCT630 is taken as control for study drug'), so the Humira factor on V/F is formed in model() as (1 - TRT_SCT630). Data after the week-16 re-randomisation in the phase III study were excluded from the analysis ('PK and immunogenicity sample analysis'), so the indicator does not switch within a subject.",
      source_name = "DRUG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 510,
    n_studies = 2,
    n_observations = 2822,
    age_range = "19-69 years",
    age_median = "34 years",
    weight_range = "46.5-128 kg",
    weight_median = "69.9 kg",
    sex_female_pct = 13.7,
    race_ethnicity = c(`Han Chinese` = 96.7, `Other Chinese nationality` = 3.3),
    disease_state = "healthy participants (n = 146) and patients with moderate to severe plaque psoriasis (n = 364)",
    dose_range = "single 40 mg SC (healthy); 80 mg SC then 40 mg SC every 2 weeks to week 16 (psoriasis)",
    regions = "China",
    notes = paste(
      "Pooled phase I SCT630PS01 (NCT03917628; healthy male participants",
      "randomised 1:1 to a single 40 mg SC dose of SCT630 or Humira, 73 per",
      "arm, intensive sampling to day 71) and phase III SCT630PS03",
      "(NCT03927352; plaque psoriasis patients randomised 1:1 to SCT630 or",
      "Humira, 182 per arm, 80 mg on day 1 of week 1, 40 mg on day 1 of",
      "week 2, then 40 mg every 2 weeks to week 16; sparse troughs).",
      "Baseline demographics from Li 2026 Table 1. All healthy participants",
      "were male; 19.2% of patients were female. Serum adalimumab measured",
      "by a single ELISA for both products (LLOQ 15.6 ng/mL); BQL data",
      "omitted (M1). ADA by bridging ECLIA; 87.5% ADA-positive overall.",
      sep = " "
    )
  )

  ini({
    # Typical values are for the paper's typical individual: a plaque
    # psoriasis patient weighing 69.9 kg, TBIL 12.7 umol/L, ALT 21.0 U/L,
    # treated with SCT630 and ADA-positive (Results 'Effect of significant
    # covariates'). All disposition parameters are apparent (CL/F, V/F).
    lka <- log(0.0219); label("First-order absorption rate constant ka (1/h)")          # Table 2: Ka = 0.0219 1/h (RSE 6.0%)
    lcl <- log(0.0162); label("Apparent clearance CL/F (L/h)")                          # Table 2: CL/F = 0.0162 L/h (RSE 2.6%)
    lvc <- log(8.63);   label("Apparent volume of distribution V/F (L)")                # Table 2: V/F = 8.63 L (RSE 2.4%)

    # Continuous covariates: power model (cov / median)^theta (Methods).
    cov_wt_cl    <- 1.12;   label("Power exponent of (WT/69.9) on CL/F (unitless)")       # Table 2: BW ON CL/F = 1.12 (RSE 10.4%)
    cov_tbili_cl <- -0.134; label("Power exponent of (TBILI/12.7) on CL/F (unitless)")    # Table 2: TBIL ON CL/F = -0.134 (RSE 35.8%)
    cov_wt_vc    <- 1.04;   label("Power exponent of (WT/69.9) on V/F (unitless)")        # Table 2: BW ON V/F = 1.04 (RSE 10.6%)
    cov_alt_vc   <- -0.104; label("Power exponent of (ALT/21.0) on V/F (unitless)")       # Table 2: ALT ON V/F = -0.104 (RSE 33.5%)

    # Categorical covariates: P = PTV * (1 + theta) in the non-reference
    # category (Methods).
    cov_ada_neg_cl <- -0.358; label("Fractional change in CL/F for ADA-negative vs ADA-positive subjects (unitless)")  # Table 2: ADA ON CL/F = -0.358 (RSE 12.8%)
    cov_healthy_cl <- 0.317;  label("Fractional change in CL/F for healthy participants vs psoriasis patients (unitless)")  # Table 2: TYPE ON CL/F = 0.317 (RSE 21.1%); Discussion '31.7% higher CL/F'
    cov_humira_vc  <- 0.185;  label("Fractional change in V/F for Humira vs SCT630 (unitless)")  # Table 2: DRUG ON V/F = 0.185 (RSE 20.1%)

    # IIV: exponential model, diagonal OMEGA (the block in Supplementary
    # Table S2 run 7 was not carried into the final model). Table 2 reports
    # variances.
    etalcl ~ 0.133   # Table 2: omega2 CL/F = 0.133 (RSE 7.0%; shrinkage 5.8%)
    etalvc ~ 0.0503  # Table 2: omega2 V/F = 0.0503 (RSE 16.0%; shrinkage 34.3%)
    etalka ~ 0.358   # Table 2: omega2 Ka = 0.358 (RSE 14.6%; shrinkage 47.5%)

    # Residual error: W = SQRT((THETA(4)*IPRED)**2 + THETA(5)**2), Y = IPRED
    # + W*EPS(1) (Supplementary Table S2 footnote b), so both thetas are SDs.
    propSd <- 0.145; label("Proportional residual error (fraction)")  # Table 2: proportional error = 0.145
    addSd  <- 0.182; label("Additive residual error (mg/L)")          # Table 2: additive error = 182 ng/mL = 0.182 mg/L
  })

  model({
    # Individual parameters at the typical-individual reference set.
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) *
      (WT / 69.9)^cov_wt_cl *
      (TBILI / 12.7)^cov_tbili_cl *
      (1 + cov_ada_neg_cl * (1 - ADA_POS)) *
      (1 + cov_healthy_cl * DIS_HEALTHY)
    vc <- exp(lvc + etalvc) *
      (WT / 69.9)^cov_wt_vc *
      (ALT / 21.0)^cov_alt_vc *
      (1 + cov_humira_vc * (1 - TRT_SCT630))

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # central in mg and vc in L, so Cc is mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
