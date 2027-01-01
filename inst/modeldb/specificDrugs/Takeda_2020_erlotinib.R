Takeda_2020_erlotinib <- function() {
  description <- "Two-compartment population PK model with first-order absorption for oral erlotinib in Japanese adults with EGFR-mutant non-small cell lung cancer, with serum creatinine effects on CL/F and Q/F and body-weight effects on Q/F and V2/F (Takeda 2020)"
  reference <- "Takeda Y, Ishizuka N, Sano K, Hirano S, Suzuki M, Naka G, Sugiyama H. Phase I/II Study of Erlotinib to Determine the Optimal Dose in Patients With Non-Small Cell Lung Cancer Harboring Only EGFR Mutations. Clin Transl Sci. 2020;13(6):1150-1160. doi:10.1111/cts.12796"
  vignette <- "Takeda_2020_erlotinib"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (CREAT/0.69)^exponent on CL/F and Q/F, with a separate estimated exponent on each (Table 3). Reference 0.69 mg/dL as printed in the Table 3 covariate equations; observed range 0.38-1.29 mg/dL (Discussion). Treated as baseline.",
      source_name = "CRE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (WT/50.6)^exponent on Q/F and V2/F, with a separate estimated exponent on each (Table 3). Reference 50.6 kg as printed in the Table 3 covariate equations; observed range 33.8-72.2 kg (Discussion). Treated as baseline.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on CL/F, V1/F, Q/F and V2/F (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/dL (unit not stated in the source)",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    TBILI = list(
      description = "Total bilirubin concentration",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    AST = list(
      description = "Serum aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    ALP = list(
      description = "Serum alkaline phosphatase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model (serum creatinine was retained instead)."
    ),
    WHO_PS = list(
      description = "ECOG performance status (0-2 in this cohort)",
      units = "(score)",
      type = "categorical",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods 'Covariates of PK parameters'); not retained in the final model."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "erlotinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "erlotinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "erlotinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  dosing <- c("depot")

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "45-90 years",
    age_median = "71 years",
    weight_range = "33.8-72.2 kg",
    weight_median = "50.6 kg (Table 3 covariate reference; the median is not printed separately)",
    sex_female_pct = 63.2,
    race_ethnicity = c(Asian = 100),
    disease_state = "EGFR-tyrosine kinase inhibitor-naive stage IIIB/IV or recurrent lung adenocarcinoma harboring an EGFR sensitizing mutation (exon 19 deletion or L858R)",
    dose_range = "25-150 mg oral once daily (single dose on day 1, no dose on day 2, daily from day 3); 20 phase II patients at 25 mg/day",
    regions = "Japan (single institution, National Center for Global Health and Medicine, Tokyo)",
    renal_function = "Serum creatinine 0.38-1.29 mg/dL",
    notes = "Prospective single-institute phase I/II continual-reassessment-method dose de-escalation study (UMIN000005556), 18 phase I and 20 phase II patients (Table 1). Rich sampling at 0-48 h after the day-1 dose and pre-dose, 2, 4 and 24 h on day 14. HPLC assay, LLOQ 0.008 ug/mL. NONMEM 7.3.0 FOCE-I."
  )

  ini({
    lka <- log(0.165); label("Absorption rate constant Ka (1/h)") # Table 3 final model 'Ka' = 0.165 /hour
    lcl <- log(3.09); label("Apparent clearance CL/F at CREAT 0.69 mg/dL (L/h)") # Table 3 final model 'thetaCL' = 3.09 L/hour
    lvc <- log(13.4); label("Apparent central volume V1/F (L)") # Table 3 final model 'V1/F' = 13.4 L
    lq <- log(7.95); label("Apparent intercompartmental clearance Q/F at CREAT 0.69 mg/dL and WT 50.6 kg (L/h)") # Table 3 final model 'thetaQ' = 7.95 L/hour (Results text prints 7.56; see vignette Errata)
    lvp <- log(456); label("Apparent peripheral volume V2/F at WT 50.6 kg (L)") # Table 3 final model 'thetaV2' = 456 L

    cov_creat_cl <- 0.671; label("Power exponent of CREAT/0.69 on CL/F (unitless)") # Table 3 final model, CL/F row 'thetacre' = 0.671
    cov_creat_q <- 0.959; label("Power exponent of CREAT/0.69 on Q/F (unitless)") # Table 3 final model, Q/F row 'thetacre' = 0.959
    cov_wt_q <- 1.39; label("Power exponent of WT/50.6 on Q/F (unitless)") # Table 3 final model, Q/F row 'thetawt' = 1.39
    cov_wt_vp <- 1.47; label("Power exponent of WT/50.6 on V2/F (unitless)") # Table 3 final model, V2/F row 'thetawt' = 1.47

    # IIV: Table 3 reports a CV% per parameter; variance = log(CV^2 + 1).
    etalka ~ 1e-6 # Table 3 'Ka' CV 0.1% -> log(0.001^2 + 1)
    etalcl ~ 0.2248 # Table 3 'thetaCL' CV 50.2% -> log(0.502^2 + 1)
    etalvc ~ 0.3181 # Table 3 'V1/F' CV 61.2% -> log(0.612^2 + 1)
    etalq ~ 0.2199 # Table 3 'thetaQ' CV 49.6% -> log(0.496^2 + 1)
    etalvp ~ 0.2770 # Table 3 'thetaV2' CV 56.5% -> log(0.565^2 + 1)

    # Residual error: not reported in the article or either supplement.
    propSd <- fixed(0); label("Proportional residual error; 0 - not reported by the source (fraction)") # not reported
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (CREAT / 0.69)^cov_creat_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq) * (CREAT / 0.69)^cov_creat_q * (WT / 50.6)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 50.6)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
