LeLouedec_2023_busulfan <- function() {
  description <- paste(
    "One-compartment IV population PK model for high-dose once-daily",
    "intravenous busulfan (3-h infusion over 4-5 days) in Thai pediatric",
    "patients undergoing conditioning for hematopoietic stem cell",
    "transplantation. Power body-weight scaling referenced to 25 kg on CL",
    "(exponent 0.834) and V (exponent 0.927), a shared multiplicative 5.8%",
    "decrease (0.942) on CL and V for conditioning days 2-4 relative to days",
    "0-1, correlated inter-individual variability on CL and V (r = 0.844),",
    "correlated inter-occasion variability on CL and V (r = 0.679), and",
    "proportional residual error (6.1%). Base population PK model used for",
    "Bayesian therapeutic drug monitoring in Le Louedec et al., PAGE 31",
    "(2023) Abstr 10294."
  )
  reference <- "Le Louedec F, Puangpetch A, Anurathapan U, Pakakasama S, Hongeng S, Chatelut E, Thomas F, Sukasem C. Model-informed precision dosing of high-dose IV busulfan in Thai pediatric patients. PAGE 31 (2023) Abstr 10294 [www.page-meeting.org/?abstract=10294]."
  vignette <- "LeLouedec_2023_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed at baseline over the 4-5 day busulfan conditioning course.",
        "Enters CL and V via power scaling (WT / 25)^cov_wt_cl and",
        "(WT / 25)^cov_wt_vc with estimated constant exponents (0.834 and 0.927).",
        "The reference weight is not printed in Section 1 of the poster; 25 kg",
        "is used because it is the cohort median in both the full cohort",
        "(N = 135: median 25 kg, IQR 15-40 kg) and genetics sub-cohort",
        "(N = 114: median 25 kg, IQR 18-39 kg) and is explicitly printed as the",
        "centring weight in the Section 2 a priori CL formula (BW / 25)."
      ),
      source_name = "BW"
    ),
    DAY2 = list(
      description = "Treatment-day indicator: 1 = conditioning days 2, 3, or 4; 0 = conditioning day 0 or day 1",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (conditioning day 0 or day 1)",
      notes = paste(
        "Time-varying within subject. Encodes the poster's DAY234_CLV factor",
        "(0.942, RSE 1.51%), described in Section 1 as 'Systematic decrease of",
        "CL and V at Day 2-3-4 (- 6%)'. Enters both CL and V as",
        "cov_day2_cl_vc^DAY2. For the 4-day conditioning regimen (86% of",
        "patients, days 1-4), set DAY2 = 0 on day 1 (t < 24 h) and DAY2 = 1 on",
        "days 2-4 (t >= 24 h). For the 5-day regimen (14% of patients, days",
        "0-4), set DAY2 = 0 on days 0-1 and DAY2 = 1 on days 2-4."
      ),
      source_name = "DAY234"
    ),
    OCC = list(
      description = "Busulfan dosing-day occasion index for correlated inter-occasion variability on CL and V",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Integer 1-5 identifying the daily busulfan dosing occasion across",
        "4-day (86% of patients) and 5-day (14% of patients) conditioning",
        "regimens. Decomposed inside model() into binary indicators oc1..oc5",
        "multiplying per-occasion correlated (CL, V) eta blocks sharing one",
        "covariance matrix (NONMEM $OMEGA BLOCK(2) SAME). Records with OCC",
        "outside 1-5 carry zero IOV."
      ),
      source_name = "OCC"
    )
  )

  # Covariates screened in stepwise covariate modelling (Methods and poster
  # Section 2 genetics sub-cohort, N = 114) and not included in the Base Model
  # used for Bayesian TDM (poster Section 1 and Section 3).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened both as actual age and via a maturation function in stepwise",
        "covariate modelling (abstract Methods) and not retained in either the",
        "Base Model or the Section 2 a priori CL formula. Full cohort median",
        "8.0 years (IQR 4.0-12.0); genetics sub-cohort median 8.0 years",
        "(IQR 5.0-12.0)."
      ),
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modelling (abstract Methods) and not",
        "retained. Full cohort: 62/135 (46%) female; genetics sub-cohort:",
        "51/114 (45%) female."
      ),
      source_name = "Sex"
    ),
    DIS_CANCER_PED = list(
      description = "Malignant diagnosis indicator (hematologic or non-hematologic malignancy vs benign/metabolic/immunodeficiency)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Source name MALIGN. Retained in the separate Section 2 a priori Day-1",
        "CL formula fitted to the N = 114 genetics sub-cohort",
        "(CL = 6.38 * (BW/25)^0.768 * 0.896^MALIGN * 0.894^GSTA1), where",
        "malignancy reduced Day-1 CL by 10.4%. Not part of the Base Model used",
        "for Bayesian TDM (poster Section 3), and the Section 2 sub-model does",
        "not report V, BW_V, DAY234_CLV, IIV, IOV, or RUV. Full cohort:",
        "55/135 (41%) malignant (38 hematologic, 17 non-hematologic); genetics",
        "sub-cohort: 43/114 (38%) malignant (29 hematologic, 14 non-hematologic)."
      ),
      source_name = "MALIGN"
    ),
    SNP_GSTA1_RS3957356 = list(
      description = "GSTA1 variant carrier indicator (rs3957357 and rs3957356)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Source name GSTA1 (rs3957357 and rs3957356). Retained in the separate",
        "Section 2 a priori Day-1 CL formula fitted to the N = 114 genetics",
        "sub-cohort (factor 0.894^GSTA1, -10.6% CL), but excluded from the",
        "Base Model used for Bayesian TDM (poster Section 3 and Conclusion:",
        "'Limited perspective for pharmacogenetics of busulfan'). Genetics",
        "sub-cohort (N = 114): WT 90 (79%), HET 19 (17%), HOM 5 (4%); genotype",
        "missing for 21 of 135 patients. Not stated in the poster whether GSTA1",
        "in the formula is coded 0/1 (carrier) or 0/1/2 (allele count)."
      ),
      source_name = "GSTA1"
    ),
    CONMED_FLUDARABINE = list(
      description = "Fludarabine conditioning regimen co-administration indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in stepwise covariate modelling (abstract Methods) and not",
        "retained. Full cohort: 104/135 (77%); genetics sub-cohort: 89/114 (78%).",
        "Descriptive name only -- not referenced in model()."
      ),
      source_name = "Fludarabin Conditioning Regimen"
    ),
    GSTP1 = list(
      description = "GSTP1 variant carrier genotype (WT / HET / HOM)",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Screened in stepwise covariate modelling (abstract Methods) and not",
        "retained. Genetics sub-cohort (N = 114): WT 65 (57%), HET 46 (40%),",
        "HOM 3 (3%). Descriptive name only -- not referenced in model()."
      ),
      source_name = "GSTP1"
    ),
    GSTM1 = list(
      description = "GSTM1 copy number variation (0 / 1 / 2 / 3 copies)",
      units = "(count)",
      type = "categorical",
      notes = paste(
        "Screened in stepwise covariate modelling (abstract Methods) and not",
        "retained. Genetics sub-cohort (N = 114): 0 copies 78 (68%), 1 copy 33",
        "(29%), 2 copies 2 (2%), 3 copies 1 (1%). Descriptive name only -- not",
        "referenced in model()."
      ),
      source_name = "GSTM1"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 135L,
    n_observations = 2018L,
    n_studies = 1L,
    n_centers = 1L,
    age_median = "8.0 years (IQR 4.0-12.0; genetics sub-cohort N = 114: 8.0 years, IQR 5.0-12.0)",
    weight_median = "25 kg (IQR 15-40; genetics sub-cohort N = 114: 25 kg, IQR 18-39)",
    height_median = "126 cm (IQR 102-146; genetics sub-cohort N = 114: 127 cm, IQR 105-147)",
    bsa_median = "0.93 m^2 (IQR 0.66-1.28; genetics sub-cohort N = 114: 0.94 m^2, IQR 0.72-1.27)",
    sex_female_pct = 46,
    race_ethnicity = "Thai pediatric patients (Ramathibodi Hospital, Bangkok, Thailand)",
    disease_state = paste(
      "Thai pediatric patients undergoing conditioning for hematopoietic stem",
      "cell transplantation: hematologic benign disease 68 (50%), hematologic",
      "malignancy 38 (28%), non-hematologic malignancy 17 (13%), primary",
      "immunodeficiency 7 (5.2%), metabolic disease 5 (3.7%). Fludarabine",
      "conditioning regimen in 104/135 (77%)."
    ),
    dose_range = paste(
      "High-dose IV busulfan administered as a once-daily 3-h infusion for",
      "4 days (116 patients, 86%) or 5 days (19 patients, 14%), targeting a",
      "cumulative AUC of 16,000 or 18,000 uM*min (65.7 or 73.9 mg*h/L) over",
      "4-5 days with routine TDM (7 blood samples/day on Days 1 and 3)."
    ),
    regions = "Thailand (single center: Ramathibodi Hospital, Mahidol University, Bangkok)",
    notes = paste(
      "Demographics from the PAGE 31 (2023) Abstr 10294 poster table (Full",
      "cohort N = 135; Genetics sub-cohort N = 114 with pharmacogenetic data",
      "missing for 21 patients). Total of 2,018 plasma busulfan concentrations",
      "across 285 courses on the poster (323 courses reported in the abstract",
      "text). Number of PK explorations per patient: 1 (7, 5.2%), 2 (107,",
      "79%), 3 (20, 15%), 4 (1, 0.7%); explored on Day 0 (18, 95% of 5-day",
      "regimens), Day 1 (133, 99%), Day 2 (50, 37%), Day 3 (83, 61%), and",
      "Day 4 (1, 0.7%). Modelled in NONMEM 7.4; dosing-strategy simulations",
      "performed in R with mrgsolve and mapbayr. A subsequent full journal",
      "article on this cohort was published as Puangpetch et al., Ther Drug",
      "Monit 2024;46(6):778-785 (doi:10.1097/FTD.0000000000001225); this",
      "model file was extracted solely from the PAGE 2023 abstract and poster."
    )
  )

  ini({
    # Structural PK parameters at reference WT = 25 kg and Day 0/1 (DAY2 = 0).
    # Poster Section 1 table reports Typical values with RSE% in parentheses.
    lcl <- log(5.85); label("Typical busulfan clearance at 25 kg on days 0-1 (L/h)")   # Poster Sec. 1 table 'Clearance (L/h)' = 5.85 (RSE 2.52%)
    lvc <- log(18.8); label("Typical busulfan volume of distribution at 25 kg on days 0-1 (L)")  # Poster Sec. 1 table 'Volume (L)' = 18.8 (RSE 1.80%)

    # Actual body-weight power exponents on CL and V (estimated constant exponents).
    # Reference body weight (25 kg) is the cohort median and the centring weight
    # printed in Poster Sec. 2.
    cov_wt_cl <- 0.834; label("Body-weight power exponent on CL (unitless)")             # Poster Sec. 1 table 'Body weight on CL' = 0.834 (RSE 5.45%)
    cov_wt_vc <- 0.927; label("Body-weight power exponent on V (unitless)")              # Poster Sec. 1 table 'Body weight on V' = 0.927 (RSE 3.58%)

    # Shared multiplicative day effect on CL and V for conditioning days 2-4.
    # Poster Sec. 1 bullet: 'Systematic decrease of CL and V at Day 2-3-4 (- 6%)'.
    cov_day2_cl_vc <- 0.942; label("Multiplicative factor on CL and V for conditioning days 2-4 vs days 0-1 (unitless)")  # Poster Sec. 1 table 'DAY234_CLV' = 0.942 (RSE 1.51%)

    # Correlated inter-individual variability (IIV) on CL and V.
    # Poster Sec. 1 table reports %CV and correlation:
    #   IIV CL = 26.0% (RSE 8.05%) -> omega^2 = log(1 + 0.260^2) = 0.065413
    #   IIV V  = 16.3% (RSE 8.41%) -> omega^2 = log(1 + 0.163^2) = 0.026222
    #   Corr CL~V = 84.4% (RSE 4.83%) -> cov = 0.844 * sqrt(0.065413 * 0.026222) = 0.034955
    etalcl + etalvc ~ c(
      0.065413,
      0.034955, 0.026222
    ) # Poster Sec. 1 table IIV CL 26.0%, V 16.3%, Correlation CL~V 84.4%

    # Correlated inter-occasion variability (IOV) on CL and V across up to 5
    # daily conditioning occasions (86% 4-day, 14% 5-day regimens).
    # Poster Sec. 1 table reports %CV and correlation:
    #   IOV CL = 14.1% (RSE 9.88%) -> omega^2 = log(1 + 0.141^2) = 0.019686
    #   IOV V  = 13.8% (RSE 8.63%) -> omega^2 = log(1 + 0.138^2) = 0.018865
    #   Corr CL~V = 67.9% (RSE 13.80%) -> cov = 0.679 * sqrt(0.019686 * 0.018865) = 0.013085
    # Occasions 2-5 are fixed to the occasion-1 block (NONMEM $OMEGA BLOCK(2) SAME).
    etaiov_lcl_1 + etaiov_lvc_1 ~ c(
      0.019686,
      0.013085, 0.018865
    ) # Poster Sec. 1 table IOV CL 14.1%, V 13.8%, Correlation CL~V 67.9%
    etaiov_lcl_2 + etaiov_lvc_2 ~ fixed(c(
      0.019686,
      0.013085, 0.018865
    )) # same covariance block as occasion 1
    etaiov_lcl_3 + etaiov_lvc_3 ~ fixed(c(
      0.019686,
      0.013085, 0.018865
    )) # same covariance block as occasion 1
    etaiov_lcl_4 + etaiov_lvc_4 ~ fixed(c(
      0.019686,
      0.013085, 0.018865
    )) # same covariance block as occasion 1
    etaiov_lcl_5 + etaiov_lvc_5 ~ fixed(c(
      0.019686,
      0.013085, 0.018865
    )) # same covariance block as occasion 1

    # Residual unexplained variability. Poster Sec. 1 bullet states 'Small
    # residual variability (6.1%)' without specifying error type or RSE;
    # proportional error is assumed.
    propSd <- 0.061; label("Proportional residual error; type not stated, proportional assumed (fraction)")  # Poster Sec. 1 bullet 'Small residual variability (6.1%)'
  })

  model({
    # 1. Derived covariate and occasion terms
    wt_ratio <- WT / 25
    day_factor <- cov_day2_cl_vc^DAY2

    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3 +
      oc4 * etaiov_lcl_4 + oc5 * etaiov_lcl_5
    iov_vc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2 + oc3 * etaiov_lvc_3 +
      oc4 * etaiov_lvc_4 + oc5 * etaiov_lvc_5

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl) * wt_ratio^cov_wt_cl * day_factor
    vc <- exp(lvc + etalvc + iov_vc) * wt_ratio^cov_wt_vc * day_factor

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment IV ODE
    d/dt(central) <- -kel * central

    # 5. Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
