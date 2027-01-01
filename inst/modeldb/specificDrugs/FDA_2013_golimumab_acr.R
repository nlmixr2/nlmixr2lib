FDA_2013_golimumab_acr <- function() {
  description <- paste(
    "Sequential exposure-response model for the probabilities of ACR20,",
    "ACR50 and ACR70 response over time in adults with active rheumatoid",
    "arthritis given intravenous golimumab with methotrexate (sponsor's",
    "final model as summarised in the FDA Pharmacometric Review of BLA",
    "125433, Table 10; 976 subjects from CNTO148ART3001 and C0524T12). A",
    "mixed-effect cumulative logit with response-specific intercepts, a",
    "placebo (methotrexate) onset term log(1 - exp(-konset * t)), and a drug",
    "term emax * (1 - R) driven by an inhibitory indirect-response latent",
    "variable R (R(0) = 1, kin = kout, inhibition Cc / (EC50 + Cc)); one",
    "subject-level random effect on the logit. The golimumab concentration",
    "comes from the embedded two-compartment population PK model",
    "(FDA_2013_golimumab, Table 6), whose individual parameters the sponsor",
    "fixed at their Bayesian estimates for the ER fit."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Simponi Aria (golimumab) injection for intravenous use, BLA",
    "125433 ORIG-1 (Janssen Biotech): Clinical Pharmacology Review,",
    "Office of Clinical Pharmacology Pharmacometric Review (L. Zhao, V. A.",
    "Bhattaram), exposure-response model equations and Table 10 (review PDF",
    "p. 205), Table 11 (p. 207), and population PK Table 6 (pp. 198-199;",
    "Reference ID 3325465), reproducing Tables 3-4 of the sponsor's report",
    "'Exposure-Response Analysis for Intravenous Golimumab with Concomitant",
    "Methotrexate in Subjects with Rheumatoid Arthritis'. Drugs@FDA review",
    "document, decision date 2013-07-18.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2013/125433review.pdf"
  )
  vignette <- "FDA_2013_golimumab"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "Cc in ug/mL; prob_acr20 / prob_acr50 / prob_acr70 are probabilities (0-1)"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "golimumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "golimumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    response_norm = list(
      analyte = "latent rheumatoid-arthritis disease-activity variable R driving the ACR response logits (dimensionless, 1 at baseline)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects (WT/70)^theta on CL (0.512), V (0.513), Q (0.555) and V2 (0.528) (Table 6). Pooled median 70 kg, IQR 59.3-81.5 (Table 4).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (AGE/35)^-0.188 on CL (Table 6). Pooled median 52 years, IQR 44-59 (Table 4).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "female (SEXF = 1)",
      notes = paste(
        "The review prints (1 + 0.114 * SEX) on CL without stating which sex",
        "is coded 1. Encoded with SEX = 1 for male, i.e. SEX = 1 - SEXF, so",
        "the printed typical CL (0.623 L/day) applies to the 81.5% female",
        "majority and males have 11.4% higher CL; see the vignette's",
        "Assumptions and deviations."
      ),
      source_name = "SEX"
    ),
    RACE_ASIAN = list(
      description = "Asian race, 1 = Asian, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "Caucasian",
      notes = "Proportional effect (1 + 0.0699 * ASN) on CL (Table 6). 7.36% of subjects (Table 5).",
      source_name = "ASN"
    ),
    RACE_OTHER = list(
      description = "Race other than Caucasian or Asian, 1 = yes, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "Caucasian",
      notes = "Proportional effect (1 + 0.0193 * OTH) on CL (Table 6). In this model 'other' includes Black subjects (n = 11), who were combined with Race-other because of small n (Table 6 footnote); 16.8% of subjects in all (Table 5).",
      source_name = "OTH"
    ),
    CRP = list(
      description = "Baseline C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The source analysed CRP in mg/dL and entered it uncentred,",
        "CRP^0.0105 on CL (Table 6). The model converts the canonical mg/L",
        "column with CRP / 10, so the CL factor is 1 at 1 mg/dL (10 mg/L).",
        "Pooled median 1.72 mg/dL, IQR 0.8-3.3 (Table 4). Must be > 0."
      ),
      source_name = "CRP"
    ),
    ADA_POS = list(
      description = "Antibodies to golimumab, 1 = positive at any visit, 0 = negative",
      units = "(binary)",
      type = "binary",
      reference_category = "ADA-negative",
      notes = "Proportional effect (1 + 0.333 * IRP) on CL (Table 6). IRP is 1 for a subject with a positive immune response at any visit during therapy (Table 5 footnote); 3.93% of subjects.",
      source_name = "IRP"
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate, 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "no methotrexate",
      notes = "Proportional effect (1 - 0.0869 * MTX) on CL (Table 6). 74.4% of subjects; all CNTO148ART3001 subjects received MTX (Table 5).",
      source_name = "MTX"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (ALB/4.2 g/dL)^-0.769 on CL (Table 6); the source used g/dL, so the model centres the canonical g/L column on 42 g/L. Pooled median 4.0 g/dL, IQR 3.7-4.2 (Table 4).",
      source_name = "ALB"
    ),
    SWOL_66JOINT = list(
      description = "Baseline swollen joint count (66-joint scale)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect ((SJC + 1)/14)^0.0126 on CL (Table 6). The review does",
        "not name the joint scale; the 66/68-joint ACR counts are assumed",
        "because the median tender joint count (23, IQR 15-36, Table 4) is",
        "implausible on a 28-joint scale. Pooled median 13, IQR 9-19."
      ),
      source_name = "SJC"
    ),
    DIS_DIAB = list(
      description = "Diabetic comorbidity, 1 = yes, 0 = no",
      units = "(binary)",
      type = "binary",
      reference_category = "no diabetes",
      notes = "Proportional effect (1 + 0.106 * DIAB) on CL (Table 6). 6.18% of subjects; 1.67% missing (Table 5).",
      source_name = "DIAB"
    ),
    SMOKE = list(
      description = "Smoking status, 1 = smoker, 0 = non-smoker",
      units = "(binary)",
      type = "binary",
      reference_category = "non-smoker",
      notes = "Proportional effect (1 + 0.0319 * SMOK) on CL (Table 6). 21.2% of subjects; 1.67% missing (Table 5).",
      source_name = "SMOK"
    ),
    WBC = list(
      description = "Baseline white blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (WBC/7.5)^0.037 on CL (Table 6). Pooled median 7.9 x 10^9/L, IQR 6.5-9.88 (Table 4).",
      source_name = "WBC"
    )
  )

  covariatesDataExcluded <- list(
    TEND_68JOINT = list(
      description = "Baseline tender joint count (68-joint scale)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Listed among the intrinsic factors evaluated (review filing form) and summarised in Table 4 (median 23), but absent from the final confirmatory full model equations (Table 6).",
      source_name = "TJC"
    ),
    RACE_BLACK = list(
      description = "Black race, 1 = Black, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = NULL,
      notes = "Not estimated ('Race-black: NA', Table 6): with n = 10-11 it was combined with Race-other, so Black subjects take RACE_OTHER = 1 in this model.",
      source_name = "Race-black"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 976L,
    n_studies = 2L,
    age_range = "adults (PK population: mean 50.6 years, SD 12.0)",
    weight_range = "PK population: mean 72.3 kg (SD 17.8)",
    sex_female_pct = 81.5,
    disease_state = "Active rheumatoid arthritis on concomitant methotrexate",
    dose_range = paste(
      "CNTO148ART3001: golimumab 2 mg/kg IV at weeks 0 and 4 then every 8",
      "weeks + MTX (n = 395), or placebo + MTX with crossover to that",
      "regimen at week 16 or 24 (n = 197). C0524T12: 2 or 4 mg/kg IV every",
      "12 weeks + MTX (n = 129 and 126), or placebo + MTX crossing over to",
      "4 mg/kg every 12 weeks (n = 129)."
    ),
    regions = "Multinational",
    n_observations = "7535 ordered-categorical ACR observations through week 24 (Table 9)",
    notes = paste(
      "Table 9 of the review. Only the MTX-treated arms of C0524T12 entered",
      "the ER analysis. Demographics of the ER subset are not printed; sex",
      "and body-size figures are those of the 1019-subject PK population",
      "(Tables 4-5)."
    )
  )

  ini({
    lcl <- log(0.623)
    label("Clearance CL for the reference subject (L/day)") # Table 6, theta2 'CL (L/day)' = 0.623 +/- 0.024
    lvc <- log(3.99)
    label("Central volume V at 70 kg (L)") # Table 6, theta1 'V (L)' = 3.99 +/- 0.0739
    lq <- log(0.229)
    label("Intercompartmental clearance Q at 70 kg (L/day)") # Table 6, theta3 'Q' = 0.229 +/- 0.00725
    lvp <- log(2.52)
    label("Peripheral volume V2 at 70 kg (L)") # Table 6, theta4 'V2' = 2.52 +/- 0.0524

    cov_wt_cl <- 0.512
    label("Power exponent of (WT/70) on CL (unitless)") # Table 6, theta10 'Weight' (CL) = 0.512 +/- 0.067
    cov_wt_vc <- 0.513
    label("Power exponent of (WT/70) on V (unitless)") # Table 6, theta9 'Weight' (V) = 0.513 +/- 0.0656
    cov_wt_q <- 0.555
    label("Power exponent of (WT/70) on Q (unitless)") # Table 6, theta25 'Weight' (Q) = 0.555 +/- 0.143
    cov_wt_vp <- 0.528
    label("Power exponent of (WT/70) on V2 (unitless)") # Table 6, theta26 'Weight' (V2) = 0.528 +/- 0.0879
    cov_age_cl <- -0.188
    label("Power exponent of (AGE/35) on CL (unitless)") # Table 6, theta11 'Age' = -0.188 +/- 0.0505
    cov_sexf_cl <- 0.114
    label("Fractional change in CL for males relative to females (unitless)") # Table 6, theta12 'Sex' = 0.114 +/- 0.0379; applied as (1 + theta12 * (1 - SEXF))
    cov_race_asian_cl <- 0.0699
    label("Fractional change in CL for Asian race (unitless)") # Table 6, theta14 'Race -Asian' = 0.0699 +/- 0.0694
    cov_race_other_cl <- 0.0193
    label("Fractional change in CL for other race, Black included (unitless)") # Table 6, theta15 'Race-other' = 0.0193 +/- 0.0373
    cov_crp_cl <- 0.0105
    label("Power exponent of CRP (mg/dL, uncentred) on CL (unitless)") # Table 6, theta16 'C-reactive protein' = 0.0105 +/- 0.0188
    cov_ada_pos_cl <- 0.333
    label("Fractional change in CL with antibodies to golimumab (unitless)") # Table 6, theta17 'Immune response' = 0.333 +/- 0.158
    cov_conmed_mtx_cl <- -0.0869
    label("Fractional change in CL with methotrexate co-administration (unitless)") # Table 6, theta18 'Methotrexate coadministration' = -0.0869 +/- 0.0323
    cov_alb_cl <- -0.769
    label("Power exponent of (ALB/4.2 g/dL) on CL (unitless)") # Table 6, theta19 'Albumin' = -0.769 +/- 0.145
    cov_swol_66joint_cl <- 0.0126
    label("Power exponent of ((SJC + 1)/14) on CL (unitless)") # Table 6, theta20 'Swollen joint counts' = 0.0126 +/- 0.0297
    cov_dis_diab_cl <- 0.106
    label("Fractional change in CL with diabetes (unitless)") # Table 6, theta22 'Status of diabetes' = 0.106 +/- 0.0643
    cov_smoke_cl <- 0.0319
    label("Fractional change in CL in smokers (unitless)") # Table 6, theta23 'Smoking status' = 0.0319 +/- 0.0323
    cov_wbc_cl <- 0.037
    label("Power exponent of (WBC/7.5) on CL (unitless)") # Table 6, theta24 'White blood cell counts' = 0.037 +/- 0.0399

    # Table 6 'Omega (Cov)' prints the square roots of the OMEGA elements:
    # the diagonal equals the prose IIV (CL 40.4%, V 36.2%, V2 32.4%, review
    # p. 199) and 0.258 cannot be a covariance (0.258 > 0.362 * 0.404), so
    # each printed value is squared (V-CL correlation 0.455).
    etalvc + etalcl ~ c(0.131044, 0.066564, 0.163216) # Table 6 'Omega (Cov)': V 0.362, V-CL 0.258, CL 0.404; squared
    etalvp ~ 0.104976 # Table 6 'Omega (Cov)': V2 0.324; squared

    # The PK residual error (Table 6, proportional 0.312) is omitted: the ER
    # model takes the individual concentration prediction, not an observation.

    # Exposure-response layer (review p. 205, Table 10). The review does not
    # say which intercept belongs to which response; Table 11's simulated
    # response rates are reproduced only with alpha3 = 2.25 on ACR20 and
    # alpha1 = -1.87 on ACR70 (see the vignette's Assumptions and deviations).
    logit_placebo_acr20 <- 2.25
    label("Logit of ACR20 response once the placebo effect is complete, no drug (unitless)") # Table 10, alpha3 = 2.25 (RSE 2.6%)
    logit_placebo_acr50 <- fixed(0)
    label("Logit of ACR50 response once the placebo effect is complete, no drug, reference (unitless)") # review p. 205: 'a2 was set to be 0 for modeling convenience'
    logit_placebo_acr70 <- -1.87
    label("Logit of ACR70 response once the placebo effect is complete, no drug (unitless)") # Table 10, alpha1 = -1.87 (RSE 3.6%)
    lkonset <- log(2.16e-4)
    label("Rate of placebo (methotrexate) effect onset Rp (1/day)") # Table 10, Rp = 2.16 x 10^-4 1/day (RSE 16.7%)
    lec50 <- log(0.132)
    label("Golimumab concentration giving half-maximal inhibition of R input (ug/mL)") # Table 10, EC50 = 0.132 ug/mL (RSE 23.8%)
    lkout <- log(0.155)
    label("Disease amelioration rate constant kout = kin (1/day)") # Table 10, Kout = 0.155 (RSE 25.4%); printed unit 'L/day' read as 1/day
    emax <- 2.38
    label("Maximum drug effect DE on the response logit (unitless)") # Table 10, DE = 2.38 (RSE 7.8%)

    etalogit_placebo ~ 5.13 # Table 10, 'Var (eta)' = 5.13 (RSE 6.5%)

    # The source likelihood is the multinomial ordered-categorical one and
    # estimates no residual error; these keep the nlmixr2 observation
    # machinery working and are not published quantities.
    addSd_prob_acr20 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_acr20; not from source (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_acr50 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_acr50; not from source (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_acr70 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_acr70; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (AGE / 35)^cov_age_cl *
      (1 + cov_sexf_cl * (1 - SEXF)) * (1 + cov_race_asian_cl * RACE_ASIAN) *
      (1 + cov_race_other_cl * RACE_OTHER) * (CRP / 10)^cov_crp_cl *
      (1 + cov_ada_pos_cl * ADA_POS) * (1 + cov_conmed_mtx_cl * CONMED_MTX) *
      (ALB / 42)^cov_alb_cl * ((SWOL_66JOINT + 1) / 14)^cov_swol_66joint_cl *
      (1 + cov_dis_diab_cl * DIS_DIAB) * (1 + cov_smoke_cl * SMOKE) *
      (WBC / 7.5)^cov_wbc_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc

    kout <- exp(lkout)
    ec50 <- exp(lec50)
    response_norm(0) <- 1
    d / dt(response_norm) <- kout * (1 - Cc / (ec50 + Cc)) - kout * response_norm

    # Placebo (MTX) term; -Inf at time 0, so every response probability is 0
    # at the start of treatment.
    fpbo <- log(1 - exp(-exp(lkonset) * time))
    fdrug <- emax * (1 - response_norm)
    common <- fpbo + fdrug + etalogit_placebo

    prob_acr20 <- expit(logit_placebo_acr20 + common)
    prob_acr50 <- expit(logit_placebo_acr50 + common)
    prob_acr70 <- expit(logit_placebo_acr70 + common)

    prob_acr20 ~ add(addSd_prob_acr20)
    prob_acr50 ~ add(addSd_prob_acr50)
    prob_acr70 ~ add(addSd_prob_acr70)
  })
}
