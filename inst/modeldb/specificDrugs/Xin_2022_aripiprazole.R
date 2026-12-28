Xin_2022_aripiprazole <- function() {
  description <- paste(
    "Joint one-compartment tandem population PK model for oral aripiprazole",
    "and its active metabolite dehydroaripiprazole in Chinese pediatric",
    "patients with tic disorders (Xin 2022). First-order absorption (ka fixed",
    "at 1.06 1/h from prior literature), allometric body-weight scaling on",
    "parent and metabolite apparent disposition (reference 70 kg; estimated",
    "exponent 0.64 on parent CL/F, fixed 1.0 on volumes and 0.75 on metabolite",
    "CLm/Fm), exponential CYP2D6 phenotype shifts on parent CL/F (-20.55% in",
    "IMs, +23.37% in UMs relative to NMs), exponential inter-individual",
    "variability on Vd/F, CL/F, and CLm/Fm, and separate proportional residual",
    "errors for serum aripiprazole and dehydroaripiprazole.",
    sep = " "
  )
  reference <- paste(
    "Xin Y, Gao L, Tuo Y, Nie G, Mei Y, Chen C, Wang J, Li S, Sun D, Qian Q,",
    "Fu Y, Wang Y, Liu Z. Understanding inter-individual variability in",
    "pharmacokinetics/pharmacodynamics of aripiprazole in children with tic",
    "disorders: Individualized administration based on physiological",
    "development and CYP2D6 genotypes. Front Pharmacol. 2022 Dec 2;13:1048498.",
    "doi:10.3389/fphar.2022.1048498. PMID: 36532742; PMCID: PMC9755210.",
    sep = " "
  )
  vignette <- "Xin_2022_aripiprazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Used for allometric power scaling on all four disposition parameters",
        "with reference weight 70 kg (Equations 9-12): exponent 1.0 (fixed) on",
        "Vd/F and Vd(m)/Fm, 0.64 (estimated) on CL/F, and 0.75 (fixed) on",
        "CL(m)/Fm. Cohort mean 40.25 +/- 16.76 kg, median 36.00 kg, range",
        "17.90-100.00 kg (Xin 2022 Table 1).",
        sep = " "
      ),
      source_name        = "WT"
    ),
    CYP2D6_IM = list(
      description        = "CYP2D6 intermediate-metabolizer phenotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (CYP2D6 normal metabolizer when both CYP2D6_IM = 0 and CYP2D6_UM = 0)",
      notes              = paste(
        "1 = CYP2D6 intermediate metabolizer (IM; 1 decreased-function allele",
        "+ 1 non-function allele or 2 decreased-function alleles, e.g. *10/*10,",
        "*10/*14, *10/*41; 35/84 = 41.67% of cohort, Xin 2022 Table 2), 0",
        "otherwise. Enters parent CL/F exponentially as exp(-0.23 * CYP2D6_IM),",
        "reducing CL/F by 20.55% relative to normal metabolizers (Equation 10,",
        "Table 3). No CYP2D6 poor metabolizers (PMs) were observed in the",
        "cohort (0/84 = 0.00%), so no PM effect was estimated.",
        sep = " "
      ),
      source_name        = "IM"
    ),
    CYP2D6_UM = list(
      description        = "CYP2D6 ultra-rapid-metabolizer phenotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (CYP2D6 normal metabolizer when both CYP2D6_IM = 0 and CYP2D6_UM = 0)",
      notes              = paste(
        "1 = CYP2D6 ultra-rapid metabolizer (UM; 15/84 = 17.86% of cohort,",
        "Xin 2022 Table 2, comprising *1/*1 [n=1], *1/*2 [n=6], and *39/*39",
        "[n=8] under the Zhang et al., 2021 classification cited in Methods),",
        "0 otherwise. Enters parent CL/F exponentially as exp(0.21 * CYP2D6_UM),",
        "increasing CL/F by 23.37% relative to normal metabolizers (Equation 10,",
        "Table 3). Set CYP2D6_IM = 0 and CYP2D6_UM = 0 for normal metabolizers",
        "(NM; 34/84 = 40.48%, theta_NM = 0.00 fixed).",
        sep = " "
      ),
      source_name        = "UM"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units       = "years",
      type        = "continuous",
      notes       = paste(
        "Evaluated in developmental models (maturation and age-dependent",
        "models, Supplementary Table S1) and not retained in favor of the",
        "simpler body-weight exponent model. Cohort mean 9.62 +/- 2.73 years,",
        "median 9.17 (range 4.83-17.33) years (Table 1).",
        sep = " "
      )
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "binary",
      notes       = paste(
        "Screened in stepwise covariate modeling and not retained. Cohort:",
        "20 female / 64 male (23.81% female; Table 1).",
        sep = " "
      )
    ),
    HT = list(
      description = "Height",
      units       = "cm",
      type        = "continuous",
      notes       = paste(
        "Screened in stepwise covariate modeling and not retained. Cohort mean",
        "141.92 +/- 15.85 cm, median 142.00 (range 108.00-176.00) cm (Table 1).",
        sep = " "
      )
    ),
    BSA = list(
      description = "Body surface area (Mosteller formula)",
      units       = "m^2",
      type        = "continuous",
      notes       = paste(
        "Screened in stepwise covariate modeling and not retained. Cohort mean",
        "1.24 +/- 0.32 m^2, median 1.21 (range 0.73-2.21) m^2 (Table 1).",
        sep = " "
      )
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = paste(
        "Tested on the simple exponent model (Supplementary Table S1; OFV",
        "2594.6 vs 2598.5, dOFV = -3.9) and did not survive backward",
        "elimination (dOFV >= 6.64 required). Cohort median 13.00 (range",
        "5.00-50.00) U/L (Table 1).",
        sep = " "
      )
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 21.00 (range 12.00-33.00)",
        "U/L (Table 1).",
        sep = " "
      )
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units       = "umol/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 3.60 (range 1.90-8.40)",
        "umol/L (Table 1; printed unit 'mol/L' in Table 1 is a typographical",
        "omission of the micro prefix).",
        sep = " "
      )
    ),
    TBILI = list(
      description = "Total bilirubin",
      units       = "umol/L",
      type        = "continuous",
      notes       = paste(
        "Tested on the simple exponent model (Supplementary Table S1; OFV",
        "2598.1 vs 2598.5, dOFV = -0.4) and not retained. Cohort median 8.65",
        "(range 3.00-23.70) umol/L (Table 1).",
        sep = " "
      )
    ),
    GGT = list(
      description = "Gamma-glutamyltranspeptidase",
      units       = "U/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 12.00 (range 7.00-40.00)",
        "U/L (Table 1).",
        sep = " "
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units       = "g/L",
      type        = "continuous",
      notes       = paste(
        "Tested on the simple exponent model (Supplementary Table S1; OFV",
        "2599.6 vs 2598.5) and not retained. Cohort median 48.25 (range",
        "43.10-55.30) g/L (Table 1).",
        sep = " "
      )
    ),
    CREAT = list(
      description = "Serum creatinine",
      units       = "umol/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 42.05 (range 28.00-91.70)",
        "umol/L (Table 1).",
        sep = " "
      )
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units       = "mmol/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 4.59 (range 2.20-7.60)",
        "mmol/L (Table 1).",
        sep = " "
      )
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units       = "mg/L",
      type        = "continuous",
      notes       = paste(
        "Screened and not retained. Cohort median 0.86 (range 0.62-1.25)",
        "mg/L (Table 1).",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    depot = list(
      analyte  = "aripiprazole",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "aripiprazole",
      units    = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    central_dhari = list(
      analyte  = "dehydroaripiprazole",
      units    = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species             = "human",
    n_subjects          = 84L,
    n_studies           = 1L,
    n_observations      = 143L,
    age_range           = "4.83-17.33 years",
    age_median          = "9.17 years",
    weight_range        = "17.90-100.00 kg",
    weight_median       = "36.00 kg",
    sex_female_pct      = 23.81,
    race_ethnicity      = c(Asian = 100),
    disease_state       = "Pediatric tic disorders (DSM-5; including Tourette syndrome and chronic motor or vocal tic disorders)",
    dose_range          = "1.25-5 mg once daily in week 1, titrated to target 2.5-20 mg/day (dose adjustment interval >= 1 week)",
    regions             = "China (Department of Pediatric Neurology, Wuhan Children's Hospital, Huazhong University of Science and Technology)",
    cyp2d6_distribution = "UM 15/84 (17.86%), NM 34/84 (40.48%), IM 35/84 (41.67%), PM 0/84 (0.00%) (Table 2)",
    notes               = paste(
      "Prospective single-centre pediatric study (January 2021 to July 2022;",
      "64 males, 20 females; Table 1). 143 serum concentration samples (1-5 per",
      "patient), mostly obtained after >= 14 days of continuous oral dosing,",
      "quantified by HPLC-UV (linear ranges 10-1490 ng/mL for ARI, 15-1070",
      "ng/mL for DARI; observed ARI median 123.96 [11.31-346.55] ng/mL, DARI",
      "median 44.10 [15.19-162.40] ng/mL). Additional screened covariates not",
      "retained included globulin (GLB), modified-Schwartz eGFR (median 121.56",
      "mL/min/1.73m^2), ABCB1 C3435T and G2677T/A genotypes, and concomitant",
      "medications (clonidine n=41, tiapride n=26, Chinese traditional medicine",
      "n=10, inosine n=4, topiramate n=3, methylphenidate n=1, trihexyphenidate",
      "n=1; Table 1 and Table S1). A 56-patient PD subcohort (Table S3) was",
      "analysed by non-parametric ROC for 12-week YGTSS >= 50% reduction (ARI",
      "trough cut-off 101.636 ng/mL, AUC 0.680; no parametric PD model fit).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Xin 2022 Table 3 and Equations 8-12; Phoenix
    # NLME 8.2 FOCE ELS). Reference individual: 70 kg CYP2D6 normal metabolizer.
    lka <- fixed(log(1.06))
    label("First-order absorption rate constant ka; literature value from Jovanovic 2020 and Kim 2008 (1/h)")  # Xin 2022 Table 3 'theta_ka = 1.06 (fixed)', Eq. 8
    lvc <- log(219.91)
    label("Apparent central volume of distribution Vd/F of aripiprazole at 70 kg (L)")  # Xin 2022 Table 3 'theta_Vd/F = 219.91 (RSE 23.36%; bootstrap median 226.07, 95% CI 158.86-370.98)', Eq. 9
    lcl <- log(3.06)
    label("Apparent oral clearance CL/F of aripiprazole at 70 kg in CYP2D6 NM (L/h)")  # Xin 2022 Table 3 'theta_CL/F = 3.06 (RSE 11.92%; bootstrap median 2.99, 95% CI 2.37-4.05)', Eq. 10
    lvc_dhari <- log(423.78)
    label("Apparent volume of distribution Vd(m)/Fm of dehydroaripiprazole at 70 kg (L)")  # Xin 2022 Table 3 'theta_Vd(m)/Fm = 423.78 (RSE 43.01%; bootstrap median 431.19, 95% CI 44.47-1097.35)', Eq. 11
    lcl_dhari <- log(8.86)
    label("Apparent clearance CL(m)/Fm of dehydroaripiprazole at 70 kg (L/h)")  # Xin 2022 Table 3 'theta_CL(m)/Fm = 8.86 (RSE 5.56%; bootstrap median 8.87, 95% CI 7.90-9.78)', Eq. 12

    # Allometric body-weight exponents (Xin 2022 Table 3 footnote and Eqs. 9-12)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on aripiprazole Vd/F (unitless)")  # Xin 2022 Table 3 'theta_1 = 1.00 (fixed)', Eq. 9
    cov_wt_cl <- 0.64
    label("Allometric exponent of body weight on aripiprazole CL/F (unitless)")  # Xin 2022 Table 3 'theta_2 = 0.64 (RSE 21.86%; bootstrap median 0.62, 95% CI 0.37-0.89)', Eq. 10
    cov_wt_vc_dhari <- fixed(1)
    label("Allometric exponent of body weight on dehydroaripiprazole Vd(m)/Fm (unitless)")  # Xin 2022 Table 3 'theta_3 = 1.00 (fixed)', Eq. 11
    cov_wt_cl_dhari <- fixed(0.75)
    label("Allometric exponent of body weight on dehydroaripiprazole CL(m)/Fm (unitless)")  # Xin 2022 Table 3 'theta_4 = 0.75 (fixed)', Eq. 12

    # CYP2D6 phenotype effects on parent CL/F (NM reference: theta_NM = 0.00 fixed)
    cov_cyp2d6_im_cl <- -0.23
    label("Log-scale shift in aripiprazole CL/F for CYP2D6 IM vs NM (unitless)")  # Xin 2022 Table 3 'theta_IM = -0.23 (RSE 25.32%; bootstrap median -0.23, 95% CI -0.42 to -0.03)', Eq. 10; exp(-0.23) = 0.7945 (-20.55%)
    cov_cyp2d6_um_cl <- 0.21
    label("Log-scale shift in aripiprazole CL/F for CYP2D6 UM vs NM (unitless)")  # Xin 2022 Table 3 'theta_UM = 0.21 (RSE 35.09%; bootstrap median 0.21, 95% CI 0.01-0.53)', Eq. 10; exp(0.21) = 1.2337 (+23.37%)

    # Inter-individual variability (exponential model, Eq. 4). Table 3 prints
    # percent-scaled variances (100 * omega^2): 79.99, 12.07, 15.31. Dividing by
    # 100 yields omega^2 = 0.7999, 0.1207, 0.1531, verified quantitatively
    # against Supplementary Table S4 PTAs and Figure 5 10th-90th prediction
    # intervals (treating the tabulated numbers as CV% fails PTA >= 350 ng/mL
    # by >15-fold). No IIV was estimated on ka or Vd(m)/Fm (Eqs. 8 and 11).
    etalvc       ~ 0.7999  # Xin 2022 Table 3 'omega^2 Vd/F = 79.99' (percent-scaled variance = 0.7999; RSE 39.38%; bootstrap median 73.52, 95% CI 12.81-134.22)
    etalcl       ~ 0.1207  # Xin 2022 Table 3 'omega^2 CL/F = 12.07' (percent-scaled variance = 0.1207; RSE 24.52%; bootstrap median 10.90, 95% CI 4.43-17.35)
    etalcl_dhari ~ 0.1531  # Xin 2022 Table 3 'omega^2 CL(m)/Fm = 15.31' (percent-scaled variance = 0.1531; RSE 30.63%; bootstrap median 14.75, 95% CI 5.44-24.05)

    # Residual unexplained variability (proportional model, Eq. 5: Y = IPRED*(1+eps)).
    # Table 3 reports proportional SD in percent: sigma_ARI = 35.45%, sigma_DARI = 35.37%.
    propSd <- 0.3545
    label("Proportional residual error SD for serum aripiprazole (fraction)")  # Xin 2022 Table 3 'sigma_ARI (%) = 35.45 (RSE 9.34%; bootstrap median 36.10, 95% CI 25.72-43.17)', Eq. 5
    propSd_dhari <- 0.3537
    label("Proportional residual error SD for serum dehydroaripiprazole (fraction)")  # Xin 2022 Table 3 'sigma_DARI (%) = 35.37 (RSE 7.17%; bootstrap median 34.66, 95% CI 29.38-39.44)', Eq. 5
  })

  model({
    # 1. Individual PK parameters (Equations 8-12)
    ka       <- exp(lka)
    vc       <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl       <- exp(lcl + etalcl + cov_cyp2d6_im_cl * CYP2D6_IM + cov_cyp2d6_um_cl * CYP2D6_UM) *
      (WT / 70)^cov_wt_cl
    vc_dhari <- exp(lvc_dhari) * (WT / 70)^cov_wt_vc_dhari
    cl_dhari <- exp(lcl_dhari + etalcl_dhari) * (WT / 70)^cov_wt_cl_dhari

    # 2. Micro-constants
    kel       <- cl / vc
    kel_dhari <- cl_dhari / vc_dhari

    # 3. Tandem one-compartment parent + metabolite ODEs (Equations 1-3).
    # Bioavailability F and conversion fraction Fm are not separately
    # identifiable and are absorbed into apparent CL/F, Vd/F, CL(m)/Fm, and
    # Vd(m)/Fm. Molecular mass ratio DARI/ARI kn = 0.995 (Methods, Eq. 3).
    d/dt(depot)         <- -ka * depot
    d/dt(central)       <-  ka * depot - kel * central
    d/dt(central_dhari) <-  0.995 * kel * central - kel_dhari * central_dhari

    # 4. Observations: dose in mg and volumes in L yield mg/L (= ug/mL);
    # scale by 1000 for serum concentrations in ng/mL.
    Cc       <- 1000 * central       / vc
    Cc_dhari <- 1000 * central_dhari / vc_dhari

    Cc       ~ prop(propSd)
    Cc_dhari ~ prop(propSd_dhari)
  })
}
