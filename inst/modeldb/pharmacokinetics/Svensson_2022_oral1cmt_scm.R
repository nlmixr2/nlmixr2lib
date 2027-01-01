Svensson_2022_oral1cmt_scm <- function() {
  description <- paste(
    "Methodology reference. Ground-truth (data-generating) one-compartment",
    "population PK model with sequential zero-order and first-order",
    "absorption and parallel hepatic plus renal elimination for a HYPOTHETICAL",
    "orally administered CYP2D6-substrate drug, from Svensson and Jonsson",
    "2022, the simulation study introducing SCM+ (adaptive scope reduction)",
    "and stage-wise covariate filtering. There is no real molecule and no",
    "real patients: the authors DEFINED these parameters in Appendix S1",
    "(Model code 1 - Simulation model) and simulated 100 pooled Phase I +",
    "Phase III analysis datasets (560 virtual subjects per dataset) to",
    "compare SCM, SCM+, and SCM+ with stage-wise filtering. Every value here",
    "is therefore an author-chosen simulation constant, not an estimate, and",
    "all are encoded with fixed(). Total clearance splits into hepatic",
    "(1 - fe) and renal (fe) components, where fe = expit(logit(0.4) + eta)",
    "carries logit-normal IIV. Hepatic clearance scales allometrically with",
    "WT^0.75 and varies with NCI hepatic impairment and CYP2D6 metabolizer",
    "phenotype; renal clearance scales with (CRCL/120)^0.11; central volume",
    "scales linearly with WT/70; relative bioavailability F1 varies with fed",
    "state, formulation, CYP2D6 phenotype, and NCI hepatic impairment; and",
    "fed state also modifies ka and the zero-order absorption duration D1.",
    "F1, CL, V, ka, and D1 carry a correlated 5x5 log-normal IIV block, and",
    "the exponential residual error carries log-normal IIV on its SD.",
    sep = " "
  )
  reference <- paste(
    "Svensson RJ, Jonsson EN. Efficient and relevant stepwise covariate model",
    "building for pharmacometrics. CPT Pharmacometrics Syst Pharmacol.",
    "2022;11(9):1210-1222. doi:10.1002/psp4.12838. PMID 35851587. PMCID",
    "PMC9469697.",
    "Structure and all parameter values transcribed verbatim from Supporting",
    "Information Appendix S1 (Model code 1 - Simulation model, NONMEM ADVAN2",
    "TRANS2 $SIMULATION control stream) and cross-checked against Methods",
    "('Simulation model for PK data') and Figure S1 (covariate-effect",
    "ratios). No erratum or corrigendum found as of 2026-12-27.",
    sep = " "
  )
  vignette <- "Svensson_2022_oral1cmt_scm"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "hypothetical drug",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight; mean 90.9 kg across the 100 simulated datasets",
        "(Table 3), median 88.9 kg, 5th-95th percentile 60.9-127.7 kg (Figure",
        "S1). Scales hepatic clearance as (WT/70)^0.75 and central volume as",
        "(WT/70)^1 in Appendix S1 Model code 1.",
        sep = " "
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, capped at 150 mL/min)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline Cockcroft-Gault CRCL capped at 150 mL/min (Methods); mean",
        "119 mL/min (Table 3), median 119.9 mL/min, 5th-95th percentile",
        "74.2-150 mL/min (Figure S1). Scales renal clearance as (CRCL/120)^0.11",
        "in Appendix S1 Model code 1.",
        sep = " "
      ),
      source_name = "CRCL"
    ),
    FED = list(
      description = "Fed-vs-fasted state indicator (1 = fed, 0 = fasted)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (fasted)",
      notes = paste(
        "Coded as FOOD = 1 (fed) vs FOOD = 0 (fasted) in Appendix S1 Model",
        "code 1: multiplies F1 by 1.3, ka by 0.7, and D1 by 1.3 when FED = 1.",
        "Orientation verified against Figure S1, which takes Fed (91.8%) as",
        "reference and plots Fasted (8.21%) at Frel = 1/1.3 = 0.77, ka =",
        "1/0.7 = 1.43, and Dur0-order = 1/1.3 = 0.77.",
        sep = " "
      ),
      source_name = "FOOD"
    ),
    FORM_ORAL1CMT_FORM2 = list(
      description = "Oral Formulation 2 indicator (1 = Formulation 2, 0 = Formulation 1)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (Formulation 1)",
      notes = paste(
        "Coded as IF(FORM.EQ.3) TVF1 = TVF1*0.85 in Appendix S1 Model code 1.",
        "Orientation verified against Table 3 (Formulation 1: 35%, Formulation",
        "2: 65%) and Figure S1, which takes Formulation 2 (65.2%) as reference",
        "and plots Formulation 1 (34.8%) at Frel = 1/0.85 = 1.18.",
        sep = " "
      ),
      source_name = "FORM"
    ),
    CYP2D6_UM = list(
      description = "CYP2D6 ultrarapid metabolizer indicator (1 = UM, 0 = not UM)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (extensive/normal metabolizer when UM = IM = PM = 0)",
      notes = paste(
        "Coded as GENO = 1 in Appendix S1 Model code 1 (4% of simulated",
        "subjects, Table 3; 3.96% in Figure S1). Multiplies F1 by 0.95 and",
        "hepatic clearance CLH by 1.1 relative to EM/NM (GENO = 2). Mutually",
        "exclusive with CYP2D6_IM and CYP2D6_PM.",
        sep = " "
      ),
      source_name = "GENO"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate metabolizer indicator (1 = IM, 0 = not IM)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (extensive/normal metabolizer when UM = IM = PM = 0)",
      notes = paste(
        "Coded as GENO = 3 in Appendix S1 Model code 1 (7.3% of simulated",
        "subjects, Table 3; 7.34% in Figure S1). Multiplies F1 by 1.1 and",
        "hepatic clearance CLH by 0.9 relative to EM/NM (GENO = 2). Mutually",
        "exclusive with CYP2D6_UM and CYP2D6_PM.",
        sep = " "
      ),
      source_name = "GENO"
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor metabolizer indicator (1 = PM, 0 = not PM)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (extensive/normal metabolizer when UM = IM = PM = 0)",
      notes = paste(
        "Coded as GENO = 4 in Appendix S1 Model code 1 (5.7% of simulated",
        "subjects, Table 3; 5.72% in Figure S1). Multiplies F1 by 1.2 and",
        "hepatic clearance CLH by 0.7 relative to EM/NM (GENO = 2). Mutually",
        "exclusive with CYP2D6_UM and CYP2D6_IM.",
        sep = " "
      ),
      source_name = "GENO"
    ),
    HEPIMP_MILD = list(
      description = "NCI-ODWG mild hepatic impairment indicator (1 = mild, 0 = not mild)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (normal hepatic function when MILD = MOD = SEV = 0)",
      notes = paste(
        "Coded as NCI = 1 in Appendix S1 Model code 1 (14% of simulated",
        "subjects, Table 3; 13.8% in Figure S1). Multiplies F1 by 1.2 and",
        "hepatic clearance CLH by 0.7 relative to normal liver function",
        "(NCI = 0). Mutually exclusive with HEPIMP_MOD and HEPIMP_SEV.",
        sep = " "
      ),
      source_name = "NCI"
    ),
    HEPIMP_MOD = list(
      description = "NCI-ODWG moderate hepatic impairment indicator (1 = moderate, 0 = not moderate)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (normal hepatic function when MILD = MOD = SEV = 0)",
      notes = paste(
        "Coded as NCI = 2 in Appendix S1 Model code 1 (1.1% of simulated",
        "subjects, Table 3; 1.13% in Figure S1). Multiplies F1 by 1.3 and",
        "hepatic clearance CLH by 0.5 relative to normal liver function",
        "(NCI = 0). Mutually exclusive with HEPIMP_MILD and HEPIMP_SEV.",
        sep = " "
      ),
      source_name = "NCI"
    ),
    HEPIMP_SEV = list(
      description = "NCI-ODWG severe hepatic impairment indicator (1 = severe, 0 = not severe)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (normal hepatic function when MILD = MOD = SEV = 0)",
      notes = paste(
        "Coded as NCI = 3 in Appendix S1 Model code 1 (0% prevalence in the",
        "simulated datasets of Table 3 and Figure S1, but explicitly encoded in",
        "Model code 1). Multiplies F1 by 1.4 and hepatic clearance CLH by 0.3",
        "relative to normal liver function (NCI = 0). Mutually exclusive with",
        "HEPIMP_MILD and HEPIMP_MOD.",
        sep = " "
      ),
      source_name = "NCI"
    )
  )

  # Seven baseline covariates simulated and screened as exploratory candidates
  # in Table 1 and Table 3, with zero true effect in the simulation model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Mean 49.1 years (fixed seed across all 100 simulated datasets, Table 3); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "AGE"
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Mean 30.5 U/L across simulated datasets (Table 3); strongly correlated with AST and NCI; screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "ALT"
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Mean 26.8 U/L across simulated datasets (Table 3); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "AST"
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Mean 9.05 across simulated datasets (Table 3, units not printed; consistent with umol/L); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "BILI"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      notes = "44% female / 56% male (fixed seed across all 100 simulated datasets, Table 3); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "SEX"
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "categorical",
      notes = "80% White, 15% Black or African American, 3.4% Asian, 1.2% Native Hawaiian/Pacific Islander, 0.88% American Indian/Alaska Native (Table 3); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "RACE"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator",
      units = "(binary)",
      type = "categorical",
      notes = "43% Hispanic or Latino / 57% not Hispanic nor Latino (Table 3); screened in SCM/SCM+ with no true effect in Model code 1.",
      source_name = "ETHNIC"
    )
  )

  population <- list(
    species = "None (methodology paper; hypothetical orally administered CYP2D6-substrate drug simulated in 560 virtual subjects per replicate, not a fit of any real molecule).",
    n_subjects = 560L,
    n_studies = 3L,
    age_mean = "49.1 years (fixed seed across all 100 simulated datasets, Table 3)",
    weight_mean = "90.9 kg (range of dataset means 88.6-94.3 kg, Table 3; overall median 88.9 kg, 5th-95th percentile 60.9-127.7 kg, Figure S1)",
    sex_female_pct = 44,
    race_ethnicity = c(
      White = 80,
      Black = 15,
      Asian = 3.4,
      Native_Hawaiian_Pacific_Islander = 1.2,
      American_Indian_Alaska_Native = 0.88
    ),
    ethnicity_hispanic_pct = 43,
    cyp2d6_phenotype_pct = c(EM = 83, IM = 7.3, PM = 5.7, UM = 4.0),
    nci_hepatic_pct = c(Normal = 85, Mild = 14, Moderate = 1.1, Severe = 0),
    renal_function = "CRCL mean 119 mL/min (Table 3), median 119.9 mL/min, 5th-95th percentile 74.2-150 mL/min (Figure S1; Cockcroft-Gault capped at 150 mL/min)",
    disease_state = "N/A (Monte Carlo simulation mimicking two Phase I healthy-volunteer studies [n = 30 food-effect crossover; n = 30 CYP2D6 PM/NM multiple-dose] pooled with one Phase III patient study [n = 500, sparse sampling]).",
    dose_range = "Low, middle, and high oral doses (exact mg values not printed in the article; Methods 'The studies'): single high dose crossover (Phase I study 1, 0-48 h, 11 samples/subject), daily dosing for 14 days (Phase I study 2, 0-24 h after first and last dose, 19 samples/subject), and daily dosing for 4 weeks (Phase III study, 1 predose + 1 postdose 2-4 h sample at week 4).",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ rather than specificDrugs/",
      "because the modeled compound is a hypothetical drug used to benchmark",
      "covariate-selection algorithms (following Beal_2001_iv1cmt_bql,",
      "Wang_2019_oral1cmt_covariate, Nguyen_2017_iv2cmt, and",
      "Schoning_2026_oral1cmt_groundtruth). Only Appendix S1 Model code 1",
      "(the ground-truth data-generating $SIMULATION model) is packaged.",
      "Appendix S1 Model code 2 is the covariate-free base $ESTIMATION",
      "control stream for simulated replicate 1 (DAT-1-SCM-PMX-2.csv), whose",
      "$THETA/$OMEGA/$SIGMA values are replicate-1 base-model run-1 values",
      "not tabulated as final estimates in the paper; the 300 final SCM/SCM+",
      "models have no published parameter estimates and are not encodable.",
      sep = " "
    ),
    notes = paste(
      "Covariate vectors were simulated by conditional distribution modeling",
      "templated on three real studies from Smania and Jonsson (2021) (Table",
      "3, Figure S2). Because the simulation uses sequential zero-order (D1)",
      "into depot followed by first-order absorption (ka) matching NONMEM",
      "ADVAN2 TRANS2 with D1, dose records must carry rate = -2 so rxode2",
      "honours dur(depot) <- d1. Units (mg dose, L volume, h time, ng/mL",
      "concentration) follow standard NONMEM PK conventions and the control",
      "stream's scaling AA2 = A(2)*1000/V (mg/L * 1000 = ug/L = ng/mL);",
      "explicit dose and concentration units are not printed in the paper.",
      sep = " "
    )
  )

  ini({
    # All values below are author-defined ground-truth simulation constants
    # from Appendix S1, Model code 1 - Simulation model ($THETA, $PK, $OMEGA,
    # $SIGMA), so every entry is wrapped in fixed().

    # Structural PK parameters (reference: 70 kg, CRCL 120 mL/min, fasted,
    # Formulation 1, CYP2D6 EM/NM, normal NCI hepatic function)
    lfdepot <- fixed(log(1));   label("Relative bioavailability anchor (fraction)")  # Appendix S1 Model code 1 $THETA 1 FIX ; 1 F1
    lcl     <- fixed(log(18));  label("Typical total clearance at 70 kg and CRCL 120 mL/min (L/h)")  # Appendix S1 Model code 1 $THETA (0,18) ; 2 Total CL
    lvc     <- fixed(log(200)); label("Typical central volume of distribution at 70 kg (L)")  # Appendix S1 Model code 1 $THETA (0,200) ; 3 V1
    lka     <- fixed(log(0.6)); label("First-order absorption rate constant, fasted (1/h)")  # Appendix S1 Model code 1 $THETA (0,0.6) ; 4 KA
    ld1     <- fixed(log(2));   label("Zero-order absorption duration into depot, fasted (h)")  # Appendix S1 Model code 1 $THETA (0,2) ; 5 D1
    logitfe <- fixed(log(0.4 / (1 - 0.4))); label("Logit of typical renal fraction of total clearance fe = 0.4 (fraction)")  # Appendix S1 Model code 1 PHI = LOG(0.4/(1-0.4))+ETA(7); Methods fe = 0.4

    # Continuous covariate exponents
    cov_wt_cl         <- fixed(0.75); label("Allometric exponent of body weight on hepatic clearance (unitless)")  # Appendix S1 Model code 1 CLH = TVCL*(1-FR)*(WT/70)**0.75; Methods 0.75
    cov_wt_vc         <- fixed(1);    label("Allometric exponent of body weight on central volume (unitless)")  # Appendix S1 Model code 1 TVV = THETA(3)*(WT/70)**1; Methods 1
    cov_crcl_cl_renal <- fixed(0.11); label("Power exponent of CRCL on renal clearance (unitless)")  # Appendix S1 Model code 1 CLR = TVCL*FR*(CRCL/120)**0.11

    # Categorical covariate multipliers on F1 (depot bioavailability)
    cov_fed_fdepot                 <- fixed(1.3);  label("Multiplicative effect of fed state on F1 (unitless)")  # Appendix S1 Model code 1 IF(FOOD.EQ.1) TVF1 = TVF1*1.3
    cov_form_oral1cmt_form2_fdepot <- fixed(0.85); label("Multiplicative effect of Formulation 2 on F1 (unitless)")  # Appendix S1 Model code 1 IF(FORM.EQ.3) TVF1 = TVF1*0.85
    cov_cyp2d6_um_fdepot           <- fixed(0.95); label("Multiplicative effect of CYP2D6 UM on F1 (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.1) TVF1 = TVF1*0.95
    cov_cyp2d6_im_fdepot           <- fixed(1.1);  label("Multiplicative effect of CYP2D6 IM on F1 (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.3) TVF1 = TVF1*1.1
    cov_cyp2d6_pm_fdepot           <- fixed(1.2);  label("Multiplicative effect of CYP2D6 PM on F1 (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.4) TVF1 = TVF1*1.2
    cov_hepimp_mild_fdepot         <- fixed(1.2);  label("Multiplicative effect of NCI mild hepatic impairment on F1 (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.1) TVF1 = TVF1*1.2
    cov_hepimp_mod_fdepot          <- fixed(1.3);  label("Multiplicative effect of NCI moderate hepatic impairment on F1 (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.2) TVF1 = TVF1*1.3
    cov_hepimp_sev_fdepot          <- fixed(1.4);  label("Multiplicative effect of NCI severe hepatic impairment on F1 (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.3) TVF1 = TVF1*1.4

    # Categorical covariate multipliers on hepatic clearance CLH
    cov_cyp2d6_um_cl   <- fixed(1.1); label("Multiplicative effect of CYP2D6 UM on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.1) CLH = CLH*1.1
    cov_cyp2d6_im_cl   <- fixed(0.9); label("Multiplicative effect of CYP2D6 IM on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.3) CLH = CLH*0.9
    cov_cyp2d6_pm_cl   <- fixed(0.7); label("Multiplicative effect of CYP2D6 PM on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(GENO.EQ.4) CLH = CLH*0.7
    cov_hepimp_mild_cl <- fixed(0.7); label("Multiplicative effect of NCI mild hepatic impairment on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.1) CLH = 0.7*CLH
    cov_hepimp_mod_cl  <- fixed(0.5); label("Multiplicative effect of NCI moderate hepatic impairment on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.2) CLH = 0.5*CLH
    cov_hepimp_sev_cl  <- fixed(0.3); label("Multiplicative effect of NCI severe hepatic impairment on hepatic clearance (unitless)")  # Appendix S1 Model code 1 IF(NCI.EQ.3) CLH = 0.3*CLH

    # Categorical covariate multipliers on absorption (ka and D1)
    cov_fed_ka <- fixed(0.7); label("Multiplicative effect of fed state on ka (unitless)")  # Appendix S1 Model code 1 IF(FOOD.EQ.1) TVKA = TVKA*0.7
    cov_fed_d1 <- fixed(1.3); label("Multiplicative effect of fed state on zero-order duration D1 (unitless)")  # Appendix S1 Model code 1 IF(FOOD.EQ.1) TVD1 = TVD1*1.3

    # Inter-individual variability: Appendix S1 Model code 1 $OMEGA BLOCK(5)
    # for ETA(1..5) on (F1, CL, V, KA, D1), lower-triangular row-major order.
    # Strictly positive definite (smallest eigenvalue 0.0616).
    etalfdepot + etalcl + etalvc + etalka + etald1 ~ fixed(c(
      0.3,
      0.049, 0.09,
      0.049, 0.027, 0.09,
      0.164, 0.049, 0.090, 1,
      0.090, 0.036, 0.049, 0.164, 0.3
    ))

    # Independent IIV on residual error SD and on logit(fe)
    etaexpSd   ~ fixed(0.1)   # Appendix S1 Model code 1 $OMEGA 0.1 ; ETA on EPS (Y = IPRED*EXP(EPS(1)*EXP(ETA(6))))
    etalogitfe ~ fixed(0.25)  # Appendix S1 Model code 1 $OMEGA 0.25 FIX ; FR (PHI = LOG(0.4/(1-0.4))+ETA(7))

    # Residual error: Appendix S1 Model code 1 $SIGMA 0.04 (variance -> SD = sqrt(0.04) = 0.2)
    expSd <- fixed(0.2); label("Exponential residual error SD on log concentration scale (fraction)")  # sqrt(0.04) from Appendix S1 Model code 1 $SIGMA 0.04 ; prop Residual error
  })

  model({
    # 1. Renal vs hepatic clearance split (logit-normal IIV on fe)
    logit_fe <- logitfe + etalogitfe
    fe <- expit(logit_fe)

    # 2. Individual PK parameters (Appendix S1 Model code 1 $PK)
    cl_nonren <- exp(lcl) * (1 - fe) * (WT / 70)^cov_wt_cl *
      cov_hepimp_mild_cl^HEPIMP_MILD *
      cov_hepimp_mod_cl^HEPIMP_MOD *
      cov_hepimp_sev_cl^HEPIMP_SEV *
      cov_cyp2d6_um_cl^CYP2D6_UM *
      cov_cyp2d6_im_cl^CYP2D6_IM *
      cov_cyp2d6_pm_cl^CYP2D6_PM
    cl_renal <- exp(lcl) * fe * (CRCL / 120)^cov_crcl_cl_renal
    cl <- (cl_nonren + cl_renal) * exp(etalcl)

    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka) * cov_fed_ka^FED
    d1 <- exp(ld1 + etald1) * cov_fed_d1^FED
    fdepot <- exp(lfdepot + etalfdepot) *
      cov_fed_fdepot^FED *
      cov_form_oral1cmt_form2_fdepot^FORM_ORAL1CMT_FORM2 *
      cov_cyp2d6_um_fdepot^CYP2D6_UM *
      cov_cyp2d6_im_fdepot^CYP2D6_IM *
      cov_cyp2d6_pm_fdepot^CYP2D6_PM *
      cov_hepimp_mild_fdepot^HEPIMP_MILD *
      cov_hepimp_mod_fdepot^HEPIMP_MOD *
      cov_hepimp_sev_fdepot^HEPIMP_SEV

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (NONMEM ADVAN2 TRANS2: depot -> central)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Bioavailability and sequential zero-order input duration into depot.
    # Dose records MUST carry rate = -2 so rxode2 uses dur(depot) <- d1;
    # a plain bolus (rate = 0) would bypass the zero-order phase.
    f(depot) <- fdepot
    dur(depot) <- d1

    # 6. Observation and exponential residual error with IIV on residual SD
    # Appendix S1 Model code 1 $ERROR:
    #   AA2 = A(2)*1000/V; IPRED = AA2; Y = IPRED*EXP(EPS(1)*EXP(ETA(6)))
    Cc <- central / vc * 1000
    expSd_i <- expSd * exp(etaexpSd)
    Cc ~ lnorm(expSd_i)
  })
}
