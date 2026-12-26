Lv_2017_warfarin_s <- function() {
  description <- paste(
    "S-warfarin population PK-PD model (1-compartment, first-order absorption",
    "linked to a biophase effect-compartment Emax model for INR) in Chinese",
    "adults with coronary heart disease and atrial fibrillation receiving",
    "racemic warfarin with or without Compound Danshen dripping pill",
    "(Lv 2017). Apparent CL/F and V/F are scaled to the administered racemic",
    "warfarin dose; PROC rs5936 and concomitant CDDP modify Ka, CYP2C9*3",
    "modifies CL/F, and AST modifies ke0. Total warfarin PK and R-warfarin PK",
    "models are packaged separately (modellib('Lv_2017_warfarin'),",
    "modellib('Lv_2017_warfarin_r')).",
    sep = " "
  )
  reference <- paste(
    "Lv C, Liu C, Yao Z, Gao X, Sun L, Liu J, Song H, Li Z, Du X, Sun J,",
    "Li Y, Ye K, Wang R, Huang Y. The Clinical Pharmacokinetics and",
    "Pharmacodynamics of Warfarin When Combined with Compound Danshen: A Case",
    "Study for Combined Treatment of Coronary Heart Diseases with Atrial",
    "Fibrillation. Front Pharmacol. 2017;8:826.",
    "doi:10.3389/fphar.2017.00826. PMID: 29209208. PMCID: PMC5702344.",
    "Final S-warfarin PK-PD parameters from Table 5 and Table 6.",
    sep = " "
  )
  vignette <- "Lv_2017_warfarin"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot   = list(analyte = "S-warfarin", units = "mg",   specimen = "administration site", verified = TRUE),
    central = list(analyte = "S-warfarin", units = "mg",   specimen = "plasma",              verified = TRUE),
    effect  = list(analyte = "S-warfarin", units = "mg/L", specimen = "not applicable",      verified = TRUE)
  )

  covariateData <- list(
    SNP_PROC_RS5936_HET = list(
      description        = "PROC rs5936 (G>T) heterozygous T/G genotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (PROC rs5936 G/G homozygote when paired with SNP_PROC_RS5936_HOM = 0)",
      notes              = "Time-fixed germline genotype. Multiplicative factor on S-warfarin Ka (12.2) relative to G/G = 1 (Lv 2017 Table 5). Cohort distribution (Table 1, n = 59): G/G 18.64% (11/59), T/G 59.32% (35/59), T/T 22.03% (13/59).",
      source_name        = "PROC (T/G)"
    ),
    SNP_PROC_RS5936_HOM = list(
      description        = "PROC rs5936 (G>T) homozygous T/T genotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (PROC rs5936 G/G homozygote when paired with SNP_PROC_RS5936_HET = 0)",
      notes              = "Time-fixed germline genotype. Multiplicative factor on S-warfarin Ka (0.272) relative to G/G = 1 (Lv 2017 Table 5). Paired with SNP_PROC_RS5936_HET; see that entry for cohort frequencies.",
      source_name        = "PROC (T/T)"
    ),
    CONMED_CDDP = list(
      description        = "Concomitant Compound Danshen dripping pill (CDDP) coadministration indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (warfarin alone; Period 1 without CDDP)",
      notes              = "Time-varying period indicator (0 = Period 1 without CDDP; 1 = Period 2 with CDDP 10 dripping pills orally TID for >= 4 weeks; Lv 2017 Tables 4 and 5 footnote). Applied as fractional linear factor (1 + e_conmed_cddp_ka * CONMED_CDDP) on S-warfarin Ka.",
      source_name        = "CDDP"
    ),
    CYP2C9_S3_COUNT = list(
      description        = "Count of CYP2C9*3 (rs1057910, 1075 A>C) alleles per subject (0, 1, or 2)",
      units              = "(count)",
      type               = "continuous",
      notes              = paste(
        "Time-fixed germline genotype. Only A/A (51/59, 86.44%) and A/C (8/59, 13.56%) were observed in Lv 2017 (Table 1); no C/C homozygotes were enrolled. Any carrier (CYP2C9_S3_COUNT >= 1) receives the A/C multiplier of 0.69 on CL/F relative to A/A = 1 (Table 5).",
        "Reference as the source reports it: 0 (CYP2C9*3 A/A wild-type homozygote)."
      ),
      source_name        = "CYP2C9*3 (A/A vs A/C)"
    ),
    AST = list(
      description        = "Aspartate aminotransferase",
      units              = "U/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Linear fractional effect on effect-compartment equilibration rate ke0 centered at 22.9 U/L (Table 1 cohort mean; range 8-80 U/L) per Methods Eq. 5: ke0 = TVke0 * (1 + e_ast_ke0 * (AST - 22.9)).",
      source_name        = "AST"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units       = "kg",
      type        = "continuous",
      notes       = "Tested via allometric scaling on CL/F and V/F (Methods Eq. 3; Results 'Covariate Models for PK Models'); OFV drop was < 3.84 (-1449.40 on CL, -1448.94 on V vs base -1448.94) so not retained. Cohort mean (range): 73 (50-99) kg (Table 1)."
    ),
    AGE = list(
      description = "Age at baseline",
      units       = "years",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Cohort mean (range): 63 (49-79) years (Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units       = "kg/m^2",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Cohort mean (range): 25.70 (16.03-34.48) kg/m^2 (Table 1)."
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened in stepwise covariate search and not retained. Cohort: 38 male / 21 female (35.6% female; Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Cohort mean (range): 28.7 (10-137) U/L (Table 1)."
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units       = "mmol/L",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Cohort mean (range): 5.45 (2.30-13.70) mmol/L (Table 1)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units       = "umol/L",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Table 1 prints units as mmol/L (likely typo for umol/L given mean 81.64, range 48-278)."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units       = "mL/min",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search and not retained. Cohort mean (range): 85.39 (19.15-158.7) mL/min (Table 1)."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 59L,
    n_studies      = 1L,
    age_range      = "49-79 years",
    age_mean       = "63 years",
    weight_range   = "50-99 kg",
    weight_mean    = "73 kg",
    bmi_range      = "16.03-34.48 kg/m^2 (mean 25.70 kg/m^2)",
    sex_female_pct = 35.6,
    race_ethnicity = "Chinese (four hospitals in Tianjin, China)",
    disease_state  = "Coronary heart disease (CHD) with atrial fibrillation (AF) on long-term warfarin anticoagulation",
    dose_range     = "0.75-7.50 mg/day racemic warfarin orally (mean 3.41 mg/day; Period 1 fixed dose 3.39 +/- 1.04 mg, Period 2 with CDDP 3.36 +/- 0.92 mg); dose input is racemic warfarin mg",
    regions        = "China (four hospitals in Tianjin, Nov 2013 - Jan 2016)",
    n_pk_records   = 404L,
    n_inr_records  = 600L,
    genotypes      = "VKORC1 rs9923231: T/T 91.53%, C/T 8.47%; CYP2C9*3 rs1057910: A/A 86.44%, A/C 13.56%; CYP4F2 rs2108622: C/C 59.32%, C/T 32.20%, T/T 8.47%; EPHX1 rs2292566: A/A 3.39%, A/G 55.93%, G/G 40.68%; PROC rs5936: G/G 18.64%, T/T 22.03%, T/G 59.32% (Table 1)",
    co_medication  = "Self-controlled two-period design: Period 1 warfarin alone, Period 2 warfarin + Compound Danshen dripping pill (CDDP, 10 pills orally TID for >= 4 weeks). Other concomitant medications held constant.",
    notes          = "Baseline demographics from Lv 2017 Table 1 (64 enrolled, 59 completed; 404 plasma samples and 600 INR observations). Doses are racemic warfarin (mg), so apparent CL/F and V/F absorb the 0.5 enantiomer fraction into F. EPHX1 on V and VKORC1 on CL entered forward inclusion in S-warfarin PK development but were eliminated during backward elimination."
  )

  ini({
    # Structural PK parameters (S-warfarin dosed as racemic warfarin mg; Table 5 & Table 6)
    lka <- log(1.44)  ; label("Absorption rate constant Ka for PROC G/G without CDDP (1/h)")                     # Lv 2017 Table 5 & Table 6 'KA' (estimated, RSE 44.2%)
    lcl <- log(0.356) ; label("Apparent oral clearance CL/F for CYP2C9*3 A/A relative to racemic dose (L/h)")    # Lv 2017 Table 5 & Table 6 'CL/F' (estimated, RSE 4.7%)
    lvc <- log(26.1)  ; label("Apparent volume of distribution V/F relative to racemic dose (L)")                # Lv 2017 Table 5 & Table 6 'V/F' (estimated, RSE 14.3%)

    # PK covariate effects (Table 5 & Table 6)
    e_snp_proc_rs5936_hom_ka <- 0.272  ; label("Ka multiplier for PROC rs5936 T/T vs G/G reference (unitless)")  # Lv 2017 Table 5 & Table 6 'PROC on Ka(T/T)' (estimated, RSE 64%)
    e_snp_proc_rs5936_het_ka <- 12.2   ; label("Ka multiplier for PROC rs5936 T/G vs G/G reference (unitless)")  # Lv 2017 Table 5 & Table 6 'PROC on Ka(T/G)' (estimated, RSE 65.1%)
    e_conmed_cddp_ka         <- -0.728 ; label("Fractional linear effect of concomitant CDDP on Ka (unitless)")  # Lv 2017 Table 5 & Table 6 'CDDP* on Ka' (estimated, RSE 20.1%)
    e_cyp2c9_s3_cl           <- 0.69   ; label("CL/F multiplier for CYP2C9*3 A/C vs A/A reference (unitless)")   # Lv 2017 Table 5 & Table 6 'CYP2C9*3 on CL(A/C)' (estimated, RSE 14.5%)

    # Structural PD parameters (biophase Emax model for INR; Table 5 & Table 6)
    lke0  <- log(0.0365) ; label("Effect-compartment equilibration rate constant ke0 at AST 22.9 U/L (1/h)")     # Lv 2017 Table 5 & Table 6 'KE0' (estimated, RSE 48.2%)
    le0   <- log(1.21)   ; label("Baseline INR E0 (unitless)")                                                   # Lv 2017 Table 5 & Table 6 'E0' (estimated, RSE 4.9%)
    lemax <- log(3.54)   ; label("Maximum INR increment Emax above baseline (unitless)")                         # Lv 2017 Table 5 & Table 6 'EMAX' (estimated, RSE 81.1%)
    lec50 <- log(0.889)  ; label("Effect-site S-warfarin concentration for half-maximal INR increase (mg/L)")    # Lv 2017 Table 5 & Table 6 'EC50' (estimated, RSE 113.6%)

    # PD covariate effect (Table 5 & Table 6; centered at Table 1 mean AST = 22.9 U/L per Methods Eq. 5)
    e_ast_ke0 <- 0.0006  ; label("Fractional linear effect of AST on ke0; reference 22.9 U/L (L/U)")             # Lv 2017 Table 5 & Table 6 'AST ON KE0' (estimated, RSE 0.7%)

    # Inter-individual variability (NONMEM OMEGA variances; Table 5 & Table 6)
    etalka   ~ 2.14   # Lv 2017 Table 5 & Table 6 'IIV KA' variance (RSE 58.9%)
    etalcl   ~ 0.0984 # Lv 2017 Table 5 & Table 6 'IIV CL/F' variance (RSE 14.5%; approximate CV 32.2%)
    etalvc   ~ 0.503  # Lv 2017 Table 5 & Table 6 'IIV V/F' variance (RSE 41.6%; approximate CV 80.9%)
    etale0   ~ 0.0196 # Lv 2017 Table 5 & Table 6 'IIVE0' variance (RSE 54.6%; approximate CV 14.1%)
    etalec50 ~ 0.198  # Lv 2017 Table 5 & Table 6 'IIVEC50' variance (RSE 31.6%; approximate CV 46.8%)

    # Residual errors (Table 5 & Table 6 print 'PK Prop.RE (SD)' = 0.014 and 'PD Prop.RE (SD)' = 0.0112;
    # diagnostic plots Fig 2(3)-(4) and Table 4 S-warfarin Prop.RE = 0.18 confirm these are NONMEM SIGMA
    # variances, giving SD = sqrt(0.014) = 0.1183 and sqrt(0.0112) = 0.1058; both Add.RE = 0 FIX)
    propSd     <- sqrt(0.014)  ; label("Proportional residual SD on S-warfarin concentration (fraction)") # Lv 2017 Table 5 & Table 6 'PK Prop.RE (SD)' = 0.014 (RSE 7.7%; interpreted as SIGMA variance; PK Add.RE = 0 FIX)
    propSd_INR <- sqrt(0.0112) ; label("Proportional residual SD on INR (fraction)")                      # Lv 2017 Table 5 & Table 6 'PD Prop.RE (SD)' = 0.0112 (RSE 5.3%; interpreted as SIGMA variance; PD Add.RE = 0 FIX)
  })

  model({
    # Genotype and comedication multipliers
    is_proc_gg    <- 1 - SNP_PROC_RS5936_HET - SNP_PROC_RS5936_HOM
    proc_ka_mult  <- is_proc_gg +
                     e_snp_proc_rs5936_het_ka * SNP_PROC_RS5936_HET +
                     e_snp_proc_rs5936_hom_ka * SNP_PROC_RS5936_HOM
    cddp_ka_mult  <- 1 + e_conmed_cddp_ka * CONMED_CDDP
    is_cyp2c9_ac  <- ifelse(CYP2C9_S3_COUNT >= 1, 1, 0)
    cyp2c9_mult   <- (1 - is_cyp2c9_ac) + e_cyp2c9_s3_cl * is_cyp2c9_ac

    # Individual PK parameters (log-normal IIV per Eq. 1)
    ka <- exp(lka + etalka) * proc_ka_mult * cddp_ka_mult
    cl <- exp(lcl + etalcl) * cyp2c9_mult
    vc <- exp(lvc + etalvc)

    # Individual PD parameters (Methods Eq. 5 for AST on ke0; log-normal IIV on E0 and EC50)
    ke0  <- exp(lke0) * (1 + e_ast_ke0 * (AST - 22.9))
    e0   <- exp(le0 + etale0)
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment oral PK + biophase effect-compartment ODEs
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central
    Cc            <- central / vc
    d/dt(effect)  <- ke0 * (Cc - effect)

    # Biophase Emax PD observation (INR) and proportional residual errors
    INR <- e0 + emax * effect / (ec50 + effect)
    Cc  ~ prop(propSd)
    INR ~ prop(propSd_INR)
  })
}
