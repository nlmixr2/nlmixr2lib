Lv_2017_warfarin <- function() {
  description <- paste(
    "Total warfarin population PK (1-compartment, first-order absorption) in",
    "Chinese adults with coronary heart disease and atrial fibrillation",
    "receiving warfarin with or without Compound Danshen dripping pill",
    "(Lv 2017). PROC rs5936 genotype modifies Ka and CL/F. R-warfarin PK and",
    "S-warfarin PK-PD models from the same study are packaged separately",
    "(modellib('Lv_2017_warfarin_r'), modellib('Lv_2017_warfarin_s')).",
    sep = " "
  )
  reference <- paste(
    "Lv C, Liu C, Yao Z, Gao X, Sun L, Liu J, Song H, Li Z, Du X, Sun J,",
    "Li Y, Ye K, Wang R, Huang Y. The Clinical Pharmacokinetics and",
    "Pharmacodynamics of Warfarin When Combined with Compound Danshen: A Case",
    "Study for Combined Treatment of Coronary Heart Diseases with Atrial",
    "Fibrillation. Front Pharmacol. 2017;8:826.",
    "doi:10.3389/fphar.2017.00826. PMID: 29209208. PMCID: PMC5702344.",
    "Total warfarin PK parameters from Table 4 and Table 6.",
    sep = " "
  )
  vignette <- "Lv_2017_warfarin"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot   = list(analyte = "warfarin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "warfarin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    SNP_PROC_RS5936_HET = list(
      description        = "PROC rs5936 (G>T) heterozygous T/G genotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (PROC rs5936 G/G homozygote when paired with SNP_PROC_RS5936_HOM = 0)",
      notes              = "Time-fixed germline genotype. Multiplicative factor on Ka (4.29) and CL/F (0.941) relative to G/G = 1 (Lv 2017 Table 4). Cohort distribution (Table 1, n = 59): G/G 18.64% (11/59), T/G 59.32% (35/59), T/T 22.03% (13/59).",
      source_name        = "PROC (T/G)"
    ),
    SNP_PROC_RS5936_HOM = list(
      description        = "PROC rs5936 (G>T) homozygous T/T genotype indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (PROC rs5936 G/G homozygote when paired with SNP_PROC_RS5936_HET = 0)",
      notes              = "Time-fixed germline genotype. Multiplicative factor on Ka (0.0355) and CL/F (0.764) relative to G/G = 1 (Lv 2017 Table 4). Paired with SNP_PROC_RS5936_HET; see that entry for cohort frequencies.",
      source_name        = "PROC (T/T)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units       = "kg",
      type        = "continuous",
      notes       = "Tested via allometric scaling on CL/F and V/F (Methods Eq. 3; Results 'Covariate Models for PK Models'); OFV drop was < 3.84 (-623.958 on CL, -622.423 on V vs base -622.414) so not retained. Cohort mean (range): 73 (50-99) kg (Table 1)."
    ),
    AGE = list(
      description = "Age at baseline",
      units       = "years",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search (Methods 'Covariate Models') and not retained. Cohort mean (range): 63 (49-79) years (Table 1)."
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
    AST = list(
      description = "Aspartate aminotransferase",
      units       = "U/L",
      type        = "continuous",
      notes       = "Screened in stepwise covariate search for total warfarin PK and not retained. Cohort mean (range): 22.9 (8-80) U/L (Table 1)."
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
    ),
    CYP2C9_S3_COUNT = list(
      description = "Count of CYP2C9*3 (rs1057910, 1075 A>C) alleles",
      units       = "(count)",
      type        = "continuous",
      notes       = "Screened for total warfarin PK and not retained (retained only in the S-warfarin model). Cohort (Table 1): A/A 51 (86.44%), A/C 8 (13.56%)."
    ),
    CONMED_CDDP = list(
      description = "Concomitant Compound Danshen dripping pill (CDDP) indicator",
      units       = "(binary)",
      type        = "binary",
      notes       = "Tested as a period-level covariate (0 = warfarin alone, 1 = warfarin + CDDP 10 pills TID) and not retained in total warfarin PK."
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
    dose_range     = "0.75-7.50 mg/day racemic warfarin orally (mean 3.41 mg/day; Period 1 fixed dose 3.39 +/- 1.04 mg, Period 2 with CDDP 3.36 +/- 0.92 mg)",
    regions        = "China (four hospitals in Tianjin, Nov 2013 - Jan 2016)",
    n_pk_records   = 404L,
    genotypes      = "VKORC1 rs9923231: T/T 91.53%, C/T 8.47%; CYP2C9*3 rs1057910: A/A 86.44%, A/C 13.56%; CYP4F2 rs2108622: C/C 59.32%, C/T 32.20%, T/T 8.47%; EPHX1 rs2292566: A/A 3.39%, A/G 55.93%, G/G 40.68%; PROC rs5936: G/G 18.64%, T/T 22.03%, T/G 59.32% (Table 1)",
    co_medication  = "Self-controlled two-period design: Period 1 warfarin alone (titrated to INR 2-3, stable 2 weeks), Period 2 warfarin + Compound Danshen dripping pill (CDDP, 10 pills orally TID for >= 4 weeks). Other concomitant medications held constant (beta-blockers 39.0%, nitric esters 33.9%, statins 22.0%, diuretics 22.0%, cardiac glycosides 18.7%, CCBs 15.3%, antidiabetics 15.3%).",
    notes          = "Baseline demographics from Lv 2017 Table 1 (64 enrolled, 59 completed). Long use (LU) of warfarin (54.24%) entered forward inclusion on CL but was dropped during backward elimination. VKORC1, CYP4F2, and EPHX1 were also screened and not retained."
  )

  ini({
    # Structural PK parameters (total warfarin = S-warfarin + R-warfarin; Table 4 & Table 6)
    lka <- log(0.999) ; label("Absorption rate constant Ka for PROC rs5936 G/G reference (1/h)")      # Lv 2017 Table 4 & Table 6 (estimated, RSE 43.7%)
    lcl <- log(0.117) ; label("Apparent oral clearance CL/F for PROC rs5936 G/G reference (L/h)")     # Lv 2017 Table 4 & Table 6 (estimated, RSE 8%)
    lvc <- log(11.3)  ; label("Apparent volume of distribution V/F (L)")                              # Lv 2017 Table 4 & Table 6 (estimated, RSE 16%)

    # Covariate effects: PROC rs5936 genotype multipliers (G/G reference = 1; Table 4 & Table 6)
    e_snp_proc_rs5936_hom_ka <- 0.0355 ; label("Ka multiplier for PROC rs5936 T/T vs G/G reference (unitless)")    # Lv 2017 Table 4 & Table 6 'PROC on Ka(T/T)' (estimated, RSE 45.6%)
    e_snp_proc_rs5936_het_ka <- 4.29   ; label("Ka multiplier for PROC rs5936 T/G vs G/G reference (unitless)")    # Lv 2017 Table 4 & Table 6 'PROC on Ka(T/G)' (estimated, RSE 60.1%)
    e_snp_proc_rs5936_hom_cl <- 0.764  ; label("CL/F multiplier for PROC rs5936 T/T vs G/G reference (unitless)")  # Lv 2017 Table 4 & Table 6 'PROC on CL(T/T)' (estimated, RSE 9.4%)
    e_snp_proc_rs5936_het_cl <- 0.941  ; label("CL/F multiplier for PROC rs5936 T/G vs G/G reference (unitless)")  # Lv 2017 Table 4 & Table 6 'PROC on CL(T/G)' (estimated, RSE 9.1%)

    # Inter-individual variability (NONMEM OMEGA variances; Table 4 & Table 6)
    # Note: IIVKa/F was 0 (FIX) in Table 4 & Table 6, so no random effect is placed on Ka.
    etalcl ~ 0.0552 # Lv 2017 Table 4 & Table 6 'IIV CL/F' variance (RSE 8.8%; approximate CV 23.8%)
    etalvc ~ 0.501  # Lv 2017 Table 4 & Table 6 'IIV V/F' variance (RSE 17%; approximate CV 80.7%)

    # Residual error (Table 4 & Table 6; Add.RE (sd) = 0 FIX)
    propSd <- 0.172 ; label("Proportional residual SD on total warfarin concentration (fraction)") # Lv 2017 Table 4 & Table 6 'Prop.RE (sd)' (RSE 8.8%; Add.RE (sd) = 0 FIX)
  })

  model({
    # PROC rs5936 genotype multipliers (G/G = 1, T/G = het, T/T = hom)
    is_proc_gg   <- 1 - SNP_PROC_RS5936_HET - SNP_PROC_RS5936_HOM
    proc_ka_mult <- is_proc_gg +
                    e_snp_proc_rs5936_het_ka * SNP_PROC_RS5936_HET +
                    e_snp_proc_rs5936_hom_ka * SNP_PROC_RS5936_HOM
    proc_cl_mult <- is_proc_gg +
                    e_snp_proc_rs5936_het_cl * SNP_PROC_RS5936_HET +
                    e_snp_proc_rs5936_hom_cl * SNP_PROC_RS5936_HOM

    # Individual PK parameters (log-normal IIV per Eq. 1; IIV on Ka = 0 FIX)
    ka <- exp(lka) * proc_ka_mult
    cl <- exp(lcl + etalcl) * proc_cl_mult
    vc <- exp(lvc + etalvc)

    # Elimination micro-constant
    kel <- cl / vc

    # One-compartment oral PK ODEs
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Observation and proportional residual error (Eq. 2 with additive error = 0 FIX)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
