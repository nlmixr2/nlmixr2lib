Hsin_2020_digoxin <- function() {
  description <- "Two-compartment population PK model for oral digoxin in healthy Caucasian adults with parallel zero-order (into central) and lagged first-order absorption, separable renal and non-renal elimination, body-weight allometric scaling, trial/period effects, and ABCB1 C1236T/G2677T/C3435T SNP-combination effects on apparent bioavailability (Hsin 2020)"
  reference <- paste(
    "Hsin CH, Stoffel MS, Gazzaz M, Schaeffeler E, Schwab M, Fuhr U, Taubert M.",
    "Combinations of common SNPs of the transporter gene ABCB1 influence apparent",
    "bioavailability, but not renal elimination of oral digoxin.",
    "Sci Rep. 2020;10(1):12457. doi:10.1038/s41598-020-69326-y.",
    sep = " "
  )
  vignette <- "Hsin_2020_digoxin"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")
  # Unit note: clinical doses are 0.5 mg (two 0.25 mg Digacin tablets) and
  # volumes are in L, so ODE states hold amounts in mg. Inside model(), plasma
  # concentration (Cc, nmol/L) and cumulative urinary amount (Aurine, nmol) are
  # converted from mg using digoxin molecular weight MW = 780.938 g/mol
  # (factor 1e6 / 780.938 nmol/mg), matching Figures 2 and 3.

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on clearances (CLNR, CLR, Q/F; exponent 0.75) and volumes (V2/F, V3/F; exponent 1.0) normalized to 70 kg (Methods states allometric scaling with body weight without reporting custom exponents or reference weight; standard theoretical 0.75/1.0 and 70 kg are assumed). Cohort mean 73.1 kg, range 54.4-97.0 kg.",
      source_name = "body weight"
    ),
    STUDY_NCT02515526 = list(
      description = "Trial I (NCT02515526; Gazzaz 2018 cocktail study) indicator (1 = Trial I, 0 = Trial II)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Trial II, NCT02743260)",
      notes = "Subject-level indicator capturing the -30.3% lower apparent oral bioavailability observed in Trial I (digoxin co-administered with midazolam, tolbutamide, caffeine, omeprazole, and dextromethorphan +/- ethanol; n = 16) compared to Trial II (n = 24); Table 3 'BIO' = -0.303.",
      source_name = "Trial I"
    ),
    STUDY_NCT02743260_TEST = list(
      description = "Test period of Trial II (NCT02743260; Trueck 2019 transporter cocktail period) indicator (1 = Trial II test period, 0 = Trial II reference period or Trial I)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Trial II reference period or Trial I)",
      notes = "Period-level indicator capturing the slower first-order absorption rate constant (KAT = 0.201 1/h vs Ka = 0.636 1/h) when 0.5 mg oral digoxin was co-administered with adefovir 10 mg, metformin 500 mg, pitavastatin 2 mg, and sitagliptin 100 mg in the test period of Trial II (Table 3 'KAT' and Table 4).",
      source_name = "Test period of trial II"
    ),
    SNP_ABCB1_RS1128503_T_COUNT = list(
      description = "ABCB1 c.1236C>T (rs1128503) variant T-allele count (0 = CC, 1 = CT, 2 = TT)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Germline genotype, time-invariant. Composed inside model() with SNP_ABCB1_RS2032582_T_COUNT and SNP_ABCB1_RS1045642_T_COUNT to match the four unphased 1236/2677/3435 SNP-combination groups of Hsin 2020 Table 1: CGC/CGC (0,0,0; reference, n = 9), CGC/CGT (0,0,1; n = 5), CGC/TTT (1,1,1; n = 15), and TTT/TTT (2,2,2; n = 9). Two rare non-included combinations in the source cohort (CGT/TTT and CGT/CTT) evaluate to reference (0 on all three indicators).",
      source_name = "C1236T"
    ),
    SNP_ABCB1_RS2032582_T_COUNT = list(
      description = "ABCB1 c.2677G>T/A (rs2032582) variant T-allele count (0 = GG, 1 = GT, 2 = TT)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Germline genotype, time-invariant. Composed inside model() with SNP_ABCB1_RS1128503_T_COUNT and SNP_ABCB1_RS1045642_T_COUNT to identify the four unphased 1236/2677/3435 SNP-combination groups of Hsin 2020 Table 1. No 2677A alleles were observed in the 40 Caucasian study subjects.",
      source_name = "G2677T"
    ),
    SNP_ABCB1_RS1045642_T_COUNT = list(
      description = "ABCB1 c.3435C>T (rs1045642) variant T-allele count (0 = CC, 1 = CT, 2 = TT)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Germline genotype, time-invariant. Composed inside model() with SNP_ABCB1_RS1128503_T_COUNT and SNP_ABCB1_RS2032582_T_COUNT to identify the four unphased 1236/2677/3435 SNP-combination groups of Hsin 2020 Table 1.",
      source_name = "C3435T"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "digoxin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "digoxin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "digoxin", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "digoxin", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 2L,
    n_observations = 2083L,
    age_range = "20-68 years",
    age_mean = "38 years",
    weight_range = "54.4-97.0 kg",
    weight_mean = "73.1 kg",
    height_range = "1.54-1.92 m (mean 1.73 m)",
    sex_female_pct = 55,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "Healthy volunteers",
    dose_range = "0.5 mg single oral dose (two 0.25 mg Digacin tablets) per study period",
    regions = "Germany (University Hospital Cologne)",
    abcb1_snp_combinations = c(
      "CGC/CGC" = 9L,
      "CGC/CGT" = 5L,
      "CGC/TTT" = 15L,
      "TTT/TTT" = 9L,
      "CGT/TTT (excluded from genotype covariate)" = 1L,
      "CGT/CTT (excluded from genotype covariate)" = 1L
    ),
    notes = "Pooled analysis of Trial I (NCT02515526, n = 16: 8 male, 8 female; Gazzaz 2018) and Trial II (NCT02743260, n = 24: 10 male, 14 female; Trueck 2019); demographics in Results 'Summary of subject demographics' and Tables 1 and 4. 38 of 40 subjects carried one of the four evaluated ABCB1 SNP combinations; 1 subject in the CGC/CGT group was non-compliant in the reference period of Trial II and had that period excluded (1.1% of total observations). Plasma and urine samples were collected up to 24 h post-dose."
  )

  ini({
    # Structural PK parameters -- Hsin 2020 Table 3 (Final model, Model 4; NONMEM 7.4.2 FOCE+I).
    lcl_nonrenal <- log(0.254);  label("Non-renal clearance CLNR at 70 kg (L/h)")                                 # Table 3 'CLNR' = 0.254 L/h (bootstrap median 0.251, 95% CI 0.0232 to 0.257)
    lcl_renal  <- log(8.08);   label("Renal clearance CLR at 70 kg (L/h)")                                      # Table 3 'CLR' = 8.08 L/h (bootstrap median 8.00, 95% CI 7.17 to 8.91)
    lvc        <- log(109);    label("Apparent central volume of distribution V2/F at 70 kg (L)")               # Table 3 'V2/F' = 109 L (bootstrap median 107, 95% CI 92.1 to 121)
    lq         <- log(61.1);   label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)")                # Table 3 'Q/F' = 61.1 L/h (bootstrap median 60.1, 95% CI 54.1 to 67.8)
    lvp        <- log(774);    label("Apparent peripheral volume of distribution V3/F at 70 kg (L)")            # Table 3 'V3/F' = 774 L (bootstrap median 765, 95% CI 682 to 879)
    ld2        <- log(0.536);  label("Zero-order absorption duration D2 (h)")                                   # Table 3 'D2' = 0.536 h (bootstrap median 0.521, 95% CI 0.464 to 0.577)
    ltlag2     <- log(0.0955); label("Lag time for zero-order absorption ALAG2 (h)")                            # Table 3 'ALAG2' = 0.0955 h (bootstrap median 0.0940, 95% CI 0.0781 to 0.105)
    lka        <- log(0.636);  label("First-order absorption rate constant Ka for reference periods (1/h)")     # Table 3 'Ka' = 0.636 1/h (bootstrap median 0.658, 95% CI 0.500 to 1.04)
    ltlag      <- log(2.43);   label("Lag time for first-order absorption ALAG1 (h)")                           # Table 3 'ALAG1' = 2.43 h (bootstrap median 2.42, 95% CI 2.20 to 2.71)
    lf_first_order       <- log(0.267);  label("Fraction of bioavailable dose absorbed by the first-order route FF1 (fraction)") # Table 3 'FF1' = 0.267 (bootstrap median 0.278, 95% CI 0.217 to 0.343)
    lfdepot    <- fixed(log(1)); label("Reference apparent oral bioavailability for Trial II and ABCB1 CGC/CGC (fraction)") # Table 3 structural reference anchor F = 1

    # Allometric scaling exponents -- Methods 'Digoxin empirical model' states
    # clearances and volumes were scaled allometrically with body weight;
    # exponents and reference weight are not tabulated separately, so standard
    # theoretical exponents (0.75 for clearances, 1.0 for volumes) centered at
    # 70 kg are assumed.
    cov_wt_cl_q  <- fixed(0.75); label("Allometric body-weight exponent on clearances; assumed standard theoretical value (unitless)") # Methods 'Digoxin empirical model' (allometric scaling; assumed 0.75)
    cov_wt_vc_vp <- fixed(1);    label("Allometric body-weight exponent on volumes; assumed standard theoretical value (unitless)")    # Methods 'Digoxin empirical model' (allometric scaling; assumed 1.0)

    # Trial, period, and ABCB1 SNP-combination covariate effects -- Table 3.
    cov_study_nct02515526_fdepot <- -0.303; label("Relative difference in apparent bioavailability in Trial I versus Trial II (fraction)")              # Table 3 'BIO' = -0.303 (bootstrap median -0.304, 95% CI -0.392 to -0.218)
    cov_snp_abcb1_cgc_cgt_fdepot <-  0.350; label("Relative difference in apparent bioavailability for ABCB1 CGC/CGT versus CGC/CGC (fraction)")        # Table 3 'BIOH2' = 0.350 (bootstrap median 0.339, 95% CI 0.131 to 0.672)
    cov_snp_abcb1_cgc_ttt_fdepot <-  0.0613; label("Relative difference in apparent bioavailability for ABCB1 CGC/TTT versus CGC/CGC (fraction)")       # Table 3 'BIOH3' = 0.0613 (bootstrap median 0.0421, 95% CI -0.0757 to 0.203)
    cov_snp_abcb1_ttt_ttt_fdepot <-  0.348; label("Relative difference in apparent bioavailability for ABCB1 TTT/TTT versus CGC/CGC (fraction)")        # Table 3 'BIOH4' = 0.348 (bootstrap median 0.320, 95% CI 0.167 to 0.490)
    cov_study_nct02743260_test_ka <- 0.201 / 0.636 - 1; label("Fractional change in Ka during Trial II test period versus reference (fraction)")        # Table 3 'KAT' = 0.201 1/h (bootstrap median 0.197, 95% CI 0.155 to 0.263) vs 'Ka' = 0.636 1/h

    # Inter-individual variability -- Table 3 'IIV CV%' converted via
    # omega^2 = log(1 + CV^2). CLNR had no IIV estimated (Table 3 '-').
    # Between-occasion variability (BOV) was mentioned in Methods but no BOV
    # estimates were reported in Table 3 or text.
    etalcl_renal ~ log(1 + 0.328^2) # Table 3 'CLR' IIV 32.8% CV -> omega^2 = 0.10218
    etalvc       ~ log(1 + 0.157^2) # Table 3 'V2/F' IIV 15.7% CV -> omega^2 = 0.02435
    etalq        ~ log(1 + 0.103^2) # Table 3 'Q/F' IIV 10.3% CV -> omega^2 = 0.01055
    etalvp       ~ log(1 + 0.179^2) # Table 3 'V3/F' IIV 17.9% CV -> omega^2 = 0.03154
    etald2       ~ log(1 + 0.278^2) # Table 3 'D2' IIV 27.8% CV -> omega^2 = 0.07444
    etaltlag2    ~ log(1 + 0.480^2) # Table 3 'ALAG2' IIV 48.0% CV -> omega^2 = 0.20734
    etalka       ~ log(1 + 0.685^2) # Table 3 'Ka' IIV 68.5% CV -> omega^2 = 0.38473
    etaltlag     ~ log(1 + 0.118^2) # Table 3 'ALAG1' IIV 11.8% CV -> omega^2 = 0.01383
    etalf_first_order      ~ log(1 + 0.184^2) # Table 3 'FF1' IIV 18.4% CV -> omega^2 = 0.03329
    etalfdepot   ~ log(1 + 0.131^2) # Table 3 'BIO' IIV 13.1% CV -> omega^2 = 0.01702

    # Residual error -- Methods 'Digoxin empirical model' states that a
    # combined proportional and additive error model was applied, but numeric
    # residual-error estimates were not published in Table 3 or text. Encoded
    # as fixed(0) per convention rather than inventing values.
    propSd        <- fixed(0); label("Proportional residual error for plasma digoxin; not published (fraction)")        # Methods (combined error; value not published)
    addSd         <- fixed(0); label("Additive residual error for plasma digoxin; not published (nmol/L)")              # Methods (combined error; value not published)
    propSd_Aurine <- fixed(0); label("Proportional residual error for urinary digoxin amount; not published (fraction)") # Methods (combined error; value not published)
    addSd_Aurine  <- fixed(0); label("Additive residual error for urinary digoxin amount; not published (nmol)")        # Methods (combined error; value not published)
  })

  model({
    # 1. Derived covariate terms: allometric size scaling and unphased ABCB1
    #    1236/2677/3435 SNP-combination indicators (Table 1).
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v  <- (WT / 70)^cov_wt_vc_vp

    is_cgc_cgt <- (SNP_ABCB1_RS1128503_T_COUNT == 0) *
      (SNP_ABCB1_RS2032582_T_COUNT == 0) *
      (SNP_ABCB1_RS1045642_T_COUNT == 1)
    is_cgc_ttt <- (SNP_ABCB1_RS1128503_T_COUNT == 1) *
      (SNP_ABCB1_RS2032582_T_COUNT == 1) *
      (SNP_ABCB1_RS1045642_T_COUNT == 1)
    is_ttt_ttt <- (SNP_ABCB1_RS1128503_T_COUNT == 2) *
      (SNP_ABCB1_RS2032582_T_COUNT == 2) *
      (SNP_ABCB1_RS1045642_T_COUNT == 2)

    # 2. Individual PK parameters (Table 3, Model 4).
    cl_nonrenal <- exp(lcl_nonrenal) * wt_cl
    cl_renal  <- exp(lcl_renal + etalcl_renal) * wt_cl
    vc        <- exp(lvc + etalvc) * wt_v
    q         <- exp(lq + etalq) * wt_cl
    vp        <- exp(lvp + etalvp) * wt_v

    d2    <- exp(ld2 + etald2)
    tlag2 <- exp(ltlag2 + etaltlag2)
    ka    <- exp(lka + etalka) * (1 + cov_study_nct02743260_test_ka * STUDY_NCT02743260_TEST)
    tlag  <- exp(ltlag + etaltlag)
    f_first_order   <- min(exp(lf_first_order + etalf_first_order), 1)

    fdepot <- exp(lfdepot + etalfdepot) *
      (1 + cov_study_nct02515526_fdepot * STUDY_NCT02515526) *
      (1 + cov_snp_abcb1_cgc_cgt_fdepot * is_cgc_cgt +
        cov_snp_abcb1_cgc_ttt_fdepot * is_cgc_ttt +
        cov_snp_abcb1_ttt_ttt_fdepot * is_ttt_ttt)

    # 3. Micro-constants.
    kel_r  <- cl_renal / vc
    kel_nr <- cl_nonrenal / vc
    k12    <- q / vc
    k21    <- q / vp

    # 4. ODE system (two-compartment disposition with parallel first-order
    #    and zero-order absorption plus renal urinary excretion state).
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel_r + kel_nr) * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(urine)       <-  kel_r * central

    # 5. Parallel bioavailability, duration, and lag times.
    #    Each oral dose is supplied as two simultaneous records with the same
    #    amt (mg): one bolus into cmt = "depot" (lagged first-order arm,
    #    fraction ffo) and one zero-order infusion into cmt = "central" with
    #    rate = -2 (lagged zero-order arm, fraction 1 - ffo, duration d2).
    f(depot)      <- fdepot * f_first_order
    alag(depot)   <- tlag
    f(central)    <- fdepot * (1 - f_first_order)
    dur(central)  <- d2
    alag(central) <- tlag2

    # 6. Observations and error model (digoxin MW = 780.938 g/mol).
    #    Cc is plasma concentration (nmol/L); Aurine is cumulative urinary
    #    excretion amount (nmol) since last urine-compartment reset.
    MW_digoxin <- 780.938
    Cc     <- (central / vc) * 1e6 / MW_digoxin
    Aurine <- urine * 1e6 / MW_digoxin

    Cc     ~ add(addSd)        + prop(propSd)
    Aurine ~ add(addSd_Aurine) + prop(propSd_Aurine)
  })
}
