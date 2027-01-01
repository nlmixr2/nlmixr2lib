Yamamoto_2018_axitinib <- function() {
  description <- "Pharmacogenetics-based exposure-prediction model for oral axitinib in Japanese adults with advanced renal cell carcinoma (Yamamoto 2018). Algebraic log-linear regression, without ODEs, of the dose-normalised steady-state AUC0-12 (AUC divided by the total daily dose) on six germline genotypes (UGT1A7 rs17868323, UGT1A9*1b rs3832043, ABCG2 rs2231142, ABCB1 rs2032582, ABCB1 rs1045642, OR2B11 rs35305980; each coded wild-type / heterozygous / homozygous variant by two binary indicators, eight of which were retained) and the daily dose: AUC/dose = exp(b0 + sum(b_i * x_i)). The output AUC is the predicted AUC0-12 on day 8 of twice-daily dosing. Fitted by least squares on the log scale; no between-subject or residual variance was reported, so the model is deterministic (typical-value prediction only)."
  reference <- paste(
    "Yamamoto Y, Tsunedomi R, Fujita Y, Otori T, Ohba M, Kawai Y, Hirata H,",
    "Matsumoto H, Haginaka J, Suzuki S, Dahiya R, Hamamoto Y, Matsuyama K,",
    "Hazama S, Nagano H, Matsuyama H.",
    "Pharmacogenetics-based area-under-curve model can predict efficacy and",
    "adverse events from axitinib in individual patients with advanced renal",
    "cell carcinoma.",
    "Oncotarget. 2018;9(25):17160-17170.",
    "doi:10.18632/oncotarget.24715.",
    sep = " "
  )
  vignette <- "Yamamoto_2018_axitinib"
  paper_specific_parameters <- c(
    "lauc_dose",
    "auc_dose",
    "cov_snp_ugt1a7_rs17868323_het_auc_dose",
    "cov_snp_ugt1a9_rs3832043_hom_auc_dose",
    "cov_snp_abcg2_rs2231142_hom_auc_dose",
    "cov_snp_abcb1_rs2032582_het_auc_dose",
    "cov_snp_abcb1_rs1045642_hom_auc_dose",
    "cov_snp_or2b11_rs35305980_het_auc_dose",
    "cov_snp_or2b11_rs35305980_hom_auc_dose",
    "cov_dose_axitinib_mgd_auc_dose"
  )
  units <- list(
    time = "n/a (static exposure-prediction model; no time dimension, AUC is the 0-12 h integral at steady state)",
    dosing = "mg/day (carried in the DOSE_AXITINIB_MGD covariate; no dose events)",
    concentration = "n/a (outputs are AUC0-12 in ng*h/mL and the dose-normalised AUC in (ng*h/mL)/(mg/day))",
    AUC = "ng*h/mL",
    auc_dose = "(ng*h/mL)/(mg/day)"
  )

  covariateData <- list(
    DOSE_AXITINIB_MGD = list(
      description = "Total daily axitinib dose (mg/day); 10 for 5 mg twice daily.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the log-linear predictor untransformed and uncentred (Figure 2B column 'Dosage', coefficient -0.141 per mg/day) and multiplies the dose-normalised AUC back to AUC. Observed daily doses 2-12 mg/day (Table 1; Methods states a permitted range of 2-20 mg/day).",
      source_name = "Dosage"
    ),
    SNP_UGT1A7_RS17868323_HET = list(
      description = "UGT1A7 387T>G (rs17868323) heterozygote indicator: 1 = 387T/G, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (387T/T wild-type; the homozygous-variant indicator was not retained in the final model)",
      notes = "Figure 2B column 'UGT1A7 rs17868323, Hetero'. The 'Variant' column is empty, so homozygous-variant subjects share the wild-type value.",
      source_name = "UGT1A7 rs17868323 Hetero"
    ),
    SNP_UGT1A9_RS3832043_HOM = list(
      description = "UGT1A9*1b -118(dT)9>10 (rs3832043) homozygous-variant indicator: 1 = T10/T10, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (T9/T9 wild-type and T9/T10 heterozygotes pooled; the heterozygote indicator was not retained)",
      notes = "Figure 2B column 'UGT1A9*1b rs3832043, Variant'.",
      source_name = "UGT1A9*1b rs3832043 Variant"
    ),
    SNP_ABCG2_RS2231142_HOM = list(
      description = "ABCG2 421C>A (rs2231142, Q141K) homozygous-variant indicator: 1 = 421A/A, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (421C/C and 421C/A pooled; the heterozygote indicator was not retained)",
      notes = "Figure 2B column 'ABCG2 rs2231142, Variant'.",
      source_name = "ABCG2 rs2231142 Variant"
    ),
    SNP_ABCB1_RS2032582_HET = list(
      description = "ABCB1 2677G>T/A (rs2032582) heterozygote indicator: 1 = heterozygous, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (2677G/G wild-type; the homozygous-variant indicator was not retained)",
      notes = "Figure 2B column 'ABCB1 rs2032582, Hetero'. The locus is tri-allelic and the paper does not say where 2677G/A or T/A carriers were placed among its wild-type / hetero / variant groups; the register definition (1 = 2677G/T only) is used here, and the ambiguity is recorded in the article.",
      source_name = "ABCB1 rs2032582 Hetero"
    ),
    SNP_ABCB1_RS1045642_HOM = list(
      description = "ABCB1 3435C>T (rs1045642) homozygous-variant indicator: 1 = 3435T/T, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3435C/C and 3435C/T pooled; the heterozygote indicator was not retained)",
      notes = "Figure 2B column 'ABCB1 rs1045642, Variant'.",
      source_name = "ABCB1 rs1045642 Variant"
    ),
    SNP_OR2B11_RS35305980_HET = list(
      description = "OR2B11 23delT (rs35305980) heterozygote indicator: 1 = one deletion allele (GA/G in Figure 2A), 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (GA/GA wild-type when SNP_OR2B11_RS35305980_HOM = 0)",
      notes = "Figure 2B column 'OR2B11 rs35305980, Hetero'. Paired with SNP_OR2B11_RS35305980_HOM.",
      source_name = "OR2B11 rs35305980 Hetero"
    ),
    SNP_OR2B11_RS35305980_HOM = list(
      description = "OR2B11 23delT (rs35305980) homozygous-variant indicator: 1 = two deletion alleles (G/G in Figure 2A), 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (GA/GA wild-type when SNP_OR2B11_RS35305980_HET = 0)",
      notes = "Figure 2B column 'OR2B11 rs35305980, Variant'. Paired with SNP_OR2B11_RS35305980_HET.",
      source_name = "OR2B11 rs35305980 Variant"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    age_range = "42-90 years (mean 67.3; all 60 enrolled patients)",
    sex_female_pct = 18 / 60 * 100,
    race_ethnicity = "Japanese",
    disease_state = "Metastatic or locally advanced renal cell carcinoma (50/60 clear-cell)",
    dose_range = "Oral axitinib, starting dose 5 mg twice daily, modified for adverse events; observed 2-12 mg/day",
    regions = "Japan (Yamaguchi University Hospital)",
    notes = "Model trained on the first 44 consecutive patients of a single-centre prospective phase II study (UMIN000011147) and validated prospectively in 16 further patients. Demographics (Table 1) are reported for all 60. AUC0-12 by the trapezoidal method from samples at 0, 1, 2, 3, 4, 8 and 12 h on day 8."
  )

  ini({
    lauc_dose <- 4.132; label("Intercept b0 of the dose-normalised AUC0-12 predictor, on the log scale; exp(b0) has units ((ng*h/mL)/(mg/day))") # Figure 2B, '(Intercept)' = 4.132

    cov_snp_ugt1a7_rs17868323_het_auc_dose <- -0.191; label("Log-AUC/dose shift, UGT1A7 rs17868323 heterozygote (unitless)") # Figure 2B, UGT1A7 rs17868323 'Hetero' = -0.191
    cov_snp_ugt1a9_rs3832043_hom_auc_dose <- 0.364; label("Log-AUC/dose shift, UGT1A9*1b rs3832043 homozygous variant (unitless)") # Figure 2B, UGT1A9*1b rs3832043 'Variant' = 0.364
    cov_snp_abcg2_rs2231142_hom_auc_dose <- 1.081; label("Log-AUC/dose shift, ABCG2 rs2231142 homozygous variant (unitless)") # Figure 2B, ABCG2 rs2231142 'Variant' = 1.081
    cov_snp_abcb1_rs2032582_het_auc_dose <- 0.686; label("Log-AUC/dose shift, ABCB1 rs2032582 heterozygote (unitless)") # Figure 2B, ABCB1 rs2032582 'Hetero' = 0.686
    cov_snp_abcb1_rs1045642_hom_auc_dose <- 0.677; label("Log-AUC/dose shift, ABCB1 rs1045642 homozygous variant (unitless)") # Figure 2B, ABCB1 rs1045642 'Variant' = 0.677
    cov_snp_or2b11_rs35305980_het_auc_dose <- -1.379; label("Log-AUC/dose shift, OR2B11 rs35305980 heterozygote (unitless)") # Figure 2B, OR2B11 rs35305980 'Hetero' = -1.379
    cov_snp_or2b11_rs35305980_hom_auc_dose <- -1.547; label("Log-AUC/dose shift, OR2B11 rs35305980 homozygous variant (unitless)") # Figure 2B, OR2B11 rs35305980 'Variant' = -1.547
    cov_dose_axitinib_mgd_auc_dose <- -0.141; label("Log-AUC/dose change per mg/day of daily dose (day/mg)") # Figure 2B, 'Dosage' = -0.141
  })
  model({
    # Methods, 'Pharmacogenetics-based AUC model': y = exp(sum_i b_i x_i + b0),
    # y = AUC/dose with the dose in mg/day; genotypes as two indicators each.
    auc_dose <- exp(
      lauc_dose +
        cov_snp_ugt1a7_rs17868323_het_auc_dose * SNP_UGT1A7_RS17868323_HET +
        cov_snp_ugt1a9_rs3832043_hom_auc_dose * SNP_UGT1A9_RS3832043_HOM +
        cov_snp_abcg2_rs2231142_hom_auc_dose * SNP_ABCG2_RS2231142_HOM +
        cov_snp_abcb1_rs2032582_het_auc_dose * SNP_ABCB1_RS2032582_HET +
        cov_snp_abcb1_rs1045642_hom_auc_dose * SNP_ABCB1_RS1045642_HOM +
        cov_snp_or2b11_rs35305980_het_auc_dose * SNP_OR2B11_RS35305980_HET +
        cov_snp_or2b11_rs35305980_hom_auc_dose * SNP_OR2B11_RS35305980_HOM +
        cov_dose_axitinib_mgd_auc_dose * DOSE_AXITINIB_MGD
    )
    AUC <- DOSE_AXITINIB_MGD * auc_dose
  })
}
