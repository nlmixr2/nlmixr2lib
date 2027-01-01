Djordjevic_2025_carbamazepine <- function() {
  description <- paste0(
    "Steady-state apparent-clearance population PK model for oral carbamazepine ",
    "in Serbian pediatric patients with epilepsy (Djordjevic 2025; n = 40 PK / ",
    "47 genotyped). Fitted in NONMEM 7.3.0 (ADVAN1) to steady-state serum ",
    "concentrations with no volume of distribution, absorption rate constant, ",
    "or dosing interval reported; encoded as the algebraic steady-state ",
    "identity Css = (DOSE_CBZ_MGD / 24) / cl. Apparent clearance CL/F is an ",
    "additive linear function of male sex, the ABCB1 1236-2677-3435 ",
    "C-G-C/T-T-T diplotype, the CYP1A2 -163A/A (rs762551) genotype, and total ",
    "daily carbamazepine dose, with exponential IIV on CL/F and proportional ",
    "residual error. NOTE: the published CL/F equation (~0.27-0.36 L/h at ",
    "600 mg/day) is roughly 12-13-fold smaller than the ~3.9 L/h implied by ",
    "the paper's own Table 1 doses and observed steady-state concentrations ",
    "(median 6.40 mg/L), so predicted concentrations are correspondingly ",
    "~12-13-fold higher -- see the validation vignette."
  )
  reference <- paste(
    "Djordjevic N, Cukic J, Dragas Milovanovic D, Radovanovic M,",
    "Radosavljevic I, Vuckovic Filipovic J, Obradovic S, Baskic D,",
    "Milovanovic JR, Jankovic S, Milovanovic D.",
    "ABCB1 Polymorphism Is Associated with Higher Carbamazepine Clearance in",
    "Children. Pediatr Rep. 2025;17(1):10.",
    "doi:10.3390/pediatric17010010. PMID 39846525. PMCID PMC11755583.",
    sep = " "
  )
  vignette <- "Djordjevic_2025_carbamazepine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; inverted inside model() via sex_male <- 1 - SEXF so the paper's female reference intercept 0.175 L/h and +0.0403 L/h male shift stay verbatim)",
      notes = paste0(
        "ORIENTATION IS INVERTED RELATIVE TO THE SOURCE COLUMN. Djordjevic 2025 ",
        "Abstract and Results define 'SEX has a value of 1 if male and 0 if ",
        "female', the inverse of the canonical SEXF orientation. Inside model() ",
        "the source indicator is reconstructed as sex_male <- 1 - SEXF so the ",
        "published Table 3 intercept (0.175 L/h) and male additive shift ",
        "(+0.0403 L/h, 95% CI 0.0324-0.0482) are preserved verbatim with no ",
        "re-parameterisation. Enrolled cohort: 29 male and 18 female (38.3% ",
        "female; Results paragraph 1)."
      ),
      source_name = "SEX"
    ),
    ABCB1_DIPLOTYPE_CGC_TTT = list(
      description = paste0(
        "Phased ABCB1 1236-2677-3435 (rs1128503 / rs2032582 / rs1045642) ",
        "C-G-C/T-T-T diplotype indicator: 1 = C-G-C/T-T-T diplotype, ",
        "0 = any other ABCB1 diplotype."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any ABCB1 1236-2677-3435 diplotype other than C-G-C/T-T-T)",
      notes = paste0(
        "Djordjevic 2025 Abstract and Results: 'ABCB1 has a value of 1 if ",
        "C-G-C/T-T-T and 0 if any other ABCB1 diplotype'. Distinct from ",
        "ABCB1_HAP_TTT (any TTT haplotype carrier): here T-T-T/T-T-T (6/47, ",
        "12.8%) and all other non-C-G-C/T-T-T diplotypes are coded 0. Observed ",
        "frequencies in Table 2 (n = 47): C-G-C/T-T-T 17/47 (36.2%), ",
        "T-T-T/T-T-T 6/47 (12.8%), C-G-C/C-G-T 6/47 (12.8%), C-G-C/C-G-C ",
        "3/47 (6.4%), rarer diplotypes 15/47 (31.9%). Enters CL/F as an ",
        "additive shift of +0.0332 L/h (95% CI 0.0235-0.0429; Table 3)."
      ),
      source_name = "ABCB1"
    ),
    SNP_CYP1A2_RS762551_C_CARRIER = list(
      description = paste0(
        "CYP1A2 rs762551 (c.-163C>A) C-allele carrier indicator: ",
        "1 = -163C/C or C/A, 0 = -163A/A."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (-163A/A homozygote; inverted inside model() via cyp1a2_aa <- 1 - SNP_CYP1A2_RS762551_C_CARRIER so the paper's C-carrier reference intercept 0.175 L/h and +0.0176 L/h -163A/A shift stay verbatim)",
      notes = paste0(
        "ORIENTATION IS INVERTED RELATIVE TO THE SOURCE COLUMN. Djordjevic 2025 ",
        "Abstract and Results define 'CYP1A2 has a value of 1 if -163A/A and 0 ",
        "if -163C/C or C/A', the exact complement of canonical ",
        "SNP_CYP1A2_RS762551_C_CARRIER. Inside model() the source indicator is ",
        "reconstructed as cyp1a2_aa <- 1 - SNP_CYP1A2_RS762551_C_CARRIER so ",
        "the published Table 3 intercept (0.175 L/h) and -163A/A additive shift ",
        "(+0.0176 L/h, 95% CI 0.0133-0.0219) are preserved verbatim. CYP1A2 ",
        "genotype counts are not tabulated in Djordjevic 2025 (available for ",
        "40 of 47 patients from prior study Ref 20, Djordjevic 2016)."
      ),
      source_name = "CYP1A2"
    ),
    DOSE_CBZ_MGD = list(
      description = paste0(
        "Total daily oral carbamazepine dose (mg/day). Supplied as a data ",
        "column rather than an event-table amt because this steady-state ",
        "algebraic model has no ODE compartments."
      ),
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters twice: as the continuous daily input rate DOSE_CBZ_MGD / 24 ",
        "(mg/h) in Css = (DOSE_CBZ_MGD / 24) / cl, and as an uncentred additive ",
        "linear term +0.000151 * DOSE_CBZ_MGD (L/h) on CL/F (autoinduction / ",
        "dose-clearance association). Table 3 misprints the row label as ",
        "'DD (mg/L)', whereas both the Abstract and Results prose explicitly ",
        "define DD as 'the total CBZ daily dose (mg/day)'. Must be strictly ",
        "positive. Table 1 reports weight-adjusted daily doses of median 15.38 ",
        "(IQR 12.06-18.94, range 6.90-24.24) mg/kg before adjustment and 16.33 ",
        "(IQR 12.50-18.79, range 6.90-24.24) mg/kg after adjustment (~600 mg/day ",
        "at the 39.0 kg cohort median weight)."
      ),
      source_name = "DD"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age at study entry.",
      units = "years",
      type = "continuous",
      notes = paste0(
        "Screened among 21 covariates in NONMEM univariate analysis (Methods); ",
        "not retained in the final model. Mean 10.32 +/- 3.06 years, median 11 ",
        "(IQR 8-12), range 4-17 years (Results paragraph 1 and Table 1)."
      )
    ),
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      notes = paste0(
        "Screened among 21 covariates in NONMEM univariate analysis (Methods); ",
        "not retained in the final model, so the final CL/F equation carries no ",
        "body-size scaling. Median 39.0 (IQR 31.5-48.5), range 17.0-65.0 kg ",
        "(Table 1)."
      )
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate therapy indicator.",
      units = "(binary)",
      type = "binary",
      notes = paste0(
        "Co-therapy with valproate (5 of 47 patients; Results paragraph 1) was ",
        "significant in univariate screening (MOF decrease > 3.84, p < 0.05) ",
        "but failed backward deletion (required MOF increase > 6.6, p < 0.005; ",
        "Results paragraph 5) and was excluded from the final model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = "4-17 years (mean 10.32 +/- 3.06; Results and Table 1)",
    age_median = "11 years (IQR 8-12; Table 1)",
    weight_range = "17.0-65.0 kg (Table 1)",
    weight_median = "39.0 kg (IQR 31.5-48.5; Table 1)",
    sex_female_pct = 38.3,
    race_ethnicity = c(White = 100),
    disease_state = paste0(
      "Pediatric patients (>3 years) with partial or generalized tonic-clonic ",
      "epilepsy (40 idiopathic, 7 symptomatic among 47 enrolled) on ",
      "carbamazepine therapy for at least 4 weeks."
    ),
    dose_range = paste0(
      "6.90-24.24 mg/kg/day (median 15.38, IQR 12.06-18.94 before dose ",
      "adjustment; median 16.33, IQR 12.50-18.79 after dose adjustment; ",
      "Table 1)."
    ),
    co_medication = paste0(
      "5 of 47 enrolled patients co-treated with valproate (Results); screened ",
      "on CL/F and dropped at backward deletion."
    ),
    regions = "Serbia (Pediatric Department, Clinical Centre, Kragujevac).",
    notes = paste0(
      "47 Serbian children were enrolled and genotyped for ABCB1 1236C>T ",
      "(rs1128503), 2677G>A/T (rs2032582), and 3435C>T (rs1045642) by TaqMan ",
      "(Table 2); steady-state CBZ serum concentrations (HPLC) and CYP1A2 ",
      "-163C>A genotypes were available for 40 patients from prior study ",
      "Djordjevic 2016 (Ref 20). Observed CBZ serum concentrations (Table 1): ",
      "median 6.40 (IQR 5.25-7.20, range 3.52-9.93) mg/L before dose ",
      "adjustment and median 6.23 (IQR 5.86-7.73, range 2.71-10.58) mg/L ",
      "after dose adjustment. Fitted in NONMEM 7.3.0 (ADVAN1); 21 covariates ",
      "screened (forward p < 0.05, dMOF > 3.84; backward p < 0.005, ",
      "dMOF > 6.6); validated internally by bootstrap (Table 3)."
    )
  )

  ini({
    # =========================================================================
    # Structural and covariate parameters on apparent clearance CL/F.
    # Verbatim final-model equation (Abstract and Results):
    #   CL (L/h) = 0.175 + 0.0403 * SEX + 0.0332 * ABCB1
    #              + 0.0176 * CYP1A2 + 0.000151 * DD
    # All point estimates from Table 3 ('NONMEM Estimate' column).
    # =========================================================================
    lcl <- log(0.175); label("Apparent oral clearance intercept for female, CYP1A2 C-carrier, non-C-G-C/T-T-T at DD = 0 (L/h)")  # Table 3 row 'CL/F (L/h)' = 0.175 (95% CI 0.14-0.21; bootstrap 0.170, 95% CI 0.16-0.19)

    cov_sexf_cl <- 0.0403; label("Additive shift on CL/F for male sex, applied to (1 - SEXF) (L/h)")  # Table 3 row 'SEX' = 0.0403 (95% CI 0.0324-0.0482; bootstrap 0.0401, 95% CI 0.0269-0.0537)
    cov_abcb1_cl <- 0.0332; label("Additive shift on CL/F for ABCB1 C-G-C/T-T-T diplotype (L/h)")  # Table 3 row 'ABCB1' = 0.0332 (95% CI 0.0235-0.0429; bootstrap 0.0329, 95% CI 0.023-0.0367)
    cov_cyp1a2_cl <- 0.0176; label("Additive shift on CL/F for CYP1A2 -163A/A, applied to (1 - SNP_CYP1A2_RS762551_C_CARRIER) (L/h)")  # Table 3 row 'CYP1A2' = 0.0176 (95% CI 0.0133-0.0219; bootstrap 0.0181, 95% CI 0.0163-0.0199)
    cov_dose_cbz_cl <- 0.000151; label("Additive increase in CL/F per mg/day of carbamazepine (L/h/(mg/day))")  # Table 3 row 'DD (mg/L)' [misprint for mg/day] = 0.000151 (95% CI 0.000097-0.000205; bootstrap 0.000154, 95% CI 0.00011-0.00019)

    # =========================================================================
    # Between-subject variability on CL/F.
    # Table 3 reports interindividual variance omega^2_CL = 0.0361 directly
    # (sqrt(0.0361) = 19.0% SD, sqrt(exp(0.0361) - 1) = 19.2% CV; Results prose
    # cites 20.97% -- see vignette Errata). Taken verbatim from Table 3.
    # =========================================================================
    etalcl ~ 0.0361  # Table 3 row 'omega2CL' = 0.0361 (95% CI 0.0216-0.0506; bootstrap 0.0385, 95% CI 0.0308-0.0415)

    # =========================================================================
    # Residual unexplained variability.
    # Table 3 reports residual variance sigma^2 = 0.025 (sqrt(0.025) = 0.1581,
    # matching the percentage-scale residual variability of 16.22% cited in
    # Results prose and confirming a relative/proportional error model).
    # =========================================================================
    propSd <- sqrt(0.025); label("Proportional residual error (fraction)")  # Table 3 row 'sigma2' = 0.025 (95% CI 0.0191-0.0309; bootstrap 0.0257, 95% CI 0.022-0.0294)
  })

  model({
    # 1. Reconstruct source-paper binary orientations from canonical columns.
    sex_male <- 1 - SEXF
    cyp1a2_aa <- 1 - SNP_CYP1A2_RS762551_C_CARRIER

    # 2. Apparent oral clearance CL/F (L/h), Djordjevic 2025 Results & Table 3,
    #    with exponential between-subject variability multiplying the full
    #    typical-value expression.
    tvcl <- exp(lcl) +
      cov_sexf_cl * sex_male +
      cov_abcb1_cl * ABCB1_DIPLOTYPE_CGC_TTT +
      cov_cyp1a2_cl * cyp1a2_aa +
      cov_dose_cbz_cl * DOSE_CBZ_MGD
    cl <- tvcl * exp(etalcl)

    # 3. Steady-state average serum concentration (mg/L).
    #    DOSE_CBZ_MGD / 24 converts daily dose (mg/day) to input rate (mg/h);
    #    dividing by cl (L/h) yields mg/L. No volume of distribution or
    #    absorption rate constant is reported in the source paper.
    Cc <- (DOSE_CBZ_MGD / 24) / cl
    Cc ~ prop(propSd)
  })
}
