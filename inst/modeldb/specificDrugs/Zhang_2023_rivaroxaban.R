Zhang_2023_rivaroxaban <- function() {
  description <- "One-compartment population PK model for oral rivaroxaban in elderly (>=75 years) Chinese patients with nonvalvular atrial fibrillation, with eGFR, total bilirubin, and ABCB1 rs1045642 effects on CL/F (Zhang 2023)"
  reference <- paste(
    "Zhang D, Chen W, Qin W, Du W, Wang X, Zuo X, Li P.",
    "Population Pharmacokinetics and Hemorrhagic Risk Analysis of Rivaroxaban",
    "in Elderly Chinese Patients With Nonvalvular Atrial Fibrillation.",
    "J Clin Pharmacol. 2023;63(1):66-76. doi:10.1002/jcph.2145.",
    sep = " "
  )
  vignette <- "Zhang_2023_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Oral rivaroxaban 5, 10, 15, or 20 mg once daily with food (Methods 'Study
  # Design' and Results 'Study Population'); rivaroxaban quantified in human
  # plasma by UPLC-MS/MS (Methods 'Sample Analysis', LLOQ 3 ng/mL = 0.003 mg/L,
  # calibration range 3-800 ng/mL = 0.003-0.800 mg/L). Figure 1 and Figure 2
  # confirm that NONMEM concentrations were modelled in mg/L (ug/mL), matching
  # mg doses and L volumes directly.
  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate (eGFR)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reported as eGFR in mL/min (Table 1 median 73.27, range 20.40-113.71,",
        "mean 71.65 +/- 22.09 mL/min; estimating equation not stated by authors).",
        "Enters CL/F as (CRCL / 73.275)^cov_crcl_cl using the 3-decimal median",
        "73.275 printed in the final CL/F equation (Results p. 70). Patients",
        "with CrCl < 15 mL/min or on dialysis were excluded."
      ),
      source_name = "eGFR"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reported in umol/L (Table 1 median 13.63, range 1.98-51.60, mean",
        "15.55 +/- 8.87 umol/L). Enters CL/F as (TBILI / 13.63)^(-cov_tbili_cl)",
        "with cov_tbili_cl = 0.246 per Table 2 and the final CL/F equation (Results p. 70)."
      ),
      source_name = "TBIL"
    ),
    SNP_ABCB1_RS1045642 = list(
      description = "ABCB1 rs1045642 (c.3435C>T) mutant allele carrier indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous wild-type CC)",
      notes = paste(
        "1 = CT or TT mutant allele carrier (87 CT [48.3%] + 53 TT [29.4%] =",
        "140/180 [77.8%]), 0 = CC homozygous wild-type (40/180 [22.2%]; Table 1).",
        "Matches the canonical orientation directly (Methods p. 68: 'COVgene = 0'",
        "for homozygous wild type and 'COVgene = 1' for heterozygous and homozygous",
        "mutation; Results p. 70: 'rs42 = 1 denotes CT and TT expression'). Enters",
        "CL/F as (1 + SNP_ABCB1_RS1045642 * cov_snp_abcb1_rs1045642_cl)."
      ),
      source_name = "rs42"
    )
  )

  # Continuous covariates and sex screened in the stepwise covariate search
  # (Methods p. 68) but not retained in the final model (forward p < 0.05,
  # backward p < 0.01). Additional genotyped SNPs screened (CYP2C19 rs4244285,
  # ABCB1 rs2032582, ABCB1 rs4148738) or excluded for lacking homozygous mutant
  # carriers (CYP2C19 rs12248560, CYP2J2 rs890293) are documented in population$notes.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 81 years (range 75-95, mean 81.77 +/- 4.26; Table 1)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 70 kg (range 40-100, mean 67.31 +/- 12.42; Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 163 cm (range 140-185, mean 164.83 +/- 8.93; Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Summary statistics not tabulated in Table 1."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as SCr in stepwise search (Methods p. 68); not retained (eGFR retained). Median 78.3 umol/L (range 37.2-239.3, mean 87.29 +/- 31.01; Table 1)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 19 IU/L (range 5-129, mean 23.89 +/- 16.10; Table 1)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 20 IU/L (range 7-112, mean 22.72 +/- 11.53; Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened in stepwise search (Methods p. 68); not retained. Median 39.3 g/L (range 26.5-51.9, mean 39.29 +/- 4.06; Table 1)."
    ),
    BUN = list(
      description = "Blood urea nitrogen / urea",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened as UR in stepwise search (Methods p. 68); not retained. Tabulated as Urea median 6.23 mmol/L (range 2.91-21.75, mean 7.39 +/- 4.02; Table 1 prints unit typo 'mom/L')."
    ),
    URIC_ACID = list(
      description = "Serum uric acid",
      units = "umol/L",
      type = "continuous",
      notes = "Screened as UA in stepwise search (Methods p. 68); not retained. Median 372 umol/L (range 123-864, mean 394.37 +/- 134.66; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in stepwise search (Methods p. 68); not retained. 84 female / 96 male patients (46.7% female; Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 180,
    n_studies = 1,
    n_observations = 360,
    age_range = "75-95 years",
    age_median = "81 years (mean 81.77 +/- 4.26 years)",
    weight_range = "40-100 kg",
    weight_median = "70 kg (mean 67.31 +/- 12.42 kg)",
    sex_female_pct = 46.7,
    race_ethnicity = c(Asian = 100),
    disease_state = "nonvalvular atrial fibrillation (NVAF)",
    dose_range = "5-20 mg orally once daily with food (5 mg: 18 [10.0%], 10 mg: 64 [35.6%], 15 mg: 62 [34.4%], 20 mg: 36 [20.0%])",
    regions = "China (single center: China-Japan Friendship Hospital, Beijing)",
    renal_function = "eGFR median 73.27 mL/min (range 20.40-113.71, mean 71.65 +/- 22.09 mL/min); 85.0% had eGFR < 90 mL/min; CrCl < 15 mL/min or dialysis excluded",
    hepatic_function = "TBIL median 13.63 umol/L (range 1.98-51.60, mean 15.55 +/- 8.87 umol/L); ALT median 19 IU/L (5-129); AST median 20 IU/L (7-112)",
    genotypes = paste(
      "ABCB1 rs1045642 (c.3435C>T): CC 40 (22.2%), CT 87 (48.3%), TT 53 (29.4%);",
      "also screened: CYP2C19 rs4244285 (GG 83 / GA 86 / AA 11),",
      "ABCB1 rs2032582 (GG 18 / GA 100 / AA 62),",
      "ABCB1 rs4148738 (GG 31 / GA 84 / AA 65);",
      "excluded from analysis (no homozygous mutants): CYP2C19 rs12248560 (CC 174 / CA 6),",
      "CYP2J2 rs890293 (GG 172 / GT 8)."
    ),
    notes = paste(
      "Retrospective single-center study at China-Japan Friendship Hospital,",
      "December 2019 to May 2021 (Methods 'Study Design'; Table 1 baseline",
      "demographics). 96 male / 84 female; 24.4% aged > 85 years; height median",
      "163 cm (140-185). Comorbidities: hypertension 67.2%, diabetes 42.3%,",
      "vascular disease 38.3%, congestive heart failure 19.4%. Hemorrhage events",
      "over 7 days: 38/180 (21.1%). Sampling after >= 3 continuous daily doses:",
      "1 pre-dose trough and 1 peak at 3 +/- 1 h post-dose per patient (360",
      "samples total). Fitted in NONMEM 7.2 with FOCE-I. Separate SPSS logistic",
      "regression evaluated bleeding vs AUC24,ss (OR 1.0006 per ug*h/L,",
      "95% CI 1.0003-1.001, p < 0.0001; intercept not reported)."
    )
  )

  ini({
    # Structural PK parameters. Dose in mg, CL/F in L/h, V/F in L -> Cc in mg/L.
    # ka was held constant from Zhang et al. 2022 (ref. 23) due to sparse
    # absorption-phase sampling (Results p. 70).
    lka <- fixed(log(0.821)); label("First-order absorption rate constant, from Zhang et al. 2022 (1/h)") # Table 2 'Ka (1/h)' = 0.821 (FIX), Results p. 70
    lcl <- log(3.68); label("Apparent clearance at eGFR 73.275 mL/min, TBIL 13.63 umol/L, ABCB1 rs1045642 CC (L/h)") # Table 2 'CL/F (L/h)' = 3.68 (7% RSE), bootstrap median 3.69 (3.15-4.21)
    lvc <- log(42.9); label("Apparent volume of distribution; V/F (L)") # Table 2 'V/F (L)' = 42.9 (5% RSE), bootstrap median 43.13 (38.41-47.36)

    # Covariate effects on CL/F (Results p. 70 final equation & Table 2).
    cov_crcl_cl <- 0.528; label("Power exponent of eGFR on CL/F (unitless)") # Table 2 'theta EGFR-CL' = 0.528 (18% RSE), bootstrap median 0.537 (0.335-0.721)
    cov_tbili_cl <- 0.246; label("Magnitude of negative power exponent of total bilirubin on CL/F (unitless)") # Table 2 'theta TBIL-CL' = 0.246 (25% RSE), entering as (TBIL/13.63)^(-theta) in Results p. 70 equation
    cov_snp_abcb1_rs1045642_cl <- 0.257; label("Fractional increase in CL/F for ABCB1 rs1045642 CT/TT carriers vs CC (unitless)") # Table 2 'theta rs42-CL' = 0.257 (39% RSE), bootstrap median 0.26 (0.056-0.457)

    # IIV on CL/F. Eta on V/F was removed in the final model due to 63.8%
    # shrinkage (Results p. 70). Table 2 reports the raw NONMEM OMEGA variance
    # 0.16 (15% RSE, 10% shrinkage; bootstrap 0.157 [0.109-0.209]) under the
    # subheader 'Interindividual variability (CV%)', corresponding to 41.7% CV
    # (sqrt(exp(0.16) - 1)); confirmed by replicating Table 3 PTAs and Figure 2.
    etalcl ~ 0.16 # Table 2 'CL/F (L/h)' OMEGA variance = 0.16 (15% RSE, 10% shrinkage)

    # Combined residual error on Cc (mg/L). Table 2 lists two raw NONMEM SIGMA
    # variances whose labels ('proportional' / 'additive') are transposed:
    # Sigma1 = 0.00002 (49% RSE) is the additive variance in (mg/L)^2
    # (SD = 0.00447 mg/L = 4.47 ng/mL, near the 3 ng/mL LLOQ), and
    # Sigma2 = 0.193 (9% RSE) is the proportional variance (SD = 0.439, 43.9% CV).
    # Both assignments are verified quantitatively against all 24 rows of Table 3
    # PTAs, Figure 1(d) DV vs IPRED, and Figure 2 pcVPC (see vignette Errata).
    propSd <- sqrt(0.193); label("Proportional residual error SD (fraction)") # Table 2 'Sigma2' variance = 0.193 (9% RSE, 16% shrinkage), label transposed with Sigma1
    addSd <- sqrt(0.00002); label("Additive residual error SD (mg/L)") # Table 2 'Sigma1' variance = 0.00002 (49% RSE, 16% shrinkage), label transposed with Sigma2
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (CRCL / 73.275)^cov_crcl_cl *
      (TBILI / 13.63)^(-cov_tbili_cl) *
      (1 + SNP_ABCB1_RS1045642 * cov_snp_abcb1_rs1045642_cl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
