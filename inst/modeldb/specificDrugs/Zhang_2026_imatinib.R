Zhang_2026_imatinib <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and ",
    "first-order elimination for oral imatinib in Chinese adults with ",
    "gastrointestinal stromal tumors monitored by routine trough therapeutic ",
    "drug monitoring (Zhang 2026, center-specific model). The absorption ",
    "rate constant (1.22 1/h) and apparent volume V/F (229 L) are fixed to ",
    "the Jiang 2023 imatinib model because the data were sparse steady-state ",
    "troughs. Apparent oral clearance CL/F carries a power body-weight ",
    "effect ((WT/60)^0.942) and a three-level ABCG2 rs2231142 genotype ",
    "effect encoded with paired binary indicators (GG reference = 1, GT = ",
    "0.775, TT = 0.886). Inter-individual variability is on CL/F only; ",
    "residual error is proportional."
  )
  reference <- paste0(
    "Zhang et al. Model-Informed Precision Dosing of Imatinib in ",
    "Gastrointestinal Stromal Tumors: External Evaluation of Published ",
    "Population Pharmacokinetic Models and Development of a Center-Specific ",
    "Model. Drug Des Devel Ther. 2026. doi:10.2147/DDDT.S655694."
  )
  vignette <- "Zhang_2026_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters CL/F as the power function (WT/60)^0.942 (Zhang 2026 ",
        "final-model equation; Table 5 'Body-weight on CL/F' = 0.942, RSE ",
        "20.7%, bootstrap median 0.925, 95% CI 0.524-1.334). The reference ",
        "weight 60 kg is printed in the final-model equation; the cohort ",
        "median was 61.1 kg (range 40.0-98.0; Table 3)."
      ),
      source_name = "WT"
    ),
    SNP_ABCG2_RS2231142_HET = list(
      description = "ABCG2 (BCRP) rs2231142 heterozygote indicator (GT genotype)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ABCG2 rs2231142 GG wild-type homozygote, when paired with SNP_ABCG2_RS2231142_HOM = 0)",
      notes = paste0(
        "Time-fixed germline genotype. 1 = GT (421C/A) heterozygote; 0 = ",
        "GG or TT. Zhang 2026 reports the SNP on the G>T strand, so GG = ",
        "421C/C, GT = 421C/A, TT = 421A/A. Zhang 2026 Methods: 'GG was ",
        "specified as the reference genotype, and the GT and TT genotypes ",
        "were modeled separately'; final-model equation writes the factor ",
        "as 0.775^GT with GT = 1 for the GT genotype and 0 otherwise. Cohort ",
        "(n = 150, Table 3): GG 74 (49.3%), GT 63 (42.0%), TT 13 (8.7%)."
      ),
      source_name = "GT"
    ),
    SNP_ABCG2_RS2231142_HOM = list(
      description = "ABCG2 (BCRP) rs2231142 homozygous-variant indicator (TT genotype)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ABCG2 rs2231142 GG wild-type homozygote, when paired with SNP_ABCG2_RS2231142_HET = 0)",
      notes = paste0(
        "Time-fixed germline genotype. 1 = TT (421A/A) homozygous variant; ",
        "0 = GG or GT. Final-model equation factor 0.886^TT. Only 13 of 150 ",
        "patients were TT and the bootstrap 95% CI of the TT factor ",
        "(0.594-1.331) includes 1; the paper states the TT effect is ",
        "uncertain and should be interpreted cautiously."
      ),
      source_name = "TT"
    )
  )

  # Covariates Zhang 2026 screened but did not retain (Methods, Data
  # Collection and Covariate Model Development). Documentation only.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Table 3: median 58.0 years (range 21.0-84.0). Screened and not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Table 3: 75 male / 75 female. Screened and not retained."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Table 3: median 37.3 g/L (range 27.0-47.0). Screened and not retained."
    ),
    HGB = list(
      description = "Hemoglobin",
      units = "g/L",
      type = "continuous",
      notes = "Table 3: median 117 g/L (range 63-151). Screened and not retained."
    ),
    RBC = list(
      description = "Red blood cell (erythrocyte) count",
      units = "10^12 cells/L",
      type = "continuous",
      notes = paste0(
        "Table 3: median 3.82 x 10^12/L (range 2.40-5.32). Screened and not ",
        "retained, unlike the Jiang 2023 imatinib model (whose ka and V/F ",
        "Zhang 2026 adopts), which kept (RBC/3.7)^0.49 on CL/F."
      )
    ),
    SNP_CYP3A4_RS2242480 = list(
      description = "CYP3A4 rs2242480 genotype (paper abbreviation; not used by any model)",
      units = "(categorical)",
      type = "categorical",
      notes = "Table 3: CC 93 / CT 45 / TT 8 (n = 146 genotyped). Screened and not retained."
    ),
    SNP_CYP3A4_RS4646437 = list(
      description = "CYP3A4 rs4646437 genotype (paper abbreviation; not used by any model)",
      units = "(categorical)",
      type = "categorical",
      notes = "Table 3: AA 3 / AG 33 / GG 114. Screened and not retained."
    ),
    SNP_CYP3A5_RS776746 = list(
      description = "CYP3A5 rs776746 (CYP3A5*3) genotype (paper abbreviation; not used by any model)",
      units = "(categorical)",
      type = "categorical",
      notes = "Table 3: CC 84 / CT 55 / TT 11. Screened and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 1L,
    age_range = "21-84 years (median 58.0)",
    weight_range = "40.0-98.0 kg (median 61.1)",
    sex_female_pct = 50.0,
    race_ethnicity = "Chinese (single centre)",
    disease_state = paste0(
      "Adults (>= 18 years) with gastrointestinal stromal tumors receiving ",
      "oral imatinib with at least one therapeutic drug monitoring sample. ",
      "Tumour location stomach 39.3%, small intestine 48.0%, other 12.7%."
    ),
    dose_range = paste0(
      "Oral imatinib once daily: 200 mg (4.0%), 300 mg (6.0%), 400 mg ",
      "(88.0%), 600 mg (2.0%) (Table 3)."
    ),
    regions = "China (Chongqing University Cancer Hospital)",
    enrollment_period = "April 2021 to December 2025",
    sampling_design = paste0(
      "Sparse routine trough monitoring, mostly at steady state (>= 29 days ",
      "of continuous treatment). HPLC-MS/MS assay, 5-2000 ng/mL, LLOQ 5 ",
      "ng/mL. Median trough 1520 ng/mL (546-5980)."
    ),
    genotype_rs2231142 = c(GG = 49.3, GT = 42.0, TT = 8.7),
    notes = paste0(
      "NONMEM 7.5 (PsN 5.2.6). Final-model evaluation: MDPE 0.46%, MAPE ",
      "28.48%, F20 36.52%, F30 59.22% (Table 4); bootstrap and VPC. The ",
      "same paper externally evaluated five published imatinib popPK models ",
      "(Judson 2005, Delbaldo 2006, Petain 2008, Haouala 2013, Jiang 2023); ",
      "Eechoute 2012 could not be reproduced."
    )
  )

  ini({
    # ka fixed to the Jiang 2023 value (Zhang 2026 Methods, Structural Model
    # Development: 'Ka ... and V/F were fixed at 1.22 h-1 and 229 L').
    lka <- fixed(log(1.22)); label("First-order absorption rate constant ka (1/h)") # Zhang 2026 Table 5, Ka = 1.22 (fixed)

    # Typical CL/F for the reference subject: 60 kg, ABCG2 rs2231142 GG.
    lcl <- log(9.77); label("Apparent oral clearance CL/F at 60 kg, ABCG2 rs2231142 GG (L/h)") # Zhang 2026 Table 5, CL/F = 9.77 L/h (RSE 5.0%; bootstrap 9.74, 8.78-10.72)

    lvc <- fixed(log(229)); label("Apparent volume of distribution V/F (L)") # Zhang 2026 Table 5, V/F = 229 L (fixed); Equation 'V/F (L) = 229'

    # Power body-weight effect on CL/F, reference 60 kg (final-model equation).
    cov_wt_cl <- 0.942; label("Power exponent of (WT / 60) on CL/F (unitless)") # Zhang 2026 Table 5, 'Body-weight on CL/F' = 0.942 (RSE 20.7%)

    # ABCG2 rs2231142 multiplicative factors relative to GG (final-model
    # equation: 0.886^TT x 0.775^GT).
    cov_abcg2_het_cl <- 0.775; label("CL/F multiplicative factor for ABCG2 rs2231142 GT heterozygote (unitless)") # Zhang 2026 Table 5, 'ABCG2 rs2231142 GT on CL/F' = 0.775 (RSE 6.6%)
    cov_abcg2_hom_cl <- 0.886; label("CL/F multiplicative factor for ABCG2 rs2231142 TT homozygous variant (unitless)") # Zhang 2026 Table 5, 'ABCG2 rs2231142 TT on CL/F' = 0.886 (RSE 19.8%)

    # Exponential IIV on CL/F (final-model equation e^etaCL). Table 5 reports
    # 'IIV CL/F 37.4%' (RSE 7.5%, shrinkage 5%), read as a CV%:
    # omega^2 = log(1 + 0.374^2) = 0.1308. The SD reading (0.374^2 = 0.1399)
    # differs by 7% in variance. No IIV on ka or V/F (both fixed).
    etalcl ~ 0.1308 # Zhang 2026 Table 5, IIV CL/F = 37.4% (CV); omega^2 = log(1 + 0.374^2)

    propSd <- 0.282; label("Proportional residual error (fraction)") # Zhang 2026 Table 5, proportional residual error = 0.282 (RSE 4.1%)
  })

  model({
    # Covariate factors on CL/F (Zhang 2026 final-model equation):
    # CL/F = 9.77 x (WT/60)^0.942 x 0.886^TT x 0.775^GT x e^etaCL
    wt_factor <- (WT / 60)^cov_wt_cl
    abcg2_factor <-
      cov_abcg2_het_cl^SNP_ABCG2_RS2231142_HET *
      cov_abcg2_hom_cl^SNP_ABCG2_RS2231142_HOM

    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * wt_factor * abcg2_factor
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # central in mg, vc in L: mg/L x 1000 = ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
