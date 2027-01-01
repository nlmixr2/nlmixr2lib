Schulte_2021_methotrexate_rs2306283 <- function() {
  description <- "Two-compartment population PK model for high-dose intravenous methotrexate in children and young adults with acute lymphoblastic leukemia or lymphoblastic lymphoma (Schulte 2021, supplementary Model 3: weight and SLCO1B1 c.388A>G only; the paper's final model is Schulte_2021_methotrexate), with estimated allometric body-weight exponents on all four disposition parameters, SLCO1B1 c.388A>G (AG, GG) genotype effects on clearance, inter-individual variability on CL, V1, Q and V2, course-specific inter-occasion variability on clearance for courses 1-4, and proportional residual error."
  reference <- paste(
    "Schulte RR, Choi L, Utreja N, Van Driest SL, Stein CM, Ho RH. (2021).",
    "Effect of SLCO1B1 Polymorphisms on High-Dose Methotrexate Clearance in",
    "Children and Young Adults With Leukemia and Lymphoblastic Lymphoma.",
    "Clin Transl Sci 14(1):343-353.",
    "doi:10.1111/cts.12879.",
    sep = " "
  )
  vignette <- "Schulte_2021_methotrexate"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Total body weight on the date the high-dose methotrexate course was given (Table S3 footnote), so it may change between courses. Normalized to 70 kg in every disposition parameter with an estimated power exponent (Table 3 'CL = theta1 (wgt/70)^theta2', and likewise V1, Q and V2). Cohort weights span roughly 7-145 kg (Figure 1a).",
      source_name = "wgt"
    ),
    SNP_SLCO1B1_RS2306283_HET = list(
      description = "SLCO1B1 c.388A>G (rs2306283) heterozygous 388A/G indicator (1 = A/G, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild-type 388A/A, when SNP_SLCO1B1_RS2306283_HOM = 0)",
      notes = "The paper's SNP2:AG indicator (Table 3 footnote: 'SNP2:AG, SLCO1B1 388AG').",
      source_name = "SNP2:AG"
    ),
    SNP_SLCO1B1_RS2306283_HOM = list(
      description = "SLCO1B1 c.388A>G (rs2306283) homozygous-variant 388G/G indicator (1 = G/G, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild-type 388A/A, when SNP_SLCO1B1_RS2306283_HET = 0)",
      notes = "The paper's SNP2:GG indicator (Table 3 footnote: 'SNP2:GG, 388GG').",
      source_name = "SNP2:GG"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator (high-dose methotrexate course number 1-4).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Only the first four courses with complete information were analysed per patient (Results), and the paper estimates a separate inter-occasion variance on clearance for each course (Table 3 rows 'omega2 BOV1'..'omega2 BOV4'). Decomposed inside model() into indicators oc1..oc4; a record with OCC outside 1-4 gets no inter-occasion term.",
      source_name = "course"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened after weight was included; explained very little between-individual variability (OFV decrease < 3; Results) and was not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened after weight was included; OFV decrease < 3 (Results); not retained."
    ),
    RACE_WHITE = list(
      description = "Self-reported race/ethnicity (white, Hispanic/Latino, other)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a three-level category after weight was included; OFV decrease < 3 (Results); not retained."
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened after weight was included; OFV decrease < 3 (Results); not retained."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened after weight was included; OFV decrease < 3 (Results); not retained."
    )
  )

  compartmentData <- list(
    central = list(analyte = "methotrexate", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methotrexate", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_studies = 1L,
    n_observations = 1990L,
    n_courses = 396L,
    age_range = "0.6-27.6 years (median 10.1) at the first course",
    weight_range = "approximately 7-145 kg (Figure 1a); genotype-group medians 19-44 kg (Table S3)",
    sex_female_pct = 50.0,
    race_ethnicity = "White 83.0%, Hispanic/Latino 10.4%, other 6.6% (black 3, East Asian 1, mixed 3)",
    disease_state = "B-cell or T-cell acute lymphoblastic leukemia (including relapsed B-ALL) or lymphoblastic lymphoma treated on COG / CCG protocols",
    dose_range = "Intravenous methotrexate 1-8 g/m^2 over 24 h (one 1 g/m^2 regimen over 36 h); 360 of 396 courses were 5 g/m^2 over 24 h, usually given as 10% of the dose over 0.5 h followed by 90% over 23.5 h, with alkalinising i.v. fluids and folinic acid rescue.",
    genotypes = "SLCO1B1 521T>C: TT 74, CT/CC 32 (3 CC); 388A>G within 521TT: AA 28, AG 31, GG 14; within 521CT/CC: AA 7, AG 15, GG 10 (Figure 3). Minor allele frequencies 0.16 (521C) and 0.45 (388G) (Table 2).",
    regions = "United States (single center: Vanderbilt University Medical Center), 2003-2018.",
    notes = "Human-subject cohort (n = 89) plus BioVU biobank cohort (n = 17). Up to four courses per patient; levels used up to the first value < 0.10 umol/L; 16 of 1,990 levels BLOQ (< 0.04 umol/L). NONMEM VII, SAEM followed by importance sampling. Demographics from Table 1; parameters from Table S2, Model 3 column."
  )

  ini({
    # Structural parameters -- Table S2, 'Model 3: weight and SLCO1B1 388A>G'
    # column (OFV = -5822). Each is the typical value for a 70 kg SLCO1B1 388AA
    # patient. The paper's V1 / V2 map to vc / vp.
    lcl <- log(10.35); label("Clearance for a 70 kg SLCO1B1 388AA patient (L/h)") # Table S2 Model 3 theta1 = 10.35 (0.62) [9.13, 11.57]
    lvc <- log(38.47); label("Central volume of distribution V1 for a 70 kg patient (L)") # Table S2 Model 3 theta3 = 38.47 (2.57) [33.43, 43.51]
    lq <- log(0.13); label("Inter-compartmental clearance Q for a 70 kg patient (L/h)") # Table S2 Model 3 theta5 = 0.13 (0.02) [0.09, 0.17]
    lvp <- log(4.49); label("Peripheral volume of distribution V2 for a 70 kg patient (L)") # Table S2 Model 3 theta7 = 4.49 (0.7) [3.12, 5.86]

    # Allometric weight exponents, all estimated.
    cov_wt_cl <- 0.59; label("Power exponent on (WT / 70 kg) for CL (unitless)") # Table S2 Model 3 theta2 = 0.59 (0.06) [0.47, 0.71]
    cov_wt_vc <- 0.67; label("Power exponent on (WT / 70 kg) for V1 (unitless)") # Table S2 Model 3 theta4 = 0.67 (0.08) [0.51, 0.83]
    cov_wt_q <- 0.76; label("Power exponent on (WT / 70 kg) for Q (unitless)") # Table S2 Model 3 theta6 = 0.76 (0.12) [0.52, 1.00]
    cov_wt_vp <- 0.85; label("Power exponent on (WT / 70 kg) for V2 (unitless)") # Table S2 Model 3 theta8 = 0.85 (0.14) [0.58, 1.12]

    # CL = theta1 (wgt/70)^theta2 x theta9^SNP2:AG x theta10^SNP2:GG
    cov_snp_slco1b1_rs2306283_het_cl <- 1.03; label("CL multiplier for SLCO1B1 388AG vs 388AA (unitless)") # Table S2 Model 3 theta9 = 1.03 (0.06) [0.91, 1.15]
    cov_snp_slco1b1_rs2306283_hom_cl <- 0.98; label("CL multiplier for SLCO1B1 388GG vs 388AA (unitless)") # Table S2 Model 3 theta10 = 0.98 (0.03) [0.92, 1.04]

    # Inter-individual variability; '%CV' read as 100 x sqrt(omega2), so the
    # variance is (CV/100)^2 (vignette section 'Random-effect scale').
    etalcl ~ 0.330^2 # Table S2 Model 3 'omega2 CL (%CV)' = 33.0 (5.2) [22.8, 43.2]
    etalvc ~ 0.363^2 # Table S2 Model 3 'omega2 V1 (%CV)' = 36.3 (8.7) [19.3, 53.3]
    etalq ~ 0.734^2 # Table S2 Model 3 'omega2 Q (%CV)' = 73.4 (10.6) [52.7, 94.1]
    etalvp ~ 0.815^2 # Table S2 Model 3 'omega2 V2 (%CV)' = 81.5 (14.4) [53.3, 109.7]

    # Course-specific inter-occasion variability on CL (courses 1-4).
    etaiov_lcl_1 ~ 0.200^2 # Table S2 Model 3 'omega2 BOV1 (%CV)' = 20.0 (7.1) [6.1, 34.0]
    etaiov_lcl_2 ~ 0.106^2 # Table S2 Model 3 'omega2 BOV2 (%CV)' = 10.6 (4.3) [2.3, 19.0]
    etaiov_lcl_3 ~ 0.128^2 # Table S2 Model 3 'omega2 BOV3 (%CV)' = 12.8 (3.4) [6.1, 20.0]
    etaiov_lcl_4 ~ 0.102^2 # Table S2 Model 3 'omega2 BOV4 (%CV)' = 10.2 (3.3) [3.6, 16.7]

    propSd <- 0.317; label("Proportional residual error (fraction)") # Table S2 Model 3 'sigma2 proportional (%CV)' = 31.7 (0.7) [30.3, 33.1]
  })

  model({
    # Course-specific inter-occasion variability on log-CL.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3 + oc4 * etaiov_lcl_4

    cl <- exp(lcl + etalcl + iov_cl) * (WT / 70)^cov_wt_cl *
      cov_snp_slco1b1_rs2306283_het_cl^SNP_SLCO1B1_RS2306283_HET *
      cov_snp_slco1b1_rs2306283_hom_cl^SNP_SLCO1B1_RS2306283_HOM
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Intravenous infusion into central.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; multiply by 1000 / 454.44 (MW,
    # g/mol) for the umol/L the paper reports.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
