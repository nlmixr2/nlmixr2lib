Schulte_2021_methotrexate_rs4149056 <- function() {
  description <- "Two-compartment population PK model for high-dose intravenous methotrexate in children and young adults with acute lymphoblastic leukemia or lymphoblastic lymphoma (Schulte 2021, Model 1: weight and SLCO1B1 c.521T>C only; the paper's final model is Schulte_2021_methotrexate), with estimated allometric body-weight exponents on all four disposition parameters, an SLCO1B1 c.521T>C (any variant) genotype effect on clearance, inter-individual variability on CL, V1, Q and V2, course-specific inter-occasion variability on clearance for courses 1-4, and proportional residual error."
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
    SNP_SLCO1B1_RS4149056_HET = list(
      description = "SLCO1B1 c.521T>C (rs4149056) heterozygous 521T/C indicator (1 = T/C, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild-type 521T/T, when SNP_SLCO1B1_RS4149056_HOM = 0)",
      notes = "The paper pools 521CT and 521CC into one 'any variant' indicator SNP1 because only 3 patients were 521CC (Methods 'Population PK analysis'). The model forms SNP1 = SNP_SLCO1B1_RS4149056_HET + SNP_SLCO1B1_RS4149056_HOM, so either genotype column may carry a variant subject; both must be 0 for 521TT.",
      source_name = "SNP1"
    ),
    SNP_SLCO1B1_RS4149056_HOM = list(
      description = "SLCO1B1 c.521T>C (rs4149056) homozygous-variant 521C/C indicator (1 = C/C, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild-type 521T/T, when SNP_SLCO1B1_RS4149056_HET = 0)",
      notes = "Pooled with SNP_SLCO1B1_RS4149056_HET into the paper's SNP1 'any variant (CC or CT)' indicator; the paper estimates no separate homozygous effect.",
      source_name = "SNP1"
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
    notes = "Human-subject cohort (n = 89) plus BioVU biobank cohort (n = 17). Up to four courses per patient; levels used up to the first value < 0.10 umol/L; 16 of 1,990 levels BLOQ (< 0.04 umol/L). NONMEM VII, SAEM followed by importance sampling. Demographics from Table 1; parameters from Table 3, Model 1 column (repeated in Table S2)."
  )

  ini({
    # Structural parameters -- Table 3, 'Model 1: weight and SLCO1B1 521T>C'
    # column (OFV = -5,819; identical values in Table S2). Each is the typical
    # value for a 70 kg SLCO1B1 521TT patient. The paper's V1 / V2 map to vc / vp.
    lcl <- log(10.73); label("Clearance for a 70 kg SLCO1B1 521TT patient (L/h)") # Table 3 Model 1 theta1 = 10.73 (0.75) [9.26, 12.20]
    lvc <- log(38.87); label("Central volume of distribution V1 for a 70 kg patient (L)") # Table 3 Model 1 theta3 = 38.87 (2.60) [33.77, 43.97]
    lq <- log(0.13); label("Inter-compartmental clearance Q for a 70 kg patient (L/h)") # Table 3 Model 1 theta5 = 0.13 (0.02) [0.09, 0.17]
    lvp <- log(4.79); label("Peripheral volume of distribution V2 for a 70 kg patient (L)") # Table 3 Model 1 theta7 = 4.79 (0.65) [3.52, 6.06]

    # Allometric weight exponents, all estimated.
    cov_wt_cl <- 0.60; label("Power exponent on (WT / 70 kg) for CL (unitless)") # Table 3 Model 1 theta2 = 0.60 (0.06) [0.48, 0.72]
    cov_wt_vc <- 0.69; label("Power exponent on (WT / 70 kg) for V1 (unitless)") # Table 3 Model 1 theta4 = 0.69 (0.07) [0.55, 0.83]
    cov_wt_q <- 0.77; label("Power exponent on (WT / 70 kg) for Q (unitless)") # Table 3 Model 1 theta6 = 0.77 (0.13) [0.52, 1.02]
    cov_wt_vp <- 0.91; label("Power exponent on (WT / 70 kg) for V2 (unitless)") # Table 3 Model 1 theta8 = 0.91 (0.13) [0.66, 1.16]

    # CL = theta1 (wgt/70)^theta2 x theta9^SNP1
    cov_snp_slco1b1_rs4149056_cl <- 0.96; label("CL multiplier for SLCO1B1 521CT/CC (any variant) vs 521TT (unitless)") # Table 3 Model 1 theta9 = 0.96 (0.03) [0.90, 1.02]

    # Inter-individual variability; '%CV' read as 100 x sqrt(omega2), so the
    # variance is (CV/100)^2 (vignette section 'Random-effect scale').
    etalcl ~ 0.330^2 # Table 3 Model 1 'omega2 CL (%CV)' = 33.0 (4.6) [24.0, 42.0]
    etalvc ~ 0.360^2 # Table 3 Model 1 'omega2 V1 (%CV)' = 36.0 (8.5) [19.4, 52.6]
    etalq ~ 0.733^2 # Table 3 Model 1 'omega2 Q (%CV)' = 73.3 (10.2) [53.3, 93.3]
    etalvp ~ 0.809^2 # Table 3 Model 1 'omega2 V2 (%CV)' = 80.9 (15.6) [50.3, 111.6]

    # Course-specific inter-occasion variability on CL (courses 1-4).
    etaiov_lcl_1 ~ 0.203^2 # Table 3 Model 1 'omega2 BOV1 (%CV)' = 20.3 (9.2) [2.2, 38.4]
    etaiov_lcl_2 ~ 0.108^2 # Table 3 Model 1 'omega2 BOV2 (%CV)' = 10.8 (5.1) [0.7, 20.8]
    etaiov_lcl_3 ~ 0.130^2 # Table 3 Model 1 'omega2 BOV3 (%CV)' = 13.0 (3.8) [5.4, 20.5]
    etaiov_lcl_4 ~ 0.104^2 # Table 3 Model 1 'omega2 BOV4 (%CV)' = 10.4 (4.2) [2.2, 18.7]

    propSd <- 0.317; label("Proportional residual error (fraction)") # Table 3 Model 1 'sigma2 prop (%CV)' = 31.7 (0.7) [30.3, 33.1]
  })

  model({
    # Course-specific inter-occasion variability on log-CL.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3 + oc4 * etaiov_lcl_4

    # SNP1: any c.521T>C variant (CT or CC), pooled as in the paper.
    snp521 <- SNP_SLCO1B1_RS4149056_HET + SNP_SLCO1B1_RS4149056_HOM

    cl <- exp(lcl + etalcl + iov_cl) * (WT / 70)^cov_wt_cl *
      cov_snp_slco1b1_rs4149056_cl^snp521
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
