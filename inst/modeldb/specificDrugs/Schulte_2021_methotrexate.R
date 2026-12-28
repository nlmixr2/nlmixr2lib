Schulte_2021_methotrexate <- function() {
  description <- "Two-compartment population PK model for high-dose intravenous methotrexate in children and young adults with acute lymphoblastic leukemia or lymphoblastic lymphoma (Schulte 2021, final Model 2), with estimated allometric body-weight exponents on all four disposition parameters, SLCO1B1 c.521T>C (any variant) and c.388A>G (AG, GG) genotype effects with their interaction on clearance, inter-individual variability on CL, V1, Q and V2, course-specific inter-occasion variability on clearance for courses 1-4, and proportional residual error."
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
    notes = "Human-subject cohort (n = 89) plus BioVU biobank cohort (n = 17). Up to four courses per patient; levels used up to the first value < 0.10 umol/L; 16 of 1,990 levels BLOQ (< 0.04 umol/L). NONMEM VII, SAEM followed by importance sampling. Demographics from Table 1; parameters from Table 3, Model 2 column."
  )

  ini({
    # Structural parameters -- Table 3, 'Model 2: weight and genotypes
    # interaction' column (OFV = -5,827). Each is the typical value for a 70 kg
    # patient who is wild type at both SLCO1B1 loci (521TT, 388AA). The paper's
    # V1 / V2 map to vc / vp.
    lcl <- log(10.79); label("Clearance for a 70 kg SLCO1B1 521TT/388AA patient (L/h)") # Table 3 Model 2 theta1 = 10.79 (0.67) [9.48, 12.1]
    lvc <- log(38.8); label("Central volume of distribution V1 for a 70 kg patient (L)") # Table 3 Model 2 theta3 = 38.8 (2.52) [33.86, 43.74]
    lq <- log(0.13); label("Inter-compartmental clearance Q for a 70 kg patient (L/h)") # Table 3 Model 2 theta5 = 0.13 (0.02) [0.09, 0.17]
    lvp <- log(4.54); label("Peripheral volume of distribution V2 for a 70 kg patient (L)") # Table 3 Model 2 theta7 = 4.54 (0.55) [3.46, 5.62]

    # Allometric weight exponents, all estimated (Discussion: 'We estimated these
    # allometric scaling factors instead of fixing at 0.75 (CL and Q) and 1 (V1
    # and V2)').
    cov_wt_cl <- 0.58; label("Power exponent on (WT / 70 kg) for CL (unitless)") # Table 3 Model 2 theta2 = 0.58 (0.07) [0.44, 0.72]
    cov_wt_vc <- 0.67; label("Power exponent on (WT / 70 kg) for V1 (unitless)") # Table 3 Model 2 theta4 = 0.67 (0.08) [0.51, 0.83]
    cov_wt_q <- 0.75; label("Power exponent on (WT / 70 kg) for Q (unitless)") # Table 3 Model 2 theta6 = 0.75 (0.13) [0.50, 1.00]
    cov_wt_vp <- 0.87; label("Power exponent on (WT / 70 kg) for V2 (unitless)") # Table 3 Model 2 theta8 = 0.87 (0.13) [0.62, 1.12]

    # SLCO1B1 genotype multipliers on CL, each raised to its 0/1 indicator:
    # CL = theta1 (wgt/70)^theta2 x theta9^SNP1 x theta10^SNP2:AG x
    #      theta11^SNP2:GG x theta12^(SNP1 x SNP2:AG) x theta13^(SNP1 x SNP2:GG)
    cov_snp_slco1b1_rs4149056_cl <- 0.84; label("CL multiplier for SLCO1B1 521CT/CC (any variant) vs 521TT (unitless)") # Table 3 Model 2 theta9 = 0.84 (0.04) [0.76, 0.92]
    cov_snp_slco1b1_rs2306283_het_cl <- 1.00; label("CL multiplier for SLCO1B1 388AG vs 388AA (unitless)") # Table 3 Model 2 theta10 = 1.00 (0.14) [0.73, 1.27]
    cov_snp_slco1b1_rs2306283_hom_cl <- 0.92; label("CL multiplier for SLCO1B1 388GG vs 388AA (unitless)") # Table 3 Model 2 theta11 = 0.92 (0.03) [0.86, 0.98]
    cov_snp_slco1b1_rs4149056_rs2306283_het_cl <- 1.15; label("Interaction CL multiplier for SLCO1B1 521 any variant x 388AG (unitless)") # Table 3 Model 2 theta12 = 1.15 (0.14) [0.88, 1.42]
    cov_snp_slco1b1_rs4149056_rs2306283_hom_cl <- 1.23; label("Interaction CL multiplier for SLCO1B1 521 any variant x 388GG (unitless)") # Table 3 Model 2 theta13 = 1.23 (0.08) [1.07, 1.39]

    # Inter-individual variability. Table 3 reports each omega2 as a '%CV';
    # these are read as 100 x sqrt(omega2), so the variance is (CV/100)^2 (see
    # the vignette section 'Random-effect scale' for the evidence).
    etalcl ~ 0.329^2 # Table 3 Model 2 'omega2 CL (%CV)' = 32.9 (4.9) [23.4, 42.4]
    etalvc ~ 0.359^2 # Table 3 Model 2 'omega2 V1 (%CV)' = 35.9 (7.1) [22.1, 49.7]
    etalq ~ 0.728^2 # Table 3 Model 2 'omega2 Q (%CV)' = 72.8 (9.0) [55.2, 90.4]
    etalvp ~ 0.819^2 # Table 3 Model 2 'omega2 V2 (%CV)' = 81.9 (12.5) [57.3, 106.5]

    # Inter-occasion variability on CL, a separately estimated variance for each
    # of courses 1-4 (Table 3 footnote: 'inter-occasion variance for CL from
    # course 1 to course 4, respectively').
    etaiov_lcl_1 ~ 0.203^2 # Table 3 Model 2 'omega2 BOV1 (%CV)' = 20.3 (7.8) [5.0, 35.6]
    etaiov_lcl_2 ~ 0.110^2 # Table 3 Model 2 'omega2 BOV2 (%CV)' = 11.0 (4.6) [2.0, 20.1]
    etaiov_lcl_3 ~ 0.132^2 # Table 3 Model 2 'omega2 BOV3 (%CV)' = 13.2 (3.5) [6.3, 20.1]
    etaiov_lcl_4 ~ 0.104^2 # Table 3 Model 2 'omega2 BOV4 (%CV)' = 10.4 (3.0) [4.6, 16.2]

    propSd <- 0.316; label("Proportional residual error (fraction)") # Table 3 Model 2 'sigma2 prop (%CV)' = 31.6 (0.7) [30.3, 33.0]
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
      cov_snp_slco1b1_rs4149056_cl^snp521 *
      cov_snp_slco1b1_rs2306283_het_cl^SNP_SLCO1B1_RS2306283_HET *
      cov_snp_slco1b1_rs2306283_hom_cl^SNP_SLCO1B1_RS2306283_HOM *
      cov_snp_slco1b1_rs4149056_rs2306283_het_cl^(snp521 * SNP_SLCO1B1_RS2306283_HET) *
      cov_snp_slco1b1_rs4149056_rs2306283_hom_cl^(snp521 * SNP_SLCO1B1_RS2306283_HOM)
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
