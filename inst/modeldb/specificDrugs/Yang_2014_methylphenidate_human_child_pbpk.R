Yang_2014_methylphenidate_human_child_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, acslX) for oral immediate-release",
    "methylphenidate (d- and l-MPH) and its primary metabolite ritalinic",
    "acid (d- and l-RA) in children aged 4-15 years with ADHD or ADD.",
    "Shares the symmetrical 8-compartment plus 2-compartment GI PBPK",
    "structure of the adult human model (Text S2) with age- and sex-specific",
    "pediatric physiological growth equations from Text S3 (cubic age",
    "polynomials for cardiac output and brain blood flow, piecewise-linear",
    "age lookup tables for liver blood flow and fat volume, polynomial and",
    "rational age functions for liver, heart, brain and gonad volumes, and",
    "a log10 body-weight regression for plasma volume). Chemical-specific",
    "parameters match the adult human model except for lower l-MPH gut",
    "metabolism (K5lC = 0.1 vs 1.426 1/h/kg^0.75) and pediatric body-water",
    "RA distribution volume (VbodyC = 0.572 L/kg). Doses in the acslX",
    "program are free-base MPH in ug (clinical MPH hydrochloride doses",
    "multiply by 233.3062/269.77 = 0.8648 and split 50:50 between",
    "enantiomers). Deterministic typical-value model (no IIV or residual",
    "error reported)."
  )
  reference <- paste(
    "Yang X, Morris SM, Gearhart JM, Ruark CD, Paule MG, Slikker W,",
    "Mattison DR, Vitiello B, Twaddle NC, Doerge DR, Young JF, Fisher JW",
    "(2014). Development of a Physiologically Based Model to Describe the",
    "Pharmacokinetics of Methylphenidate in Juvenile and Adult Humans and",
    "Nonhuman Primates. PLoS One 9(9):e106101.",
    "doi:10.1371/journal.pone.0106101. PMID:25184666; PMCID:PMC4153582.",
    "Structure and equations from Text S2 and Text S3 (pediatric",
    "physiological acslX code); Equations 1a-2b; partition coefficients from",
    "Table 1; physiological parameters from Table 2 (Children); chemical-",
    "specific parameters from Table 3 (Children)."
  )
  vignette <- "Yang_2014_methylphenidate_pbpk"
  paper_specific_parameters <- c(
    "a_brain_f",
    "a_brain_m",
    "a_gonad_f",
    "a_gonad_m",
    "a_heart_f",
    "a_heart_m",
    "a_liver_f",
    "a_liver_m",
    "a_qbrain_f",
    "a_qbrain_m",
    "a_qc_f",
    "a_qc_m",
    "a_vplasma_f",
    "a_vplasma_m",
    "b_brain_f",
    "b_brain_m",
    "b_gonad_f",
    "b_gonad_m",
    "b_heart_f",
    "b_heart_m",
    "b_liver_f",
    "b_liver_m",
    "b_qbrain_f",
    "b_qbrain_m",
    "b_qc_f",
    "b_qc_m",
    "b_vplasma_f",
    "b_vplasma_m",
    "c_brain_f",
    "c_brain_m",
    "c_gonad_f",
    "c_gonad_m",
    "c_heart_f",
    "c_heart_m",
    "c_liver_f",
    "c_liver_m",
    "c_qbrain_f",
    "c_qbrain_m",
    "c_qc_f",
    "c_qc_m",
    "d_brain_f",
    "d_brain_m",
    "d_gonad_m",
    "d_heart_f",
    "d_heart_m",
    "d_liver_f",
    "d_liver_m",
    "ge_dc",
    "ge_lc",
    "k3_dc",
    "k3_lc",
    "q_liver_age13_15",
    "q_liver_age4_8",
    "q_liver_age9_12",
    "v_fat_age10",
    "v_fat_age14",
    "v_fat_age6",
    "y0_gonad_f",
    "y0_gonad_m",
    "y0_heart_f",
    "y0_heart_m",
    "y0_liver_f",
    "y0_liver_m",
    "y0_qbrain_f",
    "y0_qbrain_m",
    "y0_qc_f",
    "y0_qc_m"
  )
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  # Calibrated for oral dosing into stomach_d and stomach_l (free-base ug,
  # half of a racemic dose per enantiomer); central_d / central_l also accept
  # IV doses in the ODE structure.
  dosing <- c("stomach_d", "stomach_l", "central_d", "central_l")

  paper_specific_compartments <- c(
    "central_ra_d",
    "urine_ra_d",
    "central_ra_l",
    "urine_ra_l"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales plasma volume via log10(WT), slowly and richly perfused",
        "volumes via total body mass (0.60*WT and 0.33*WT), RA volume via",
        "fv_body*WT, gastric emptying and oral uptake as WT^-0.25, and gut",
        "metabolism, hepatic Vmax, hepatic oxidation and RA urinary clearance",
        "as WT^0.75. Text S3 default is 54.9 kg; HED simulations use 21.3 kg",
        "(6-yr boy) and 59.5 kg (15-yr boy)."
      ),
      source_name = "BW"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives pediatric cardiac output (Eqs 1a-1b), brain blood flow",
        "(Eqs 2a-2b), piecewise-linear liver blood flow (4-15 yr) and fat",
        "volume (6-14 yr, clamped outside), and Haddad tissue volume",
        "polynomials for liver, heart, brain and gonads (Text S3). Validated",
        "over 4-15 years."
      ),
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; Text S3 default sex = 1 is male)",
      notes = paste(
        "Text S3 encodes sex = 1 (male) and sex = 2 (female), mapped here to",
        "canonical SEXF = 0 (male) and SEXF = 1 (female). Selects the",
        "sex-specific pediatric physiological equations (Text S3) and",
        "fractional blood flows to fat, heart and gonads (Table 2)."
      ),
      source_name = "sex"
    )
  )

  compartmentData <- list(
    stomach_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    central_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "plasma", verified = TRUE),
    adipose_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    gonads_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    liver_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    brain_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    heart_d = list(analyte = "d-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    central_ra_d = list(analyte = "d-ritalinic acid", units = "ug", specimen = "plasma", verified = TRUE),
    urine_ra_d = list(analyte = "d-ritalinic acid", units = "ug", specimen = "urine", verified = TRUE),
    stomach_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "administration site", verified = TRUE),
    central_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "plasma", verified = TRUE),
    adipose_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    gonads_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    liver_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    brain_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    a_slowly_perfused_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    heart_l = list(analyte = "l-methylphenidate", units = "ug", specimen = "tissue", verified = TRUE),
    central_ra_l = list(analyte = "l-ritalinic acid", units = "ug", specimen = "plasma", verified = TRUE),
    urine_ra_l = list(analyte = "l-ritalinic acid", units = "ug", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 115L,
    n_studies = 8L,
    age_range = "4-15 years (study cohorts 4-13 years; physiological model covers 4-15 years)",
    weight_range = "study specific (HED simulations: 21.3 kg at 6 yr, 59.5 kg at 15 yr)",
    sex_female_pct = NA,
    disease_state = "children with ADHD or ADD",
    dose_range = "2.5-40 mg or 0.25-0.65 mg/kg oral immediate-release MPH (single or repeated doses)",
    regions = "not reported",
    notes = paste(
      "Not a fit to individual data: calibrated against 3 oral pediatric",
      "datasets (n = 19 boys: Chan 1983 n = 5 peak RA, Srinivas 1987 n = 5",
      "d/l-MPH, Srinivas 1992 n = 9 d/l-MPH) and evaluated against 5",
      "additional oral pediatric datasets (n = 96 boys and girls; Table S2).",
      "Two pediatric IV studies (Chan 1983, Hungund 1979) were excluded by",
      "the authors as inconsistent with oral pediatric PK and hCES1 ontogeny."
    )
  )

  ini({
    # All values are fixed: Yang 2014 is a deterministic PBPK model.
    # 'Text S2' = supplement 11; 'Text S3' = supplement 12 (children physiology).

    # ---- Pediatric cardiac output cubic polynomial coefficients (Eqs 1a-1b; Text S3) ----
    y0_qc_m <- fixed(79.7195); label("Pediatric male cardiac output intercept (L/h)") # Eq 1a; Text S3 y0_QC_M = 79.7195
    a_qc_m <- fixed(19.2943); label("Pediatric male cardiac output linear age coefficient (L/h/year)") # Eq 1a; Text S3 a_QC_M = 19.2943
    b_qc_m <- fixed(-0.5954); label("Pediatric male cardiac output quadratic age coefficient (L/h/year^2)") # Eq 1a; Text S3 b_QC_M = -0.5954
    c_qc_m <- fixed(0.0501); label("Pediatric male cardiac output cubic age coefficient (L/h/year^3)") # Eq 1a; Text S3 c_QC_M = 0.0501
    y0_qc_f <- fixed(78.5177); label("Pediatric female cardiac output intercept (L/h)") # Eq 1b; Text S3 y0_QC_F = 78.5177
    a_qc_f <- fixed(6.9146); label("Pediatric female cardiac output linear age coefficient (L/h/year)") # Eq 1b; Text S3 a_QC_F = 6.9146
    b_qc_f <- fixed(2.6301); label("Pediatric female cardiac output quadratic age coefficient (L/h/year^2)") # Eq 1b; Text S3 b_QC_F = 2.6301
    c_qc_f <- fixed(-0.1122); label("Pediatric female cardiac output cubic age coefficient (L/h/year^3)") # Eq 1b; Text S3 c_QC_F = -0.1122

    # ---- Pediatric brain blood flow cubic polynomial coefficients (Eqs 2a-2b; Text S3) ----
    y0_qbrain_m <- fixed(25.2643); label("Pediatric male brain blood flow intercept (L/h)") # Eq 2a; Text S3 y0_QBrain_M = 25.2643
    a_qbrain_m <- fixed(14.5166); label("Pediatric male brain blood flow linear age coefficient (L/h/year)") # Eq 2a; Text S3 a_QBrain_M = 14.5166
    b_qbrain_m <- fixed(-1.6861); label("Pediatric male brain blood flow quadratic age coefficient (L/h/year^2)") # Eq 2a; Text S3 b_QBrain_M = -1.6861
    c_qbrain_m <- fixed(0.0537); label("Pediatric male brain blood flow cubic age coefficient (L/h/year^3)") # Eq 2a; Text S3 c_QBrain_M = 0.0537
    y0_qbrain_f <- fixed(24.0103); label("Pediatric female brain blood flow intercept (L/h)") # Eq 2b; Text S3 y0_QBrain_F = 24.0103
    a_qbrain_f <- fixed(12.9428); label("Pediatric female brain blood flow linear age coefficient (L/h/year)") # Eq 2b; Text S3 a_QBrain_F = 12.9428
    b_qbrain_f <- fixed(-1.4845); label("Pediatric female brain blood flow quadratic age coefficient (L/h/year^2)") # Eq 2b; Text S3 b_QBrain_F = -1.4845
    c_qbrain_f <- fixed(0.0462); label("Pediatric female brain blood flow cubic age coefficient (L/h/year^3)") # Eq 2b; Text S3 c_QBrain_F = 0.0462

    # ---- Fractional blood flows and pediatric liver blood flow table (Table 2; Text S3) ----
    fq_fat <- fixed(0.053); label("Fat blood flow, male; fraction of QC (fraction)") # Table 2 QFC = 0.053/0.091; Text S3 QFatC = 0.053
    fq_fat_f <- fixed(0.091); label("Fat blood flow, female; fraction of QC (fraction)") # Table 2 QFC = 0.053/0.091 (footnote b: adult human)
    fq_gonad <- fixed(0.00054); label("Gonad blood flow, male; fraction of QC (fraction)") # Table 2 QGC = 0.00054/0.00022; Text S3 QgonadC = 0.00054
    fq_gonad_f <- fixed(0.00022); label("Gonad blood flow, female; fraction of QC (fraction)") # Table 2 QGC = 0.00054/0.00022 (footnote b: adult human)
    fq_heart <- fixed(0.038); label("Heart blood flow, male; fraction of QC (fraction)") # Table 2 QHC = 0.038/0.047; Text S3 QHeartC = 0.038
    fq_heart_f <- fixed(0.047); label("Heart blood flow, female; fraction of QC (fraction)") # Table 2 QHC = 0.038/0.047 (footnote b: adult human)
    q_liver_age4_8 <- fixed(19.5); label("Pediatric liver blood flow, ages 4-8 yr (L/h)") # Text S3 TABLE QliverC = 19.5; Methods 325 mL/min
    q_liver_age9_12 <- fixed(39.9); label("Pediatric liver blood flow, ages 9-12 yr (L/h)") # Text S3 TABLE QliverC = 39.9; Methods 665 mL/min
    q_liver_age13_15 <- fixed(54.9); label("Pediatric liver blood flow, ages 13-15 yr (L/h)") # Text S3 TABLE QliverC = 54.9; Methods 915 mL/min
    fq_slow_total <- fixed(0.24); label("Slowly perfused + fat + heart blood flow; fraction of QC (fraction)") # Table 2 QSC = 0.24-QFC-QHC; Text S3 QS = 0.24*QC - QFat - Qheart
    fq_rich_total <- fixed(0.76); label("Richly perfused + liver + gonad + brain blood flow; fraction of QC (fraction)") # Table 2 QRC = 0.76-QLC-QGC-QBC; Text S3 QR = 0.76*QC - QLiver - Qgonad - Qbrain

    # ---- Pediatric plasma volume, fat volume table, and Haddad tissue volume equations (Text S3) ----
    a_vplasma_m <- fixed(0.8139); label("Pediatric male log10 plasma volume slope on log10(BW) (unitless)") # Text S3 a_VPlasma_M = 0.8139
    b_vplasma_m <- fixed(1.9224); label("Pediatric male log10 plasma volume intercept (log10 mL)") # Text S3 b_VPlasma_M = 1.9224
    a_vplasma_f <- fixed(0.7988); label("Pediatric female log10 plasma volume slope on log10(BW) (unitless)") # Text S3 a_Vplasma_F = 0.7988
    b_vplasma_f <- fixed(1.9314); label("Pediatric female log10 plasma volume intercept (log10 mL)") # Text S3 b_VPlasma_F = 1.9314
    v_fat_age6 <- fixed(3.68); label("Pediatric adipose volume at age 6 yr (L)") # Text S3 TABLE VfatC 6 -> 3.68; Methods 3.68 L
    v_fat_age10 <- fixed(6.25); label("Pediatric adipose volume at age 10 yr (L)") # Text S3 TABLE VfatC 10 -> 6.25; Methods 6.25 L
    v_fat_age14 <- fixed(11.49); label("Pediatric adipose volume at age 14 yr (L)") # Text S3 TABLE VfatC 14 -> 11.49; Methods 11.49 L

    y0_liver_m <- fixed(157.52); label("Pediatric male liver volume intercept (mL)") # Text S3 y0_Liver_M = 157.52
    a_liver_m <- fixed(262.02); label("Pediatric male liver volume age^1 coefficient (mL/year)") # Text S3 a_Liver_M = 262.02
    b_liver_m <- fixed(-65.624); label("Pediatric male liver volume age^2 coefficient (mL/year^2)") # Text S3 b_Liver_M = -65.624
    c_liver_m <- fixed(7.9052); label("Pediatric male liver volume age^3 coefficient (mL/year^3)") # Text S3 c_Liver_M = 7.9052
    d_liver_m <- fixed(-0.3975); label("Pediatric male liver volume age^4 coefficient (mL/year^4)") # Text S3 d_Liver_M = -0.3975
    cov_liver_m <- fixed(0.0072); label("Pediatric male liver volume age^5 coefficient (mL/year^5)") # Text S3 e_Liver_M = 0.0072
    y0_liver_f <- fixed(139.65); label("Pediatric female liver volume intercept (mL)") # Text S3 y0_Liver_F = 139.65
    a_liver_f <- fixed(251.9); label("Pediatric female liver volume age^1 coefficient (mL/year)") # Text S3 a_Liver_F = 251.9
    b_liver_f <- fixed(-59.539); label("Pediatric female liver volume age^2 coefficient (mL/year^2)") # Text S3 b_Liver_F = -59.539
    c_liver_f <- fixed(7.0134); label("Pediatric female liver volume age^3 coefficient (mL/year^3)") # Text S3 c_Liver_F = 7.0134
    d_liver_f <- fixed(-0.3396); label("Pediatric female liver volume age^4 coefficient (mL/year^4)") # Text S3 d_Liver_F = -0.3396
    cov_liver_f <- fixed(0.0057); label("Pediatric female liver volume age^5 coefficient (mL/year^5)") # Text S3 e_Liver_F = 0.0057

    y0_heart_m <- fixed(20.364); label("Pediatric male heart volume intercept (mL)") # Text S3 y0_Heart_M = 20.364
    a_heart_m <- fixed(32.213); label("Pediatric male heart volume age^1 coefficient (mL/year)") # Text S3 a_Heart_M = 32.213
    b_heart_m <- fixed(-5.7113); label("Pediatric male heart volume age^2 coefficient (mL/year^2)") # Text S3 b_Heart_M = -5.7113
    c_heart_m <- fixed(0.5051); label("Pediatric male heart volume age^3 coefficient (mL/year^3)") # Text S3 c_Heart_M = 0.5051
    d_heart_m <- fixed(-0.0132); label("Pediatric male heart volume age^4 coefficient (mL/year^4)") # Text S3 d_Heart_M = -0.0132
    y0_heart_f <- fixed(21.509); label("Pediatric female heart volume intercept (mL)") # Text S3 y0_Heart_F = 21.509
    a_heart_f <- fixed(28.486); label("Pediatric female heart volume age^1 coefficient (mL/year)") # Text S3 a_Heart_F = 28.486
    b_heart_f <- fixed(-5.5116); label("Pediatric female heart volume age^2 coefficient (mL/year^2)") # Text S3 b_Heart_F = -5.5116
    c_heart_f <- fixed(0.6539); label("Pediatric female heart volume age^3 coefficient (mL/year^3)") # Text S3 c_Heart_F = 0.6539
    d_heart_f <- fixed(-0.0297679); label("Pediatric female heart volume age^4 coefficient (mL/year^4)") # Text S3 d_Heart_F = -2.97679E-2
    cov_heart_f <- fixed(0.0004246); label("Pediatric female heart volume age^5 coefficient (mL/year^5)") # Text S3 e_Heart_F = 4.246E-4

    a_brain_m <- fixed(10000); label("Pediatric male brain volume rational scale (mL)") # Text S3 a_Brain_M = 10000
    b_brain_m <- fixed(0.213); label("Pediatric male brain volume numerator offset (year)") # Text S3 b_Brain_M = 0.213
    c_brain_m <- fixed(6.030); label("Pediatric male brain volume denominator intercept (year)") # Text S3 c_Brain_M = 6.030
    d_brain_m <- fixed(6.895); label("Pediatric male brain volume denominator slope (unitless)") # Text S3 d_Brain_M = 6.895
    a_brain_f <- fixed(10000); label("Pediatric female brain volume rational scale (mL)") # Text S3 a_Brain_F = 10000
    b_brain_f <- fixed(0.226); label("Pediatric female brain volume numerator offset (year)") # Text S3 b_Brain_F = 0.226
    c_brain_f <- fixed(6.521); label("Pediatric female brain volume denominator intercept (year)") # Text S3 c_Brain_F = 6.521
    d_brain_f <- fixed(7.514); label("Pediatric female brain volume denominator slope (unitless)") # Text S3 d_Brain_F = 7.514

    y0_gonad_m <- fixed(1.78); label("Pediatric male gonads volume intercept (mL)") # Text S3 y0_Gonads_M = 1.78
    a_gonad_m <- fixed(1.0584); label("Pediatric male gonads volume age^1 coefficient (mL/year)") # Text S3 a_Gonads_M = 1.0584
    b_gonad_m <- fixed(-0.104); label("Pediatric male gonads volume age^2 coefficient (mL/year^2)") # Text S3 b_Gonads_M = -0.104
    c_gonad_m <- fixed(-0.01); label("Pediatric male gonads volume age^3 coefficient (mL/year^3)") # Text S3 c_Gonads_M = -0.01
    d_gonad_m <- fixed(0.0013); label("Pediatric male gonads volume age^4 coefficient (mL/year^4)") # Text S3 d_Gonads_M = 0.0013
    y0_gonad_f <- fixed(2.1725); label("Pediatric female gonads volume intercept (mL)") # Text S3 y0_Gonads_F = 2.1725
    a_gonad_f <- fixed(0.2333); label("Pediatric female gonads volume age^1 coefficient (mL/year)") # Text S3 a_Gonads_F = 0.2333
    b_gonad_f <- fixed(0.0412); label("Pediatric female gonads volume age^2 coefficient (mL/year^2)") # Text S3 b_Gonads_F = 0.0412
    c_gonad_f <- fixed(0.0044); label("Pediatric female gonads volume age^3 coefficient (mL/year^3)") # Text S3 c_Gonads_F = 0.0044

    fvol_slow_total <- fixed(0.60); label("Slowly perfused + fat + heart volume; fraction of BW (fraction)") # Table 2 VSC = 0.60-VFC-VHC; Text S3 VS = 0.60*BW - VFat - Vheart
    fvol_rich_total <- fixed(0.33); label("Richly perfused + liver + plasma + gonad + brain volume; fraction of BW (fraction)") # Table 2 VRC = 0.33-VLC-VPC-VGC-VBC; Text S3 VR = 0.33*BW - VLiver - Vplasma - Vgonad - Vbrain
    fvol_body <- fixed(0.572); label("Ritalinic acid volume of distribution; pediatric body water (L/kg)") # Table 3 VbodyC = 0.572 L/kg (Children)

    # ---- Partition coefficients (Table 1; Text S2) ----
    p_fat <- fixed(1.79); label("Fat:plasma partition coefficient (unitless)") # Table 1 Pfat = 1.79; Text S2 PFat = 1.79
    p_brain <- fixed(6.07); label("Brain:plasma partition coefficient (unitless)") # Table 1 Pbrain = 6.07; Text S2 Pbrain = 6.07
    p_rich <- fixed(5.66); label("Richly perfused:plasma partition coefficient (unitless)") # Table 1 Prich = 5.66; Text S2 PRich = 5.66
    p_slow <- fixed(2.47); label("Slowly perfused:plasma partition coefficient (unitless)") # Table 1 Pslow = 2.47; Text S2 PSlow = 2.47
    p_gonad <- fixed(3.12); label("Gonads:plasma partition coefficient (unitless)") # Table 1 Pgonads = 3.12; Text S2 PGonad = 3.12
    p_heart <- fixed(2.19); label("Heart:plasma partition coefficient (unitless)") # Table 1 Pheart = 2.19; Text S2 Pheart = 2.19
    p_liver <- fixed(5.66); label("Liver:plasma partition coefficient (unitless)") # Table 1 Pliver = 5.66; Text S2 PLiver = 5.66

    # ---- Molecular weights for MPH -> RA conversion (Text S2) ----
    mw <- fixed(233.3062); label("Methylphenidate free-base molecular weight (g/mol)") # Text S2 '220/233.3062'
    mw_ra <- fixed(220); label("Ritalinic acid molecular weight used in mass conversion (g/mol)") # Text S2 '220/233.3062'

    # ---- Oral uptake, gut metabolism, hepatic metabolism, RA clearance (Table 3, Children) ----
    ge_dc <- fixed(3.5); label("Gastric emptying rate constant, d-MPH (1/h/kg^-0.25)") # Table 3 GEdC = 3.5 (Children Oral)
    ge_lc <- fixed(3.5); label("Gastric emptying rate constant, l-MPH (1/h/kg^-0.25)") # Table 3 GElC = 3.5 (Children Oral)
    k3_dc <- fixed(1.293); label("Oral uptake from small intestine to liver, d-MPH (1/h/kg^-0.25)") # Table 3 K3dC = 1.293 (Children Oral)
    k3_lc <- fixed(1.293); label("Oral uptake from small intestine to liver, l-MPH (1/h/kg^-0.25)") # Table 3 K3lC = 1.293 (Children Oral)
    kdeg_gut_dexmethylphenidate <- fixed(0.042); label("Gut metabolism rate constant, d-MPH (1/h/kg^0.75)") # Table 3 K5dC = 0.042 (Children Oral)
    kdeg_gut_levomethylphenidate <- fixed(0.1); label("Gut metabolism rate constant, l-MPH (1/h/kg^0.75)") # Table 3 K5lC = 0.1 (Children Oral, visually fitted)
    f_hydrolysis_gut <- fixed(0.8); label("Fraction of gut metabolism undergoing hydrolysis to RA (fraction)") # Table 3 F = 0.8 (Children Oral)
    km_liver_d <- fixed(27600); label("Hepatic hydrolysis Km, d-MPH (ug/L)") # Table 3 Kmliverd = 27,600
    km_liver_l <- fixed(10172); label("Hepatic hydrolysis Km, l-MPH (ug/L)") # Table 3 Kmliverl = 10,172
    vmax_liver_dc <- fixed(38000); label("Hepatic hydrolysis Vmax, d-MPH (ug/h/kg^0.75)") # Table 3 VmaxliverdC = 38,000 (Children)
    vmax_liver_lc <- fixed(90000); label("Hepatic hydrolysis Vmax, l-MPH (ug/h/kg^0.75)") # Table 3 VmaxliverlC = 90,000 (Children)
    kmet_dc <- fixed(0.7); label("Hepatic oxidation clearance, d-MPH (L/h/kg^0.75)") # Table 3 KmetdC = 0.7 (Children)
    kmet_lc <- fixed(0.7); label("Hepatic oxidation clearance, l-MPH (L/h/kg^0.75)") # Table 3 KmetlC = 0.7 (Children)
    ku_ra_dc <- fixed(0.305); label("Urinary excretion clearance, d-RA (L/h/kg^0.75)") # Table 3 Ku_RAdC = 0.305 (Children)
    ku_ra_lc <- fixed(0.168); label("Urinary excretion clearance, l-RA (L/h/kg^0.75)") # Table 3 Ku_RAlC = 0.168 (Children)

    # ---- Residual error (not reported; deterministic PBPK model) ----
    propSd_d <- fixed(0); label("Proportional residual error, d-MPH plasma; not reported (fraction)") # not reported
    propSd_l <- fixed(0); label("Proportional residual error, l-MPH plasma; not reported (fraction)") # not reported
    propSd_rac <- fixed(0); label("Proportional residual error, total MPH plasma; not reported (fraction)") # not reported
  })

  model({
    # ---- Pediatric age- and sex-dependent physiology (Text S3; Eqs 1a-2b; Table 2) ----
    bw075 <- WT^0.75
    bw025 <- WT^0.25

    qc_m <- y0_qc_m + a_qc_m * AGE + b_qc_m * AGE^2 + c_qc_m * AGE^3
    qc_f <- y0_qc_f + a_qc_f * AGE + b_qc_f * AGE^2 + c_qc_f * AGE^3
    qc <- qc_m * (1 - SEXF) + qc_f * SEXF

    qbrain_m <- y0_qbrain_m + a_qbrain_m * AGE + b_qbrain_m * AGE^2 + c_qbrain_m * AGE^3
    qbrain_f <- y0_qbrain_f + a_qbrain_f * AGE + b_qbrain_f * AGE^2 + c_qbrain_f * AGE^3
    qbrain <- qbrain_m * (1 - SEXF) + qbrain_f * SEXF

    vliver_m <- (y0_liver_m + a_liver_m * AGE + b_liver_m * AGE^2 + c_liver_m * AGE^3 +
      d_liver_m * AGE^4 + cov_liver_m * AGE^5) * 0.001
    vliver_f <- (y0_liver_f + a_liver_f * AGE + b_liver_f * AGE^2 + c_liver_f * AGE^3 +
      d_liver_f * AGE^4 + cov_liver_f * AGE^5) * 0.001
    vliver <- vliver_m * (1 - SEXF) + vliver_f * SEXF

    vheart_m <- (y0_heart_m + a_heart_m * AGE + b_heart_m * AGE^2 + c_heart_m * AGE^3 +
      d_heart_m * AGE^4) * 0.001
    vheart_f <- (y0_heart_f + a_heart_f * AGE + b_heart_f * AGE^2 + c_heart_f * AGE^3 +
      d_heart_f * AGE^4 + cov_heart_f * AGE^5) * 0.001
    vheart <- vheart_m * (1 - SEXF) + vheart_f * SEXF

    vbrain_m <- a_brain_m * ((AGE + b_brain_m) / (c_brain_m + d_brain_m * AGE)) * 0.001
    vbrain_f <- a_brain_f * ((AGE + b_brain_f) / (c_brain_f + d_brain_f * AGE)) * 0.001
    vbrain <- vbrain_m * (1 - SEXF) + vbrain_f * SEXF

    vgonad_m <- (y0_gonad_m + a_gonad_m * AGE + b_gonad_m * AGE^2 + c_gonad_m * AGE^3 +
      d_gonad_m * AGE^4) * 0.001
    vgonad_f <- (y0_gonad_f + a_gonad_f * AGE + b_gonad_f * AGE^2 + c_gonad_f * AGE^3) * 0.001
    vgonad <- vgonad_m * (1 - SEXF) + vgonad_f * SEXF

    vplasma_m <- 10^(a_vplasma_m * log10(WT) + b_vplasma_m) * 0.001
    vplasma_f <- 10^(a_vplasma_f * log10(WT) + b_vplasma_f) * 0.001
    vplasma <- vplasma_m * (1 - SEXF) + vplasma_f * SEXF

    # Text S3 acslX TABLE QliverC (piecewise linear, clamped outside 4-15 yr)
    if (AGE <= 8) {
      qliver <- q_liver_age4_8
    } else if (AGE < 9) {
      qliver <- q_liver_age4_8 + (q_liver_age9_12 - q_liver_age4_8) * (AGE - 8)
    } else if (AGE <= 12) {
      qliver <- q_liver_age9_12
    } else if (AGE < 13) {
      qliver <- q_liver_age9_12 + (q_liver_age13_15 - q_liver_age9_12) * (AGE - 12)
    } else {
      qliver <- q_liver_age13_15
    }

    # Text S3 acslX TABLE VfatC (piecewise linear across 6, 10, 14 yr, clamped outside)
    if (AGE <= 6) {
      vfat <- v_fat_age6
    } else if (AGE <= 10) {
      vfat <- v_fat_age6 + (v_fat_age10 - v_fat_age6) * (AGE - 6) / 4
    } else if (AGE <= 14) {
      vfat <- v_fat_age10 + (v_fat_age14 - v_fat_age10) * (AGE - 10) / 4
    } else {
      vfat <- v_fat_age14
    }

    qfat <- (fq_fat * (1 - SEXF) + fq_fat_f * SEXF) * qc
    qgonad <- (fq_gonad * (1 - SEXF) + fq_gonad_f * SEXF) * qc
    qheart <- (fq_heart * (1 - SEXF) + fq_heart_f * SEXF) * qc
    qslow <- fq_slow_total * qc - qfat - qheart
    qrich <- fq_rich_total * qc - qliver - qgonad - qbrain

    vslow <- fvol_slow_total * WT - vfat - vheart
    vrich <- fvol_rich_total * WT - vliver - vplasma - vgonad - vbrain
    vbody <- fvol_body * WT

    # ---- Scaled kinetic parameters (Text S2 DERIVATIVE block) ----
    ge_d <- ge_dc / bw025
    ge_l <- ge_lc / bw025
    k3_d <- k3_dc / bw025
    k3_l <- k3_lc / bw025
    k5_d <- kdeg_gut_dexmethylphenidate * bw075
    k5_l <- kdeg_gut_levomethylphenidate * bw075
    vmax_liver_d <- vmax_liver_dc * bw075
    vmax_liver_l <- vmax_liver_lc * bw075
    ku_ra_d <- ku_ra_dc * bw075
    ku_ra_l <- ku_ra_lc * bw075
    kmet_d <- kmet_dc * bw075
    kmet_l <- kmet_lc * bw075

    # ---- Arterial plasma and tissue venous concentrations (ug/L = ng/mL) ----
    ca_d <- central_d / vplasma
    cv_liver_d <- liver_d / (vliver * p_liver)
    cv_fat_d <- adipose_d / (vfat * p_fat)
    cv_gonad_d <- gonads_d / (vgonad * p_gonad)
    cv_brain_d <- brain_d / (vbrain * p_brain)
    cv_rich_d <- a_rapidly_perfused_d / (vrich * p_rich)
    cv_slow_d <- a_slowly_perfused_d / (vslow * p_slow)
    cv_heart_d <- heart_d / (vheart * p_heart)
    cv_d <- (cv_liver_d * qliver + cv_fat_d * qfat + cv_rich_d * qrich +
      cv_slow_d * qslow + cv_gonad_d * qgonad + cv_brain_d * qbrain +
      cv_heart_d * qheart) / qc

    ca_l <- central_l / vplasma
    cv_liver_l <- liver_l / (vliver * p_liver)
    cv_fat_l <- adipose_l / (vfat * p_fat)
    cv_gonad_l <- gonads_l / (vgonad * p_gonad)
    cv_brain_l <- brain_l / (vbrain * p_brain)
    cv_rich_l <- a_rapidly_perfused_l / (vrich * p_rich)
    cv_slow_l <- a_slowly_perfused_l / (vslow * p_slow)
    cv_heart_l <- heart_l / (vheart * p_heart)
    cv_l <- (cv_liver_l * qliver + cv_fat_l * qfat + cv_rich_l * qrich +
      cv_slow_l * qslow + cv_gonad_l * qgonad + cv_brain_l * qbrain +
      cv_heart_l * qheart) / qc

    # ---- d-MPH ODEs (Text S2) ----
    rge_d <- ge_d * stomach_d
    r3_d <- k3_d * gut_lumen_d
    rx_d <- k5_d * gut_lumen_d
    rmet_ox_d <- kmet_d * cv_liver_d
    rmet_hyd_d <- vmax_liver_d * cv_liver_d / (km_liver_d * (1 + cv_liver_l / km_liver_l) + cv_liver_d)

    d/dt(stomach_d) <- -rge_d
    d/dt(gut_lumen_d) <- rge_d - r3_d - rx_d
    d/dt(central_d) <- qc * (cv_d - ca_d)
    d/dt(adipose_d) <- qfat * (ca_d - cv_fat_d)
    d/dt(gonads_d) <- qgonad * (ca_d - cv_gonad_d)
    d/dt(liver_d) <- qliver * (ca_d - cv_liver_d) + r3_d - rmet_hyd_d - rmet_ox_d
    d/dt(brain_d) <- qbrain * (ca_d - cv_brain_d)
    d/dt(a_rapidly_perfused_d) <- qrich * (ca_d - cv_rich_d)
    d/dt(a_slowly_perfused_d) <- qslow * (ca_d - cv_slow_d)
    d/dt(heart_d) <- qheart * (ca_d - cv_heart_d)

    # ---- d-RA ODEs (Text S2) ----
    c_ra_d <- central_ra_d / vbody
    rur_ra_d <- ku_ra_d * c_ra_d
    d/dt(central_ra_d) <- (rmet_hyd_d + rx_d * f_hydrolysis_gut) * (mw_ra / mw) - rur_ra_d
    d/dt(urine_ra_d) <- rur_ra_d

    # ---- l-MPH ODEs (Text S2) ----
    rge_l <- ge_l * stomach_l
    r3_l <- k3_l * gut_lumen_l
    rx_l <- k5_l * gut_lumen_l
    rmet_ox_l <- kmet_l * cv_liver_l
    rmet_hyd_l <- vmax_liver_l * cv_liver_l / (km_liver_l * (1 + cv_liver_d / km_liver_d) + cv_liver_l)

    d/dt(stomach_l) <- -rge_l
    d/dt(gut_lumen_l) <- rge_l - r3_l - rx_l
    d/dt(central_l) <- qc * (cv_l - ca_l)
    d/dt(adipose_l) <- qfat * (ca_l - cv_fat_l)
    d/dt(gonads_l) <- qgonad * (ca_l - cv_gonad_l)
    d/dt(liver_l) <- qliver * (ca_l - cv_liver_l) + r3_l - rmet_hyd_l - rmet_ox_l
    d/dt(brain_l) <- qbrain * (ca_l - cv_brain_l)
    d/dt(a_rapidly_perfused_l) <- qrich * (ca_l - cv_rich_l)
    d/dt(a_slowly_perfused_l) <- qslow * (ca_l - cv_slow_l)
    d/dt(heart_l) <- qheart * (ca_l - cv_heart_l)

    # ---- l-RA ODEs (Text S2) ----
    c_ra_l <- central_ra_l / vbody
    rur_ra_l <- ku_ra_l * c_ra_l
    d/dt(central_ra_l) <- (rmet_hyd_l + rx_l * f_hydrolysis_gut) * (mw_ra / mw) - rur_ra_l
    d/dt(urine_ra_l) <- rur_ra_l

    # ---- Outputs: mixed venous MPH plasma and systemic RA concentrations (ng/mL) ----
    Cc_d <- cv_d
    Cc_l <- cv_l
    Cc_rac <- Cc_d + Cc_l
    C_ra_d <- c_ra_d
    C_ra_l <- c_ra_l
    C_ra_rac <- C_ra_d + C_ra_l

    Cc_d ~ prop(propSd_d)
    Cc_l ~ prop(propSd_l)
    Cc_rac ~ prop(propSd_rac)
  })
}
