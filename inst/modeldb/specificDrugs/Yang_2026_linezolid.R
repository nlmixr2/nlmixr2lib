Yang_2026_linezolid <- function() {
  description <- "One-compartment population PK model for single-dose oral linezolid (600 mg ZYVOX reference tablet) in 48 healthy Chinese adults from the fasting and fed cohorts of a crossover bioequivalence study (Yang 2026). Absorption is sequential zero- then first-order (Monolix library model oral0_oral1_seqAbs_1cpt_Tk01ka2F1Tlag1VCl): after a lag time Tlag a fraction F0 of the dose enters the central compartment by zero-order input over Tk0, and the remaining 1 - F0 is absorbed first-order (ka) starting when the zero-order input ends (Tlag + Tk0). Linear elimination. Covariates: a high-fat meal on Tlag (0.075 h fasting vs 0.25 h fed), female sex on V/F (43.8 L male vs 32.1 L female), and ABCB1 C1236T (rs1128503) genotype on CL/F (5.00 L/h T/T, 5.77 L/h C/T, 7.36 L/h C/C). Log-normal IIV on Tk0, ka, Tlag, V/F and CL/F; logit-normal IIV on F0; combined additive + proportional residual error."
  reference <- paste(
    "Yang Y, Li Y, Yuan R, et al. (2026). Population Pharmacokinetics of",
    "Linezolid in Healthy Chinese Adults: Absorption Characteristics and",
    "Exploratory ABCB1-Related Variability. Pharmaceutics 18(11):1423.",
    "doi:10.3390/pharmaceutics18111423.",
    sep = " "
  )
  vignette <- "Yang_2026_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # One oral dose is two dose records: the zero-order arm into `central`
  # (rate = -2, duration dur(central)) and the first-order arm into `depot`.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FED_HIGHFAT = list(
      description = "High-fat meal at dosing indicator: 1 = dosed 30 min after a standard high-fat, high-calorie meal (fed cohort); 0 = dosed after an overnight fast of at least 10 h (fasting cohort).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasting cohort)",
      notes = "Yang 2026 Section 2.2. The paper names the covariate 'food status' (fasting/fed); the fed condition was the standard high-fat, high-calorie meal 30 min before dosing, so the high-fat canonical applies. Food status was a property of the cohort (separate fasting and fed cohorts of 24 each), so it is time-fixed per subject. Exponential effect on Tlag only: Tlag = Tlag_fasting * exp(1.199 * FED_HIGHFAT) (Table 4/5). Food effects on F0, Tk0 and ka were eligible during forward inclusion but not retained (Table 3).",
      source_name = "Food"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effect on V/F: V/F = 43.78 * exp(-0.3107 * SEXF), i.e. 32.09 L in females (Yang 2026 Tables 4-5).",
      source_name = "Sex"
    ),
    ABCB1_C1236T_HET = list(
      description = "1 = subject is an ABCB1 C1236T (rs1128503) C/T heterozygote; 0 = otherwise (C/C or T/T).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 in combination with ABCB1_C1236T_MUT = 1, i.e. the T/T genotype (the most frequent genotype, 50% of the cohort, used as reference by Yang 2026).",
      notes = "Yang 2026 three-category C1236T coding (C/C, C/T, T/T) with T/T as reference. Used jointly with ABCB1_C1236T_MUT: C/T is ABCB1_C1236T_HET = 1; C/C is ABCB1_C1236T_HET = 0 and ABCB1_C1236T_MUT = 0. Exponential effect on CL/F: exp(0.1435 * HET + 0.3860 * CC) with CC = 1 - HET - MUT.",
      source_name = "ABCB1 C1236T (C/T)"
    ),
    ABCB1_C1236T_MUT = list(
      description = "1 = subject is ABCB1 C1236T (rs1128503) T/T homozygous variant; 0 = otherwise (C/C or C/T).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 is the Yang 2026 reference genotype (T/T); the C/C stratum is HET = 0 and MUT = 0.",
      notes = "Paired with ABCB1_C1236T_HET. Yang 2026 Table 1 genotype counts: C/C 3 (6.3%), C/T 21 (43.8%), T/T 24 (50.0%). The C/C effect (exp(0.386) = 1.47-fold CL/F) rests on 3 participants.",
      source_name = "ABCB1 C1236T (T/T)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Eligible on V/F in forward-inclusion rounds 1-2 (Yang 2026 Table 3, dOFV 44.12 and 14.17) but not retained after sex on V/F was included. Cohort 61.0 +/- 6.7 kg (Table 1)."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Eligible on V/F in forward-inclusion rounds 1-2 (Yang 2026 Table 3, dOFV 41.28 and 7.50) but not retained. Cohort 42.7 +/- 4.0% (Table 1)."
    ),
    ABCB1_C3435T_HET = list(
      description = "ABCB1 C3435T (rs1045642) C/T heterozygote indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Yang 2026 Section 2.4) but not retained. Cohort C/C 15, C/T 23, T/T 10 (Table 1)."
    ),
    ABCB1_C3435T_MUT = list(
      description = "ABCB1 C3435T (rs1045642) T/T homozygous-variant indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Yang 2026 Section 2.4) but not retained."
    ),
    SNP_ABCG2_RS2231142_HET = list(
      description = "ABCG2 C421A (rs2231142) heterozygote indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Yang 2026 Section 2.4) but not retained. Cohort C/C 22, A/C 23, A/A 3 (Table 1)."
    ),
    SNP_ABCG2_RS2231142_HOM = list(
      description = "ABCG2 C421A (rs2231142) homozygous-variant indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Yang 2026 Section 2.4) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "26.9 +/- 3.1 years (mean +/- SD, Yang 2026 Table 1)",
    age_median = "26.9 years (mean)",
    weight_range = "61.0 +/- 6.7 kg (mean +/- SD, Yang 2026 Table 1)",
    weight_median = "61.0 kg (mean)",
    height_range = "165.2 +/- 8.9 cm (mean +/- SD)",
    bmi_range = "22.3 +/- 1.4 kg/m^2 (mean +/- SD)",
    sex_female_pct = 50,
    race_ethnicity = c(Chinese = 100),
    disease_state = "Healthy adult volunteers (baseline laboratory values within normal ranges).",
    dose_range = "Single oral 600 mg linezolid tablet (ZYVOX reference product) with ~240 mL water; fasting cohort (n = 24, overnight fast >= 10 h) and fed cohort (n = 24, standard high-fat, high-calorie meal 30 min before dosing). Only the reference-product period of the two-period crossover bioequivalence study was modelled.",
    regions = "China (Zhongshan Hospital, Fudan University, Shanghai)",
    genotypes = "ABCB1 C1236T (rs1128503): C/C 3, C/T 21, T/T 24; ABCB1 C3435T (rs1045642): C/C 15, C/T 23, T/T 10; ABCB1 G2677T/A (rs2032582): G/G 12, G/T 15, T/T 12, A/T 6, G/A 3; ABCG2 C421A (rs2231142): C/C 22, A/C 23, A/A 3 (Yang 2026 Table 1).",
    notes = "Sampling pre-dose and 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 12, 24, 36 and 48 h post-dose. 634 post-dose records modelled (12 pre-Tmax BLQ values set to zero, 38 post-Tmax BLQ values excluded; LLOQ 0.02 ug/mL). Estimated in Monolix 2024R1 (SAEM). Screened but not retained: age, weight, height, BMI, serum creatinine, liver enzymes, bilirubin, albumin, total protein, uric acid, glucose, urea, creatine kinase, hematocrit, hemoglobin, blood cell counts, ABCB1 C3435T, ABCB1 G2677T/A and ABCG2 C421A."
  )

  ini({
    # Final estimates: Yang 2026 Table 5 'Final Model Estimate' column (4
    # significant figures); Table 4 prints the same values rounded.
    ld1 <- log(0.3025); label("Duration of the zero-order input Tk0 (h)") # Table 5 Tk0 = 0.3025 (Table 4: 0.30, RSE 18.4%)
    lka <- log(3.256); label("First-order absorption rate constant ka (1/h)") # Table 5 ka = 3.256 (Table 4: 3.26, RSE 21.8%)
    logitfrel <- qlogis(0.2769); label("Logit of the fraction of the dose in the zero-order pathway F0 (unitless)") # Table 5 F0 = 0.2769 (Table 4: 0.28, RSE 17.3%)
    ltlag <- log(0.07544); label("Absorption lag time Tlag, fasting (h)") # Table 5 Tlag fasting = 0.07544 (Table 4: 0.075, RSE 30.1%)
    lvc <- log(43.78); label("Apparent volume of distribution V/F, male (L)") # Table 5 V/F male = 43.78 (Table 4 RSE 2.03%)
    lcl <- log(5.001); label("Apparent oral clearance CL/F, ABCB1 C1236T T/T (L/h)") # Table 5 CL/F = 5.001 (Table 4: 5.00, RSE 3.78%)

    cov_fed_highfat_tlag <- 1.199; label("Exponential effect of a high-fat meal on Tlag (unitless)") # Table 5 Food on Tlag = 1.199 (Table 4: 1.20, RSE 28.4%); 0.07544 * exp(1.199) = 0.250 h = Table 4 'Tlag, fed' 0.25
    cov_sexf_vc <- -0.3107; label("Exponential effect of female sex on V/F (unitless)") # Table 5 Sex (female) on V/F = -0.3107 (Table 4: -0.31, RSE 9.41%); 43.78 * exp(-0.3107) = 32.09 L = Table 4 'V/F, female'
    cov_abcb1_c1236t_het_cl <- 0.1435; label("Exponential effect of ABCB1 C1236T C/T on CL/F (unitless)") # Table 5 C1236T (C/T) on CL/F = 0.1435 (Table 4: 0.14, RSE 38.5%); 5.001 * exp(0.1435) = 5.77 L/h = Table 4 'CL/F, C/T'
    cov_abcb1_c1236t_cc_cl <- 0.3860; label("Exponential effect of ABCB1 C1236T C/C on CL/F (unitless)") # Table 5 C1236T (C/C) on CL/F = 0.3860 (Table 4: 0.39, RSE 29.3%); 5.001 * exp(0.386) = 7.36 L/h = Table 4 'CL/F, C/C'

    # IIV: Table 5 reports omega as the SD of the random effect; variance =
    # omega^2. Table 4 prints the log-normal ones as CV% = sqrt(exp(omega^2) - 1)
    # (0.9273 -> 116.7%, 1.316 -> 215.7%, 0.8824 -> 108.6%, 0.09026 -> 9.04%,
    # 0.1828 -> 18.4%), which confirms the SD reading. F0 is logit-normal.
    etald1 ~ 0.85988529 # Table 5 omega Tk0 = 0.9273; 0.9273^2
    etalka ~ 1.731856 # Table 5 omega ka = 1.316; 1.316^2
    etalogitfrel ~ 1.183744 # Table 5 omega F0 = 1.088 (logit scale); 1.088^2
    etaltlag ~ 0.77862976 # Table 5 omega Tlag = 0.8824; 0.8824^2
    etalvc ~ 0.0081468676 # Table 5 omega V/F = 0.09026; 0.09026^2
    etalcl ~ 0.03341584 # Table 5 omega CL/F = 0.1828; 0.1828^2

    # Residual error: Monolix combined2, Y = f + sqrt(a^2 + b^2 f^2) * eps.
    addSd <- 0.07540; label("Additive residual error (ug/mL)") # Table 5 a = 0.07540 (Table 4: 0.075, RSE 7.91%)
    propSd <- 0.07173; label("Proportional residual error (fraction)") # Table 5 b = 0.07173 (Table 4: 0.072, RSE 4.20%)
  })

  model({
    # C1236T C/C indicator from the paired HET / MUT indicators (T/T reference).
    abcb1_c1236t_cc <- 1 - ABCB1_C1236T_HET - ABCB1_C1236T_MUT

    d1 <- exp(ld1 + etald1)
    ka <- exp(lka + etalka)
    logitfrel_ind <- logitfrel + etalogitfrel
    frel <- expit(logitfrel_ind)
    tlag <- exp(ltlag + cov_fed_highfat_tlag * FED_HIGHFAT + etaltlag)
    vc <- exp(lvc + cov_sexf_vc * SEXF + etalvc)
    cl <- exp(lcl + cov_abcb1_c1236t_het_cl * ABCB1_C1236T_HET + cov_abcb1_c1236t_cc_cl * abcb1_c1236t_cc + etalcl)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Sequential zero- to first-order absorption (Monolix
    # oral0_oral1_seqAbs; Yang 2026 Section 2.5 and Scheme 1). Each oral dose
    # is entered twice at the same time with the full amount: once into
    # `central` with rate = -2 (zero-order arm) and once into `depot`
    # (first-order arm). The zero-order arm carries fraction F0 over Tk0
    # starting at Tlag; the first-order arm carries 1 - F0 and starts when
    # the zero-order input ends, Tlag2 = Tlag + Tk0 (Section 2.5: the
    # rejected variant adds diffTlag2 to Tlag + Tk0).
    f(central) <- frel
    dur(central) <- d1
    alag(central) <- tlag
    f(depot) <- 1 - frel
    alag(depot) <- tlag + d1

    # Dose in mg, V/F in L: central / vc is mg/L = ug/mL, the assay units.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
