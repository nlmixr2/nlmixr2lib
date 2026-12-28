Chen_2022_omeprazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral enteric-coated omeprazole",
    "(20 mg) in Chinese adults with obesity studied before and after",
    "laparoscopic sleeve gastrectomy (LSG) (Chen 2022). Absorption runs",
    "through a chain of 12 transit compartments (ktr = 13 / MTT) into the",
    "central compartment; elimination is linear. The mean transit time is",
    "1.91 h before surgery and is shortened to 0.27-fold 7 days and 0.45-fold",
    "1 month after LSG. Apparent clearance (16.7 L/h for CYP2C19 normal",
    "metabolizers with normal liver function) is 0.80-fold in CYP2C19",
    "intermediate and 0.34-fold in poor metabolizers and 0.60-fold with mild",
    "liver dysfunction. Exponential inter-individual variability on MTT and",
    "CL/F, inter-occasion (per-visit) variability on CL/F, and proportional",
    "residual error."
  )
  reference <- paste(
    "Chen K, Luo P, Zhu S, Lin Y, Yang N, Huang S, Ding Q, Zhu L, Pei Q",
    "(2022). Effect of laparoscopic sleeve gastrectomy on the",
    "pharmacokinetics of oral omeprazole using a population approach.",
    "Pharmaceutics 14(10):1986. doi:10.3390/pharmaceutics14101986.",
    sep = " "
  )
  vignette <- "Chen_2022_omeprazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit9 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit10 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit11 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    transit12 = list(analyte = "omeprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "omeprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Study visit (occasion): 1 = before surgery, 2 = 7 days after LSG, 3 = 1 month after LSG",
      units = "(count)",
      type = "categorical",
      reference_category = "1 (before surgery; the typical MTT of 1.91 h)",
      notes = paste(
        "Source column VISIT (supplement NONMEM code). The visit is both",
        "the occasion of the inter-occasion variability on CL/F",
        "(IOVCL = VISIT1*ETA(3) + VISIT2*ETA(4) + VISIT3*ETA(5)) and a",
        "categorical covariate on MTT (IF(VISIT.EQ.2) MTT = THETA(2)*MTT;",
        "IF(VISIT.EQ.3) MTT = THETA(3)*MTT), so OCC carries the surgical",
        "state as well as the occasion and must take only the values 1, 2",
        "or 3. Visit 1: single 20 mg dose 2-3 days before surgery; visit 2:",
        "single 20 mg dose 7 days after LSG; visit 3: once-daily 20 mg at",
        "steady state 1 month after LSG (Methods 2.2). 62 / 41 / 20",
        "patients sampled at visits 1 / 2 / 3."
      ),
      source_name = "VISIT"
    ),
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP2C19 normal metabolizer when CYP2C19_PM is also 0)",
      notes = paste(
        "Source column CYP coded 1 = NM, 2 = IM, 3 = PM (NONMEM code",
        "IF(CYP.EQ.2) CL = THETA(5)*CL); CYP2C19_IM = (CYP == 2).",
        "Phenotype assigned from CYP2C19*2 (rs4244285), *3 (rs4986893) and",
        "*17 (rs12248560) genotypes per the updated CPIC guideline",
        "(Methods 2.1). Cohort 26 NM / 27 IM / 9 PM (Results 3.1)."
      ),
      source_name = "CYP"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP2C19 normal metabolizer when CYP2C19_IM is also 0)",
      notes = paste(
        "Source column CYP coded 1 = NM, 2 = IM, 3 = PM (NONMEM code",
        "IF(CYP.EQ.3) CL = THETA(6)*CL); CYP2C19_PM = (CYP == 3). Mutually",
        "exclusive with CYP2C19_IM."
      ),
      source_name = "CYP"
    ),
    HEPIMP_MILD = list(
      description = "Mild liver dysfunction indicator (1 = mild dysfunction, 0 = normal liver function)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal liver function)",
      notes = paste(
        "Source column LF coded 1 = normal liver function, 2 = mild liver",
        "dysfunction (NONMEM code IF(LF.EQ.2) CL = THETA(7)*CL);",
        "HEPIMP_MILD = LF - 1. Chen 2022 Methods 2.1 defines mild liver",
        "dysfunction as total bilirubin > 1-1.5 x ULN, or ALT > ULN, or",
        "AST > ULN (ULN 20.5 umol/L, 40 U/L and 35 U/L), which adds the ALT",
        "criterion to the NCI ODWG mild category. Patients with worse than",
        "mild dysfunction were not enrolled. Assessed per visit; 56.5% /",
        "85.4% / 65% had mild dysfunction at visits 1 / 2 / 3 (Table 1)."
      ),
      source_name = "LF"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a power function normalised to 70 kg (Eq. 1) and not retained (Results 3.2). Lean, ideal and adjusted body weight and BMI were also screened and not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a power function centred at the median (Eq. 1) and not retained (Results 3.2)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened and not retained (Results 3.2; Discussion notes no gender effect)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 62L,
    n_studies = 1L,
    n_observations = 331L,
    age_range = "median 31 years (Q1-Q3 27-35) at visit 1",
    weight_range = "median 110.8 kg (Q1-Q3 91-127) at visit 1",
    bmi_range = "median 40.3 kg/m^2 (range 30-72.8) at visit 1",
    sex_female_pct = 69,
    race_ethnicity = "Chinese",
    disease_state = "Adults with obesity (BMI >= 30 kg/m^2) undergoing laparoscopic sleeve gastrectomy, with normal liver function or mild liver dysfunction",
    dose_range = "20 mg oral enteric-coated omeprazole capsule: single fasting dose before surgery and 7 days after LSG; once daily at steady state 1 month after LSG",
    regions = "China (Third Xiangya Hospital of Central South University, Changsha)",
    cyp2c19_phenotypes = "26 normal, 27 intermediate, 9 poor metabolizers (CPIC)",
    notes = paste(
      "Prospective study (ChiCTR2100046578). 62 patients sampled before",
      "surgery (190 concentrations), 41 at 7 days after LSG (101) and 20 at",
      "1 month after LSG (40); samples at about 1, 2, 4, 6, 8 and 9 h after",
      "the dose, typically 2-3 per patient per visit. LC-MS/MS, LLOQ",
      "1 ng/mL. NONMEM 7.5, FOCE-I. Demographics from Table 1."
    )
  )

  ini({
    # Final estimates from Chen 2022 Table 2; structure from the supplement
    # NONMEM code ($PK / $ERROR, ADVAN5).
    lmtt <- log(1.91); label("Mean transit time before surgery, visit 1 (h)") # Table 2 'MTT for visit 1 (h)' = 1.91 (RSE 6%)
    lcl <- log(16.7); label("Apparent clearance CL/F, CYP2C19 normal metabolizer with normal liver function (L/h)") # Table 2 'CL/F for normal metabolizers with normal liver function (L/h)' = 16.7 (RSE 14.9%)
    lvc <- log(22.1); label("Apparent volume of distribution Vd/F (L)") # Table 2 'Vd/F (L)' = 22.1 (RSE 5.5%)

    cov_occ2_mtt <- 0.27; label("MTT ratio 7 days after LSG (visit 2) vs before surgery (unitless)") # Table 2 'MTT ratio for visit 2: visit 1 (theta1)' = 0.27 (RSE 11.4%)
    cov_occ3_mtt <- 0.45; label("MTT ratio 1 month after LSG (visit 3) vs before surgery (unitless)") # Table 2 'MTT ratio for visit 3: visit 1 (theta2)' = 0.45 (RSE 7.6%)
    cov_cyp2c19_im_cl <- 0.8; label("CL/F ratio for CYP2C19 intermediate vs normal metabolizers (unitless)") # Table 2 'CL/F ratio for CYP2C19 intermediate metabolizers: normal metabolizers (theta3)' = 0.8 (RSE 12.4%)
    cov_cyp2c19_pm_cl <- 0.34; label("CL/F ratio for CYP2C19 poor vs normal metabolizers (unitless)") # Table 2 'CL/F ratio for CYP2C19 poor metabolizers: normal metabolizers (theta4)' = 0.34 (RSE 17.8%)
    cov_hepimp_mild_cl <- 0.6; label("CL/F ratio for mild liver dysfunction vs normal liver function (unitless)") # Table 2 'CL/F ratio for mild liver dysfunction: normal liver function (theta5)' = 0.6 (RSE 11.6%)

    # Inter-individual variability (exponential); no IIV on Vd/F (Results 3.2).
    etalmtt ~ 0.16 # Table 2 'omega2 MTT' = 0.16 (RSE 19.7%)
    etalcl ~ 0.16 # Table 2 'omega2 CL/F' = 0.16 (RSE 22.8%)

    # Inter-occasion variability on CL/F, one eta per visit (NONMEM ETA(3),
    # ETA(4), ETA(5)); Table 2 prints a single variance, so visits 2 and 3
    # share it (NONMEM $OMEGA BLOCK(1) SAME).
    etaiov_lcl_1 ~ 0.05 # Table 2 'IOV on CL/F' = 0.05 (RSE 39.3%)
    etaiov_lcl_2 ~ fixed(0.05) # Table 2 'IOV on CL/F' = 0.05, shared with visit 1
    etaiov_lcl_3 ~ fixed(0.05) # Table 2 'IOV on CL/F' = 0.05, shared with visit 1

    propSd <- sqrt(0.175); label("Proportional residual error (fraction)") # Table 2 'sigma2 Proportional error' = 0.175 (variance; SD 0.418, the 41.8% of Results 3.2)
  })

  model({
    # Visit indicators (NONMEM VISIT1 / VISIT2 / VISIT3)
    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)

    # Mean transit time with the visit (surgical state) effect
    mtt <- exp(lmtt + etalmtt) * cov_occ2_mtt^occ2 * cov_occ3_mtt^occ3

    # Apparent clearance with inter-occasion variability and covariates
    iov_cl <- occ1 * etaiov_lcl_1 + occ2 * etaiov_lcl_2 + occ3 * etaiov_lcl_3
    cl <- exp(lcl + etalcl + iov_cl) *
      cov_cyp2c19_im_cl^CYP2C19_IM *
      cov_cyp2c19_pm_cl^CYP2C19_PM *
      cov_hepimp_mild_cl^HEPIMP_MILD
    vc <- exp(lvc)

    # 12 transit compartments between the dose and central; the dosing
    # compartment counts as a stage, so ktr = (ntr + 1) / mtt (NONMEM NT = 12,
    # KTR = (NT + 1) / MTT)
    ntr <- 12
    ktr <- (ntr + 1) / mtt
    kel <- cl / vc

    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * (depot - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(transit4) <- ktr * (transit3 - transit4)
    d/dt(transit5) <- ktr * (transit4 - transit5)
    d/dt(transit6) <- ktr * (transit5 - transit6)
    d/dt(transit7) <- ktr * (transit6 - transit7)
    d/dt(transit8) <- ktr * (transit7 - transit8)
    d/dt(transit9) <- ktr * (transit8 - transit9)
    d/dt(transit10) <- ktr * (transit9 - transit10)
    d/dt(transit11) <- ktr * (transit10 - transit11)
    d/dt(transit12) <- ktr * (transit11 - transit12)
    d/dt(central) <- ktr * transit12 - kel * central

    # mg / L -> ng/mL (NONMEM S2 = V / 1000)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
