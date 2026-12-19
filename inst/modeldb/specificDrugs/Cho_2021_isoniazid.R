Cho_2021_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model with absorption lag time and",
    "sequential zero-order and first-order absorption for oral isoniazid",
    "in Korean adult patients with tuberculosis (Cho 2021). Allometric",
    "scaling by lean body weight (reference 50 kg; fixed exponents 0.75",
    "on CL/F and 1 on Vc/F) and proportional CL/F shifts for trimodal",
    "NAT2 acetylator phenotype (rapid reference, intermediate, slow)."
  )
  reference <- paste(
    "Cho YS, Jang TW, Kim HJ, Oh JY, Lee HK, Park HK, Ghim JL, Long NP,",
    "Park Y, Choi YK, Phuong NTT, Shin JG; Center for Personalized",
    "Precision Medicine of Tuberculosis (2021). Isoniazid population",
    "pharmacokinetics and dose recommendation for Korean patients with",
    "tuberculosis based on target attainment analysis. J Clin Pharmacol",
    "61(12):1567-1578. doi:10.1002/jcph.1931"
  )
  vignette <- "Cho_2021_isoniazid"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte  = "isoniazid",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "isoniazid",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte  = "isoniazid",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    LBM = list(
      description        = "Lean body mass (lean body weight)",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Allometric scaling applied a priori to CL/F (exponent 0.75) and",
        "Vc/F (exponent 1) using reference lean body weight 50 kg (Table 2",
        "footnote, p. 1572; Methods, p. 1569). Q/F and Vp/F are not",
        "allometrically scaled. Cohort median LBW was 47.8 kg (range",
        "23.1-74.0 kg; mean 47.8, SD 7.8 kg; Results p. 1570, Table 1",
        "p. 1571). The paper does not state which body-composition formula",
        "(e.g., James, Boer, Hume, or Janmahasatian) was used to compute",
        "LBW from weight, height, and sex."
      ),
      source_name        = "LBW"
    ),
    NAT2_RAPID = list(
      description        = paste(
        "NAT2 rapid acetylator phenotype indicator (1 = rapid acetylator,",
        "0 = intermediate or slow). Paired with NAT2_SLOW; the joint state",
        "NAT2_RAPID = 0, NAT2_SLOW = 0 denotes an intermediate acetylator."
      ),
      units              = "(binary)",
      type               = "binary",
      reference_category = paste(
        "1 (rapid acetylator) is the reference level of the source paper's",
        "CL/F covariate model (lcl is the rapid-acetylator CL/F at 50 kg LBM)."
      ),
      notes              = paste(
        "NAT2 phenotype classified via NAT2PRED from six SNPs (c.191G>A,",
        "c.282C>T, c.341T>C, c.590G>A, c.803A>G, c.857G>A; Methods p. 1569).",
        "Cohort distribution (Table 1, p. 1571): 184 rapid (40.5%),",
        "212 intermediate (46.7%), 53 slow (11.7%), and 5 unknown (1.1%)."
      ),
      source_name        = "NAT2"
    ),
    NAT2_SLOW = list(
      description        = paste(
        "NAT2 slow acetylator phenotype indicator (1 = slow acetylator,",
        "0 = intermediate or rapid). Paired with NAT2_RAPID; the joint",
        "state NAT2_RAPID = 0, NAT2_SLOW = 0 denotes an intermediate",
        "acetylator."
      ),
      units              = "(binary)",
      type               = "binary",
      reference_category = paste(
        "0; rapid acetylator (NAT2_RAPID = 1, NAT2_SLOW = 0) is the",
        "reference level of the source paper's CL/F covariate model."
      ),
      notes              = paste(
        "Same NAT2PRED phenotyping as NAT2_RAPID. Carries theta3 = -0.646",
        "proportional shift in CL/F relative to rapid acetylators (Table 2,",
        "p. 1572), reducing typical CL/F from 22.2 to 7.86 L/h (7.9 L/h)."
      ),
      source_name        = "NAT2"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description        = "Total body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Evaluated against lean body weight for a priori allometric scaling",
        "of CL/F and Vc/F; lean body weight was selected based on OFV",
        "(Results p. 1570). Cohort median 58.8 kg (range 28.8-189.6 kg;",
        "mean 60.0, SD 11.7 kg; Table 1 p. 1571)."
      )
    ),
    AGE = list(
      description        = "Patient age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened in stepwise covariate modeling (P < 0.01 forward,",
        "P > 0.005 backward) and not retained (Methods p. 1569, Results",
        "p. 1570). Cohort median 58 years (range 19-96; mean 55.4, SD 17.4)."
      )
    ),
    SEXF = list(
      description        = "Biological sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = paste(
        "Screened in stepwise covariate modeling and not retained (Methods",
        "p. 1569, Results p. 1570). Cohort: 32.8% female (149/454), 66.7%",
        "male (303/454), 0.5% unknown (2/454; Table 1 p. 1571)."
      )
    ),
    ALB = list(
      description        = "Serum albumin",
      units              = "g/dL",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened in stepwise covariate modeling and not retained (Methods",
        "p. 1569, Results p. 1570). Cohort mean 4.1 (SD 0.6) g/dL (Table 1)."
      )
    ),
    TBILI = list(
      description        = "Total bilirubin",
      units              = "mg/dL",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened in stepwise covariate modeling and not retained (Methods",
        "p. 1569, Results p. 1570). Cohort mean 0.6 (SD 0.3) mg/dL (Table 1)."
      )
    ),
    FED = list(
      description        = "Food intake status at dosing (1 = fed, 0 = fasting)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (fasting)",
      notes              = paste(
        "Screened in stepwise covariate modeling and not retained (Methods",
        "p. 1569, Results p. 1570). Cohort: 86.6% fasting (393/454), 8.6%",
        "food intake (39/454), 4.8% unknown (22/454; Table 1 p. 1571)."
      )
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 454L,
    n_studies      = 1L,
    age_range      = "19-96 years",
    age_median     = "58 years",
    weight_range   = "28.8-189.6 kg",
    weight_median  = "58.8 kg",
    lbm_range      = "23.1-74.0 kg",
    lbm_median     = "47.8 kg",
    sex_female_pct = 32.8,
    race_ethnicity = c(Korean = 100),
    disease_state  = "tuberculosis (active TB receiving first-line anti-TB therapy)",
    dose_range     = "100-400 mg oral once daily (100, 200, 225, 250, 300, or 400 mg; 96.5% received 300 mg QD)",
    regions        = "South Korea (13 clinical centers)",
    nat2_phenotype = c(Rapid = 40.5, Intermediate = 46.7, Slow = 11.7, Unknown = 1.1),
    notes          = paste(
      "Multicenter prospective cohort (cPMTb) across 13 clinical centers in",
      "South Korea; 477 plasma samples from 454 TB patients randomly split",
      "4:1 into establishment/training (n = 363) and external validation/test",
      "(n = 91) groups (Table 1, p. 1571; Results, p. 1570). Eligibility",
      "stated >= 21 years (Methods p. 1568) while observed range was 19-96",
      "years (Results p. 1570). Samples were drawn after > 2 weeks of daily",
      "dosing (sparse random outpatient samples; predose and 1, 2, 5 h in",
      "hospitalized patients); LC-MS/MS linear range 0.1-5.0 mg/L. Anti-TB",
      "regimens were HREZ (53.9%), HRE (20.5%), HR (14.9%), and others",
      "(10.7%); diabetes mellitus status (Table 1: 84.4% Yes, 15.2% No,",
      "0.4% Unknown) and regimen were screened and not retained. The paper",
      "does not state how the 5 patients with unknown NAT2 phenotype (1.1%)",
      "were handled in the covariate model."
    )
  )

  ini({
    # Structural PK parameters -- typical values for NAT2 rapid acetylator at LBM 50 kg (Table 2, p. 1572)
    lcl   <- log(22.2);        label("Apparent oral clearance CL/F, NAT2 rapid acetylator at LBM 50 kg (L/h)") # Table 2, p. 1572: theta1 = 22.2 L/h (RSE 0.62%; bootstrap median 21.8, 90% CI 20.0-24.0)
    lvc   <- log(16.5);        label("Apparent central volume of distribution Vc/F at LBM 50 kg (L)")          # Table 2, p. 1572: theta4 = 16.5 L (RSE 26.8%; bootstrap median 16.1, 90% CI 14.0-18.0)
    lq    <- log(18.4);        label("Apparent intercompartmental clearance Q/F (L/h)")                        # Table 2, p. 1572: theta5 = 18.4 L/h (RSE 0.12%; bootstrap median 18.4, 90% CI 18.3-18.5)
    lvp   <- log(36.8);        label("Apparent peripheral volume of distribution Vp/F (L)")                    # Table 2, p. 1572: theta6 = 36.8 L (RSE 0.82%; bootstrap median 36.5, 90% CI 35.8-37.8)
    lka   <- log(1.21);        label("First-order absorption rate constant ka (1/h)")                          # Table 2, p. 1572: theta7 = 1.21 1/h (RSE 5.0%; bootstrap median 1.27, 90% CI 0.84-1.85)
    ltlag <- fixed(log(0.02)); label("Absorption lag time Alag (h)")                                           # Table 2, p. 1572: theta8 = 0.02 h (FIX)
    ld1   <- log(0.47);        label("Zero-order absorption duration D0 into depot (h)")                       # Table 2, p. 1572: theta9 = 0.47 h (RSE 1.0%; bootstrap median 0.49, 90% CI 0.42-0.52)

    # Allometric scaling exponents (a priori Anderson and Holford; Methods p. 1569; Table 2 footnote p. 1572)
    e_lbm_cl <- fixed(0.75); label("Allometric exponent of lean body weight on CL/F (unitless)") # Methods p. 1569: fixed a priori at 0.75 on CL/F
    e_lbm_vc <- fixed(1);    label("Allometric exponent of lean body weight on Vc/F (unitless)") # Methods p. 1569: fixed a priori at 1 on Vc/F

    # NAT2 acetylator phenotype covariate effects on CL/F (Equation 2, p. 1569; Table 2, p. 1572)
    e_nat2_int_cl  <- -0.274; label("Proportional shift in CL/F, NAT2 intermediate vs rapid acetylator (unitless)") # Table 2, p. 1572: theta2 = -0.274 (RSE 12.4%; bootstrap median -0.274, 90% CI -0.353 to -0.171)
    e_nat2_slow_cl <- -0.646; label("Proportional shift in CL/F, NAT2 slow vs rapid acetylator (unitless)")         # Table 2, p. 1572: theta3 = -0.646 (RSE 2.2%; bootstrap median -0.642, 90% CI -0.703 to -0.579)

    # Interindividual variability -- diagonal omega^2 variances (Table 2, p. 1572)
    etalcl   ~ 0.14         # Table 2, p. 1572: 'omega^2, CL/F' = 0.14 (RSE 0.155%; bootstrap median 0.14, 90% CI 0.00002-0.25)
    etalvc   ~ fixed(0.03)  # Table 2, p. 1572: 'omega^2, Vc/F' = 0.03 (FIX)
    etalvp   ~ fixed(0.15)  # Table 2, p. 1572: 'omega^2, Vp/F' = 0.15 (FIX)
    etalka   ~ fixed(0.60)  # Table 2, p. 1572: 'omega^2, ka' = 0.60 (FIX)
    etaltlag ~ fixed(0.22)  # Table 2, p. 1572: 'omega^2, Alag' = 0.22 (FIX)
    etald1   ~ fixed(0.2)   # Table 2, p. 1572: 'omega^2, D0' = 0.2 (FIX)

    # Combined residual variability (Table 2, p. 1572)
    propSd <- 0.292; label("Proportional residual error SD (fraction)") # Table 2, p. 1572: Proportional = 0.292 (RSE 0.345%; bootstrap median 0.281, 90% CI 0.122-0.487)
    addSd  <- 0.134; label("Additive residual error SD (ug/mL)")        # Table 2, p. 1572: Additive = 0.134 ug/mL (RSE 0.631%; bootstrap median 0.119, 90% CI 0.004-0.176)
  })

  model({
    # 1. NAT2 acetylator phenotype multiplier on CL/F (Equation 2, p. 1569; Table 2, p. 1572)
    # Rapid acetylator (NAT2_RAPID = 1, NAT2_SLOW = 0) is the reference group.
    # Intermediate acetylator is the joint state (NAT2_RAPID = 0, NAT2_SLOW = 0).
    nat2_int <- (1 - NAT2_RAPID) * (1 - NAT2_SLOW)
    nat2_cl  <- 1 + e_nat2_int_cl * nat2_int + e_nat2_slow_cl * NAT2_SLOW

    # 2. Individual PK parameters (allometric scaling by LBM/50 on CL/F and Vc/F only)
    cl   <- exp(lcl + etalcl) * nat2_cl * (LBM / 50)^e_lbm_cl
    vc   <- exp(lvc + etalvc) * (LBM / 50)^e_lbm_vc
    q    <- exp(lq)
    vp   <- exp(lvp + etalvp)
    ka   <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    d1   <- exp(ld1 + etald1)

    # 3. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with sequential zero-order and first-order absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Absorption lag time and zero-order input duration into depot
    # Dose records must set rate = -2 so rxode2 applies the modeled duration d1.
    alag(depot) <- tlag
    dur(depot)  <- d1

    # 6. Plasma concentration (mg / L == ug/mL) and combined residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
