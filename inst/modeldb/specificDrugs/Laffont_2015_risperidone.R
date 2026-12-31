Laffont_2015_risperidone <- function() {
  description <- paste(
    "Joint population pharmacokinetic model for risperidone and its active",
    "metabolite 9-hydroxyrisperidone following single and once-monthly",
    "subcutaneous injections of RBP-7000 (ATRIGEL sustained-release",
    "formulation of risperidone) in 90 clinically stable adults with",
    "schizophrenia (Laffont 2015). Absorption from the SC depot splits into",
    "a fast first-order pathway (ka1) directly to the risperidone central",
    "compartment and a slow pathway (ka2) through a 5-compartment transit",
    "chain (rate constant ktr) mimicking release from the solidified ATRIGEL",
    "implant. Risperidone follows two-compartment disposition with parallel",
    "conversion to 9-hydroxyrisperidone (kr9) and non-metabolite elimination",
    "(krel); 9-hydroxyrisperidone follows one-compartment disposition with",
    "apparent volume V, while risperidone apparent central volume is V * SF",
    "sharing the same inter-individual random effect. Higher BMI attenuates",
    "ka1 exponentially (reference median 29.2 kg/m^2), and Black race",
    "approximately doubles ka2 relative to non-Black subjects. Active moiety",
    "(AM = Cc + Cc_9oh * 410/426) drives a published fixed Emax dopamine D2",
    "receptor occupancy layer (ROmax = 100%, Kd = 10.1 ng/mL).",
    sep = " "
  )
  reference <- paste(
    "Laffont CM, Gomeni R, Zheng B, Heidbreder C, Fudala PJ, Nasser AF (2015).",
    "Population Pharmacokinetic Modeling and Simulation to Guide Dose",
    "Selection for RBP-7000, A New Sustained-Release Formulation of",
    "Risperidone. Journal of Clinical Pharmacology 55(1):93-103.",
    "doi:10.1002/jcph.366.",
    sep = " "
  )
  vignette <- "Laffont_2015_risperidone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit5 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "risperidone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_9oh = list(
      analyte = "9-hydroxyrisperidone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BMI = list(
      description = "Body mass index at baseline",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centered at the dataset median of 29.2 kg/m^2 (Table 2 footnote;",
        "mean 28.5 kg/m^2, SD 3.9 kg/m^2 in Table 1). Exponentially attenuates",
        "the fast SC absorption rate ka1: ka1tv = theta1 * exp(-theta2 *",
        "(BMI - 29.2))."
      ),
      source_name = "BMI"
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black: White 18.9% and Others 2.2% pooled)",
      notes = paste(
        "1 = Black or African American (78.9% of cohort, Table 1), 0 = Others",
        "(White 18.9% and Others 2.2%). Table 2 estimates separate slow",
        "absorption rates ka2 for Blacks (0.0513 1/h) and Others (0.0258 1/h),",
        "encoded here as reference lka_slow = log(0.0258) plus log-ratio",
        "cov_race_black_ka_slow = log(0.0513 / 0.0258)."
      ),
      source_name = "Race (Blacks vs Others)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in covariate analysis (Methods p. 95; mean 87.8 kg, SD 14.3 kg in Table 1) but not retained in the final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in covariate analysis (Methods p. 95; mean 42.8 years, SD 9.8 years in Table 1) but not retained in the final model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate analysis (Methods p. 95; 27.8% female, 72.2% male in Table 1) but not retained in the final model."
    ),
    CYP2D6_PM = list(
      description = "CYP2D6 poor-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      notes = "Preliminary EBE screening suggested lower kr9 in CYP2D6 poor metabolizers (3.3% of cohort, n = 3; Table 1), but sample size was too small for formal NONMEM testing (Discussion p. 100)."
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate analysis (23.3% of cohort, Table 1); no significant difference versus extensive metabolizers (Discussion p. 100)."
    ),
    CYP2D6_UM = list(
      description = "CYP2D6 ultrarapid-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      notes = "Preliminary EBE screening suggested higher kr9 in CYP2D6 ultrarapid metabolizers (3.3% of cohort, n = 3; Table 1), but sample size was too small for formal NONMEM testing (Discussion p. 100)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 90L,
    n_studies = 2L,
    age_range = "mean 42.8 years (SD 9.8 years); Table 1",
    weight_range = "mean 87.8 kg (SD 14.3 kg); Table 1",
    bmi_range = "mean 28.5 kg/m^2 (SD 3.9 kg/m^2); median 29.2 kg/m^2 (Table 1 and Table 2 footnote)",
    sex_female_pct = 27.8,
    race_ethnicity = c(
      `Black or African American` = 78.9,
      White = 18.9,
      Others = 2.2
    ),
    cyp2d6_phenotype = c(
      `Poor metabolizers` = 3.3,
      `Intermediate metabolizers` = 23.3,
      `Extensive metabolizers` = 70.0,
      `Ultrarapid metabolizers` = 3.3
    ),
    disease_state = "Clinically stable adults with schizophrenia",
    dose_range = paste(
      "60, 90, or 120 mg RBP-7000 SC in the abdomen: single ascending dose",
      "(Phase I, n = 45, 15 per dose, sampled through Day 85) and multiple",
      "ascending dose (Phase IIa, n = 45, 15 per dose, 3 monthly SC injections",
      "on Days 1, 29, and 57 after 7-day oral risperidone pretreatment at",
      "2, 3, or 4 mg/day)."
    ),
    notes = paste(
      "7568 total PK observations (3724 risperidone + 3844 9-hydroxyrisperidone);",
      "3.5% BLQ (<0.1 ng/mL) excluded. RBP-7000 dose level was also tested as",
      "a covariate and not retained. Estimated in NONMEM 7.2 with FOCE-I.",
      "Demographics from Table 1 (p. 96)."
    )
  )

  ini({
    # ---------------- Structural PK parameters (Table 2, p. 97) -------------
    lka_fast <- log(0.0151); label("Fast SC absorption rate constant ka1 at median BMI 29.2 kg/m^2 (1/h)") # Table 2: ka1 (theta1) = 0.0151 1/h (RSE 11%)
    cov_bmi_ka_fast <- 0.0803; label("Exponential BMI attenuation slope theta2 on ka1 (m^2/kg)") # Table 2: BMI on ka1 (theta2) = 0.0803 (RSE 18%); ka1tv = theta1 * exp(-theta2 * (BMI - 29.2))
    lka_slow <- log(0.0258); label("Slow SC transit-entry absorption rate constant ka2 in non-Black subjects (1/h)") # Table 2: ka2, Others = 0.0258 1/h (RSE 16%)
    cov_race_black_ka_slow <- log(0.0513 / 0.0258); label("Log-ratio effect of Black race on slow SC absorption rate ka2 (unitless)") # Table 2: ka2, Blacks = 0.0513 1/h (RSE 11%) vs ka2, Others = 0.0258 1/h (RSE 16%)
    lktr <- log(0.0283); label("Transit rate constant ktr through the 5-compartment ATRIGEL chain (1/h)") # Table 2: ktr = 0.0283 1/h (RSE 7.1%)

    # Table 2 footnote: apparent volume of distribution is V*SF for risperidone
    # and V for 9-hydroxyrisperidone, with V = 125 L (IIV 27%) and SF = 3.65
    # (no IIV). Encoding lvc_9oh = log(125) and lvc = log(125 * 3.65) with the
    # shared random effect etalvc_9oh is an exact 1-to-1 reparameterization.
    lvc_9oh <- log(125); label("Apparent volume of distribution V of 9-hydroxyrisperidone (L)") # Table 2: V = 125 L (RSE 12%)
    lvc <- log(125 * 3.65); label("Apparent central volume of distribution V*SF of risperidone (L)") # Table 2: V = 125 L (RSE 12%), scaling factor SF = 3.65 (RSE 17%); V*SF = 456.25 L

    lkel <- log(0.0092); label("Risperidone elimination rate constant krel via non-9-OH routes (1/h)") # Table 2: krel = 0.0092 1/h (RSE 55%)
    lkmet <- log(0.0474); label("Risperidone-to-9-hydroxyrisperidone conversion rate constant kr9 (1/h)") # Table 2: kr9 = 0.0474 1/h (RSE 23%)
    lk12 <- log(0.537); label("Central-to-peripheral transfer rate constant krrp of risperidone (1/h)") # Table 2: krrp = 0.537 1/h (RSE 11%)
    lk21 <- log(0.0226); label("Peripheral-to-central transfer rate constant krpr of risperidone (1/h)") # Table 2: krpr = 0.0226 1/h (RSE 12%)
    lkel_9oh <- log(0.0620); label("Elimination rate constant k9el of 9-hydroxyrisperidone (1/h)") # Table 2: k9el = 0.0620 1/h (RSE 5.2%)

    # ---------------- Dopamine D2 receptor occupancy PD (p. 96) -------------
    # Published Emax model (Gomeni 2013 ref 6; Nucci 2009 ref 20):
    # RO = ROmax * C / (Kd + C), where C is active moiety plasma concentration.
    emax <- fixed(100); label("Maximal dopamine D2 receptor occupancy ROmax, literature value (%)") # Methods p. 96: ROmax = 100% (ref 20)
    lec50 <- fixed(log(10.1)); label("Active-moiety concentration for 50% D2 receptor occupancy Kd, from Gomeni 2013 (ng/mL)") # Methods p. 96: Kd = 10.1 ng/mL (ref 6)

    # ---------------- Inter-individual variability (Table 2, p. 97) ---------
    # Table 2 footnote: 'Interindividual variability was expressed as a
    # coefficient of variation (calculated as the standard deviation x 100).'
    # Thus omega = CV / 100 and variance omega^2 = (CV / 100)^2.
    etalka_fast ~ 0.1936 # Table 2: IIV ka1 = 44% (RSE 12%); omega^2 = 0.44^2 = 0.1936
    etalka_slow ~ 0.1849 # Table 2: IIV ka2 = 43% (RSE 13%); omega^2 = 0.43^2 = 0.1849
    etalktr ~ 0.2116 # Table 2: IIV ktr = 46% (RSE 13%); omega^2 = 0.46^2 = 0.2116
    etalvc_9oh ~ 0.0729 # Table 2: IIV V = 27% (RSE 17%); shared with V_risp = V*SF; omega^2 = 0.27^2 = 0.0729
    etalkel ~ 0.8281 # Table 2: IIV krel = 91% (RSE 29%); omega^2 = 0.91^2 = 0.8281
    etalkmet ~ 0.4356 # Table 2: IIV kr9 = 66% (RSE 8.7%); omega^2 = 0.66^2 = 0.4356
    etalk12 ~ 0.3249 # Table 2: IIV krrp = 57% (RSE 11%); omega^2 = 0.57^2 = 0.3249
    etalk21 ~ 0.3481 # Table 2: IIV krpr = 59% (RSE 14%); omega^2 = 0.59^2 = 0.3481
    etalkel_9oh ~ 0.0729 # Table 2: IIV k9el = 27% (RSE 20%); omega^2 = 0.27^2 = 0.0729

    # ---------------- Residual error (Table 2, p. 97) -----------------------
    # Combined additive and proportional error common to risperidone and
    # 9-hydroxyrisperidone (Results p. 96 and Table 2).
    addSd <- 0.0774; label("Additive residual error SD on risperidone plasma concentration (ng/mL)") # Table 2: Add. error = 0.0774 ng/mL (RSE 2.0%)
    propSd <- 0.335; label("Proportional residual error SD on risperidone plasma concentration (fraction)") # Table 2: Proportional error = 0.335 (RSE 0.5%)
    addSd_9oh <- 0.0774; label("Additive residual error SD on 9-hydroxyrisperidone plasma concentration (ng/mL)") # Table 2: Add. error = 0.0774 ng/mL (RSE 2.0%), shared with parent
    propSd_9oh <- 0.335; label("Proportional residual error SD on 9-hydroxyrisperidone plasma concentration (fraction)") # Table 2: Proportional error = 0.335 (RSE 0.5%), shared with parent
  })

  model({
    # 1. Individual PK and PD parameters (Table 2 and p. 96)
    ka_fast <- exp(lka_fast - cov_bmi_ka_fast * (BMI - 29.2) + etalka_fast)
    ka_slow <- exp(lka_slow + cov_race_black_ka_slow * RACE_BLACK + etalka_slow)
    ktr <- exp(lktr + etalktr)
    vc_9oh <- exp(lvc_9oh + etalvc_9oh)
    vc <- exp(lvc + etalvc_9oh)
    kel <- exp(lkel + etalkel)
    kmet <- exp(lkmet + etalkmet)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kel_9oh <- exp(lkel_9oh + etalkel_9oh)
    ec50 <- exp(lec50)

    # 2. ODE system (Figure 1, p. 97)
    # Single SC depot empties simultaneously via fast absorption ka1 directly
    # into risperidone central and slow absorption ka2 into a 5-compartment
    # transit chain (rate ktr per step) feeding risperidone central.
    d/dt(depot) <- -(ka_fast + ka_slow) * depot
    d/dt(transit1) <- ka_slow * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(central) <- ka_fast * depot + ktr * transit5 - (kel + kmet + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_9oh) <- kmet * central - kel_9oh * central_9oh

    # 3. Observation variables and derived PD (Methods p. 95-96)
    # Dose in mg, volumes in L -> mg/L = ug/mL; multiply by 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc_9oh <- 1000 * central_9oh / vc_9oh

    # Active moiety in risperidone-equivalent ng/mL (MW ratio 410 / 426, p. 95)
    AM <- Cc + Cc_9oh * (410 / 426)

    # Dopamine D2 receptor occupancy (%, p. 96; deterministic Emax transform)
    D2RO <- emax * AM / (ec50 + AM)

    # 4. Residual error models (Table 2, p. 97)
    Cc ~ add(addSd) + prop(propSd)
    Cc_9oh ~ add(addSd_9oh) + prop(propSd_9oh)
  })
}
