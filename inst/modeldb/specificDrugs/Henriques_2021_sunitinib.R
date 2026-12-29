Henriques_2021_sunitinib <- function() {
  description <- paste(
    "One-compartment population PK model for oral sunitinib (50 mg single",
    "dose, fasting) in healthy adult volunteers from a 2x2x2 bioequivalence",
    "crossover study (Henriques 2021, PAGE 29 Abstr 9604), with zero-order",
    "absorption (duration Tk0) after a lag time (tlag) directly into the",
    "central compartment and first-order linear elimination. Body weight",
    "scales apparent central volume (power model, 70 kg reference), sex",
    "reduces apparent clearance in females, and relative bioavailability",
    "increases in females both without and (more strongly) with continuous",
    "hormonal contraception. Includes log-normal inter-individual",
    "variability on Tk0, CL/F, and F, inter-occasion variability across the",
    "two crossover periods on tlag, Tk0, CL/F, and F, and log-scale",
    "additive (log-normal) residual error on plasma sunitinib."
  )
  reference <- paste(
    "Henriques SC, Ameijeiras-Rodriguez C, Guimaraes S, Troconiz IF,",
    "Silva NE. Population pharmacokinetic analysis on data from a",
    "bioequivalence study - Effects of hormonal contraceptives on drug",
    "exposure. PAGE 29 (2021) Abstr 9604 [www.page-meeting.org/?abstract=9604]."
  )
  vignette <- "Henriques_2021_sunitinib"
  # Doses in mg of sunitinib, V/F in L, concentrations reported in ug/L
  # (= ng/mL): mg/L is converted to ug/L by multiplying by 1000 in model().
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    central = list(
      analyte = "sunitinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V/F as (WT / 70)^cov_wt_vc. Reference weight was not",
        "printed in the PAGE 29 abstract or poster; 70 kg is used as the",
        "standard adult reference (cohort median 72.9 kg, range 53.5-96.6 kg;",
        "poster Table 1)."
      ),
      source_name = "Weight"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Reduces CL/F in females via exp(cov_sexf_cl * SEXF) and, paired with",
        "CONMED_BIRTHCONTROL, encodes the two female relative bioavailability",
        "strata (female without hormonal contraception and female with",
        "continuous hormonal contraception) relative to males (F = 1)."
      ),
      source_name = "Sex"
    ),
    CONMED_BIRTHCONTROL = list(
      description = "Continuous hormonal contraceptive use indicator: 1 = female on stable/continuous hormonal contraception, 0 = not on hormonal contraception",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on hormonal contraception)",
      notes = paste(
        "Combined with SEXF inside model() to separate female subjects",
        "without hormonal contraception (SEXF * (1 - CONMED_BIRTHCONTROL))",
        "from female subjects on continuous hormonal contraception",
        "(SEXF * CONMED_BIRTHCONTROL); males (SEXF = 0) stay at the",
        "reference bioavailability F = 1. Five of 11 female volunteers used",
        "continuous hormonal contraception (poster Table 1)."
      ),
      source_name = "Female under contraceptive use"
    ),
    OCC = list(
      description = "Integer crossover period / dosing occasion indicator (1 or 2) for inter-occasion variability on tlag, Tk0, CL/F, and F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each volunteer received 50 mg oral sunitinib on two crossover",
        "periods (Test and Reference formulations; 2x2x2 crossover study).",
        "Decomposed into oc1 = (OCC == 1) and oc2 = (OCC == 2) inside",
        "model() to apply equal-variance per-occasion etas on tlag, d1",
        "(Tk0), cl, and fcentral. Pass OCC = 1 for single-occasion",
        "simulations."
      ),
      source_name = "Occasion"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened during covariate model building (abstract Methods; median",
        "31 years, range 20-48 years in poster Table 1) and not retained in",
        "the final model."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_observations = 759L,
    n_studies = 1L,
    age_range = "20-48 years",
    age_median = "31 years",
    height_range = "157-185 cm",
    height_median = "169 cm",
    weight_range = "53.5-96.6 kg",
    weight_median = "72.9 kg",
    bmi_range = "19.7-29.2 kg/m^2",
    bmi_median = "25.4 kg/m^2",
    sex_female_pct = 55.0,
    race_ethnicity = "Not reported",
    disease_state = "Healthy adult volunteers (fasting bioequivalence study)",
    dose_range = "50 mg oral sunitinib single dose, fasting (2x2x2 crossover of Test and Reference formulations; bioequivalent, formulation not a covariate)",
    co_medication = "5 of 11 female subjects (25% of total cohort) were on stable/continuous hormonal contraception; 6 female subjects were not on hormonal contraception",
    regions = "Portugal (authors affiliated with Universidade de Lisboa, University of Porto, and BlueClinical Ltd., Porto)",
    notes = paste(
      "Baseline demographics from poster Table 1 (9 male, 11 female; 5",
      "females on continuous hormonal contraception; 759 plasma samples",
      "across 40 profiles from 2 crossover periods). Fitted in Monolix",
      "2019R2 using SAEM. Formulation (Test vs Reference) was tested as an",
      "occasion-level covariate and was not retained, confirming",
      "bioequivalence."
    )
  )

  ini({
    # Structural PK parameters (Henriques 2021 PAGE 29 Abstr 9604 abstract
    # Results and poster Table 3). Abstract reports tlag = 0.627 h (RSE 5.8%);
    # poster Table 3 formats to two decimal places (0.63 h, SE 0.03, RSE 5.3%).
    ltlag <- log(0.627)
    label("Absorption lag time tlag (h)") # Abstract Results 'tlag of 0.627 h (5.8%)'; poster Table 3 rounds to 0.63 h (SE 0.03, RSE 5.3%)
    ld1 <- log(5.37)
    label("Zero-order absorption duration Tk0 (h)") # Abstract Results and poster Table 3 'Tk0 (h)' = 5.37 (SE 0.25, RSE 4.7%)
    lvc <- log(1542.43)
    label("Apparent central volume of distribution V/F at 70 kg reference weight (L)") # Abstract Results and poster Table 3 'V/F (L)' = 1542.43 (SE 98.21, RSE 6.4%)
    lcl <- log(41.30)
    label("Apparent oral clearance CL/F in males (L/h)") # Abstract Results and poster Table 3 'Cl/F (L/h)' = 41.30 (SE 3.01, RSE 7.3%)
    lfcentral <- fixed(log(1))
    label("Reference relative bioavailability F in males (fraction)") # Poster Table 3 'F' = 1.00 (footnote 1: 'Parameter was fixed')

    # Covariate effects (poster Table 3 'Fixed Parameters'; Monolix log-scale
    # beta exponents, footnote: 'beta: Exponent that quantifies the effect of
    # the covariate on the average PK parameter estimate').
    cov_wt_vc <- 0.812
    label("Power exponent of body weight on V/F (unitless)") # Poster Table 3 'beta_V/F, Weight' = 0.812 (SE 0.197, RSE 24.3%, 90% CI 0.488-1.136)
    cov_sexf_cl <- -0.223
    label("Log-scale effect of female sex on CL/F (unitless)") # Poster Table 3 'beta_Cl/F, Female' = -0.223 (SE 0.073, RSE 32.6%, 90% CI -0.342 to -0.103)
    cov_sexf_fcentral <- 0.163
    label("Log-scale effect of female sex without hormonal contraception on F (unitless)") # Poster Table 3 'beta_F, Female w/o Contraceptive' = 0.163 (SE 0.103, RSE 62.7%, 90% CI -0.005 to 0.332)
    cov_conmed_birthcontrol_fcentral <- 0.341
    label("Log-scale effect of female sex with continuous hormonal contraception on F (unitless)") # Poster Table 3 'beta_F, Female w/ Contraceptive' = 0.341 (SE 0.108, RSE 31.7%, 90% CI 0.163-0.518)

    # Inter-individual variability (poster Table 3 section 'Standard Deviation
    # of the Random Effects'). Although row symbols carry superscript 2 and the
    # footnote reads 'variance', Monolix 2019R2 reports random-effect standard
    # deviations; both the Cramer-Rao RSE floor (N = 20) and Figure 2 VPC
    # spread confirm these are SDs, so variances are est^2. See vignette Errata.
    etald1 ~ 0.170^2 # Poster Table 3 'omega_Tk0^2' SD = 0.170 (SE 0.042, RSE 24.9%, 90% CI 0.113-0.257)
    etalcl ~ 0.109^2 # Poster Table 3 'omega_Cl/F^2' SD = 0.109 (SE 0.027, RSE 25.3%, 90% CI 0.072-0.164)
    etalfcentral ~ 0.303^2 # Poster Table 3 'omega_F^2' SD = 0.303 (SE 0.049, RSE 16.1%; printed 90% CI 0.133-0.229 does not bracket estimate)

    # Inter-occasion variability across the two crossover periods (poster
    # Table 3 'Standard Deviation of the Random Effects', Monolix gamma SDs
    # squared to variances; equal variance across occasion 1 and occasion 2).
    etaiov_tlag_1 ~ 0.310^2 # Poster Table 3 'gamma_tlag^2' SD = 0.310 (SE 0.039, RSE 12.6%, 90% CI 0.245-0.374); occasion 1
    etaiov_tlag_2 ~ fixed(0.310^2) # Poster Table 3 'gamma_tlag^2' SD = 0.310; shared variance, occasion 2
    etaiov_d1_1 ~ 0.142^2 # Poster Table 3 'gamma_Tk0^2' SD = 0.142 (SE 0.031, RSE 22.1%, 90% CI 0.091-0.195); occasion 1
    etaiov_d1_2 ~ fixed(0.142^2) # Poster Table 3 'gamma_Tk0^2' SD = 0.142; shared variance, occasion 2
    etaiov_cl_1 ~ 0.084^2 # Poster Table 3 'gamma_Cl/F^2' SD = 0.084 (SE 0.021, RSE 25.2%, 90% CI 0.047-0.116); occasion 1
    etaiov_cl_2 ~ fixed(0.084^2) # Poster Table 3 'gamma_Cl/F^2' SD = 0.084; shared variance, occasion 2
    etaiov_fcentral_1 ~ 0.038^2 # Poster Table 3 'gamma_F^2' SD = 0.038 (SE 0.011, RSE 29.4%, 90% CI 0.021-0.058); occasion 1
    etaiov_fcentral_2 ~ fixed(0.038^2) # Poster Table 3 'gamma_F^2' SD = 0.038; shared variance, occasion 2

    # Residual error (poster Table 3 'Error Model Parameter': sigma^2 = 0.122,
    # SE 0.004, RSE 3.0%, 90% CI 0.116-0.127, footnote 'additive error model').
    # RSE 3.0% at n = 759 confirms an SD (variance floor is 5.1%), and on
    # 5-60 ug/L sunitinib profiles a 0.122 additive SD corresponds to Monolix
    # additive error on log-transformed concentrations (12.2% log-normal error).
    expSd <- 0.122
    label("Log-scale additive residual error SD (unitless)") # Poster Table 3 'sigma^2' SD = 0.122 (SE 0.004, RSE 3.0%, 90% CI 0.116-0.127)
  })

  model({
    # 1. Occasion indicators (2-period crossover) and female contraception strata
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2
    iov_d1 <- oc1 * etaiov_d1_1 + oc2 * etaiov_d1_2
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_fcentral <- oc1 * etaiov_fcentral_1 + oc2 * etaiov_fcentral_2

    female_no_bc <- SEXF * (1 - CONMED_BIRTHCONTROL)
    female_bc <- SEXF * CONMED_BIRTHCONTROL

    # 2. Individual PK parameters
    tlag <- exp(ltlag + iov_tlag)
    d1 <- exp(ld1 + etald1 + iov_d1)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + cov_sexf_cl * SEXF + etalcl + iov_cl)
    fcentral <- exp(
      lfcentral +
        cov_sexf_fcentral * female_no_bc +
        cov_conmed_birthcontrol_fcentral * female_bc +
        etalfcentral +
        iov_fcentral
    )

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment ODE with lagged zero-order oral absorption directly
    # into central. Dose records must supply cmt = "central" and rate = -2 so
    # rxode2 applies the modelled duration dur(central) = d1.
    d/dt(central) <- -kel * central
    dur(central) <- d1
    alag(central) <- tlag
    f(central) <- fcentral

    # 5. Plasma concentration (mg / L * 1000 = ug / L) and residual error
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
