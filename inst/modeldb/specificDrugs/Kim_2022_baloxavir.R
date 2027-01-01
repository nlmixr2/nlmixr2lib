Kim_2022_baloxavir <- function() {
  description <- "Three-compartment population PK model for baloxavir acid (the active form of the prodrug baloxavir marboxil) in healthy Korean and Japanese adult men after single oral doses of 20-80 mg (Kim 2022). Absorption is two PARALLEL lagged inputs that together deliver one dose: a fraction F1 enters a depot and is absorbed first-order at ka after lag ALAG1, and the complementary fraction 1 - F1 enters the central compartment as a zero-order input of duration D2 after lag ALAG2. Body weight is the only covariate, as one power exponent shared by CL/F, Q1/F and Q2/F and a second shared by Vc/F, Vp1/F and Vp2/F; ethnicity (Korean vs Japanese) was not retained."
  reference <- "Kim Y, Lee S, Kim Y, Jang I-J, Lee S. Pharmacokinetics and safety of a novel influenza treatment (baloxavir marboxil) in Korean subjects compared with Japanese subjects. Clin Transl Sci. 2022;15(2):422-432. doi:10.1111/cts.13160"
  vignette <- "Kim_2022_baloxavir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Doses are administered as baloxavir marboxil (the prodrug) and the model
  # describes plasma baloxavir acid. CL/F and V/F are apparent parameters
  # referenced to the administered baloxavir marboxil dose (Table 1 NCA CL/F
  # = dose / AUCinf uses the marboxil dose with no molecular-weight
  # correction), so compartment amounts are mg of marboxil dose equivalents.
  compartmentData <- list(
    depot = list(analyte = "baloxavir marboxil", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(
      analyte = "baloxavir acid",
      units = "mg (baloxavir marboxil dose equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "baloxavir acid",
      units = "mg (baloxavir marboxil dose equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "baloxavir acid",
      units = "mg (baloxavir marboxil dose equivalents)",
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
      notes = "Power scaling (WT/70)^theta. Kim 2022 Methods centre continuous covariates on the median of the analysis population but never print that median; 70 kg is the maintainers' rounded reference (the pooled analysis-population mean reconstructed from Table S1 is about 69 kg). One exponent (0.542) is shared by CL/F, Q1/F and Q2/F and a second (0.844) by Vc/F, Vp1/F and Vp2/F (Table 2).",
      source_name = "body weight"
    )
  )

  covariatesDataExcluded <- list(
    RACE_JAPANESE = list(
      description = "Japanese (vs Korean) ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested as an exponential categorical covariate on clearances and volumes; not significant once body weight was in the model (Kim 2022 Results, Population pharmacokinetic analysis)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (GAM, stepwise); not retained (Kim 2022 Methods / Results)."
    ),
    HT = list(description = "Height", units = "cm", type = "continuous", notes = "Screened; not retained."),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened; not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Screened; not retained."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47,
    n_studies = 2,
    n_observations = 966,
    age_range = "19-45 years (Korean inclusion criterion); mean 24-33 years by Korean dose group, 27.4 years Japanese",
    weight_range = "Korean 50-80 kg (plus a >80 kg cohort, mean 91.5 kg); mean 67.8 kg Korean (<80 kg) and 62.7 kg Japanese",
    sex_female_pct = 0,
    race_ethnicity = c(Korean = 61.7, Japanese = 38.3),
    disease_state = "Healthy adult men",
    dose_range = "Single oral doses of baloxavir marboxil 20, 40 or 80 mg, fasted",
    regions = "Republic of Korea; Japan",
    notes = "Korean data: 29 of 30 subjects of a single-centre open-label single-ascending-dose study (one 40 mg subject excluded); 20 mg (n = 8), 40 mg (n = 7), 80 mg (n = 8) and 80 mg in subjects >80 kg (n = 6). Japanese data: 18 subjects (20, 40, 80 mg, all <80 kg) of the same design from the Koshimichi 2018 phase 1 study (doi:10.1007/s40261-018-0710-9). Kim 2022 Results print '48 subjects (29 Korean and 18 Japanese)', which sums to 47. Demographics in Kim 2022 Table S1."
  )

  ini({
    # Structural parameters: typical values at the 70 kg reference weight.
    lcl  <- log(7.43); label("Apparent clearance CL/F (L/h)")                              # Kim 2022 Table 2: CL/F = 7.43 L/h (RSE 4.5%)
    lvc  <- log(251);  label("Apparent central volume of distribution Vc/F (L)")           # Kim 2022 Table 2: Vc/F = 251 L (RSE 9.0%)
    lq   <- log(51.0); label("Apparent first intercompartmental clearance Q1/F (L/h)")     # Kim 2022 Table 2: Q1/F = 51.0 L/h (RSE 9.8%)
    lvp  <- log(309);  label("Apparent first peripheral volume of distribution Vp1/F (L)") # Kim 2022 Table 2: Vp1/F = 309 L (RSE 4.7%)
    lq2  <- log(2.69); label("Apparent second intercompartmental clearance Q2/F (L/h)")    # Kim 2022 Table 2: Q2/F = 2.69 L/h (RSE 10.0%)
    lvp2 <- log(224);  label("Apparent second peripheral volume of distribution Vp2/F (L)") # Kim 2022 Table 2: Vp2/F = 224 L (RSE 7.5%)

    # Absorption: parallel first-order (depot) and zero-order (central) inputs
    lka      <- log(0.917);    label("First-order absorption rate constant ka (1/h)")                              # Kim 2022 Table 2: Ka = 0.917 1/h (RSE 11.3%)
    ltlag    <- log(0.233);    label("Absorption lag time of the first-order input ALAG1 (h)")                    # Kim 2022 Table 2: ALAG1 = 0.233 h (RSE 12.7%)
    logitf_first_order <- qlogis(0.625); label("Logit of the fraction of the dose absorbed by the first-order route F1 (unitless)") # Kim 2022 Table 2: F1 = 0.625 (RSE 9.6%); F2 = 1 - F1 (Figure 2)
    ld2      <- log(2.49);     label("Duration of the zero-order input into the central compartment D2 (h)")      # Kim 2022 Table 2: D2 = 2.49 h (RSE 8.3%)
    ltlag2   <- log(1.42);     label("Absorption lag time of the zero-order input ALAG2 (h)")                     # Kim 2022 Table 2: ALAG2 = 1.42 h (RSE 8.7%)

    # Covariate effects (power functions centred on the reference weight)
    cov_wt_cl_q  <- 0.542; label("Power exponent on (WT/70) shared by CL/F, Q1/F and Q2/F (unitless)")    # Kim 2022 Table 2: effect of body weight on CL/F, Q1/F, Q2/F = 0.542 (RSE 74%)
    cov_wt_vc_vp <- 0.844; label("Power exponent on (WT/70) shared by Vc/F, Vp1/F and Vp2/F (unitless)")  # Kim 2022 Table 2: effect of body weight on Vc/F, Vp1/F, Vp2/F = 0.844 (RSE 29.3%)

    # Inter-individual variability. Table 2 prints the diagonals as 'CV%' and
    # the off-diagonals as bare numbers labelled 'correlation coefficient'.
    # The off-diagonals are covariances: a correlation estimated from 47
    # subjects has a standard error near 0.15, yet the CL-Vc value 0.0912
    # carries RSE 47.8% (SE 0.044) and a bootstrap CI of 0.0157-0.192. A
    # covariance can only be printed on the raw OMEGA scale, so the diagonals
    # are raw too: variance = (CV%/100)^2. The third off-diagonal is printed
    # as 'Vp1/F-Vp2/F', but Table 2 reports no IIV on Vp2/F; it is read as
    # the Vc/F-Vp1/F element, completing the CL/Vc/Vp1 block (see vignette).
    etalcl + etalvc + etalvp ~ c(
      0.303^2,
      0.0912, 0.603^2,
      0.0526, 0.0648, 0.282^2
    ) # Kim 2022 Table 2: CV 30.3, 60.3 and 28.2 percent; covariances 0.0912 (CL-Vc), 0.0526 (CL-Vp1), 0.0648 (printed Vp1-Vp2)
    etalka   ~ 1.52^2  # Kim 2022 Table 2: ka IIV CV 152 percent
    etaltlag ~ 0.704^2 # Kim 2022 Table 2: ALAG1 IIV CV 70.4 percent

    # Residual error: Methods define a combined error model; only the
    # proportional component is reported in the final model.
    propSd <- 0.119; label("Proportional residual error (fraction)") # Kim 2022 Table 2: sigma prop = 11.9% (RSE 8.1%)
  })
  model({
    # Kim 2022 Methods: continuous covariates as power functions of
    # (covariate / median); Table 2 shares one exponent across the clearances
    # and one across the volumes.
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q
    q   <- exp(lq) * (WT / 70)^cov_wt_cl_q
    q2  <- exp(lq2) * (WT / 70)^cov_wt_cl_q
    vc  <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    vp  <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp
    vp2 <- exp(lvp2) * (WT / 70)^cov_wt_vc_vp

    ka    <- exp(lka + etalka)
    tlag  <- exp(ltlag + etaltlag)
    f_first_order   <- expit(logitf_first_order)
    d2    <- exp(ld2)
    tlag2 <- exp(ltlag2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # Each administration is two dose records with the same amt: one into
    # depot and one into central with rate = -2 (modelled duration D2).
    f(depot)      <- f_first_order
    alag(depot)   <- tlag
    f(central)    <- 1 - f_first_order
    dur(central)  <- d2
    alag(central) <- tlag2

    # Amounts in mg and volumes in L give mg/L; x1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
