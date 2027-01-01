Lee_2015_cholAptamerNS5B <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment population PK model for a",
    "cholesterol- and inverted d(T)-conjugated 2'-F-pyrimidine RNA aptamer",
    "against the hepatitis C virus NS5B polymerase (chol-aptamer) after a",
    "single intravenous tail-vein bolus of 1, 10 or 100 mg/kg in male",
    "BALB/c mice. Fitted in NONMEM 7.3 (ADVAN3, FOCE-I) to natural-log",
    "plasma concentrations and parameterised in micro-constant form as the",
    "authors report it: central volume Vc (mL) with first-order rate",
    "constants k10, k12 and k21, log-normal IIV on k10 and k12, and an",
    "additive residual on the log scale (log-normal residual here). Body",
    "weight was screened and not retained, so the dose is the absolute",
    "amount (mg/kg times body weight).",
    sep = " "
  )
  reference <- paste(
    "Lee CH, Lee SH, Kim JH, Noh YH, Noh GJ, Lee SW.",
    "Pharmacokinetics of a Cholesterol-conjugated Aptamer Against the",
    "Hepatitis C Virus (HCV) NS5B Protein.",
    "Mol Ther Nucleic Acids. 2015;4(10):e254.",
    "doi:10.1038/mtna.2015.30.",
    sep = " "
  )
  vignette <- "Lee_2015_cholAptamerNS5B"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    central = list(analyte = "chol-aptamer", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "chol-aptamer", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      notes = paste(
        "Screened as a covariate but not retained: it did not improve the",
        "objective function, convergence or diagnostics (Results,",
        "'Population pharmacokinetic analyses'). It only enters through the",
        "mg/kg dose, so supply the absolute dose amount (ug)."
      )
    )
  )

  population <- list(
    species = "mouse (BALB/c, male)",
    n_subjects = 9L,
    n_studies = 1L,
    n_observations = 72L,
    age_range = "18 weeks",
    weight_range = "24.2-26.8 g (mean 25.55, SD 0.65)",
    sex_female_pct = 0,
    disease_state = "Healthy (no HCV infection model)",
    dose_range = "Single intravenous tail-vein bolus of 1, 10 or 100 mg/kg (n = 3 per dose).",
    regions = "Republic of Korea (Asan Medical Center, Seoul)",
    notes = paste(
      "Population model fitted to the 9 intravenously dosed mice only",
      "(72 plasma concentrations; sampling at 0, 0.25, 0.5, 1, 2, 4, 8, 12",
      "and 24 h). Aptamer quantified in 1 uL plasma by reverse-transcription",
      "real-time qPCR. The study also dosed 3 mice with 100 mg/kg",
      "intraperitoneally and 3 mice with 100 mg/kg of the non-conjugated",
      "aptamer intravenously; those arms were analysed by NCA only",
      "(Table 1) and are not part of this model."
    )
  )

  ini({
    # Structural parameters -- Lee 2015 Table 2, 'Estimates (RSE)' column.
    # NONMEM ADVAN3 micro-constant parameterisation (Vc, k10, k12, k21);
    # the paper's k10 is the canonical kel.
    lvc <- log(3.30); label("Central volume of distribution Vc (mL)") # Table 2: Vc = 3.30 mL (RSE 18.1%)
    lkel <- log(0.967); label("Elimination rate constant from central k10 (1/h)") # Table 2: k10 = 0.967 1/h (RSE 94.0%)
    lk12 <- log(2.70); label("Rate constant central to peripheral k12 (1/h)") # Table 2: k12 = 2.70 1/h (RSE 49.6%)
    lk21 <- log(0.00232); label("Rate constant peripheral to central k21 (1/h)") # Table 2: k21 = 0.00232 1/h (RSE 78.4%)

    # IIV -- Table 2 'IIV (%CV)', log-normal model (Methods Eq. 4,
    # P_i = P_TV * exp(eta_i)). The paper does not define its %CV, so the
    # exact log-normal form omega^2 = log(1 + CV^2) is used.
    etalkel ~ log(1 + 0.530^2) # Table 2: IIV k10 = 53.00% (RSE 52.3%)
    etalk12 ~ log(1 + 1.871^2) # Table 2: IIV k12 = 187.1% (RSE 16.3%)

    # Residual error -- Methods Eq. 5 C_obs = C_pred + eps on the natural-log
    # concentrations (Figure 5b axis 'LNDV, natural log of data'); Table 2
    # reports the variance sigma^2 = 0.585, so the log-scale SD is its root.
    expSd <- sqrt(0.585); label("Residual SD on the log-concentration scale (unitless)") # Table 2: sigma^2 = 0.585 (RSE 9.8%)
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21)

    # Figure 5a: IV bolus into the central compartment, k10 elimination,
    # k12 / k21 exchange with one peripheral compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug / mL = ug/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
