Tian_2022_forsythiaside_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment population PK model for",
    "intragastric forsythiaside (from Forsythia suspensa extract) in",
    "male Sprague-Dawley rats with and without simultaneous intravenous",
    "azithromycin coadministration.",
    sep = " "
  )
  reference <- paste(
    "Tian JC, Zhang XL, Cui JR, Li XG. Impact of Azithromycin on",
    "Forsythiaside Pharmacokinetics in Rats: A Population Modeling Method.",
    "Curr Med Sci. 2022;42(4):863-870. doi:10.1007/s11596-022-2596-2.",
    sep = " "
  )
  vignette <- "Tian_2022_forsythiaside_rat"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    CONMED_AZITHROMYCIN = list(
      description        = "Simultaneous intravenous azithromycin coadministration indicator (1 = 13 mg IV azithromycin coadministered, 0 = single administration of Forsythia suspensa extract alone)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (no concomitant azithromycin)",
      notes              = "Per-animal, time-fixed treatment-arm indicator; applies an exponential factor exp(cov_conmed_azithromycin_cl * CONMED_AZITHROMYCIN) to apparent clearance CL/F (Equations 8-9, Table 2).",
      source_name        = "co-administration"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte  = "forsythiaside",
      units    = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte  = "forsythiaside",
      units    = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species        = "rat (Sprague-Dawley)",
    n_subjects     = 12L,
    n_studies      = 1L,
    weight_range   = "240-260 g",
    sex_female_pct = 0,
    disease_state  = "healthy",
    dose_range     = "3.4 mg forsythiaside single intragastric dose (Forsythia suspensa extract, 5.9% forsythiaside, in 5% glucose solution) alone (n = 6) or with 13 mg IV azithromycin (n = 6)",
    regions        = "China (Beijing)",
    co_medication  = "Azithromycin for injection 13 mg IV simultaneously with intragastric Forsythia suspensa extract (n = 6) vs single-administration control (n = 6)",
    notes          = paste(
      "Twelve fasted (12 h) male Sprague-Dawley rats (240-260 g; Vital River",
      "Laboratories, China) randomly assigned to single-administration (n = 6)",
      "or azithromycin coadministration (n = 6) groups (Section 1.1, p. 864).",
      "Retro-orbital blood samples (~0.4 mL) were collected at 5, 10, 15, 30 min",
      "and 1, 2, 4 h post-dose (Section 1.2, p. 864). Plasma forsythiaside was",
      "assayed by HPLC-UV (LLOQ 0.2 ug/mL; Section 2.2, p. 866). Fitted in",
      "Phoenix NLME using FOCE-ELS.",
      sep = " "
    )
  )

  ini({
    # Structural parameters (apparent extravascular values; Section 2.2 Eqs 6-9, Table 2, pp. 866, 868)
    lka <- log(6.891);   label("First-order absorption rate constant Ka (1/h)")                    # Table 2 & Eq 6, 'Ka (h-1)' = 6.891 (RSE 14.242%; bootstrap median 6.567, 95% CI [4.976, 7.812])
    lvc <- log(152.259); label("Apparent central volume of distribution V/F (mL)")                 # Table 2 & Eq 7, 'V (mL)' = 152.259 (RSE 10.180%; bootstrap median 149.443, 95% CI [103.052, 184.725])
    lcl <- log(158.104); label("Apparent clearance CL/F without azithromycin (mL/h)")              # Table 2 & Eq 8, 'CL' = 158.104 mL/h (RSE 6.447%; bootstrap median 153.143, 95% CI [118.152, 191.434])

    # Covariate effect (Section 2.2 Eq 9, Table 2, pp. 866, 868)
    cov_conmed_azithromycin_cl <- -0.214; label("Log-linear effect of IV azithromycin coadministration on CL/F (unitless)") # Table 2 & Eq 9, 'fCO-CL' = -0.214 (RSE 16.565%; bootstrap median -0.211, 95% CI [-0.312, -0.181])

    # Inter-individual variability (Section 1.4 Eq 4, Table 2, pp. 865, 868)
    # Phoenix NLME reports CV% = 100 * sqrt(exp(omega^2) - 1); converted via omega^2 = log(CV^2 + 1)
    etalka ~ log(0.10869^2 + 1) # Table 2, 'Ka IIV (CV%)' = 10.869; omega^2 = log(0.10869^2 + 1) = 0.011744
    etalvc ~ log(0.15049^2 + 1) # Table 2, 'V IIV (CV%)' = 15.049; omega^2 = log(0.15049^2 + 1) = 0.022395
    etalcl ~ log(0.00102^2 + 1) # Table 2, 'CL IIV (CV%)' = 0.102; omega^2 = log(0.00102^2 + 1) = 1.0404e-06

    # Residual variability (Section 1.4 Eq 5, Table 2, pp. 865, 868)
    propSd <- 0.250; label("Proportional residual error SD (fraction)") # Table 2 & Eq 5, multiplicative error 'epsilon' = 0.250 (RSE 20.921%; bootstrap median 0.241, 95% CI [0.196, 0.281])
  })

  model({
    # Individual parameters (Equations 6-9, p. 866)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + cov_conmed_azithromycin_cl * CONMED_AZITHROMYCIN + etalcl)

    # Micro-constant (1/h = (mL/h) / mL)
    kel <- cl / vc

    # One-compartment extravascular ODE system (amounts in mg)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Plasma concentration: central (mg) / vc (mL) * 1000 = ug/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
