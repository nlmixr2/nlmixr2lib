Li_2020_HY021068_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). One-compartment population PK model with first-order oral",
    "absorption and saturable Michaelis-Menten elimination for the thromboxane synthetase",
    "(TXS) inhibitor HY-021068, sequentially linked to a semi-mechanistic PD model in which",
    "the drug irreversibly inactivates active TXS (second-order rate constant) against a",
    "zero-order synthesis / first-order degradation turnover of the enzyme, with the",
    "arachidonic-acid-induced platelet aggregation rate (PAR, %) proportional to the amount",
    "of active TXS. Doses and Vmax are per kg body weight."
  )
  reference <- paste(
    "Li H, Wang Y, Fan R, Lv H, Sun H, Xie H, Xia Z. Semi-Mechanistic Modeling of",
    "HY-021068 Based on Irreversible Inhibition of Thromboxane Synthetase.",
    "Front Pharmacol. 2020;11:588286. doi:10.3389/fphar.2020.588286"
  )
  vignette <- "Li_2020_HY021068_dog"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "HY-021068",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "HY-021068",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "active platelet thromboxane synthetase (TXS)",
      units = "ng",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 12,
    n_studies = 1,
    weight_range = "8-10 kg",
    sex_female_pct = 50,
    disease_state = "healthy adult beagle dogs",
    dose_range = paste(
      "Single oral 2.5 mg/kg (n = 6) or oral 5 mg/kg once daily for 7 days (n = 6);",
      "the model was fitted to the 2.5 mg/kg single dose and the first 5 mg/kg dose, and",
      "the day-7 5 mg/kg profiles were used for external validation"
    ),
    formulation = "oral suspension in 0.5% sodium carboxymethylcellulose (vehicle as stated for the control group)",
    n_observations = paste(
      "Plasma HY-021068 and PAR at pre-dose and 0.0833, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4,",
      "6, 8, 10, 12 and 14 h after dosing (LLOQ 7.8 ng/mL)"
    ),
    notes = paste(
      "Li 2020 Methods 'Animals' and 'Experimental Design': 24 adult beagle dogs (12 male,",
      "12 female, 8-10 kg) randomised to four groups of six (half male, half female); the",
      "two HY-021068 groups (12 dogs) supplied the PK/PD data. The other two groups (vehicle",
      "control and 50 mg aspirin) contributed PAR only and were not part of the model fit.",
      "PAR is the maximum percent change in light transmission of platelet-rich plasma",
      "(20 x 10^4 platelets/uL) for 5 min after 1 mM arachidonic acid, LBY-NJ4 aggregometer."
    )
  )

  ini({
    # PK (Li 2020 Table 3; Discussion gives the unrounded values)
    lka <- log(0.211); label("First-order absorption rate constant Ka (1/h)") # Table 3 'Ka (1/h)' = 0.21 (RSE 7.52%); Discussion '0.211 1/h'
    lvc <- log(447.579); label("Apparent volume of distribution V (mL/kg)") # Table 3 'V (ml/kg)' = 447.58 (RSE 41.95%); Discussion '447.579 ml/kg'
    lvmax <- log(1252830); label("Maximum elimination rate Vmax (ng/h/kg)") # Table 3 'Vmax (ng/h/kg)' = 1,252,830 (RSE 14.20%)
    lkm <- log(237.603); label("Michaelis-Menten constant Km (ng/mL)") # Table 3 'Km (ng/ml)' = 237.60 (RSE 23.85%); Discussion '237.603 ng/ml'

    # PD (Li 2020 Table 4)
    lksyn <- log(88.501); label("Zero-order TXS synthesis rate Ksyn (ng/h)") # Table 4 'Ksyn (ng/h)' = 88.501 (RSE 2.54%)
    lkdeg <- log(0.515); label("First-order TXS degradation rate constant Kdeg (1/h)") # Table 4 'Kdeg (1/h)' = 0.515 (RSE 28.36%)
    lkirrev <- log(0.002); label("Second-order irreversible TXS inactivation rate constant K (mL/ng/h)") # Table 4 'K (ml/ng/h)' = 0.002 (RSE 24.96%)
    lrbase <- log(0.475); label("Efficacy coefficient beta: baseline PAR as a fraction (unitless)") # Table 4 'beta' = 0.475 (RSE 3.11%)

    # IIV: the tabulated omega is the eta VARIANCE (the Phoenix Omega diagonal).
    # The Methods text calls omega^2 the variance, but the variance reading
    # reproduces the Figure 5 PAR VPC bands and the SD reading is too narrow.
    etalka ~ 0.015 # Table 3 'Ka' omega = 0.015
    etalvc ~ 0.474 # Table 3 'V' omega = 0.474
    etalkm ~ 0.041 # Table 3 'Km' omega = 0.041
    etalkdeg ~ 0.466 # Table 4 'Kdeg' omega = 0.466
    etalkirrev ~ 0.775 # Table 4 'K' omega = 0.775

    # Residual error
    propSd <- 1.04; label("Proportional residual error on HY-021068 concentration (fraction)") # Table 3 'Res. Error' = 1.04 (RSE 6.81%); Ceps SD in CObs = C x (1 + Ceps)
    addSd_PAR <- 0.003; label("Additive residual error on PAR (%)") # Table 4 'Res. Error' = 0.003 (RSE 4.49%); SD of PAReps
    propSd_PAR <- 0.122; label("Proportional residual error on PAR (fraction)") # Table 4 'MultStdev' = 0.122 (RSE 7.27%)
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg + etalkdeg)
    kirrev <- exp(lkirrev + etalkirrev)
    rbase <- exp(lrbase)

    # Amounts are in mg/kg and V in mL/kg, so central / vc is mg/mL; x 1e6 gives ng/mL.
    # The printed Table 3 values give concentrations exactly half of the
    # paper's own Figure 3A population curves and NCA AUCs, at every time and
    # both doses, while the PAR predictions match Figure 3C; see the vignette.
    Cc <- 1e6 * central / vc

    d/dt(depot) <- -ka * depot
    # Vmax (ng/h/kg) x 1e-6 converts the elimination rate to mg/h/kg.
    d/dt(central) <- ka * depot - 1e-6 * vmax * Cc / (km + Cc)

    # Active TXS: zero-order synthesis, first-order degradation, irreversible
    # inactivation by drug at kirrev (mL/ng/h) x Cc (ng/mL). E0 = Ksyn / Kdeg.
    d/dt(target) <- ksyn - kdeg * target - kirrev * Cc * target
    target(0) <- ksyn / kdeg

    # PAR (%) = beta x Eact / E0 x 100
    PAR <- 100 * rbase * target / (ksyn / kdeg)

    Cc ~ prop(propSd)
    PAR ~ add(addSd_PAR) + prop(propSd_PAR) + combined2()
  })
}
