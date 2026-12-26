Santiago_2020_buprenorphine <- function() {
  description <- paste(
    "Joint parent + three-metabolite population PK model for sublingual",
    "buprenorphine (buprenorphine/naloxone film) and its metabolites",
    "norbuprenorphine (Nor-BUP), buprenorphine-3-glucuronide (BUP-g) and",
    "norbuprenorphine-3-glucuronide (Nor-BUP-g) in 10 stable maintenance",
    "opioid-use-disorder patients in Puerto Rico (Santiago 2020). The dose",
    "is absorbed first order from a depot into a buccal (pre-systemic)",
    "compartment, from which buprenorphine passes to the plasma central",
    "compartment or is glucuronidated directly to BUP-g. Buprenorphine has",
    "two-compartment disposition and is eliminated only by metabolism, to",
    "BUP-g and to Nor-BUP. Nor-BUP is glucuronidated to Nor-BUP-g or",
    "eliminated unchanged; BUP-g is converted to Nor-BUP-g, which is",
    "eliminated. Every process is a first-order rate constant; buprenorphine",
    "and Nor-BUP share one apparent volume and the two glucuronides share",
    "another. No covariates."
  )
  reference <- paste(
    "Santiago D, Mangas-Sanjuan V, Melin K, Duconge J, Zhao W,",
    "Venkataramanan R. Pharmacokinetic Characterization and",
    "External Evaluation of a Quantitative Framework of Sublingual",
    "Buprenorphine in Patients with an Opioid Disorder in Puerto Rico.",
    "Pharmaceutics. 2020;12(12):1226. doi:10.3390/pharmaceutics12121226."
  )
  vignette <- "Santiago_2020_buprenorphine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Santiago 2020 Figure 3 draws every transfer as a first-order rate
  # constant with no molecular-weight ratio, and Section 2.4 states the
  # model is "parameterized in first order rate constants and apparent
  # volumes of distribution". Every state is therefore an amount in
  # buprenorphine mass equivalents (mg); the metabolite volumes are apparent
  # volumes estimated against the measured ng/mL metabolite concentrations.
  compartmentData <- list(
    depot = list(analyte = "buprenorphine", units = "mg", specimen = "administration site", verified = TRUE),
    presystemic = list(analyte = "buprenorphine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "buprenorphine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "buprenorphine", units = "mg", specimen = "not applicable", verified = TRUE),
    central_norbup = list(
      analyte = "norbuprenorphine",
      units = "mg (buprenorphine mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_bupg = list(
      analyte = "buprenorphine-3-glucuronide",
      units = "mg (buprenorphine mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_norbupg = list(
      analyte = "norbuprenorphine-3-glucuronide",
      units = "mg (buprenorphine mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the covariate analysis (Santiago 2020 Discussion); no statistically significant relationship, not retained."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in the covariate analysis (Santiago 2020 Discussion); no statistically significant relationship, not retained."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'gender' in the covariate analysis (Santiago 2020 Discussion); no statistically significant relationship, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    n_observations = 307,
    age_mean = "46.7 years (12 recruited participants)",
    weight_mean = "68 kg (151 lb; 12 recruited participants)",
    sex_female_pct = 50,
    race_ethnicity = "Puerto Rican (participants, parents and grandparents born and raised in Puerto Rico)",
    disease_state = "Opioid use disorder, stable maintenance phase (>= 3 months) on sublingual buprenorphine/naloxone film (Suboxone)",
    dose_range = "4-16 mg buprenorphine sublingual once daily (mean 7.64 mg; most 8 mg, three 4 mg, one 16 mg)",
    regions = "Puerto Rico",
    sampling = "Pre-dose and 0.5, 1, 2, 3, 4, 6 and 8 h after the observed daily dose at steady state",
    notes = paste(
      "12 recruited (6 male, 6 female); one male excluded for suspected",
      "extra self-administration, leaving 11 for NCA; 10 patients and 307",
      "BUP, Nor-BUP, BUP-g and Nor-BUP-g concentrations in the population",
      "PK analysis (Santiago 2020 Sections 3 and 3.2)."
    )
  )

  ini({
    # Absorption and buccal (pre-systemic) compartment, Santiago 2020
    # Table 4 and Figure 3: Depot --kA--> Buccal; Buccal --k12--> BUP
    # central; Buccal --k14--> BUP-g.
    lka <- log(2.54); label("Absorption rate constant depot -> buccal, KA (1/h)") # Table 4 KA = 2.54 1/h, RSE 58%
    lk_presystemic_central <- log(2.34); label("Buccal -> buprenorphine central rate constant, K12 (1/h)") # Table 4 K12 = 2.34 1/h, RSE 34%
    lk_presystemic_central_bupg <- log(1.29); label("Buccal -> BUP-g (pre-systemic glucuronidation) rate constant, K14 (1/h)") # Table 4 K14 = 1.29 1/h, RSE 61%

    # Buprenorphine disposition
    lk12 <- log(0.218); label("Buprenorphine central -> peripheral rate constant, K26 (1/h)") # Table 4 K26 = 2.18e-1 1/h, RSE 23%
    lk21 <- log(0.0410); label("Buprenorphine peripheral -> central rate constant, K62 (1/h)") # Table 4 K62 = 4.10e-2 1/h, RSE 14%
    lk_bupg_form <- log(0.128); label("Buprenorphine -> BUP-g formation rate constant, K24 (1/h)") # Table 4 K24 = 1.28e-1 1/h, RSE 32%
    lk_norbup_form <- log(0.0643); label("Buprenorphine -> Nor-BUP formation rate constant, K23 (1/h)") # Table 4 K23 = 6.43e-2 1/h, RSE 36%
    lvc <- log(861); label("Apparent central volume of buprenorphine and Nor-BUP, V2/F (L)") # Table 4 V2/F = 861 L, RSE 11%

    # Metabolite disposition
    lk_norbupg_form_norbup <- log(0.123); label("Nor-BUP -> Nor-BUP-g formation rate constant, K35 (1/h)") # Table 4 K35 = 1.23e-1 1/h, RSE 52%
    lk_norbupg_form_bupg <- log(0.873); label("BUP-g -> Nor-BUP-g conversion rate constant, K45 (1/h)") # Table 4 K45 = 8.73e-1 1/h, RSE 43%
    # Table 4 prints K30 = 3.81 x 10^-4; the abstract and Section 3.2 both
    # give 3.81 x 10^-3 and the Table 4 bootstrap 95% interval is
    # 3.11e-3 to 4.97e-3, so the table exponent is a typesetting error.
    lkel_norbup <- log(0.00381); label("Nor-BUP elimination rate constant, K30 (1/h)") # Abstract and Section 3.2 K30 = 3.81e-3 1/h (Table 4 misprints 3.81e-4; bootstrap CI 3.11e-3 to 4.97e-3), RSE 21%
    lkel_norbupg <- log(0.127); label("Nor-BUP-g elimination rate constant, K50 (1/h)") # Table 4 K50 = 1.27e-1 1/h, RSE 15%
    lvc_bupg <- log(702); label("Apparent central volume of BUP-g and Nor-BUP-g, V3/F (L)") # Table 4 V3/F = 702 L, RSE 16%

    # IIV, exponential (Section 2.4); Table 4 reports CV%, converted as
    # omega^2 = log(1 + CV^2). Off-diagonal elements not significant.
    etalk_bupg_form ~ 0.155577 # Table 4 IIV K24 = 41% -> log(1 + 0.41^2)
    etalk_norbup_form ~ 0.333885 # Table 4 IIV K23 = 63% -> log(1 + 0.63^2)
    etalk_norbupg_form_norbup ~ 0.398776 # Table 4 IIV K35 = 70% -> log(1 + 0.70^2)
    etalk_norbupg_form_bupg ~ 0.270874 # Table 4 IIV K45 = 56% -> log(1 + 0.56^2)
    etalkel_norbupg ~ 0.255933 # Table 4 IIV K50 = 54% -> log(1 + 0.54^2)

    # Residual error: additive on log-transformed concentrations (Section 2.4)
    expSd <- 0.38; label("Additive log-scale residual SD, buprenorphine (fraction)") # Table 4 residual error BUP = 38%
    expSd_norbup <- 0.29; label("Additive log-scale residual SD, Nor-BUP (fraction)") # Table 4 residual error Nor-BUP = 29%
    expSd_bupg <- 0.80; label("Additive log-scale residual SD, BUP-g (fraction)") # Table 4 residual error BUP-g = 80%
    expSd_norbupg <- 0.26; label("Additive log-scale residual SD, Nor-BUP-g (fraction)") # Table 4 residual error Nor-BUP-g = 26%
  })
  model({
    ka <- exp(lka)
    k_presystemic_central <- exp(lk_presystemic_central)
    k_presystemic_central_bupg <- exp(lk_presystemic_central_bupg)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k_bupg_form <- exp(lk_bupg_form + etalk_bupg_form)
    k_norbup_form <- exp(lk_norbup_form + etalk_norbup_form)
    k_norbupg_form_norbup <- exp(lk_norbupg_form_norbup + etalk_norbupg_form_norbup)
    k_norbupg_form_bupg <- exp(lk_norbupg_form_bupg + etalk_norbupg_form_bupg)
    kel_norbup <- exp(lkel_norbup)
    kel_norbupg <- exp(lkel_norbupg + etalkel_norbupg)

    # V2 is shared by buprenorphine and Nor-BUP; V3 by BUP-g and Nor-BUP-g
    # (Santiago 2020 Section 2.4).
    vc <- exp(lvc)
    vc_norbup <- vc
    vc_bupg <- exp(lvc_bupg)
    vc_norbupg <- vc_bupg

    d/dt(depot) <- -ka * depot
    d/dt(presystemic) <- ka * depot - (k_presystemic_central + k_presystemic_central_bupg) * presystemic
    d/dt(central) <- k_presystemic_central * presystemic - (k_bupg_form + k_norbup_form + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_norbup) <- k_norbup_form * central - (k_norbupg_form_norbup + kel_norbup) * central_norbup
    d/dt(central_bupg) <- k_presystemic_central_bupg * presystemic + k_bupg_form * central - k_norbupg_form_bupg * central_bupg
    d/dt(central_norbupg) <- k_norbupg_form_norbup * central_norbup + k_norbupg_form_bupg * central_bupg - kel_norbupg * central_norbupg

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_norbup <- 1000 * central_norbup / vc_norbup
    Cc_bupg <- 1000 * central_bupg / vc_bupg
    Cc_norbupg <- 1000 * central_norbupg / vc_norbupg

    Cc ~ lnorm(expSd)
    Cc_norbup ~ lnorm(expSd_norbup)
    Cc_bupg ~ lnorm(expSd_bupg)
    Cc_norbupg ~ lnorm(expSd_norbupg)
  })
}
