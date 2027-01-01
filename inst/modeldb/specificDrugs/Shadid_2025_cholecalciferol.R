Shadid_2025_cholecalciferol <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption,",
    "dose-dependent apparent bioavailability (Hill equation), and linear",
    "elimination describing maternal serum 25-hydroxyvitamin D (25(OH)D)",
    "during pregnancy after daily oral vitamin D3 (cholecalciferol)",
    "supplementation in 1,333 pregnant women from the VDAART and COPSAC2010",
    "trials (Shadid 2025). The absorption rate constant (0.323 1/h) and",
    "central volume (292 L) are adopted from Wan et al. (2022) and held",
    "constant; the central compartment is initialised at each mother's",
    "baseline serum 25(OH)D concentration times volume (no separate",
    "endogenous production term, with the apparent bioavailability > 1",
    "absorbing non-supplement vitamin D sources such as sunlight and diet).",
    "Clearance scales exponentially with maternal gestational age and as",
    "power functions of time-varying body weight and baseline serum 25(OH)D,",
    "with IIV on clearance and a constant 2.5 percent proportional residual",
    "error. Doses are in nmol of vitamin D3 (1 IU = 0.025 ug = 0.0650 nmol)",
    "and concentrations are in nmol/L of serum 25(OH)D (1 ng/mL = 2.496 nmol/L)."
  )
  reference <- paste(
    "Shadid ILC, Brustad N, Chawes BL, Moes DJAR, Weiss ST, Guchelaar HJ,",
    "Mirzakhani H. Pharmacokinetic modeling of prenatal vitamin D exposure",
    "and the impact on offspring asthma and pulmonary function.",
    "Biomed Pharmacother. 2025;183:117859.",
    "doi:10.1016/j.biopha.2025.117859.",
    "Structural backbone (ka and V) adapted from Wan et al. (2022)",
    "Br J Clin Pharmacol 88(3):1223-1234; see modellib('Wan_2022_colecalciferol').",
    sep = " "
  )
  vignette <- "Shadid_2025_cholecalciferol"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )

  covariateData <- list(
    EGA = list(
      description = "Maternal estimated gestational age during pregnancy",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying maternal gestational age during pregnancy; exponential",
        "effect on CL centred at 27.64 weeks (Table 2 equation; Table 2",
        "footnote prints rounded 27.6 weeks). Table 1 enrollment mean (SD):",
        "14.15 (2.72) weeks in VDAART (inclusion 10-18 weeks) and 24.31",
        "(0.82) weeks in COPSAC2010 (inclusion 22-26 weeks)."
      ),
      source_name = "GA"
    ),
    WT = list(
      description = "Maternal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying current maternal body weight obtained by linear",
        "interpolation between clinic measurements (Methods); power effect",
        "on CL normalised to 76.82 kg (Table 2 equation; Table 2 footnote",
        "prints rounded 76.8 kg). Range approximately 40-175 kg",
        "(Supplementary Figure S1C)."
      ),
      source_name = "WT"
    ),
    D25OH_BL = list(
      description = "Maternal baseline (pre-supplementation) serum 25-hydroxyvitamin D concentration",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per mother at trial enrollment. Plays two roles: sets",
        "the initial condition of the central compartment (central(0) =",
        "D25OH_BL * vc, matching the Wan 2022 structure) and enters CL as a",
        "power covariate normalised to 63.4 nmol/L (Table 2). Table 1 reports",
        "baseline 25(OH)D in ng/mL (VDAART mean 23.01 SD 10.21 ng/mL; COPSAC",
        "mean 30.58 SD 10.16 ng/mL); convert ng/mL to nmol/L by multiplying",
        "by 2.496 (Fig. 3 caption)."
      ),
      source_name = "BASE"
    )
  )

  # Covariates screened in the COSSAC / SCM covariate analysis (Methods,
  # Results, Supplementary Table S3, Supplementary Figure S1) but not
  # retained in the final model. Vitamin D treatment arm (400, 2800, 4400 IU
  # daily) is accounted for via the dose-dependent Hill bioavailability on
  # podo(depot) rather than as a separate covariate column.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Maternal age at enrollment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened on CL by visual inspection of IIV-vs-covariate plots and",
        "COSSAC (Methods, Supplementary Figure S1D); not retained. Table 1",
        "mean (SD): 27.41 (5.50) years in VDAART, 32.27 (4.35) years in COPSAC."
      ),
      source_name = "Maternal age"
    ),
    RACE_BLACK = list(
      description = "Maternal Black / African American race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black; White or Other)",
      notes = paste(
        "Maternal race (Black/African American, White, Other) improved OFV",
        "by -10 (p < 0.001) at COSSAC iteration #4 (Supplementary Table S3)",
        "but increased BICc by +4.9 (+5 in Table S3) and was excluded from",
        "the final model; no coefficient was published. Table 1: 329 (43.1%)",
        "in VDAART, 0 (0.0%) in COPSAC."
      ),
      source_name = "mRace"
    ),
    RACE_OTHER = list(
      description = "Maternal Other race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White or Black/African American)",
      notes = paste(
        "Screened as part of 3-level maternal race (mRace) on CL",
        "(Supplementary Table S3, Supplementary Figure S1F); excluded on BICc",
        "(+4.9). Table 1: 124 (16.2%) in VDAART, 26 (4.6%) in COPSAC."
      ),
      source_name = "mRace"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "cholecalciferol",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "25-hydroxyvitamin D",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1333L,
    n_studies = 2L,
    age_range = "mean 27.41 (SD 5.50) years in VDAART; mean 32.27 (SD 4.35) years in COPSAC (range ~18-48 years in Fig. S1D)",
    weight_range = "median 76.82 kg (Table 2; range ~40-175 kg in Fig. S1C); enrollment BMI mean 28.81 (SD 7.53) in VDAART and 24.63 (SD 4.49) kg/m^2 in COPSAC",
    sex_female_pct = 100,
    race_ethnicity = c(White = 64.1, Black = 24.7, Other = 11.3),
    ga_range = "enrollment 10-18 weeks (mean 14.15, SD 2.72) in VDAART and 22-26 weeks (mean 24.31, SD 0.82) in COPSAC; median time-varying GA 27.64 weeks",
    baseline_25ohd = "VDAART mean 23.01 (SD 10.21) ng/mL; COPSAC mean 30.58 (SD 10.16) ng/mL; pooled median 63.4 nmol/L (25.4 ng/mL)",
    disease_state = paste(
      "Pregnant women enrolled in VDAART (enriched for parental history of",
      "asthma, eczema or allergic rhinitis; n = 764) and COPSAC2010",
      "(unselected population-based birth cohort; n = 569)"
    ),
    dose_range = paste(
      "Daily oral vitamin D3 (cholecalciferol) during pregnancy: 400 IU/day",
      "(placebo + 400 IU prenatal vitamin, n = 665), 2800 IU/day (COPSAC",
      "2400 IU + 400 IU prenatal vitamin, n = 289), or 4400 IU/day (VDAART",
      "4000 IU + 400 IU prenatal vitamin, n = 379); equivalent to 26.0,",
      "182.0, and 286.0 nmol/day (1 IU = 0.025 ug = 0.0650 nmol)"
    ),
    regions = "United States (VDAART) and Denmark (COPSAC2010)",
    notes = paste(
      "Demographics from Shadid 2025 Table 1 (n = 1,333 mother-child pairs",
      "with complete baseline and post-intervention maternal serum 25(OH)D",
      "measurements used in the popPK model; 1,319 pairs entered downstream",
      "offspring clinical outcome regressions after excluding 14 AUC Z-score",
      "outliers outside [-3, 3]). Mean (SD) interval between measurements:",
      "19.69 (2.97) weeks in VDAART (DiaSorin Liaison CLIA) and 15.60 (1.77)",
      "weeks in COPSAC (LC-MS/MS, measured 1 week postpartum and treated as",
      "delivery steady state after mean 109 days of dosing). Fitted by SAEM",
      "in Monolix 2024R1."
    )
  )

  ini({
    # Structural PK parameters (Shadid 2025 Table 2).
    # ka and Vpop were adopted from Wan et al. (2022) and held constant due
    # to sparse sampling (2 samples per mother).
    lka   <- fixed(log(0.323)); label("First-order absorption rate constant of vitamin D3, from Wan 2022 (1/h)") # Table 2, ka = 0.323 /h (fixed)
    lvc   <- fixed(log(292));   label("Apparent central volume of distribution of 25(OH)D, from Wan 2022 (L)") # Table 2, Vpop = 292 L (fixed)
    lcl   <- log(0.23);         label("Clearance of 25(OH)D at EGA 27.64 weeks, WT 76.82 kg, D25OH_BL 63.4 nmol/L (L/h)") # Table 2, CLpop = 0.23 L/h (RSE 1%)

    # Dose-dependent apparent bioavailability Hill equation (Shadid 2025
    # Table 2): Fapp = Emax * Dose^n / (E50^n + Dose^n).
    # NOTE on E50 units: Table 2 prints 'E50 (IU) = 75 (3)', which is a
    # unit-label typo in the paper; Discussion reports Fapp = 15.1, 3.6,
    # and 1.9 for 400, 2800, and 4400 IU/day, which matches the equation
    # exclusively when Dose and E50 are in nmol of vitamin D3 (26.0, 182.0,
    # and 286.0 nmol -> Fapp = 15.16, 3.56, and 1.94).
    lemax <- log(18);   label("Maximum apparent bioavailability multiplier in dose-dependent Hill function (unitless)") # Table 2, Emax = 18 (RSE 2%)
    led50 <- log(75);   label("Daily vitamin D3 dose for half-maximal apparent bioavailability (nmol)") # Table 2, E50 = 75 (RSE 3%; printed '(IU)' in error, verified as nmol)
    hill  <- -1.58;     label("Hill exponent of dose-dependent apparent bioavailability (unitless)") # Table 2, n = -1.58 (RSE 2%; negative natural-scale Hill coefficient)

    # Covariate effects on CL (Shadid 2025 Table 2).
    # Table 2 MathML equation has a typesetting typo 'theta_EASE' for the
    # baseline exponent; the row below and footnote correctly print theta_BASE.
    cov_ega_cl      <- 0.016;  label("Exponential slope of maternal gestational age on CL (1/week)") # Table 2, theta_GA = 0.016 (RSE 9%)
    cov_wt_cl       <- 0.176;  label("Power exponent of body weight on CL (unitless)") # Table 2, theta_WT = 0.176 (RSE 9%)
    cov_d25oh_bl_cl <- -0.408; label("Power exponent of baseline serum 25(OH)D on CL (unitless)") # Table 2, theta_BASE = -0.408 (RSE 2%)

    # IIV (Shadid 2025 Table 2 and Supplementary Table S4).
    # Table 2 prints 'IIV on CL (%) = 44 (2) [1]'. Supplementary Table S4
    # leaks the raw Monolix omega_CL SD in the V = -25% column ('0.41 [-7%]'
    # alongside '44' and '48 [9.1%]'), confirming 0.44 is Monolix's log-scale
    # SD; nlmixr2 takes the variance 0.44^2 = 0.1936.
    etalcl ~ 0.1936 # Table 2, 'IIV on CL (%)' = 44 (RSE 2%, shrinkage 1%); Monolix omega_CL = 0.44 SD, variance 0.44^2 = 0.1936

    # Residual error (Shadid 2025 Methods and Table 2).
    propSd <- fixed(0.025); label("Proportional residual error (fraction)") # Table 2, Proportional error = 2.5% (fixed)
  })

  model({
    # 1. Structural and individual parameters
    ka   <- exp(lka)
    vc   <- exp(lvc)
    emax <- exp(lemax)
    ed50 <- exp(led50)

    # Table 2 CL equation:
    #   CL_ind = CL_pop * exp((GA - 27.64) * theta_GA) *
    #            (WT / 76.82)^theta_WT * (BASE / 63.4)^theta_BASE * exp(eta_CL)
    cl <- exp(lcl + etalcl) *
      exp((EGA - 27.64) * cov_ega_cl) *
      (WT / 76.82)^cov_wt_cl *
      (D25OH_BL / 63.4)^cov_d25oh_bl_cl

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment model with first-order absorption (Wan 2022 backbone)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Central compartment starts at each mother's baseline serum 25(OH)D
    # concentration times volume (same initial-condition structure as Wan 2022,
    # with no separate endogenous input rate; baseline declines at rate kel
    # while daily dosing scaled by Fapp maintains/raises serum 25(OH)D).
    central(0) <- D25OH_BL * vc

    # 4. Dose-dependent apparent bioavailability (Table 2 Hill equation):
    #    Fapp = Emax * Dose^n / (E50^n + Dose^n)
    #         = Emax / (1 + (Dose / E50)^(-n))
    #    Rewritten in the algebraically identical denominator form so that
    #    negative n (-1.58) never produces 0^(-1.58) = Inf/Inf = NaN.
    #    podo(depot) reads the administered dose amount (nmol) directly from
    #    the event record; guarded by podo(depot) > 0 for pre-dose times.
    if (podo(depot) > 0) {
      f_app <- emax / (1 + (podo(depot) / ed50)^(-hill))
    } else {
      f_app <- 0
    }
    f(depot) <- f_app

    # 5. Observation and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
