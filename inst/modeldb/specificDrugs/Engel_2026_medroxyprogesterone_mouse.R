Engel_2026_medroxyprogesterone_mouse <- function() {
  description <- "Preclinical (mouse). Two-compartment PK model for plasma medroxyprogesterone acetate after a single intravenous bolus (65 ug) in female BALB/c mice, fitted in Phoenix NLME in the macro-constant (A, alpha, B, beta) parameterisation and used as the unit impulse response for deconvolving absorption from a cabotegravir / medroxyprogesterone acetate in situ-forming implant"
  reference <- paste(
    "Engel N, Oliveira D, Sykes C, Schauer AP, King JL, Le T, Benhabbour SR,",
    "Cottrell M.",
    "Intravenous and Subcutaneous Pharmacokinetic Modeling to Support the",
    "Development of Long-Acting Multipurpose Prevention Technology for HIV and",
    "Pregnancy. Biomedicines. 2026;14(4):873.",
    "doi:10.3390/biomedicines14040873",
    sep = " "
  )
  vignette <- "Engel_2026_cabotegravir_medroxyprogesterone_mouse"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- "central"

  # No covariates: the paper found weight-normalised dosing did not change the
  # fit (Discussion), and covariate search was not attempted.
  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "medroxyprogesterone acetate", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "medroxyprogesterone acetate", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = 24,
    n_studies = 1,
    age_range = "8-10 weeks",
    sex_female_pct = 100,
    disease_state = "healthy adult female mice",
    dose_range = "65 ug single intravenous bolus of medroxyprogesterone acetate solution",
    regions = "USA (University of North Carolina at Chapel Hill)",
    notes = paste(
      "Engel 2026 Sections 2.1 and 3: sparse destructive design, 3 mice per",
      "time point (0.08, 1, 3, 6, 8, 18, 24 and 30 h) with one plasma sample",
      "per mouse; 24 IV samples. All samples after 8 h were below the 0.5 ng/mL",
      "LLOQ; the first BLQ time (18 h) was imputed at LLOQ/2 (Beal M6) and",
      "later BLQ values were dropped, leaving 18 modelled observations.",
      "Body weights are not reported. A separate group received a 60 ug",
      "subcutaneous bolus, analysed by NCA only: subcutaneous bioavailability",
      "42% (Table 1). The subcutaneous absorption was not modelled."
    )
  )

  ini({
    # Phoenix NLME two-compartment macro model fitted to the IV data (FOCE
    # ELS; Table 2 'MPA Estimates'). Section 2.3 normalises the
    # macro-constants A and B (ng/mL) by the IV dose Dref = 65 ug to give the
    # unit impulse response, Discussion Equation (3):
    #   UIR(t) = 0.0386 exp(-10.5 t) + 0.00675 exp(-0.65 t)   (ng/mL per ng)
    # It is written here with the canonical two-compartment identities so the
    # model is dose proportional and its impulse response equals Equation (3):
    #   vc  = Dref / (A + B)
    #   k21 = (A * beta + B * alpha) / (A + B)
    #   kel = alpha * beta / k21
    #   k12 = alpha + beta - k21 - kel
    # with A = 2506 ng/mL and B = 439 ng/mL.
    lalpha <- log(10.5); label("Distribution-phase hybrid rate constant alpha (1/h)") # Table 2 'MPA Estimates' alpha = 10.5 1/h (CV 23%); Abstract; Equation (3)
    lbeta <- log(0.65); label("Terminal-phase hybrid rate constant beta (1/h)") # Table 2 'MPA Estimates' beta = 0.65 1/h (CV 6.3%); Abstract; Equation (3)
    lvc <- log(0.02207131); label("Central volume of distribution; Dref / (A + B) (L)") # derived: Section 2.3 Dref = 65 ug; Table 2 'MPA Estimates' A = 2506 ng/mL, B = 439 ng/mL; 65 / 2945 ug/L = 0.02207131 L
    lk21 <- log(2.118302); label("Peripheral to central rate constant k21; (A beta + B alpha) / (A + B) (1/h)") # derived: Table 2 'MPA Estimates' A = 2506, B = 439 ng/mL, alpha = 10.5, beta = 0.65 1/h

    # Random effects were included on alpha and B (Results: 'without random
    # effects for A and beta'), but their variances are not reported
    # (Discussion: 'random effect parameter estimates are not explicitly
    # reported'), so the model carries typical values only and no etas.

    # Results: 'log additive error' (additive on the log scale = log-normal).
    # Its magnitude is not reported, so the SD is fixed to zero.
    expSd <- fixed(0); label("Log-scale residual SD; magnitude not reported (unitless)") # Results paragraph 4: log additive error; magnitude not reported
  })

  model({
    # 1. Typical-value parameters (random-effect variances not reported)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    vc <- exp(lvc)
    k21 <- exp(lk21)

    # 2. Micro-constants from alpha * beta = kel * k21 and
    #    alpha + beta = kel + k12 + k21
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    # Clearance-parameterisation equivalents (derived outputs)
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # 3. ODE system: IV bolus into central
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation: central in ug, vc in L -> ug/L = ng/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
