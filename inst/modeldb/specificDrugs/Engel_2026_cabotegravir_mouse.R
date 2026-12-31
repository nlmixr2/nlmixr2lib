Engel_2026_cabotegravir_mouse <- function() {
  description <- "Preclinical (mouse). Two-compartment PK model for plasma cabotegravir after a single intravenous bolus (66 ug) in female BALB/c mice, fitted in Phoenix NLME in the macro-constant (A, alpha, B, beta) parameterisation and used as the unit impulse response for deconvolving absorption from a cabotegravir / medroxyprogesterone acetate in situ-forming implant"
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
    central = list(analyte = "cabotegravir", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cabotegravir", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = 23,
    n_studies = 1,
    age_range = "8-10 weeks",
    sex_female_pct = 100,
    disease_state = "healthy adult female mice",
    dose_range = "66 ug single intravenous bolus of cabotegravir solution",
    regions = "USA (University of North Carolina at Chapel Hill)",
    notes = paste(
      "Engel 2026 Sections 2.1 and 3: sparse destructive design, about 3 mice",
      "per time point (0.08, 1, 3, 6, 8, 18, 24 and 30 h) with one plasma",
      "sample per mouse. 23 IV samples were collected (one mouse scheduled for",
      "30 h died after injection); one 24 h value was excluded as a Grubbs",
      "outlier. Body weights are not reported. A separate group received a",
      "60 ug subcutaneous bolus, analysed by NCA only: subcutaneous",
      "bioavailability 61% (Table 1). The subcutaneous absorption was not",
      "modelled."
    )
  )

  ini({
    # Phoenix NLME two-compartment macro model fitted to the IV data (QRPEM;
    # Table 2 'CAB Estimates'). Section 2.3 normalises the macro-constants
    # A and B (ng/mL) by the IV dose Dref = 66 ug to give the unit impulse
    # response, Discussion Equation (2):
    #   UIR(t) = 0.252 exp(-4.52 t) + 0.458 exp(-0.053 t)   (ng/mL per ng)
    # It is written here with the canonical two-compartment identities so the
    # model is dose proportional and its impulse response equals Equation (2):
    #   vc  = Dref / (A + B)
    #   k21 = (A * beta + B * alpha) / (A + B)
    #   kel = alpha * beta / k21
    #   k12 = alpha + beta - k21 - kel
    # with A = 16,621 ng/mL and B = 30,206 ng/mL.
    lalpha <- log(4.52); label("Distribution-phase hybrid rate constant alpha (1/h)") # Abstract and Equation (2) alpha = 4.52 1/h; Table 2 'CAB Estimates' alpha = 4.5 1/h (CV 5.4%)
    lbeta <- log(0.053); label("Terminal-phase hybrid rate constant beta (1/h)") # Table 2 'CAB Estimates' beta = 0.053 1/h (CV 11%); Abstract; Equation (2)
    lvc <- log(0.001409443); label("Central volume of distribution; Dref / (A + B) (L)") # derived: Section 2.3 Dref = 66 ug; Table 2 'CAB Estimates' A = 16,621 ng/mL, B = 30,206 ng/mL; 66 / 46,827 ug/L = 0.001409443 L
    lk21 <- log(2.934462); label("Peripheral to central rate constant k21; (A beta + B alpha) / (A + B) (1/h)") # derived: Table 2 'CAB Estimates' A = 16,621, B = 30,206 ng/mL, beta = 0.053 1/h; alpha = 4.52 1/h (Abstract)

    # Random effects were included on A, B and beta (Results: 'without random
    # effects for alpha'), but their variances are not reported (Discussion:
    # 'random effect parameter estimates are not explicitly reported'), so the
    # model carries typical values only and no etas.

    # Results: 'power residual error'. Neither its coefficient nor its exponent
    # is reported, so the residual is encoded with a zero proportional SD.
    propSd <- fixed(0); label("Proportional residual SD; power-error magnitude not reported (fraction)") # Results paragraph 4: power residual error; coefficient and exponent not reported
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
    Cc ~ prop(propSd)
  })
}
