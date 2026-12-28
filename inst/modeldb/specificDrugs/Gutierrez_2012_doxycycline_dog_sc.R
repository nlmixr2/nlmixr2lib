Gutierrez_2012_doxycycline_dog_sc <- function() {
  description <- paste(
    "Preclinical (dog). Two-compartment pharmacokinetic model with",
    "first-order absorption for a subcutaneous long-acting poloxamer",
    "(beta-cyclodextrin complex) formulation of doxycycline hyclate",
    "(DOX-h-LA, 100 mg/mL) in healthy mongrel dogs given a single 10 mg/kg",
    "dose split over several 0.3 mL injection sites (Gutierrez 2012, SC arm",
    "of a three-route crossover). The authors fitted each dog separately by",
    "curve stripping in PKAnalyst (Model 13, Equation 2) and published only",
    "the means of the individual estimates (Table 1). The packaged model",
    "encodes the Table 1 mean macro-constants alpha and beta; ka (not",
    "printed) is back-solved from the mean Tmax, and V/F and k21 follow from",
    "the mean coefficients A and B. Parameters are apparent (the SC",
    "bioavailability relative to IV was 199.48%) and per kg body weight. No",
    "between-animal variability or residual error was estimated by the",
    "two-stage analysis, so none is carried.",
    sep = " "
  )
  reference <- paste(
    "Gutierrez L, Velasco ZH, Vazquez C, Vargas D, Sumano H.",
    "Pharmacokinetics of an injectable long-acting formulation of",
    "doxycycline hyclate in dogs.",
    "Acta Vet Scand. 2012;54(1):35.",
    "doi:10.1186/1751-0147-54-35.",
    sep = " "
  )
  vignette <- "Gutierrez_2012_doxycycline_dog"

  # Volumes are L/kg and the dose mg/kg, so central/vc is mg/L = ug/mL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "doxycycline",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "dog (mongrel)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "2-9 years",
    weight_range = "10-23 kg (mean +/- SD 18 +/- 4.2 kg)",
    sex_female_pct = 100 * 5 / 12,
    disease_state = "Clinically healthy",
    dose_range = paste(
      "Doxycycline hyclate 10 mg/kg single subcutaneous dose of the",
      "long-acting poloxamer preparation (100 mg/mL), in equally divided",
      "volumes of at most 0.3 mL per site in the costal area",
      sep = " "
    ),
    regions = "Mexico (Universidad Nacional Autonoma de Mexico, Mexico City)",
    notes = paste(
      "Twelve dogs (7 males, 5 bitches) each received the IV solution, the",
      "oral tablet and the subcutaneous long-acting preparation in a",
      "crossover with 21-day washouts. Blood was sampled through a radial",
      "catheter from 0 to 200 h after the SC dose (Methods; Figure 1 shows",
      "means at 1-48 h and at 200 h). Serum doxycycline was measured by",
      "microbiological agar diffusion with Bacillus cereus (linear",
      "0.05-10 ug/mL, LOQ 0.01 ug/mL). A painless, apparently",
      "non-inflammatory bulge persisted at the injection sites for up to",
      "30 days.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Table 1, column 'Doxycycline SC'. Each value is the mean of twelve
    # individual PKAnalyst fits of Equation 2,
    #   C(t) = A exp(-alpha t) + B exp(-beta t) - C exp(-KAB t),
    # a two-compartment model with first-order input and no lag (so C = A + B
    # and C(0) = 0). Table 1 prints A = 2.16 and B = 0.86 ug/mL (the row
    # unit 'h-1' is a typo for the intercepts), alpha = 0.07 and
    # beta = 0.005 1/h, but neither C nor the SC absorption rate ('K1/2ab'
    # is '-' for SC).
    #
    # ka is back-solved, not fitted: it is the root of dC/dt = 0 at the
    # Table 1 mean Tmax = 2.11 h of Equation 2 with these A, B, alpha, beta
    # (the only root above alpha; the other root, 0.0495 1/h, gives a curve
    # that is near zero at 10 h). With that ka, the extravascular
    # coefficients
    #   A = (D/V) ka (k21 - alpha) / ((ka - alpha) (beta - alpha))
    #   B = (D/V) ka (k21 - beta)  / ((ka - beta)  (alpha - beta))
    # give k21 from A / B and D/V from B:
    #   r   = (A / B) (ka - alpha) / (ka - beta) = 2.417266
    #   k21 = (alpha + r beta) / (1 + r)
    #   V/F = D / (B (ka - beta) (alpha - beta) / (ka (k21 - beta)))
    # The implied kel half-life (47.6 h) is within 5% of the printed
    # 'K1/2el' = 45.21 h, the implied Cmax 2.64 ug/mL is 6% below the
    # printed 2.8, and AUC0-inf 201.1 is 4% above the printed 194.18.
    # ------------------------------------------------------------------------
    lka <- fixed(log(1.735109))
    label("Absorption rate constant ka from the SC long-acting depot (1/h)")
    # Back-solved: Equation 2 peak at Table 1 'Tmax' = 2.11 h with 'A' 2.16, 'B' 0.86 ug/mL, 'alpha' 0.07, 'beta' 0.005 1/h

    lalpha <- fixed(log(0.07))
    label("Distribution-phase hybrid rate constant alpha (1/h)")
    # Table 1, row 'alpha (h-1)' = 0.07 +/- 0.004

    lbeta <- fixed(log(0.005))
    label("Terminal-phase hybrid rate constant beta (1/h)")
    # Table 1, row 'beta (h-1)' = 0.005 +/- 0.001

    lvc <- fixed(log(3.412526))
    label("Apparent central volume of distribution V/F per kg body weight (L/kg)")
    # Derived: dose 10 mg/kg over D/V = 2.930380 ug/mL from Table 1 'B' 0.86 ug/mL and the back-solved ka (see block comment)

    lk21 <- fixed(log(0.0240211))
    label("Peripheral to central rate constant k21 (1/h)")
    # Derived: Table 1 'A' 2.16 / 'B' 0.86 ratio with 'alpha' 0.07, 'beta' 0.005 1/h and the back-solved ka (see block comment)

    # ------------------------------------------------------------------------
    # Residual error. No residual-error model or magnitude is reported for
    # the individual curve-stripping fits, so the proportional SD is fixed
    # at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
    ka <- exp(lka)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    vc <- exp(lvc)
    k21 <- exp(lk21)

    # Micro-constants from alpha * beta = kel * k21 and
    # alpha + beta = kel + k12 + k21
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel

    # Clearance-parameterisation equivalents (derived outputs)
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # SC dose into depot; first-order absorption (Methods, Equation 2)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
