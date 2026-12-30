Gutierrez_2012_doxycycline_dog_iv <- function() {
  description <- paste(
    "Preclinical (dog). Two-compartment intravenous pharmacokinetic model for",
    "doxycycline hyclate in healthy mongrel dogs given a single 10 mg/kg",
    "intravenous bolus of a freshly prepared aqueous solution (Gutierrez",
    "2012, IV arm of a three-route crossover). The authors fitted each dog",
    "separately by curve stripping in PKAnalyst (biexponential, Model 7) and",
    "published only the means of the individual estimates (Table 1). The",
    "packaged model encodes the Table 1 mean macro-constants alpha and beta",
    "with the central volume and k21 derived from the mean coefficients A",
    "and B. Volumes are per kg body weight, so the dose is given in mg/kg",
    "and central/vc is ug/mL. No between-animal variability or residual",
    "error was estimated by the two-stage analysis, so none is carried.",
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

  # Table 1 reports volumes in L/kg and the biexponential coefficients in
  # ug/mL for a 10 mg/kg dose, so the dose is carried per kg in mg/kg and
  # central/vc (mg/kg over L/kg) is mg/L = ug/mL, the unit of the assay.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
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
      "Doxycycline hyclate 10 mg/kg single intravenous bolus of a 10%",
      "aqueous solution made immediately before injection, about 1 mL/10 kg,",
      "into the cephalic vein",
      sep = " "
    ),
    regions = "Mexico (Universidad Nacional Autonoma de Mexico, Mexico City)",
    notes = paste(
      "Twelve dogs (7 males, 5 bitches) each received the IV solution, the",
      "oral tablet and the subcutaneous long-acting preparation in a",
      "crossover with 21-day washouts. Blood was sampled through a radial",
      "catheter at 0, 0.5, 1, 2, 3, 4, 6, 8, 10, 12, 24 and 48 h after the",
      "IV dose (Figure 1). Serum doxycycline was measured by microbiological",
      "agar diffusion with Bacillus cereus (linear 0.05-10 ug/mL, LOQ",
      "0.01 ug/mL).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1, column 'Doxycycline IV'. Each value is the
    # mean of twelve individual PKAnalyst curve-stripping fits of the
    # biexponential C(t) = A exp(-alpha t) + B exp(-beta t) (Methods,
    # Equation 3), not a population estimate. The packaged parameters are
    # the macro-constants alpha and beta and, from the mean coefficients
    # A = 14.99 and B = 8.50 ug/mL at the 10 mg/kg dose,
    #
    #   vc  = Dose / (A + B)                      = 10 / 23.49
    #   k21 = (A * beta + B * alpha) / (A + B)
    #
    # The printed Table 1 rows 'A (h-1)' and 'B (h-1)' carry a unit typo:
    # they are the zero-time intercepts (ug/mL), and A + B = 23.49 ug/mL
    # matches the printed Cs0 = 23.54 ug/mL.
    # ------------------------------------------------------------------------
    lalpha <- fixed(log(2.49))
    label("Distribution-phase hybrid rate constant alpha (1/h)")
    # Table 1, row 'alpha (h-1)' = 2.49 +/- 0.02

    lbeta <- fixed(log(0.09))
    label("Terminal-phase hybrid rate constant beta (1/h)")
    # Table 1, row 'beta (h-1)' = 0.09 +/- 0.003

    lvc <- fixed(log(0.425713))
    label("Central volume of distribution; Dose / (A + B) (L/kg)")
    # Derived: Methods dose 10 mg/kg; Table 1 'A' 14.99 + 'B' 8.50 ug/mL; 10 / 23.49 = 0.425713 L/kg

    lk21 <- fixed(log(0.958450))
    label("Peripheral to central rate constant k21; (A beta + B alpha) / (A + B) (1/h)")
    # Derived: Table 1 'A' 14.99, 'B' 8.50 ug/mL, 'alpha' 2.49, 'beta' 0.09 1/h; 22.5141 / 23.49 = 0.958450 1/h

    # ------------------------------------------------------------------------
    # Residual error. The curve-stripping fits report goodness of fit only
    # (r >= 0.99, AIC); no residual-error model or magnitude is given, so the
    # proportional SD is fixed at 0.
    # ------------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual SD; not reported (fraction)")
  })

  model({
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

    # Intravenous bolus into central (Methods, Equation 3)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg over L/kg gives mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
