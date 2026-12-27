Nixon_2022_flunixin_cortisol_piglet <- function() {
  description <- paste(
    "Preclinical (piglet). Population PK/PD model of flunixin in 6-day-old",
    "male piglets given flunixin 2.2 mg/kg IM two hours before",
    "surgical castration and tail-docking (Nixon 2022). Two-compartment",
    "plasma PK with first-order absorption (micro-constant parameterisation:",
    "Ka, Ke, K12, K21 and apparent V/F per kg) and plasma cortisol (percent",
    "of the time-matched untreated castrated control) as an indirect-response",
    "model with hyperbolic (Imax) inhibition of its zero-order production by",
    "the plasma flunixin concentration. Fitted sequentially (PK, then PD) in",
    "Phoenix NLME; proportional PK and Poisson-type (power 0.5) cortisol",
    "residual errors with unreported magnitudes."
  )
  reference <- paste(
    "Nixon E, Chittenden JT, Baynes RE, Messenger KM.",
    "Pharmacokinetic/pharmacodynamic modeling of ketoprofen and flunixin at",
    "piglet castration and tail-docking. J Vet Pharmacol Ther.",
    "2022;45(5):450-466. doi:10.1111/jvp.13083"
  )
  vignette <- "Nixon_2022_nsaid_piglet_castration"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "flunixin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "flunixin",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount per kg body weight; Cc = central / vc in ug/mL."
    ),
    peripheral1 = list(
      analyte = "flunixin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    cortisol = list(
      analyte = "cortisol (percent of time-matched untreated castrated control)",
      units = "%",
      specimen = "plasma",
      verified = TRUE,
      notes = "Plasma cortisol expressed relative to the untreated castrated and tail-docked control group (Nixon 2022 'The pharmacodynamic models'); baseline kin / kout."
    )
  )

  population <- list(
    species = "pig (piglet)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "6 days",
    sex_female_pct = 0,
    disease_state = "healthy male piglets undergoing routine surgical castration and tail-docking 2 h after dosing",
    dose_range = "flunixin 2.2 mg/kg IM, single dose",
    regions = "USA (North Carolina State University)",
    notes = paste(
      "Eight piglets per treatment group, data from the randomised study of",
      "Nixon et al. 2020/2021; cortisol percentages are relative to the",
      "castrated untreated saline group. Plasma flunixin by UPLC-MS/MS (LOQ",
      "0.0005 ug/mL); plasma cortisol by radioimmunoassay (Nixon 2022 'Sample",
      "analysis'). Body weight not reported. The flunixin-PGE2 model did not",
      "pass validation and was not reported."
    )
  )

  ini({
    lka <- log(6.68); label("Absorption rate constant Ka (1/h)") # Table 6: Ka = 6.68 1/h (CV 22.29%)
    lkel <- log(0.15682); label("Elimination rate constant Ke (1/h)") # Table 6: Ke = 0.16 1/h; 0.15682 = log(2)/4.42 h from 'Ke t1/2' (CL/F / Vd/F = 99.73/636.17 = 0.1568)
    lk12 <- log(0.11); label("Central-to-peripheral rate constant K12 (1/h)") # Table 6: K12 = 0.11 1/h (CV 40.66%)
    lk21 <- log(0.16); label("Peripheral-to-central rate constant K21 (1/h)") # Table 6: K21 = 0.16 1/h (CV 41.66%)
    lvc <- log(0.63617); label("Apparent central volume of distribution Vd/F per kg (L/kg)") # Table 6: Vd/F = 636.17 mL/kg

    lkin <- log(44.93); label("Zero-order cortisol production rate Kin (%/h)") # Table 7: Kin = 44.93 %/h (CV 33.89%)
    lkout <- log(0.46); label("First-order cortisol removal rate constant Kout (1/h)") # Table 7: Kout = 0.46 1/h (CV 26.78%)
    limax <- log(0.7202); label("Maximal fractional inhibition of cortisol production Imax (fraction)") # Table 7: Imax = 72.02 % -> 0.7202 in Equation 7
    lic50 <- log(0.059); label("Plasma concentration at half-maximal inhibition IC50 (ug/mL)") # Table 7: IC50 = 0.059 ug/mL (CV 47.70%)

    etalkel ~ 0.094262 # Table 6: Ke IIV 31.44% -> log(1 + 0.3144^2)
    etalk12 ~ 0.41747 # Table 6: K12 IIV 71.98% -> log(1 + 0.7198^2)
    etalk21 ~ 0.64097 # Table 6: K21 IIV 94.78% -> log(1 + 0.9478^2)
    etalvc ~ 0.15587 # Table 6: Vd/F IIV 41.07% -> log(1 + 0.4107^2)
    etalkin ~ 0.13875 # Table 7: Kin IIV 38.58% -> log(1 + 0.3858^2)
    etalimax ~ 0.01743 # Table 7: Imax IIV 13.26% -> log(1 + 0.1326^2)
    etalic50 ~ 0.011215 # Table 7: IC50 IIV 10.62% -> log(1 + 0.1062^2)

    propSd <- fixed(0); label("Proportional residual error on plasma flunixin, magnitude not reported (fraction)") # Equation 2 form; sigma not reported
    propSd_cortisol <- fixed(0); label("Power residual error SD on cortisol percent of control, magnitude not reported (unitless)") # Equation 8: EObs = Epred + Epred^0.5 * eps; sigma not reported
    powExp_cortisol <- fixed(0.5); label("Power-error exponent on cortisol percent of control (unitless)") # Equation 8: Epred^0.5 ('Poisson model')
  })
  model({
    ka <- exp(lka)
    kel <- exp(lkel + etalkel)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    vc <- exp(lvc + etalvc)
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout)
    imax <- exp(limax + etalimax)
    ic50 <- exp(lic50 + etalic50)

    # mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Equation 7: indirect response, hyperbolic inhibition of cortisol production
    d/dt(cortisol) <- kin * (1 - imax * Cc / (Cc + ic50)) - kout * cortisol
    cortisol(0) <- kin / kout

    Cc ~ prop(propSd)
    cortisol ~ pow(propSd_cortisol, powExp_cortisol)
  })
}
