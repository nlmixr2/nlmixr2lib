Nixon_2022_ketoprofen_cortisol_piglet <- function() {
  description <- paste(
    "Preclinical (piglet). Population PK/PD model of S-(+)-ketoprofen in",
    "6-day-old male piglets given racemic ketoprofen 3.0 mg/kg IM two hours",
    "before surgical castration and tail-docking (Nixon 2022). One-compartment",
    "plasma PK with first-order absorption (micro-constant parameterisation,",
    "apparent V/F per kg), a hypothetical effect compartment (Ke0), and",
    "plasma cortisol (percent of the time-matched untreated castrated",
    "control) as an indirect-response model with sigmoid inhibition of its",
    "zero-order production by the effect-site concentration. Fitted",
    "sequentially (PK, then PD) in Phoenix NLME; residual-error magnitudes",
    "were not reported."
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
      analyte = "ketoprofen (racemic dose)",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "S-(+)-ketoprofen",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Amount per kg body weight; Cc = central / vc in ug/mL. The racemic dose enters the depot and only the S-(+)-enantiomer was modelled."
    ),
    effect = list(
      analyte = "S-(+)-ketoprofen",
      units = "ug/mL",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Hypothetical effect-compartment concentration (Nixon 2022 Figure 2, 'Ketoprofen-Cortisol model')."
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
    dose_range = "ketoprofen (racemic) 3.0 mg/kg IM, single dose",
    regions = "USA (North Carolina State University)",
    notes = paste(
      "Eight piglets per treatment group, data from the randomised study of",
      "Nixon et al. 2020/2021; cortisol percentages are relative to the",
      "castrated untreated saline group. Plasma S-(+)-ketoprofen by HPLC-UV",
      "(LOQ 0.05 ug/mL); plasma cortisol by radioimmunoassay (Nixon 2022",
      "'Sample analysis'). Body weight not reported."
    )
  )

  ini({
    lka <- log(5.63); label("Absorption rate constant Ka (1/h)") # Table 2: Ka = 5.63 1/h (CV 13.65%)
    lkel <- log(0.20091); label("Elimination rate constant Ke (1/h)") # Table 2: Ke = 0.20 1/h; 0.20091 = log(2)/3.45 h from 'Ke t1/2' (more significant figures; CL/F / Vd/F = 60.66/302.11 = 0.2008)
    lvc <- log(0.30211); label("Apparent volume of distribution Vd/F per kg (L/kg)") # Table 2: Vd/F = 302.11 mL/kg

    lke0 <- log(15.35); label("Effect-compartment equilibration rate constant Ke0 (1/h)") # Table 5: Ke0 = 15.35 1/h (CV 48.56%)
    lkin <- log(65.46); label("Zero-order cortisol production rate Kin (%/h)") # Table 5: Kin = 65.46 %/h (CV 28.11%)
    lkout <- log(0.72); label("First-order cortisol removal rate constant Kout (1/h)") # Table 5: Kout = 0.72 1/h (CV 25.41%)
    limax <- log(0.73); label("Maximal fractional inhibition of cortisol production Imax (fraction)") # Table 5: Imax = 73.00 % -> 0.73 in Equation 4
    lic50 <- log(2.56); label("Effect-site concentration at half-maximal inhibition IC50 (ug/mL)") # Table 5: IC50 = 2.56 ug/mL (CV 35.68%)
    hill <- 1.90; label("Sigmoidicity exponent gamma (unitless)") # Table 5: Gamma = 1.90 (CV 29.86%)

    etalkel ~ 0.052911 # Table 2: Ke IIV 23.31% -> log(1 + 0.2331^2)
    etalvc ~ 0.016555 # Table 2: Vd/F IIV 12.92% -> log(1 + 0.1292^2)
    etalkin ~ 0.087725 # Table 5: Kin IIV 30.28% -> log(1 + 0.3028^2)
    etalic50 ~ 0.932 # Table 5: IC50 IIV 124.08% -> log(1 + 1.2408^2)
    etahill ~ 0.48369 # Table 5: Gamma IIV 78.87% -> log(1 + 0.7887^2)

    propSd <- fixed(0); label("Proportional residual error on plasma S-(+)-ketoprofen, magnitude not reported (fraction)") # Equation 2 form; sigma not reported
    propSd_cortisol <- fixed(0); label("Proportional residual error on cortisol percent of control, magnitude not reported (fraction)") # Equation 6 form; sigma not reported
  })
  model({
    ka <- exp(lka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    ke0 <- exp(lke0)
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout)
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50)
    hill_i <- hill * exp(etahill)

    # mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    d/dt(effect) <- ke0 * (Cc - effect)
    # Equation 4 applied to cortisol with the effect-site concentration
    inh <- imax * effect^hill_i / (effect^hill_i + ic50^hill_i)
    d/dt(cortisol) <- kin * (1 - inh) - kout * cortisol
    cortisol(0) <- kin / kout

    Cc ~ prop(propSd)
    cortisol ~ prop(propSd_cortisol)
  })
}
