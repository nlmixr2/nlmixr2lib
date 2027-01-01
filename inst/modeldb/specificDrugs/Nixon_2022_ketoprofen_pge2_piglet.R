Nixon_2022_ketoprofen_pge2_piglet <- function() {
  description <- paste(
    "Preclinical (piglet). Population PK/PD model of S-(+)-ketoprofen in",
    "6-day-old male piglets given racemic ketoprofen 3.0 mg/kg IM two hours",
    "before surgical castration and tail-docking (Nixon 2022). One-compartment",
    "plasma PK with first-order absorption (micro-constant parameterisation,",
    "apparent V/F per kg); a driven subcutaneous interstitial-fluid (ISF)",
    "concentration with first-order uptake from and return towards plasma",
    "(Ke0in / Ke0out); and ISF prostaglandin E2 (PGE2, percent of the",
    "time-matched untreated castrated control) as an indirect-response model",
    "with sigmoid inhibition of its zero-order production by the ISF",
    "S-(+)-ketoprofen concentration. Fitted sequentially (PK, then PD) in",
    "Phoenix NLME; residual-error magnitudes were not reported."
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

  # PGE2 here is a percent-of-control readout of one paper's indirect-response
  # pool, not a registered biomarker state.
  paper_specific_compartments <- c("pge2")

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
      notes = "Amount per kg body weight; Cc = central / vc in ug/mL. The racemic dose enters the depot and only the S-(+)-enantiomer was modelled, so V/F absorbs the enantiomer fraction and chiral inversion."
    ),
    isf = list(
      analyte = "S-(+)-ketoprofen",
      units = "ug/mL",
      specimen = "tissue",
      verified = TRUE,
      notes = "Subcutaneous interstitial-fluid CONCENTRATION sampled by ultrafiltration probes (Nixon 2022 Equation 3). The state is driven by the plasma concentration and does not deplete the central compartment."
    ),
    pge2 = list(
      analyte = "prostaglandin E2 (percent of time-matched untreated castrated control)",
      units = "%",
      specimen = "tissue",
      verified = TRUE,
      notes = "Subcutaneous ISF PGE2 expressed relative to the untreated castrated and tail-docked control group (Nixon 2022 'The pharmacodynamic models'); baseline kin / kout."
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
      "Nixon et al. 2020/2021 (saline, meloxicam, flunixin, ketoprofen and",
      "sham arms); PGE2 percentages are relative to the castrated untreated",
      "saline group. Plasma S-(+)-ketoprofen by HPLC-UV (LOQ 0.05 ug/mL), ISF",
      "S-(+)-ketoprofen by UPLC-MS/MS (LOQ 0.001 ug/mL), ISF PGE2 by ELISA",
      "(Nixon 2022 'Sample analysis'). Body weight not reported."
    )
  )

  ini({
    lka <- log(5.63); label("Absorption rate constant Ka (1/h)") # Table 2: Ka = 5.63 1/h (CV 13.65%)
    lkel <- log(0.20091); label("Elimination rate constant Ke (1/h)") # Table 2: Ke = 0.20 1/h; 0.20091 = log(2)/3.45 h from 'Ke t1/2' (more significant figures; CL/F / Vd/F = 60.66/302.11 = 0.2008)
    lvc <- log(0.30211); label("Apparent volume of distribution Vd/F per kg (L/kg)") # Table 2: Vd/F = 302.11 mL/kg
    lkin_isf <- log(0.011570); label("Plasma-to-ISF rate constant Ke0in (1/h)") # Table 3: Ke0in = 0.012 1/h; 0.011570 = log(2)/59.91 h from 'Ke0in t1/2'
    lkout_isf <- log(0.17416); label("ISF return rate constant Ke0out (1/h)") # Table 3: Ke0out = 0.17 1/h; 0.17416 = log(2)/3.98 h from 'Ke0out t1/2' (Ke0in/Ke0out = 6.64%, the Table 3 penetration factor)

    lkin <- log(207.20); label("Zero-order PGE2 production rate Kin (%/h)") # Table 4: Kin = 207.20 %/h (CV 36.26%)
    lkout <- log(2.34); label("First-order PGE2 removal rate constant Kout (1/h)") # Table 4: Kout = 2.34 1/h (CV 24.09%)
    limax <- log(0.9733); label("Maximal fractional inhibition of PGE2 production Imax (fraction)") # Table 4: Imax = 97.33 % -> 0.9733 in Equation 4
    lic50 <- log(0.08); label("ISF concentration at half-maximal inhibition IC50 (ug/mL)") # Table 4: ISF IC50 = 0.08 ug/mL (CV 39.37%)
    hill <- 2.07; label("Sigmoidicity exponent gamma (unitless)") # Table 4: Gamma = 2.07 (CV 23.55%)

    etalkel ~ 0.052911 # Table 2: Ke IIV 23.31% -> log(1 + 0.2331^2)
    etalvc ~ 0.016555 # Table 2: Vd/F IIV 12.92% -> log(1 + 0.1292^2)
    etalkin_isf ~ 0.0074201 # Table 3: Ke0in IIV 8.63% -> log(1 + 0.0863^2)
    etalkout_isf ~ 0.0084649 # Table 3: Ke0out IIV 9.22% -> log(1 + 0.0922^2)
    etalic50 ~ 0.0040749 # Table 4: ISF IC50 IIV 6.39% -> log(1 + 0.0639^2)

    propSd <- fixed(0); label("Proportional residual error on plasma S-(+)-ketoprofen, magnitude not reported (fraction)") # Equation 2 form; sigma not reported
    propSd_Cisf <- fixed(0); label("Proportional residual error on ISF S-(+)-ketoprofen, magnitude not reported (fraction)") # Equation 5 form; sigma not reported
    propSd_pge2 <- fixed(0); label("Proportional residual error on PGE2 percent of control, magnitude not reported (fraction)") # Equation 6 form; sigma not reported
  })
  model({
    ka <- exp(lka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    kin_isf <- exp(lkin_isf + etalkin_isf)
    kout_isf <- exp(lkout_isf + etalkout_isf)
    kin <- exp(lkin)
    kout <- exp(lkout)
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50)

    # mg/kg / (L/kg) = mg/L = ug/mL
    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # Equation 3: dCe/dt = Ke0in * C - Ke0out * Ce (concentrations)
    d/dt(isf) <- kin_isf * Cc - kout_isf * isf
    # Equation 4: indirect response, sigmoid inhibition of PGE2 production
    inh <- imax * isf^hill / (isf^hill + ic50^hill)
    d/dt(pge2) <- kin * (1 - inh) - kout * pge2
    pge2(0) <- kin / kout

    Cisf <- isf

    Cc ~ prop(propSd)
    Cisf ~ prop(propSd_Cisf)
    pge2 ~ prop(propSd_pge2)
  })
}
