Fornari_2020_azd5153_rat_unstable <- function() {
  description <- paste(
    "Preclinical (rat). Friberg semi-mechanistic myelosuppression model of",
    "AZD5153 (selective BRD4 inhibitor)-induced thrombocytopenia in female",
    "Han Wistar rats, fitted by Fornari 2020 to the Collins 2017 platelet",
    "data by naive pooling WITHOUT constraining the parameters to the",
    "stability region of the homeostatic equilibrium. The estimated",
    "feedback exponent gamma = 0.72 exceeds the supercritical Hopf",
    "bifurcation point gamma* = -56 + 40 * sqrt(2) = 0.5685, so the",
    "homeostatic equilibrium is unstable. One proliferating pool, three",
    "transit compartments and a circulating-platelet pool share",
    "ktr = 4 / MTT; the drug lowers the proliferation rate linearly in the",
    "unbound AZD5153 plasma concentration. The one-compartment oral PK",
    "layer that drives the effect is the Collins 2017 rat model, carried",
    "inline. This is the unconstrained fit the paper uses as a cautionary",
    "example: after any perturbation the platelet count does not return",
    "to baseline but grows into sustained oscillations attracted by a",
    "stable limit cycle, so it should not be used for extrapolation. The",
    "stability-constrained fit is Fornari_2020_azd5153_rat_stable.",
    "Typical-value model: the naive-pooled fit has no random effects and",
    "the paper reports no residual-error estimate."
  )
  reference <- paste(
    "Fornari C, Pin C, Yates JWT, Mettetal JT, Collins TA. Importance of",
    "Stability Analysis When Using Nonlinear Semimechanistic Models to",
    "Describe Drug-Induced Hematotoxicity. CPT Pharmacometrics Syst",
    "Pharmacol. 2020;9(9):498. doi:10.1002/psp4.12514.",
    "PK layer and rat unbound fraction from: Collins TA, Hattersley MM,",
    "Yates JWT, Clark E, Mondal M, Mettetal JT. Translational Modeling of",
    "Drug-Induced Myelosuppression and Effect of Pretreatment",
    "Myelosuppression for AZD5153, a Selective BRD4 Inhibitor. CPT",
    "Pharmacometrics Syst Pharmacol. 2017;6(6):357-364.",
    "doi:10.1002/psp4.12194."
  )
  vignette <- "Fornari_2020_azd5153_stability"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "umol/L (total AZD5153, Cc); platelets 10^9 cells/L (PLT)"
  )

  compartmentData <- list(
    depot = list(analyte = "AZD5153", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "AZD5153", units = "mg/kg", specimen = "plasma", verified = TRUE),
    prol = list(
      analyte = "proliferating platelet progenitors",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "maturing platelet precursors",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "maturing platelet precursors",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "maturing platelet precursors",
      units = "10^9 cells/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(analyte = "circulating platelets", units = "10^9 cells/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Han Wistar)",
    n_subjects = 9L,
    n_studies = 1L,
    n_observations = 54L,
    sex_female_pct = 100,
    age_range = "9-10 weeks at purchase",
    disease_state = "healthy (non-tumour-bearing) rats",
    dose_range = paste(
      "AZD5153 orally at 0.1 mg/kg once daily for 10 days, 1.5 mg/kg once",
      "daily for 10 days, or 1 mg/kg twice daily 3 days on / 4 days off /",
      "3 days on; three rats per group"
    ),
    notes = paste(
      "Platelet counts from the Collins 2017 rat study, reanalysed by",
      "Fornari 2020: one pretreatment sample, three samples during dosing",
      "(days 1, 4, 7) and three after dosing (days 11, 14, 17) per rat.",
      "Fornari 2020 Results; Collins 2017 Methods 'Animals' and 'Rat",
      "study'."
    )
  )

  ini({
    # ---- AZD5153 rat PK (Collins 2017 Table 1). Fornari 2020 does not
    # report a PK layer of its own: its Table 2 lists only the four
    # myelosuppression parameters, so the PK was an input to its fit and
    # is held fixed here. In Collins 2017, ka and CL were themselves fixed
    # from a separate rat toxicology study and V was estimated.
    lka <- fixed(log(1.7))
    label("Absorption rate constant (1/h)") # Collins 2017 Table 1, ka = 1.7 h-1 (RSE -)
    lvc <- fixed(log(0.39))
    label("Apparent volume of distribution (L/kg)") # Collins 2017 Table 1, V = 0.39 L/kg (RSE 16%)
    lcl <- fixed(log(0.15))
    label("Apparent clearance (L/h/kg)") # Collins 2017 Table 1, Cl = 0.15 L/hr/kg (RSE -)
    fu <- fixed(0.05)
    label("AZD5153 fraction unbound in rat plasma (fraction)") # Collins 2017 Methods 'PD model': 'The rat and human plasma fu were 0.05 and 0.25'

    # ---- Myelosuppression parameters, unconstrained naive-pooled fit
    # (Fornari 2020 Table 2, 'Unstable region for X*' columns).
    lcirc0 <- log(549.3)
    label("Baseline circulating platelet count Circ0 (10^9 cells/L)") # Fornari 2020 Table 2, Unstable region, Circ0 = 549.3 (CV 1.7%)
    lmtt <- log(66.3)
    label("Mean transit time through the proliferation-maturation chain (h)") # Fornari 2020 Table 2, Unstable region, MTT = 66.3 h (CV 2.9%)
    pow_feedback <- 0.72
    label("Feedback exponent on (Circ0 / circ) (unitless)") # Fornari 2020 Table 2, Unstable region, gamma = 0.72 (CV 1.29%); Figure 4 legend gamma = 0.72
    lslope <- log(1.8)
    label("Linear drug-effect slope on unbound AZD5153 concentration (L/umol)") # Fornari 2020 Table 2, Unstable region, Slope = 1.8 1/uM (CV 20.2%)
  })

  model({
    # AZD5153 molecular weight 479.6 g/mol (C25H33N7O3, PubChem CID
    # 118693659) converts the mg/kg dose to umol/kg: neither source
    # paper prints it, but both drive the effect in umol/L.
    mw_azd5153 <- 479.6

    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    circ0 <- exp(lcirc0)
    mtt <- exp(lmtt)
    slope <- exp(lslope)

    # One-compartment oral PK (Collins 2017 Supplement S4 code:
    # deriv(Aa = -Ka * Aa), deriv(A1 = Ka * Aa - Cl * C), C = A1 / V).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Total plasma concentration in umol/L: (mg/kg) / (L/kg) = mg/L.
    Cc <- central / vc * 1000 / mw_azd5153
    # The Fornari 2020 slope acts on the UNBOUND concentration: it is
    # 1/fu = 20 times the Collins 2017 slope on total concentration
    # (0.09 / 0.05 = 1.8), and only the unbound reading reproduces the
    # platelet nadirs of Fornari 2020 Figure 4a.
    Cc_unbound <- fu * Cc

    # Friberg 2002 myelosuppression chain (Fornari 2020 Eq. 1-2):
    # kprol = ktr = kcirc = 4 / MTT.
    ktr <- 4 / mtt
    edrug <- slope * Cc_unbound
    feedback <- (circ0 / circ)^pow_feedback

    d/dt(prol) <- ktr * prol * feedback * (1 - edrug) - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    # Homeostatic equilibrium at time 0 (Fornari 2020 Eq. 3 and 5).
    prol(0) <- circ0
    transit1(0) <- circ0
    transit2(0) <- circ0
    transit3(0) <- circ0
    circ(0) <- circ0

    PLT <- circ
  })
}
