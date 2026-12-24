Toutain_2010_iv1cmt_longdt_horse <- function() {
  description <- paste(
    "Methodology reference. Mono-exponential (one-compartment, instantaneous",
    "input) detection-time model of a hypothetical equine therapeutic",
    "medication from Toutain 2010, the Monte Carlo appraisal of how a",
    "veterinarian may extrapolate a withdrawal time from a European Horserace",
    "Scientific Liaison Committee (EHSLC) detection time. There is no real",
    "drug and no fitted data: every value is an author-chosen design constant",
    "(Table 1) encoded with fixed(). This file is the LONG detection-time",
    "scenario (plasma clearance 5 mL/kg/h, terminal half-life 27.7 h,",
    "deterministic detection times 248.6 h and 340.7 h at 0.1 and 0.01 ug/mL",
    "screening limits).",
    "Clearance, volume, bioavailability and urine-to-plasma ratio carry the",
    "paper's normal (not log-normal) inter-horse variability at its default",
    "conservative CV of 30%, and the dose is scaled by the relative body",
    "weight WT_REL_PCT (the visually estimated weight as a percentage of the",
    "true weight). Outputs are the plasma (Cc) and urine (Curine)",
    "concentrations; the detection time is the time at which the urine",
    "concentration falls to the screening limit.",
    sep = " "
  )
  reference <- paste(
    "Toutain PL. How to extrapolate a withdrawal time from an EHSLC published",
    "detection time: A Monte Carlo simulation appraisal. Equine Vet J.",
    "2010;42(3):248-254. doi:10.1111/j.2042-3306.2010.00028.x.",
    sep = " "
  )
  vignette <- "Toutain_2010_ehslc_withdrawal"
  # Doses are per kg of the horse's TRUE body weight; the volume is per kg,
  # so mg/kg divided by L/kg gives mg/L = ug/mL, the unit of the paper's HSL.
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "hypothetical equine therapeutic medication",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT_REL_PCT = list(
      description = "Body weight used to compute the administered dose, as a percentage of the horse's true body weight",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Nominal 100 (dose given on the true weight). Toutain 2010 Table 1",
        "draws it from a discrete uniform distribution between 80 and 120 to",
        "represent the error of a visually estimated body weight; it scales",
        "the amount actually administered per kg of true weight",
        "(Eq. 5: Yz = F x BW x Dose x Rss / Vz, with BW relative to 100)."
      ),
      source_name = "BW"
    )
  )

  population <- list(
    species = "None (methodology paper; hypothetical horse population, no real drug, no fitted estimates).",
    n_subjects = 5000L,
    n_studies = 1L,
    disease_state = "N/A (Monte Carlo simulation study of a generic hypothetical therapeutic medication in racing horses).",
    dose_range = "Single nominal dose of 2 mg/kg (Table 1 footnote), route unspecified; the mono-exponential model describes only the terminal phase.",
    regions = "N/A (EHSLC, European horseracing medication control).",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ (not specificDrugs/) by the",
      "maintainers' decision: the paper is a methodology reference whose PK",
      "content is an author-defined hypothetical drug. A sibling file,",
      "Toutain_2010_iv1cmt_shortdt_horse, holds the short detection-time",
      "scenario (plasma clearance 20 mL/kg/h)."
    ),
    notes = paste(
      "Population percentiles were obtained by simulating 5000 horses",
      "(Methods, p. 249) in Crystal Ball. Table 1 means: F 0.5, Vz 200 mL/kg,",
      "Rss (urine-to-plasma ratio) 10, CLplasma 5 mL/kg/h (this file) or",
      "20 mL/kg/h, BW 100 (discrete uniform 80-120). The paper sweeps the CV of",
      "the four normally distributed parameters over 10, 20, 30, 40 and 50%",
      "(Table 2) and designates 30% the default conservative inter-horse",
      "variability (Discussion, p. 254), which is the value encoded here.",
      "Screening limits (HSL) of 0.1 and 0.01 ug/mL are analysis settings,",
      "not model parameters."
    )
  )

  ini({
    lcl <- fixed(log(0.005)); label("Plasma clearance (L/kg/h)") # Toutain 2010 Table 1 CLplasma 5 mL/kg/h (row stub prints ml/kg/min; footnote and Table 2 give ml/kg/h); = 0.005 L/kg/h
    lvc <- fixed(log(0.200)); label("Volume of distribution of the terminal phase (L/kg)") # Toutain 2010 Table 1 Vz 200 mL/kg = 0.200 L/kg
    lfcentral <- fixed(log(0.5)); label("Systemic bioavailability (fraction)") # Toutain 2010 Table 1 F 0.5 (50%)
    lratio_urine_central <- fixed(log(10)); label("Urine-to-plasma concentration ratio (unitless)") # Toutain 2010 Table 1 Rss 10

    # Normal inter-horse variability, CV 30%: parameter = mean * (1 + eta),
    # eta ~ N(0, 0.3^2). Discussion p. 254 ('a variability in PK parameters
    # of 30% in horses as a default conservative value'); p. 253 ('all the PK
    # parameters ... were normally distributed'); Table 2 row CV 30.
    etalcl ~ fixed(0.09)
    etalvc ~ fixed(0.09)
    etalfcentral ~ fixed(0.09)
    etalratio_urine_central ~ fixed(0.09)
  })

  model({
    # The paper's distributions are normal on the natural scale, so each eta
    # enters additively relative to the mean. The 1e-6 floor keeps the rare
    # (about 0.04% per parameter at CV 30%) non-positive draw from producing a
    # negative clearance, volume or ratio.
    cl <- max(exp(lcl) * (1 + etalcl), 1e-6)
    vc <- max(exp(lvc) * (1 + etalvc), 1e-6)
    fcentral <- max(exp(lfcentral) * (1 + etalfcentral), 1e-6)
    ratio_urine_central <- max(exp(lratio_urine_central) * (1 + etalratio_urine_central), 1e-6)

    # Eq. 4: lambda_z = CLplasma / Vz
    kel <- cl / vc

    d/dt(central) <- -kel * central
    # Eq. 5: Yz = F x BW x Dose x Rss / Vz, with BW relative to a nominal 100
    f(central) <- fcentral * WT_REL_PCT / 100

    # Eq. 1: C(t) = Yz x exp(-lambda_z x t), for plasma and for urine
    Cc <- central / vc
    Curine <- ratio_urine_central * Cc
  })
}
