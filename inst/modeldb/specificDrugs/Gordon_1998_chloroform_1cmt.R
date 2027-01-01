Gordon_1998_chloroform_1cmt <- function() {
  description <- paste(
    "Human dermal-bath chloroform toxicokinetics, one-compartment",
    "uptake-and-decay breath model (Gordon 1998; the paper's endorsed",
    "model, 'a single-compartment model gave a satisfactory fit').",
    "Ten adults bathed in chlorinated tap water (high-temperature cohort,",
    "~40 C) while breathing purified air through a face mask, so there was",
    "no inhalation route; exhaled-breath chloroform was measured in real",
    "time. The single state (central) is the measurable chloroform driven",
    "by dermal absorption from the bathwater and observed as the exhaled-",
    "breath concentration Cbreath. While the subject is immersed",
    "(WATER_CHLOROFORM > 0) and after the stratum-corneum lag tlag, the",
    "breath concentration approaches the water-driven equilibrium",
    "Css = fwb * WATER_CHLOROFORM at the dermal-uptake rate kup; once the",
    "subject leaves the bath the concentration decays first order at kel.",
    "This reproduces the paper's Eq 6 (uptake) and Eq 8 (decay).",
    "Parameters are the Table 3 mean estimates across 10 subjects;",
    "between-subject SDs from Table 3 are carried as IIV. No residual-error",
    "model was reported (per-subject R^2 ~ 0.97)."
  )
  reference <- paste(
    "Gordon SM, Wallace LA, Callahan PJ, Kenny DV, Brinkman MC.",
    "Effect of water temperature on dermal exposure to chloroform.",
    "Environ Health Perspect. 1998;106(6):337-345.",
    "doi:10.1289/ehp.98106337. PMCID: PMC1532999.",
    "The one- and two-compartment breath forms follow Wallace et al.",
    "(J Expo Anal Environ Epidemiol. 1997;7(2):141-163)."
  )
  vignette <- "Gordon_1998_chloroform"
  units <- list(
    time = "min",
    concentration = "ng/L (exhaled-breath chloroform, Cbreath / central)"
  )

  covariateData <- list(
    WATER_CHLOROFORM = list(
      description = paste(
        "Chloroform concentration in the bathwater the subject is immersed",
        "in; the dermal-exposure driver. Set to 0 on records after the",
        "subject leaves the bath (no exposure), which is also how the model",
        "detects immersion (WATER_CHLOROFORM > 0)."
      ),
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "ng/mL = ug/L. Table 1 / Table 3 report 39.5-101 ng/mL across",
        "subjects (high-temperature cohort mean 86.4 +- 16.3 ng/mL).",
        "The equilibrium breath concentration is fwb * WATER_CHLOROFORM."
      ),
      source_name = "Cwater"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "chloroform",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    age_range = "23-39 years (Table 1)",
    weight_range = "52.2-102 kg (Table 1)",
    sex_female_pct = 40,
    disease_state = "Healthy adult volunteers",
    dose_range = paste(
      "Dermal bath exposure: immersion to neck/shoulder height in",
      "chlorinated tap water at 39.5-101 ng/mL chloroform for 21-30 min;",
      "Table 3 estimates are the high-temperature (~40 C) experiments."
    ),
    regions = "USA (Battelle, Columbus OH)",
    notes = paste(
      "Subjects breathed purified air through a full face mask, eliminating",
      "the inhalation route, so exhaled breath reflects dermal uptake only.",
      "Seven of the 10 also bathed at 30 C and 35 C; the strong",
      "temperature dependence (about 30-fold more chloroform exhaled at 40 C",
      "than at 30 C) is the paper's main finding but is not a parameter of",
      "the fitted model - these Table 3 values are the ~40 C fits.",
      "Exhaled breath measured by a glow-discharge-source / ion-trap mass",
      "spectrometer. Empirical fits by nonlinear regression (Statgraphics /",
      "SigmaPlot)."
    )
  )

  ini({
    lkp_breath_water <- log(0.00054)
    label("Water-to-breath equilibrium partition constant f' (unitless)") # Table 3 (p.343), one-compartment, f' x10^3 = 0.54 -> 0.00054
    lkup <- log(1 / 8.2)
    label("Dermal-uptake rate constant = 1/tau_uptake (1/min)") # Table 3, one-compartment uptake residence time tau_uptake = 8.2 min
    lkel <- log(1 / 7.7)
    label("Post-bath decay rate constant = 1/tau_decay (1/min)") # Table 3, one-compartment decay residence time tau_decay = 7.7 min
    ltlag <- log(4.4)
    label("Stratum-corneum lag time T0 (min)") # Table 3, T0 'time from immersion to first measurable breath increase' = 4.4 min

    # IIV = between-subject SD of the per-subject Table 3 estimates
    # (omega^2 = log(1 + (SD/mean)^2)); includes fitting uncertainty.
    etalkp_breath_water ~ 0.180 # Table 3 f' mean 0.54 +- SD 0.24 (x10^3): CV 0.444, omega^2 = log(1 + 0.444^2)
    etalkup ~ 0.134 # Table 3 tau_uptake 8.2 +- 3.1 min: CV 0.378, omega^2 = log(1 + 0.378^2)
    etalkel ~ 0.017 # Table 3 tau_decay 7.7 +- 1.0 min: CV 0.130, omega^2 = log(1 + 0.130^2)
    etaltlag ~ 0.205 # Table 3 T0 4.4 +- 2.1 min: CV 0.477, omega^2 = log(1 + 0.477^2)
  })

  model({
    kp_breath_water <- exp(lkp_breath_water + etalkp_breath_water)
    kup <- exp(lkup + etalkup)
    kel <- exp(lkel + etalkel)
    tlag <- exp(ltlag + etaltlag)

    # Equilibrium breath concentration driven by the bathwater (Eq 6/7).
    # fwb = f' is the breath:water ratio with both in ng/L; WATER_CHLOROFORM is
    # in ng/mL, so * 1000 converts it to ng/L before applying f'. Check:
    # 0.00054 * 86.4 ng/mL * 1000 = 46.7 ng/L ~ the Table 3 max breath ~43.6 ng/L.
    Css <- kp_breath_water * WATER_CHLOROFORM * 1000
    # Immersion is read off the exposure covariate: nonzero while in the bath.
    immersed <- (WATER_CHLOROFORM > 0)
    # Uptake begins only after the stratum-corneum lag; before tlag the state
    # is still 0, so the decay term leaves it at 0.
    uptaking <- immersed * (t >= tlag)

    # One compartment: approach Css during immersion (rate kup, Eq 6),
    # first-order decay once out of the bath (rate kel, Eq 8).
    d/dt(central) <- uptaking * kup * (Css - central) -
      (1 - immersed) * kel * central

    Cbreath <- central
    # No residual-error model: the authors report per-subject R^2 ~ 0.97 but
    # no residual-error magnitude.
  })
}
