Gordon_1998_chloroform_2cmt <- function() {
  description <- paste(
    "Human dermal-bath chloroform toxicokinetics, two-compartment",
    "post-bath DECAY model (Gordon 1998). The authors fit a two-compartment",
    "form to the exhaled-breath decay phase ONLY (Eq 11,",
    "Cbreath = A1*exp(-t/tau_1decay) + A2*exp(-t/tau_2decay)); they could not",
    "fit a two-compartment uptake phase, so this is a biexponential washout",
    "from the breath concentration reached at the end of the bath, not a",
    "complete uptake+decay model (use Gordon_1998_chloroform_1cmt for the",
    "full uptake+decay course). It is encoded as a standard two-compartment",
    "mamillary model (central observed as breath, exchanging with",
    "peripheral1); the micro-constants kel, k12, k21 are back-solved from the",
    "Table 3 decay amplitudes and residence times so that central(t)",
    "reproduces Eq 11 exactly. The end-of-bath breath burden is supplied as",
    "a bolus into central (A1 + A2 ~ 46 ng/L at the ~40 C cohort mean, close",
    "to the one-compartment asymptote f'*Cwater). Typical-value",
    "(deterministic) model; no IIV or residual error is carried because the",
    "biexponential's between-subject variance does not invert cleanly onto",
    "the micro-constants (Table 3 reports A2 / tau_2decay as significant for",
    "only 3 of 10 subjects)."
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
    dosing = "ng/L (end-of-bath breath burden dosed into central)",
    concentration = "ng/L (exhaled-breath chloroform, Cbreath / central)"
  )

  compartmentData <- list(
    central = list(
      analyte = "chloroform",
      units = "ng/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral1 = list(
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
      "Dermal bath exposure (~40 C); this file models only the post-bath",
      "breath washout, initialised at the end-of-bath breath concentration."
    ),
    regions = "USA (Battelle, Columbus OH)",
    notes = paste(
      "Subjects breathed purified air through a full face mask, so exhaled",
      "breath reflects dermal uptake only. Exhaled breath measured by a",
      "glow-discharge-source / ion-trap mass spectrometer; empirical fits by",
      "nonlinear regression. The two-compartment decay was fitted to the",
      "mean normalised curve and per subject; A1 and tau_1decay were",
      "significant for all subjects, A2 and tau_2decay for only 3 of 10."
    )
  )

  ini({
    # Micro-constants back-solved from the Table 3 (p.343) two-compartment
    # decay fit so that central(t) = A1*exp(-alpha*t) + A2*exp(-beta*t):
    #   alpha = 1/tau_1decay = 1/5.3,  beta = 1/tau_2decay = 1/22.9 (1/min)
    #   A1 = 37.3, A2 = 8.8 (breath-conc amplitudes)
    #   k21 = (A1*beta + A2*alpha)/(A1 + A2) = 0.07135
    #   kel = alpha*beta/k21 = 0.11548 ; k12 = alpha + beta - k21 - kel = 0.04552
    lkel <- log(0.11548)
    label("Elimination rate constant from central (1/min)") # back-solved from Table 3 two-compartment decay (tau_1decay 5.3, tau_2decay 22.9 min; A1 37.3, A2 8.8)
    lk12 <- log(0.04552)
    label("Central -> peripheral1 rate constant k12 (1/min)") # back-solved from Table 3 two-compartment decay amplitudes/residence times
    lk21 <- log(0.07135)
    label("Peripheral1 -> central rate constant k21 (1/min)") # back-solved from Table 3 two-compartment decay amplitudes/residence times
  })

  model({
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Two-compartment washout of the end-of-bath breath burden (Eq 11). The
    # end-of-bath concentration A1 + A2 (~46 ng/L) is given as a bolus into
    # central; peripheral1 starts empty, so central(t) is the biexponential.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cbreath <- central
    # No residual-error model reported (per-subject R^2 ~ 0.97).
  })
}
