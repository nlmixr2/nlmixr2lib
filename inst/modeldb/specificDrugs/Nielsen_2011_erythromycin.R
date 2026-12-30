Nielsen_2011_erythromycin <- function() {
  description <- "In vitro (Streptococcus pyogenes M12 NCTC P1800). Semimechanistic PKPD model of erythromycin time-kill kinetics; two-stage bacterial life-cycle (proliferating drug-sensitive S and non-growing drug-insensitive R) with sigmoidal Emax killing of S via an effect compartment; first-order drug elimination (ke set per in vitro kinetic-system flow rate); drug-specific degradation kdeg fixed at zero. Parameter values are from the combined static and dynamic estimation in Table 3."
  reference <- paste(
    "Nielsen EI, Cars O, Friberg LE. (2011).",
    "Predicting in vitro antibacterial efficacy across experimental designs with a semimechanistic pharmacokinetic-pharmacodynamic model.",
    "Antimicrobial Agents and Chemotherapy 55(4):1571-1579.",
    "doi:10.1128/AAC.01286-10.",
    "Model structure originally developed in Nielsen EI, Viberg A, Lowdin E, Cars O, Karlsson MO, Sandstrom M. (2007). Semimechanistic pharmacokinetic/pharmacodynamic model for assessment of activity of antibacterial agents from time-kill curve experiments. Antimicrob Agents Chemother 51(1):128-136 (reference 31 in Nielsen 2011); the 2011 paper extends the same structure to dynamic concentration-time profiles and reports re-estimated parameters.",
    sep = " "
  )
  vignette <- "Nielsen_2011_antibacterial_efficacy"
  units <- list(
    time = "h",
    dosing = "mg/L (drug input concentration)",
    concentration = "natural log CFU/mL (observation); mg/L (drug compartment)"
  )

  paper_specific_compartments <- c("bact_sensitive", "bact_resting")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    central = list(analyte = "erythromycin", units = NA_character_, specimen = "plasma", verified = FALSE),
    effect = list(analyte = "erythromycin", units = NA_character_, specimen = "not applicable", verified = FALSE),
    bact_sensitive = list(
      analyte = "Streptococcus pyogenes M12 NCTC P1800 (sensitive)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    bact_resting = list(
      analyte = "Streptococcus pyogenes M12 NCTC P1800 (resistant)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Streptococcus pyogenes group A strain M12 NCTC P1800)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Streptococcus pyogenes group A M12 NCTC P1800 (National Culture Type Collection); erythromycin MIC 0.125 mg/L",
    medium = "Todd-Hewitt broth (35 C, 5% CO2 for plating)",
    inoculum = "Target 10^6 CFU/mL at t = 0 (logarithmic-growth-phase culture)",
    system = "Static 10-mL test tubes (4 mL broth) and a dynamic in vitro kinetic system (110-mL open-bottom spinner flask with pump-driven dilution producing first-order antibiotic elimination at flow-rate / volume)",
    duration = "24 h (some experiments 48 h)",
    drug = "Erythromycin (Abboticin; Abbott)",
    dose_range = "Static initial concentrations 0.0625, 0.125, 0.25, 0.5, 1, 2, 4, 16, 64 x MIC; dynamic initial concentrations 2 and 16 x MIC with simulated half-lives 0 (constant infusion), 1.7 (human), and 5.1 (one-third human) h",
    n_observations = 616L,
    notes = "Parameters are typical values from the simultaneous static + dynamic estimation (Table 3 'Static and dynamic' column). Random effects (eta) are NOT included: the source NONMEM run estimated only inter-experiment variability in the resting fraction at t=0 via a two-component mixture model, plus replicate and common additive residual error on the natural-log viable count. The packaged file folds the mixture into a typical starting fraction (E[f_resting] = (1 - fmix1) * fpers) and combines the replicate and common residual SDs into a single additive SD."
  )

  paper_specific_parameters <- c("lcfu0")

  ini({
    # =============================================================
    # Bacterial life-cycle parameters (shared across the five drugs)
    # =============================================================
    lkgrow <- log(1.46)
    label("Log bacterial multiplication rate kgrowth (1/h)")          # Table 3 "Static and dynamic" column: kgrowth = 1.46 (RSE 4.1%)
    lkdeath  <- log(0.187)
    label("Log natural-death rate kdeath (1/h)")                      # Table 3 "Static and dynamic" column: kdeath = 0.187 (RSE 6.2%)
    lbmax    <- log(5.00e8)
    label("Log carrying-capacity Bmax (CFU/mL)")                      # Table 3 "Static and dynamic" column: Bmax = 5.00e8 (RSE 8.7%)
    fpers <- 0.0652
    label("Fraction of bacteria in the resting stage at t = 0; subpopulation 2 (unitless)")  # Table 3 "Static and dynamic" column: fpers = 0.0652 (RSE 49%)
    fmix1 <- 0.880
    label("Proportion of experiments in subpopulation 1; no resting bacteria at t = 0 (unitless)")  # Table 3 "Static and dynamic" column: fMix1 = 0.880 (RSE 7.5%)

    # =============================================================
    # Drug-specific PK parameters (erythromycin)
    # =============================================================
    # Methods: "For the other drugs, the kdeg was set to zero."
    # Erythromycin is one of these "other drugs" (no detectable
    # in-broth degradation), so the log-transform is not applicable
    # and kdeg is set on the linear scale instead.
    kdeg <- fixed(0)
    label("Drug degradation rate kdeg in broth; per Methods 'Semimechanistic PKPD model' (1/h)")  # Methods: "For the other drugs, the kdeg was set to zero" (erythromycin = 0)

    # ke is the in vitro kinetic-system elimination rate (flow rate
    # / volume). For dynamic experiments it is set to ln(2) /
    # simulated-half-life; for static experiments it is 0. The
    # default value below corresponds to a 1.7-h simulated human
    # half-life (Table 1 dynamic-erythromycin column); override via
    # params = list(lke = ...) for a different half-life or to ~ 0
    # (e.g., log(1e-9)) for a static-concentration simulation.
    lkel <- fixed(log(log(2) / 1.7))
    label("Log in vitro kinetic-system elimination rate ke; default ln(2)/1.7 = human half-life; override per experiment (1/h)")  # Table 1: simulated human half-life for erythromycin = 1.7 h

    # =============================================================
    # Drug-specific PD parameters (erythromycin; Table 3)
    # =============================================================
    lemax <- log(2.46)
    label("Log maximum killing rate Emax (1/h)")                                          # Table 3 "Static and dynamic" column: Emax ERY = 2.46 (RSE 13%)
    lec50 <- log(0.0336)
    label("Log effect-compartment concentration for 50% of Emax (mg/L)")                  # Table 3 "Static and dynamic" column: EC50 ERY = 0.0336 (RSE 44%)
    lhill <- log(0.652)
    label("Log Hill (sigmoidicity) exponent gamma on the killing function (unitless)")    # Table 3 "Static and dynamic" column: gamma ERY = 0.652 (RSE 20%)
    lke0  <- log(1.02)
    label("Log effect-compartment delay rate ke0 (1/h)")                                  # Table 3 "Static and dynamic" column: ke0 ERY = 1.02 (RSE 21%)

    # =============================================================
    # Starting inoculum
    # =============================================================
    lcfu0 <- fixed(log(1e6))
    label("Log starting bacterial inoculum; per Methods (CFU/mL)")  # Methods: "starting inoculum of 10^6 CFU/ml"

    # =============================================================
    # Residual error
    # =============================================================
    addSd <- 1.476
    label("Additive residual SD on natural-log CFU/mL; combined common + replicate error (unitless)")  # Derived from Table 3 "Static and dynamic" column: sqrt(1.40^2 + 0.468^2)
  })

  model({
    kgrow <- exp(lkgrow)
    kdeath  <- exp(lkdeath)
    bmax    <- exp(lbmax)
    kel      <- exp(lkel)
    emax    <- exp(lemax)
    ec50    <- exp(lec50)
    hill    <- exp(lhill)
    ke0     <- exp(lke0)
    cfu0    <- exp(lcfu0)

    bact_total <- bact_sensitive + bact_resting
    ksr <- (kgrow - kdeath) / bmax * bact_total
    # max(effect, 0): past washout, integration noise can take the effect
    # compartment slightly negative, where the non-integer Hill power is NaN.
    effect_pos <- max(effect, 0)
    drug_kill <- emax * effect_pos^hill / (ec50^hill + effect_pos^hill)

    d/dt(central) <- -kel * central - kdeg * central
    d/dt(effect) <- ke0 * central - ke0 * effect
    d/dt(bact_sensitive) <- kgrow * bact_sensitive - (kdeath + drug_kill) * bact_sensitive - ksr * bact_sensitive
    d/dt(bact_resting) <- ksr * bact_sensitive - kdeath * bact_resting

    f_resting_t0 <- (1 - fmix1) * fpers
    bact_sensitive(0) <- cfu0 * (1 - f_resting_t0)
    bact_resting(0)   <- cfu0 * f_resting_t0

    cfu_obs_floor <- bact_total + 1
    log_cfu <- log(cfu_obs_floor)
    log_cfu ~ add(addSd)
  })
}
