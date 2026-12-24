Franken_2026_guanabenz_rat <- function() {
  description <- paste(
    "Preclinical (rat). Translational two-compartment plasma PK model for",
    "guanabenz in rats with a fitted brain-tissue compartment, estimated in",
    "NONMEM from plot-digitised single-dose intravenous literature data. It is",
    "the rat arm of the mouse-rat-child brain-exposure translation and the",
    "source of the brain penetration parameters (KPT, RPT) carried forward to",
    "the pediatric model. Intravenous doses are a bolus into the central",
    "compartment. The brain-tissue concentration state is a partitioned effect",
    "compartment equilibrating at first-order rate ke0 (KPT) towards",
    "ratio_brain_central (RPT) times the plasma concentration; both brain",
    "parameters were fitted to rat brain data. No interindividual variability",
    "(pooled median profiles); separate proportional residual errors for plasma",
    "and brain."
  )
  reference <- paste(
    "Franken L, van Lieshout B, Eugenio J, Verbeek R, Voermans M,",
    "van den Berg E, Bet P, Mathot R, van der Laan D, Abbink TEM,",
    "van der Knaap MS, Bartelink I.",
    "Pediatric pharmacokinetics and pharmacodynamics of guanabenz for the",
    "treatment of vanishing white matter.",
    "Sci Rep. 2026;16:... doi:10.1038/s41598-026-47959-9.",
    "Rat structural equations from supplementary Eqs. 4-5, 8; parameter",
    "estimates from Table 1 (column 'Rat'). Source rat data digitised from",
    "Meacham et al. (reference 15).",
    sep = " "
  )
  vignette <- "Franken_2026_guanabenz"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  # Doses in ug and volumes in L, so `central` / `peripheral1` hold ug and Cc is
  # ug/L. `brain` is a CONCENTRATION state (ug/L): supplementary Eq. 8 defines
  # dT/dt = KPT*(RPT*CP - Cb) directly in concentration, so no brain volume
  # enters the model. Table 1 tabulates volumes and clearances per kg for the
  # reference 0.25 kg rat; the model carries the totals (per-kg x 0.25).
  compartmentData <- list(
    central = list(analyte = "guanabenz", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "guanabenz", units = "ug", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "guanabenz", units = "ug/L", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat",
    n_subjects = NA,
    n_studies = 1,
    disease_state = "Preclinical rat plasma and brain PK, plot-digitised from published single-dose data (10 and 32 ug/kg intravenous).",
    dose_range = "Single intravenous doses of 10 and 32 ug/kg.",
    notes = paste(
      "Structural PK and brain penetration estimated in NONMEM 7.4.2 (FOCE-I)",
      "from the median of plot-digitised rat plasma and brain concentrations",
      "(Meacham et al.). A two-compartment plasma model fitted better than a",
      "one-compartment model (dOFV = -8.963). The per-kg values are carried as",
      "totals for the 0.25 kg reference rat. No interindividual variability was",
      "estimated for the animal models."
    )
  )

  ini({
    # Structural parameters, Table 1 column 'Rat'. Values are per kg; the totals
    # for the 0.25 kg reference rat are the tabulated value x 0.25.
    lcl <- log(1.14); label("Clearance (L/h)")                                                 # Table 1 Rat: CL 4.56 L/h/kg (6% RSE) * 0.25 kg
    lvc <- log(1.1); label("Central volume of distribution V1 (L)")                             # Table 1 Rat: Vd 4.4 L/kg (19% RSE) * 0.25 kg
    lvp <- log(0.9675); label("Peripheral volume of distribution V2 (L)")                       # Table 1 Rat: V2 3.87 L/kg (22% RSE) * 0.25 kg
    lq <- log(0.84); label("Intercompartmental clearance Q (L/h)")                              # Table 1 Rat: Q 3.36 L/h/kg (63% RSE) * 0.25 kg

    # Brain-tissue partition (supplementary Eq. 8), FITTED to rat brain data
    # (reported with RSE, so not fixed). These are the values scaled forward to
    # the pediatric model.
    lke0 <- log(1.43); label("Plasma-to-brain equilibration rate KPT (1/h)")                    # Table 1 Rat: KPT 1.43 (9% RSE)
    lratio_brain_central <- log(14.2); label("Brain:plasma concentration ratio RPT (unitless)") # Table 1 Rat: RPT 14.2 (2% RSE)

    # Residual error. Separate proportional models for plasma and brain.
    propSd <- 0.22; label("Proportional residual error, plasma (fraction)")                     # Table 1 Rat: CV% prop. error venous 22 (4% RSE)
    propSd_Cbrain <- 0.73; label("Proportional residual error, brain (fraction)")               # Table 1 Rat: CV% prop. error brain 73 (16% RSE)
  })

  model({
    # 1. Structural parameters (no IIV for the animal model).
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ke0 <- exp(lke0)
    ratio_brain_central <- exp(lratio_brain_central)

    # 2. Micro-constants.
    k10 <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. ODE system (supplementary Eqs. 4-5). Two-compartment disposition; the
    # intravenous dose is a bolus into `central`. The supplementary Eq. 4 prints
    # the central equation without the -k12*central distribution-outflow term;
    # the standard mass-balance form is used here.
    d/dt(central) <- -(k10 + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # 4. Brain-tissue partitioned effect compartment (supplementary Eq. 8),
    # `brain` a concentration state (no brain volume).
    d/dt(brain) <- ke0 * (ratio_brain_central * Cc - brain)

    # 5. Observations and residual error.
    Cbrain <- brain
    Cc ~ prop(propSd)
    Cbrain ~ prop(propSd_Cbrain)
  })
}
