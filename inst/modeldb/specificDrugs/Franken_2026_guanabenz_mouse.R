Franken_2026_guanabenz_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Translational two-compartment plasma PK model for",
    "guanabenz in mice, estimated in NONMEM from plot-digitised literature",
    "data and used as the mouse arm of the mouse-rat-child brain-exposure",
    "translation. Intraperitoneal doses are modelled as a direct bolus into the",
    "central compartment (no absorption parameter was reported). A brain-tissue",
    "concentration state is appended as a partitioned effect compartment",
    "equilibrating at first-order rate ke0 (KPT) towards ratio_brain_central",
    "(RPT) times the plasma concentration; the two brain parameters were",
    "brain-mass-scaled, not fitted to mouse brain data. No interindividual",
    "variability (the pooled median profiles do not support it); a single",
    "proportional residual error on plasma."
  )
  reference <- paste(
    "Franken L, van Lieshout B, Eugenio J, Verbeek R, Voermans M,",
    "van den Berg E, Bet P, Mathot R, van der Laan D, Abbink TEM,",
    "van der Knaap MS, Bartelink I.",
    "Pediatric pharmacokinetics and pharmacodynamics of guanabenz for the",
    "treatment of vanishing white matter.",
    "Sci Rep. 2026;16:... doi:10.1038/s41598-026-47959-9.",
    "Mouse structural equations from supplementary Eqs. 4-5, 8; parameter",
    "estimates from Table 1 (column 'Mice'). Source mouse data digitised from",
    "Vieira et al. (reference 17).",
    sep = " "
  )
  vignette <- "Franken_2026_guanabenz"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Doses in mg and volumes in L, so `central` / `peripheral1` hold mg and Cc is
  # mg/L. `brain` is a CONCENTRATION state (mg/L): supplementary Eq. 8 defines
  # dT/dt = KPT*(RPT*CP - Cb) directly in concentration, so no brain volume
  # enters the model. Table 1 tabulates volumes and clearances per kg for the
  # reference 0.03 kg mouse; the model carries the totals (per-kg x 0.03).
  compartmentData <- list(
    central = list(analyte = "guanabenz", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "guanabenz", units = "mg", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "guanabenz", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse",
    n_subjects = NA,
    n_studies = 1,
    disease_state = "Preclinical mouse plasma PK, plot-digitised from published single-dose data (10 mg/kg intraperitoneal).",
    dose_range = "Single intraperitoneal doses; translational simulations spanned 1-40 mg/kg.",
    notes = paste(
      "Structural PK estimated in NONMEM 7.4.2 (FOCE-I) from the median of",
      "plot-digitised mouse plasma concentrations (Vieira et al.). The reported",
      "per-kg values reproduce the supplementary Table S1 predictions for the",
      "0.03 kg reference mouse: at 1 mg/kg plasma AUC = 130.38 ug*h/L",
      "(= 30 ug / CL), plasma Cmax = 113.26 ug/L (= 30 ug / V1) and brain AUC =",
      "3.86 mg*h/L (= RPT x plasma AUC). No interindividual variability was",
      "estimated for the animal models."
    )
  )

  ini({
    # Structural parameters, Table 1 column 'Mice'. Values are per kg; the
    # totals for the 0.03 kg reference mouse are the tabulated value x 0.03.
    lcl <- log(0.2301); label("Clearance (L/h)")                                               # Table 1 Mice: CL 7.67 L/h/kg (2% RSE) * 0.03 kg
    lvc <- log(0.2649); label("Central volume of distribution V1 (L)")                          # Table 1 Mice: Vd 8.83 L/kg (6% RSE) * 0.03 kg
    lvp <- log(0.264); label("Peripheral volume of distribution V2 (L)")                        # Table 1 Mice: V2 8.80 L/kg (7% RSE) * 0.03 kg
    lq <- log(0.3159); label("Intercompartmental clearance Q (L/h)")                            # Table 1 Mice: Q 10.53 L/h/kg (15% RSE) * 0.03 kg

    # Brain-tissue partition (supplementary Eq. 8). Both are brain-mass-scaled
    # ('d' in Table 1), not fitted to mouse brain data, so fixed() here.
    lke0 <- fixed(log(2.98)); label("Plasma-to-brain equilibration rate KPT (1/h)")            # Table 1 Mice: KPT 2.98 (scaled 'd')
    lratio_brain_central <- fixed(log(29.6)); label("Brain:plasma concentration ratio RPT (unitless)") # Table 1 Mice: RPT 29.6 (scaled 'd')

    # Residual error. Proportional error on plasma only; the mouse brain
    # parameters were not fitted, so the brain output carries no residual.
    propSd <- 0.05; label("Proportional residual error, plasma (fraction)")                     # Table 1 Mice: CV% prop. error venous 5 (50.2% RSE)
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
    # intraperitoneal dose is given as a bolus directly into `central` (no
    # absorption parameter was reported). The supplementary Eq. 4 prints the
    # central equation without the -k12*central distribution-outflow term; the
    # standard mass-balance form is used here (the authors' intent is a
    # two-compartment model, confirmed by Table S1 reproducing with it).
    d/dt(central) <- -(k10 + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # 4. Brain-tissue partitioned effect compartment (supplementary Eq. 8),
    # `brain` a concentration state (no brain volume).
    d/dt(brain) <- ke0 * (ratio_brain_central * Cc - brain)

    # 5. Observations. Only plasma is fitted; Cbrain is a prediction.
    Cbrain <- brain
    Cc ~ prop(propSd)
  })
}
