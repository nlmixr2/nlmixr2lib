Yoneyama_2020_luvadaxistat_human <- function() {
  description <- "Human-translated projection (not fitted to human data) of the mouse mechanistic multilayer PK / target occupancy / PD model for oral luvadaxistat (TAK-831), a D-amino acid oxidase (DAAO) inhibitor (Yoneyama 2020, Supplementary information and Supplementary Table S2). Two-compartment PK with first-order absorption and bioavailability F, predicted from rat by single-species allometric scaling (per-kg parameters). Cerebellar DAAO occupancy follows the mouse binding kinetics, with the association rate constant rescaled by the human-to-mouse plasma free-fraction ratio (Eq. S10). Cerebellar D-serine follows the mouse indirect-response model, dPD/dt = Kin - Kout * (BRmax - Imax * TO) * PD with Kin = BL * Kout, the elimination rate constant rescaled by the mouse-to-human plasma D-serine half-life ratio (Eq. S11) and the baseline set to 1, so D-serine is a fold change from baseline. Deterministic: no IIV and no residual error. Doses in mg/kg into depot, plasma concentration in ng/mL."
  reference <- "Yoneyama T, Sato S, Sykes A, Fradley R, Stafford S, Bechar S, Howley E, Patel T, Tagawa Y, Moriwaki T, Asahi S. Mechanistic Multilayer Quantitative Model for Nonlinear Pharmacokinetics, Target Occupancy and Pharmacodynamics (PK/TO/PD) Relationship of D-Amino Acid Oxidase Inhibitor, TAK-831 in Mice. Pharm Res. 2020;37(8):164. doi:10.1007/s11095-020-02893-x"
  vignette <- "Yoneyama_2020_luvadaxistat"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ng/mL")

  # Cerebellar DAAO occupancy and cerebellar D-serine are specific to this
  # paper's PK/TO/PD layering and have no canonical compartment name.
  paper_specific_compartments <- c("occ_daao", "dserine")

  compartmentData <- list(
    depot = list(
      analyte = "luvadaxistat",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE,
      notes = "Oral dose X (Eq. S12); bioavailability F is applied on this compartment (Eq. S13)."
    ),
    central = list(
      analyte = "luvadaxistat",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Central compartment A1 (Eq. S13)."
    ),
    peripheral1 = list(
      analyte = "luvadaxistat",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral compartment A2 (Eq. S14)."
    ),
    occ_daao = list(
      analyte = "DAAO target occupancy by luvadaxistat",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE,
      notes = "Fraction of cerebellar DAAO occupied by luvadaxistat (Eq. 2 driven by the central concentration C1), bounded above by BRmax."
    ),
    dserine = list(
      analyte = "D-serine",
      units = "fold change from baseline",
      specimen = "tissue",
      verified = TRUE,
      notes = "Cerebellar D-serine relative to its pre-dose level (Eq. 5 with BL = 1; Supplementary Figure S2C plots it as a fold change)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "projection for schizophrenia patients (plasma D-serine half-life from schizophrenia patients); not fitted to human data",
    dose_range = "Simulated luvadaxistat 10, 30, 100 and 300 mg orally once daily for 7 days (Supplementary Figure S2)",
    notes = "Translational projection used to design a human PET target-occupancy study. Human PK predicted from rat by single-species allometric scaling (exponent 0.75 on CL and Q, 1 on V1 and V2); plasma free fraction 0.077 in mouse and 0.0067 in human; plasma D-serine half-life 1.2 h in mouse and 3.3 h in schizophrenia patients. Parameter values are per kg; the paper does not state the body weight used to convert the mg doses of Supplementary Figure S2."
  )

  ini({
    # Human PK predicted from rat -- Supplementary Table S2
    lka <- fixed(log(0.218)); label("Absorption rate constant Ka (1/h)") # Table S2 'Ka' = 0.218 1/h
    lcl <- fixed(log(0.101)); label("Plasma clearance CL (L/h/kg)") # Table S2 'CL' = 0.101 L/h/kg
    lvc <- fixed(log(0.0846)); label("Central volume of distribution V1 (L/kg)") # Table S2 'V1' = 0.0846 L/kg
    lq <- fixed(log(0.0613)); label("Inter-compartmental clearance Q (L/h/kg)") # Table S2 'Q' = 0.0613 L/h/kg
    lvp <- fixed(log(1.34)); label("Peripheral volume of distribution V2 (L/kg)") # Table S2 'V2' = 1.34 L/kg
    lfdepot <- fixed(log(0.334)); label("Oral bioavailability F (fraction)") # Table S2 'F' = 0.334

    # Target occupancy -- Supplementary Table S2
    lkon_daao <- fixed(log(0.00324)); label("Second-order association rate constant Kon of luvadaxistat to DAAO, total plasma concentration basis (mL/ng/h)") # Table S2 'Kon' = 0.00324 mL/ng/h = 0.0372 x 0.0067 / 0.077 (Eq. S10)
    lkoff_daao <- fixed(log(0.113)); label("First-order dissociation rate constant Koff from DAAO (1/h)") # Table S2 'Koff' = 0.113 1/h (mouse value, unchanged)
    lbmax_daao <- fixed(log(0.987)); label("Maximum binding ratio BRmax, upper bound of DAAO occupancy (fraction)") # Table S2 'BRmax' = 0.987 (mouse value, unchanged)

    # D-serine PD -- Supplementary Table S2
    lrbase_dserine <- fixed(log(1)); label("Baseline cerebellar D-serine BL (fold change; 1 = pre-dose level)") # Table S2 'BL' = 1
    lkout <- fixed(log(0.480)); label("First-order elimination rate constant of cerebellar D-serine Kout (1/h)") # Table S2 'Kout' = 0.480 1/h = 1.32 x 1.2 / 3.3 (Eq. S11)
    limax <- fixed(log(0.877)); label("Maximum inhibitory effect of occupancy on Kout Imax (fraction)") # Table S2 'Imax' = 0.877 (mouse value, unchanged)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot <- exp(lfdepot)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    kon_daao <- exp(lkon_daao)
    koff_daao <- exp(lkoff_daao)
    bmax_daao <- exp(lbmax_daao)

    rbase_dserine <- exp(lrbase_dserine)
    kout <- exp(lkout)
    imax <- exp(limax)
    kin <- rbase_dserine * kout # Eq. 6

    # Central concentration C1: (mg/kg) / (L/kg) = mg/L; x 1000 = ng/mL
    Cc <- central / vc * 1000

    d/dt(depot) <- -ka * depot # Eq. S12
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 # Eq. S13
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 # Eq. S14
    f(depot) <- fdepot
    d/dt(occ_daao) <- kon_daao * (bmax_daao - occ_daao) * Cc - koff_daao * occ_daao # Eq. 2
    d/dt(dserine) <- kin - kout * (bmax_daao - imax * occ_daao) * dserine # Eq. 5 (Supplementary form)
    dserine(0) <- rbase_dserine
  })
}
