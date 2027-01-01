Uno_2018_talaporfin_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Deterministic three-compartment catenary",
    "pharmacokinetic model of talaporfin sodium in plasma (central),",
    "interstitial space (peripheral1), and cell (peripheral2) compartments",
    "in a 9.3 kg male beagle dog after a 2.5 mg/kg IV bolus, with an",
    "algebraic myocardial concentration observable (Cmyo) weighted by",
    "histologically measured myocardial volume ratios (R1, R2, R3) and a",
    "myocardial surface fluorescence conversion constant (Rmyo). Fitted to",
    "n = 1 animal in MATLAB (fmincon); no IIV or residual error estimated."
  )
  reference <- paste(
    "Uno Y, Ogawa E, Aiyoshi E, Arai T. A Three-Compartment Pharmacokinetic",
    "Model to Predict the Interstitial Concentration of Talaporfin Sodium in",
    "the Myocardium for Photodynamic Therapy: A Method Combining Measured",
    "Fluorescence and Analysis of the Compartmental Origin of the",
    "Fluorescence. Bioengineering (Basel). 2018 Dec 21;6(1):1 (collection",
    "issue Mar 2019). doi:10.3390/bioengineering6010001. PMID:30583456;",
    "PMCID:PMC6466385."
  )
  vignette <- "Uno_2018_talaporfin_dog"
  paper_specific_parameters <- c("sf_fluorescence_myocardium")
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "talaporfin",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "talaporfin",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "talaporfin",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "9 months",
    weight_range = "9.3 kg",
    sex_female_pct = 0,
    disease_state = "Healthy open-chested male beagle dog (myocardial interstitial photodynamic therapy model)",
    dose_range = "2.5 mg/kg IV bolus (23.25 mg = 23250 ug in a 9.3 kg dog) into superficial femoral vein",
    notes = paste(
      "Section 2.1 (n = 1 male beagle dog, 9 months old, 9.3 kg). Plasma",
      "talaporfin sodium concentrations measured by visible absorption",
      "spectrophotometry at 0, 5, 10, 15, 20, 30, 40, 50, 60, 70, 75, and 85",
      "min (data from Uno et al. 2017, Ref. 24); myocardial surface",
      "fluorescence (409 nm excitation / 667 nm emission) measured at 0, 10,",
      "and 40 min. Compartment volumes V1, V2, V3 and myocardial histological",
      "volume ratios R1, R2, R3 were held constant; first-order rate",
      "constants k10, k12, k21, k23, k32 were optimized by conjugate gradient",
      "(MATLAB R2016a fmincon; R^2 = 0.99). No IIV or residual error."
    )
  )

  ini({
    # First-order transfer and elimination rate constants (estimated, Fig. 5)
    lkel <- log(1.18); label("Plasma elimination rate constant k10 (1/h)")  # Fig. 5 plot panel: k10 = 1.18 h^-1
    lk12 <- log(4.37); label("Plasma-to-interstitial-space transfer rate constant k12 (1/h)")  # Fig. 5 plot panel: k12 = 4.37 h^-1
    lk21 <- log(7.85); label("Interstitial-space-to-plasma transfer rate constant k21 (1/h)")  # Fig. 5 plot panel: k21 = 7.85 h^-1
    lk_peripheral1_peripheral2 <- log(6.41); label("Interstitial-space-to-cell transfer rate constant k23 (1/h)")  # Fig. 5 plot panel: k23 = 6.41 h^-1
    lk_peripheral2_peripheral1 <- log(0.75); label("Cell-to-interstitial-space transfer rate constant k32 (1/h)")  # Fig. 5 plot panel: k32 = 0.75 h^-1

    # Compartment volumes (held constant during optimization, Sections 2.3 & 3.1, Fig. 4)
    lvc  <- fixed(log(394)); label("Plasma compartment volume V1 (mL)")  # Section 3.1 & Fig. 4: V1 = 394 mL (7.7% blood vol of 9.3 kg x 55% plasma)
    lvp  <- fixed(log(251)); label("Interstitial space compartment volume V2 (mL)")  # Section 3.1 & Fig. 4: V2 = 251 mL (functional glucose tissue vol split by histology)
    lvp2 <- fixed(log(970)); label("Cell compartment volume V3 (mL)")  # Section 3.1 & Fig. 4: V3 = 970 mL (V2 + V3 = 1221 mL)

    # Myocardial fluorescence histological volume ratios (Sections 2.2 & 3.1, Eq. 6, Fig. 4)
    fvol_plasma_myocardium   <- fixed(0.08);  label("Plasma volume ratio in myocardial fluorescence R1 (fraction)")  # Section 3.1, Eq. 6 & Fig. 4: R1 = 0.08
    fvol_interstitial_myocardium   <- fixed(0.189); label("Interstitial space volume ratio in myocardial fluorescence R2 (fraction)")  # Section 3.1, Eq. 6 & Fig. 4: R2 = 0.189
    fvol_cell_myocardium   <- fixed(0.731); label("Cell volume ratio in myocardial fluorescence R3 (fraction)")  # Section 3.1, Eq. 6 & Fig. 4: R3 = 0.731 (R1 + R2 + R3 = 1)

    # Myocardial surface fluorescence conversion constant (Sections 2.1, 2.4, 3.1, Eq. 7, Appendix A, Fig. 4)
    sf_fluorescence_myocardium <- fixed(189);   label("Myocardial fluorescence-to-concentration conversion constant Rmyo (ug/(mL*count))")  # Section 3.1, Eq. 7, Appendix A & Fig. 4: Rmyo = 189 ug/(mL*counts)
  })

  model({
    # 1. Structural parameters
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k_peripheral1_peripheral2 <- exp(lk_peripheral1_peripheral2)
    k_peripheral2_peripheral1 <- exp(lk_peripheral2_peripheral1)
    vc  <- exp(lvc)
    vp  <- exp(lvp)
    vp2 <- exp(lvp2)

    # 2. Catenary 3-compartment mass-balance ODEs (Eqs. 2-4, Fig. 3 & Fig. 4)
    # States are amounts in ug: central = V1*C1, peripheral1 = V2*C2, peripheral2 = V3*C3
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - (k21 + k_peripheral1_peripheral2) * peripheral1 + k_peripheral2_peripheral1 * peripheral2
    d/dt(peripheral2) <- k_peripheral1_peripheral2 * peripheral1 - k_peripheral2_peripheral1 * peripheral2

    # 3. Compartment concentrations (ug/mL) and myocardial observables (Eqs. 1, 5-7)
    Cc    <- central / vc
    Cisf  <- peripheral1 / vp
    Ccell <- peripheral2 / vp2
    Cmyo  <- fvol_plasma_myocardium * Cc + fvol_interstitial_myocardium * Cisf + fvol_cell_myocardium * Ccell
    Mmyo  <- Cmyo / sf_fluorescence_myocardium
  })
}
