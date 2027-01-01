Cardilin_2022_radiation_radiosensitizer_mouse <- function() {
  # Preclinical (mouse FaDu xenograft) tumor model for fractionated ionizing
  # radiation alone or combined with one of three anonymized early-discovery
  # radiosensitizers (compounds A1, A2, A3). Untreated growth is exponential in
  # a proliferating compartment (V1) that feeds a three-stage natural-death
  # transit chain (V2-V4). Radiation is an instantaneous linear-quadratic (LQ)
  # transfer of proliferating cells into a lethally-irradiated pool that divides
  # once more (U1 -> U2) before dying; the radiosensitizer plasma concentration
  # at the time of irradiation scales the LQ lethal-lesion number by (1 + a_j C_j).
  # The radiosensitizers have no monotherapy effect. One tumor model was fitted
  # to all six treatment groups at once, so the three compounds share every
  # system and radiation parameter and differ only in PK and in a_j.
  description <- paste(
    "Preclinical (mouse, FaDu head-and-neck xenograft).",
    "Tumor growth and kill model for fractionated radiation combined with one",
    "of three coded radiosensitizers (compounds A1, A2, A3): exponential growth,",
    "a three-stage natural-death transit chain, linear-quadratic radiation kill",
    "into a one-more-division irradiated chain, enhanced by the plasma",
    "concentration of the radiosensitizer (one-compartment PK per compound)."
  )
  reference <- paste(
    "Cardilin T, Almquist J, Jirstrand M, Zimmermann A, Lignet F, El Bawab S,",
    "Gabrielsson J. Exposure-response modeling improves",
    "selection of radiation and radiosensitizer combinations. J Pharmacokinet",
    "Pharmacodyn. 2022;49(2):167-178. doi:10.1007/s10928-021-09784-7.",
    "PMID 34623558; PMCID PMC8940791."
  )
  vignette <- "Cardilin_2022_radiation_radiosensitizer_mouse"
  # Tumor volume in mm^3; radiosensitizer concentrations in ug/mL; radiation
  # dose per fraction in Gy (parameter radDose); radiosensitizer doses in mg/kg.
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("central_compounda1", "central_compounda2", "central_compounda3", "rad_depot")

  paper_specific_parameters <- c(
    "lb_rad_compounda1",

    "lb_rad_compounda2",

    "lb_rad_compounda3"
  )

  compartmentData <- list(
    central_compounda1 = list(
      analyte = "radiosensitizer compound A1",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_compounda2 = list(
      analyte = "radiosensitizer compound A2",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_compounda3 = list(
      analyte = "radiosensitizer compound A3",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    rad_depot = list(
      analyte = "radiation timing trigger",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    cycling_cells = list(analyte = "proliferating tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    irrad1 = list(
      analyte = "lethally irradiated cells (one division left)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    irrad2 = list(analyte = "lethally irradiated daughter cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells2 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells3 = list(analyte = "dying tumor cells", units = "mm^3", specimen = "tumor", verified = TRUE)
  )

  # No animal covariates: a fixed-design xenograft experiment. Which compound a
  # mouse receives is set by which central_<compound> compartment is dosed; the
  # radiation dose per fraction is the parameter `radDose` (Gy).
  covariateData <- list()

  population <- list(
    species = "mouse (female; FaDu head-and-neck squamous-cell-carcinoma xenograft)",
    n_subjects = 70,
    n_studies = 2,
    sex_female_pct = 100,
    disease_state = "FaDu xenograft (human head and neck squamous cell carcinoma)",
    dose_range = paste(
      "Radiation 2 Gy per fraction alone or with compound A1 100 mg/kg, A2 25 or",
      "100 mg/kg, or A3 20 mg/kg PO, once daily Mon-Fri for 6 weeks"
    ),
    regions = "Preclinical (Germany; Regierungspraesidium Darmstadt approval)",
    notes = paste(
      "Tumor dataset: 54 female mice in six groups of nine -- vehicle, radiation",
      "2 Gy, and radiation 2 Gy combined with A1 100 mg/kg, A2 25 mg/kg, A2",
      "100 mg/kg or A3 20 mg/kg (Methods, Experimental data). Exposure dataset:",
      "16 further tumor-bearing mice, four per compound/dose, single oral doses",
      "of A1 100, A2 25, A2 100 or A3 20 mg/kg, plasma sampled at 1, 2 and 6 h.",
      "PK fitted per compound (one-compartment) and then used to drive the tumor",
      "model; tumor model fitted by FOCE in a Mathematica framework",
      "(Fraunhofer-Chalmers Centre)."
    )
  )

  ini({
    # --- System (tumor) parameters: Table 2 ---
    lkgrow <- log(0.50); label("Proliferation rate of the proliferating compartment kg (1/day)") # Table 2: kg = 0.50 /day (RSE 5%)
    lkdeath <- log(0.34); label("Natural kill (damage-chain transit) rate kk (1/day)") # Table 2: kk = 0.34 /day (RSE 5%)
    lrbase <- log(26.0); label("Initial volume of the proliferating compartment V0 (mm^3)") # Table 2: V0 = 26.0 mm^3 (RSE 8%)

    # --- Linear-quadratic radiation parameters: Table 2 ---
    # alpha/beta was fixed to 10 (Methods, Computational methods), so beta is
    # derived as alpha/abratio; Table 2 beta = 0.011 /Gy^2 = 0.11 / 10.
    lradiosensitivity_linear <- log(0.11); label("LQ linear radiation parameter alpha (1/Gy)") # Table 2: alpha = 0.11 /Gy (RSE 6%)
    abratio <- fixed(10); label("LQ alpha/beta ratio (Gy)") # Methods, Computational methods: ratio between alpha and beta set to 10

    # --- Radiosensitizer potency a_j (Eq. 3): Table 2 ---
    lb_rad_compounda1 <- log(0.27); label("Compound A1 enhancement of the LQ radiation kill a1 (mL/ug)") # Table 2: a1 = 0.27 mL/ug (RSE 33%)
    lb_rad_compounda2 <- log(0.038); label("Compound A2 enhancement of the LQ radiation kill a2 (mL/ug)") # Table 2: a2 = 0.038 mL/ug (RSE 36%)
    lb_rad_compounda3 <- log(0.028); label("Compound A3 enhancement of the LQ radiation kill a3 (mL/ug)") # Table 2: a3 = 0.028 mL/ug (RSE 35%)

    # --- Radiosensitizer one-compartment PK: Table 1 ---
    # ke is printed in 1/h and converted to 1/day (x 24) for the day-based tumor
    # model. Doses are oral but the model has no absorption phase (Fig. 3 rises
    # instantaneously), so V is an apparent V/F; mg/kg over L/kg gives ug/mL.
    lkel_compounda1 <- log(0.092 * 24); label("Compound A1 elimination rate constant ke (1/day)") # Table 1: ke A1 = 0.092 /h (RSE 9%)
    lvc_compounda1 <- log(110); label("Compound A1 apparent volume of distribution V (L/kg)") # Table 1: V A1 = 110 L/kg (RSE 8%)
    lkel_compounda2 <- log(0.35 * 24); label("Compound A2 elimination rate constant ke (1/day)") # Table 1: ke A2 = 0.35 /h (RSE 7%)
    lvc_compounda2 <- log(12); label("Compound A2 apparent volume of distribution V (L/kg)") # Table 1: V A2 = 12 L/kg (RSE 8%)
    lkel_compounda3 <- log(0.27 * 24); label("Compound A3 elimination rate constant ke (1/day)") # Table 1: ke A3 = 0.27 /h (RSE 9%)
    lvc_compounda3 <- log(2.6); label("Compound A3 apparent volume of distribution V (L/kg)") # Table 1: V A3 = 2.6 L/kg (RSE 6%)

    # Radiation dose per fraction (Gy): an experimental input, not a fitted
    # parameter. Override per scenario (e.g. to explore the TSE curve).
    rad_dose <- fixed(2); label("Radiation dose per fraction; experimental input (Gy)") # Methods, Experimental data: 2 Gy per dose

    # --- Between-subject variability ---
    # Tables 1-2 report BSV% = sqrt(omega^2) x 100 (table footnote a), so the
    # log-scale variance is (BSV%/100)^2.
    # Table 2 prints BSV 53% on kg and 7% on V0. Those two values are
    # interchanged here: with 53% on kg about 10% of untreated tumors would
    # shrink (kg below kk) and the vehicle 90th percentile would pass
    # 3000 mm^3 by day 7, whereas the authors' own vehicle VPC (Supplemental
    # Information S1, Fig. 10) shows every band growing, a day-0 10th-90th
    # percentile range of about 30-130 mm^3 and a day-7 90th percentile of
    # about 400 mm^3 -- which 7% on kg and 53% on V0 reproduce (see vignette).
    etalkgrow ~ 0.0049 # Table 2 'kg' BSV printed 53%; 7% used (printed V0 value): 0.07^2
    etalrbase ~ 0.2809 # Table 2 'V0' BSV printed 7%; 53% used (printed kg value): 0.53^2
    etalkel_compounda1 ~ 0.3969 # Table 1: ke A1 BSV 63% -> 0.63^2
    etalvc_compounda1 ~ 0.0676 # Table 1: V A1 BSV 26% -> 0.26^2
    etalkel_compounda2 ~ 0.0324 # Table 1: ke A2 BSV 18% -> 0.18^2
    etalvc_compounda2 ~ 0.0196 # Table 1: V A2 BSV 14% -> 0.14^2
    etalkel_compounda3 ~ 0.0036 # Table 1: ke A3 BSV 6% -> 0.06^2
    etalvc_compounda3 ~ 0.0004 # Table 1: V A3 BSV 2% -> 0.02^2

    # --- Residual error (intra-individual variability, proportional) ---
    propSd_tumor_vol <- 0.28; label("Proportional residual error on tumor volume (fraction)") # Table 2: sigma_V = 28.0% (RSE 3%)
    propSd_compounda1 <- 0.14; label("Proportional residual error on compound A1 concentration (fraction)") # Table 1: sigma_c A1 = 14% (RSE 25%)
    propSd_compounda2 <- 0.15; label("Proportional residual error on compound A2 concentration (fraction)") # Table 1: sigma_c A2 = 15% (RSE 22%)
    propSd_compounda3 <- 0.27; label("Proportional residual error on compound A3 concentration (fraction)") # Table 1: sigma_c A3 = 27% (RSE 20%)
  })

  model({
    # 1. Individual parameters
    kgrow <- exp(lkgrow + etalkgrow)
    kdeath <- exp(lkdeath)
    rbase <- exp(lrbase + etalrbase)
    radiosensitivity_linear <- exp(lradiosensitivity_linear)
    beta <- radiosensitivity_linear / abratio
    bRad_compounda1 <- exp(lb_rad_compounda1)
    bRad_compounda2 <- exp(lb_rad_compounda2)
    bRad_compounda3 <- exp(lb_rad_compounda3)
    kel_compounda1 <- exp(lkel_compounda1 + etalkel_compounda1)
    vc_compounda1 <- exp(lvc_compounda1 + etalvc_compounda1)
    kel_compounda2 <- exp(lkel_compounda2 + etalkel_compounda2)
    vc_compounda2 <- exp(lvc_compounda2 + etalvc_compounda2)
    kel_compounda3 <- exp(lkel_compounda3 + etalkel_compounda3)
    vc_compounda3 <- exp(lvc_compounda3 + etalvc_compounda3)

    # 2. Radiosensitizer PK (one compartment each; a mouse receives one compound)
    d/dt(central_compounda1) <- -kel_compounda1 * central_compounda1
    d/dt(central_compounda2) <- -kel_compounda2 * central_compounda2
    d/dt(central_compounda3) <- -kel_compounda3 * central_compounda3
    Cc_compounda1 <- central_compounda1 / vc_compounda1
    Cc_compounda2 <- central_compounda2 / vc_compounda2
    Cc_compounda3 <- central_compounda3 / vc_compounda3

    # 3. Instantaneous LQ radiation kill at each fraction (Eqs. 2-3).
    # Each fraction is a unit bolus (amt = 1) into rad_depot, which decays at
    # krad so that integral(krad * rad_depot dt) = 1 per fraction. The kill
    # hazard then integrates to (1 + a_j C_j)(alpha D + beta D^2), multiplying
    # V1 by SF(D, C_j) and moving (1 - SF) V1 into U1. With only one compound
    # dosed, the sum below reduces to the paper's single (1 + a_j C_j) factor.
    # krad is a solver device (large => near-instantaneous), not a fitted
    # parameter.
    krad <- 5000
    sens <- 1 + bRad_compounda1 * Cc_compounda1 + bRad_compounda2 * Cc_compounda2 + bRad_compounda3 * Cc_compounda3
    lethal <- sens * (radiosensitivity_linear * rad_dose + beta * rad_dose * rad_dose)
    killHaz <- lethal * krad * rad_depot

    d/dt(rad_depot) <- -krad * rad_depot

    # 4. Tumor dynamics (Eq. 1)
    d/dt(cycling_cells) <- kgrow * cycling_cells - kdeath * cycling_cells - killHaz * cycling_cells
    d/dt(damaged_cells1) <- kdeath * cycling_cells + kdeath * irrad1 + kdeath * irrad2 - kdeath * damaged_cells1
    d/dt(damaged_cells2) <- kdeath * damaged_cells1 - kdeath * damaged_cells2
    d/dt(damaged_cells3) <- kdeath * damaged_cells2 - kdeath * damaged_cells3
    d/dt(irrad1) <- killHaz * cycling_cells - kgrow * irrad1 - kdeath * irrad1
    d/dt(irrad2) <- 2 * kgrow * irrad1 - kdeath * irrad2

    # 5. Initial conditions (Eq. 4): V_i(0) = V0 (kk/kg)^(i-1), U_j(0) = 0, the
    # split that makes untreated growth exponential at kg - kk from time zero.
    cycling_cells(0) <- rbase
    damaged_cells1(0) <- rbase * (kdeath / kgrow)
    damaged_cells2(0) <- rbase * (kdeath / kgrow)^2
    damaged_cells3(0) <- rbase * (kdeath / kgrow)^3

    # 6. Observations: total tumor volume (Eq. 5) and the three plasma
    # concentrations
    tumor_vol <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3 + irrad1 + irrad2
    tumor_vol ~ prop(propSd_tumor_vol)
    Cc_compounda1 ~ prop(propSd_compounda1)
    Cc_compounda2 ~ prop(propSd_compounda2)
    Cc_compounda3 ~ prop(propSd_compounda3)
  })
}
attr(Cardilin_2022_radiation_radiosensitizer_mouse, "message") <-
  "Radiation is given as a unit bolus (amt=1) into rad_depot at each irradiation time; the per-fraction dose (Gy) is the parameter radDose (default 2). Dose one radiosensitizer (mg/kg) into central_compounda1, central_compounda2 or central_compounda3. tumor_vol is total tumor volume (mm^3); Cc_compounda1..3 are plasma concentrations (ug/mL)."
Cardilin_2022_radiation_radiosensitizer_mouse
