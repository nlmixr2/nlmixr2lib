SanchezDengra_2021_amitriptyline_rat_pbpk_mdckmdr1 <- function() {
  description <- paste(
    "PBPK (semi-physiological neuro-PBPK). Preclinical (rat).",
    "Amitriptyline disposition in plasma, brain tissue and cerebrospinal",
    "fluid (CSF) after first-order absorption from an extravascular depot",
    "(Equations 7-8). One plasma compartment with first-order elimination",
    "exchanges unbound drug with the brain across the blood-brain barrier",
    "(BBB) and with the CSF across the blood-CSF barrier (BCSFB); unbound",
    "brain drug also moves to the CSF with the interstitial bulk flow,",
    "and CSF drains back to plasma with the CSF sink flow. The barrier",
    "clearances are the in vitro MDCK-MDR1 apparent permeabilities (Table",
    "2) times the rat barrier surface areas, rescaled by two fitted",
    "scaling factors (SC1 influx, SC2 efflux); a third fitted factor",
    "(SC3) rescales the in vitro pig-brain-homogenate unbound fraction in",
    "brain. Vd, kel, ka and SC1-SC3 were fitted in Berkeley Madonna to",
    "literature mean plasma and brain profiles; the model is",
    "deterministic (no between-animal variability or residual error was",
    "estimated). One of three cell-line parameterisations (MDCK,",
    "MDCK-MDR1, hCMEC/D3) fitted for this drug; this file is the",
    "MDCK-MDR1 one."
  )
  reference <- paste(
    "Sanchez-Dengra B, Gonzalez-Alvarez I, Bermejo M, Gonzalez-Alvarez M.",
    "Physiologically Based Pharmacokinetic (PBPK) Modeling for Predicting",
    "Brain Levels of Drug in Rat. Pharmaceutics. 2021;13(9):1402.",
    "doi:10.3390/pharmaceutics13091402. Equations 4-14 and Tables 1-3 of",
    "the main text; logP for the QSPR scaling-factor sub-model is",
    "Supplementary Table S2."
  )
  vignette <- "SanchezDengra_2021_neuro_pbpk_rat"

  units <- list(time = "s", dosing = "ng", concentration = "ng/mL")
  dosing <- c("depot", "central")

  covariateData <- list()

  paper_specific_parameters <- c(
    "s_bbb",
    "s_bcsfb",
    "sf_ps_in",
    "sf_ps_out",
    "sf_fu_brain"
  )

  compartmentData <- list(
    central = list(analyte = "amitriptyline", units = "ng", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "amitriptyline", units = "ng", specimen = "tissue", verified = TRUE),
    csf = list(analyte = "amitriptyline", units = "ng", specimen = "CSF", verified = TRUE),
    depot = list(analyte = "amitriptyline", units = "ng", specimen = "administration site", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "250 g (Table 1)",
    disease_state = "healthy",
    dose_range = "5,000,000 ng single extravascular dose (Table 1 D; first-order absorption, Equations 7-8)",
    in_vitro_system = "MDCK-MDR1 (MDCK transfected with human P-glycoprotein, ABCB1) transwell monolayers; fu,brain from pig brain homogenate",
    notes = paste(
      "The amitriptyline plasma and brain concentration-time profiles",
      "were taken from the published literature (Methods 2.4, refs 16-20)",
      "and fitted as mean profiles, so no number of animals is reported.",
      "The brain data are the total brain concentration (Figure 2A,",
      "Cb_exp) and the plasma data are the total plasma concentration",
      "(Figure 2A, Cp_exp). Rat weight in the source study: 250 g (Table",
      "1). In vitro inputs are from the MDCK-MDR1 (MDCK transfected with",
      "human P-glycoprotein, ABCB1) transwell assays with pig brain",
      "homogenate (Methods 2.2)."
    )
  )

  ini({
    # ---- Amitriptyline-specific in vivo parameters, fitted (Table 3) ----
    # Table 1 lists the initial estimates (marked '*', later adjusted); Table 3
    # holds the final fitted values, shared by all three cell-line fits.
    lvc <- log(14632.6); label("Apparent volume of distribution of the plasma compartment Vd (mL)") # Table 3 Amitriptyline row: Vd = 14632.6 cm^3
    lkel <- log(1.17e-4); label("First-order elimination rate constant from plasma kel (1/s)") # Table 3 Amitriptyline row: kel = 1.17 x 10^-4 s^-1
    lka <- log(5.86e-3); label("First-order absorption rate constant ka (1/s)") # Table 3 Amitriptyline row: ka = 5.86 x 10^-3 s^-1 (fitted; Table 1 initial estimate was twice the initial kel)

    # ---- Scaling factors for the MDCK-MDR1 cell line, fitted (Table 3) ----
    # All three were initialised at 1 (Results, paragraph after Figure 2).
    sf_ps_in <- 920.39; label("Scaling factor SC1 on the in vitro influx permeability (unitless)") # Table 3 Amitriptyline row, MDCK-MDR1 cell line, SC1 = 920.39
    sf_ps_out <- 2377.06; label("Scaling factor SC2 on the in vitro efflux permeability (unitless)") # Table 3 Amitriptyline row, MDCK-MDR1 cell line, SC2 = 2377.06
    sf_fu_brain <- 0.02; label("Scaling factor SC3 on the in vitro unbound fraction in brain (unitless)") # Table 3 Amitriptyline row, MDCK-MDR1 cell line, SC3 = 0.02 (printed to two decimals; the rounding shifts total brain, not unbound brain, see vignette)

    # ---- MDCK-MDR1 in vitro inputs, held fixed in the fit (Table 2) ----
    papp_ab <- fixed(17.95); label("In vitro apparent permeability apical-to-basolateral, Papp A-B (1e-6 cm/s)") # Table 2 Amitriptyline row, MDCK-MDR1 cell line: Papp A-B = 17.95 x 10^-6 cm/s (footnote a, previously published in ref 11)
    papp_ba <- fixed(16.91); label("In vitro apparent permeability basolateral-to-apical, Papp B-A (1e-6 cm/s)") # Table 2 Amitriptyline row, MDCK-MDR1 cell line: Papp B-A = 16.91 x 10^-6 cm/s (footnote a, previously published in ref 11)
    fu_brain <- fixed(0.104); label("In vitro unbound fraction in brain, fu,brain (unitless)") # Table 2 Amitriptyline row, MDCK-MDR1 cell line: fu,brain = 0.104 (footnote a, previously published in ref 11)
    fu <- fixed(0.090); label("Unbound fraction in plasma, fu,plasma (unitless)") # Table 1 fu,plasma 0.090 (footnote a, ref 23)

    # ---- Rat CNS physiology, fixed and identical for all drugs ----
    # Methods 2.4, from Ball et al. (ref 14) and Engelhard et al. (ref 15).
    # The flows are printed in cm^3/s; they are used as printed because the
    # fitted profiles of Figure 2 are reproduced with them (see vignette).
    lv_brain <- fixed(log(1.28)); label("Brain volume Vb (mL)") # Methods 2.4: Vb = 1.28 cm^3 (ref 14)
    lv_csf <- fixed(log(0.25)); label("CSF volume VCSF (mL)") # Methods 2.4: VCSF = 0.25 cm^3 (ref 14)
    q_brain_interstitial_csf <- fixed(0.012); label("Brain interstitial bulk flow to CSF Qbulk (mL/s)") # Methods 2.4: Qbulk = 0.012 cm^3/s (ref 14)
    q_csf_plasma <- fixed(0.132); label("CSF sink (drainage) flow back to plasma Qsink (mL/s)") # Methods 2.4: Qsink = 0.132 cm^3/s (ref 14)
    s_bbb <- fixed(187.5); label("Blood-brain barrier surface area SBBB (cm^2)") # Methods 2.4: SBBB = 187.5 cm^2 (ref 14)
    s_bcsfb <- fixed(0.0375); label("Blood-CSF barrier surface area SBCSFB (cm^2)") # Methods 2.4: SBCSFB = 0.0375 cm^2 (ref 15)
  })
  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    ka <- exp(lka)
    vbrain <- exp(lv_brain)
    v_csf <- exp(lv_csf)

    # Barrier permeability-surface-area products (mL/s), Equations 10-13.
    # Papp is carried in units of 1e-6 cm/s (Table 2 header).
    ps_bbb_in <- sf_ps_in * papp_ab * 1e-6 * s_bbb
    ps_bcsfb_in <- sf_ps_in * papp_ab * 1e-6 * s_bcsfb
    ps_bbb_out <- sf_ps_out * papp_ba * 1e-6 * s_bbb
    ps_bcsfb_out <- sf_ps_out * papp_ba * 1e-6 * s_bcsfb

    # Concentrations (ng/mL). Figure 1 and Equation 14: unbound plasma is
    # fu,plasma * Cp, unbound brain is SC3 * fu,brain * Cb, and all CSF drug
    # is unbound.
    Cc <- central / vc
    Cc_unbound <- fu * Cc
    Cbrain <- brain / vbrain
    Cbrain_unbound <- sf_fu_brain * fu_brain * Cbrain
    Ccsf <- csf / v_csf

    # Equations 4-8 written for amounts (state = volume x concentration).
    d/dt(depot) <- -ka * depot
    # Equation 8 (extravascular; Equation 4 with the absorption input ka * A)
    d/dt(central) <- ka * depot - ps_bbb_in * Cc_unbound + ps_bbb_out * Cbrain_unbound -
      ps_bcsfb_in * Cc_unbound + ps_bcsfb_out * Ccsf + q_csf_plasma * Ccsf - kel * central
    # Equation 5
    d/dt(brain) <- ps_bbb_in * Cc_unbound - ps_bbb_out * Cbrain_unbound - q_brain_interstitial_csf * Cbrain_unbound
    # Equation 6
    d/dt(csf) <- ps_bcsfb_in * Cc_unbound - ps_bcsfb_out * Ccsf - q_csf_plasma * Ccsf + q_brain_interstitial_csf * Cbrain_unbound
  })
}
