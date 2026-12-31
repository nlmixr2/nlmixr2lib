SanchezDengra_2021_pefloxacin_rat_pbpk_hcmec <- function() {
  description <- paste(
    "PBPK (semi-physiological neuro-PBPK). Preclinical (rat). Pefloxacin",
    "disposition in plasma, brain tissue and cerebrospinal fluid (CSF)",
    "after an intravenous loading bolus plus a constant-rate infusion",
    "into plasma (Equations 4 and 9). One plasma compartment with",
    "first-order elimination exchanges unbound drug with the brain across",
    "the blood-brain barrier (BBB) and with the CSF across the blood-CSF",
    "barrier (BCSFB); unbound brain drug also moves to the CSF with the",
    "interstitial bulk flow, and CSF drains back to plasma with the CSF",
    "sink flow. The barrier clearances are the in vitro hCMEC/D3 apparent",
    "permeabilities (Table 2) times the rat barrier surface areas,",
    "rescaled by two fitted scaling factors (SC1 influx, SC2 efflux); a",
    "third fitted factor (SC3) rescales the in vitro pig-brain-homogenate",
    "unbound fraction in brain. Vd, kel and SC1-SC3 were fitted in",
    "Berkeley Madonna to literature mean plasma and brain profiles; the",
    "model is deterministic (no between-animal variability or residual",
    "error was estimated). One of three cell-line parameterisations",
    "(MDCK, MDCK-MDR1, hCMEC/D3) fitted for this drug; this file is the",
    "hCMEC/D3 one."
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

  covariateData <- list()

  paper_specific_parameters <- c(
    "s_bbb",
    "s_bcsfb",
    "sf_ps_in",
    "sf_ps_out",
    "sf_fu_brain"
  )

  compartmentData <- list(
    central = list(analyte = "pefloxacin", units = "ng", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "pefloxacin", units = "ng", specimen = "tissue", verified = TRUE),
    csf = list(analyte = "pefloxacin", units = "ng", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "285 g (Table 1)",
    disease_state = "healthy",
    dose_range = "intravenous loading bolus of 3,676,500 ng followed by a constant-rate infusion at k0 = 214.542 ng/s (Table 1 D and k0; Equation 9)",
    in_vitro_system = "hCMEC/D3 (immortalised human cerebral microvascular endothelial cells) transwell monolayers; fu,brain from pig brain homogenate",
    notes = paste(
      "The pefloxacin plasma and brain concentration-time profiles were",
      "taken from the published literature (Methods 2.4, refs 16-20) and",
      "fitted as mean profiles, so no number of animals is reported. The",
      "brain data are the unbound brain concentration (Figure 2E,",
      "Cb,u_exp) and the plasma data are the total plasma concentration",
      "(Figure 2E, Cp_exp). Rat weight in the source study: 285 g (Table",
      "1). In vitro inputs are from the hCMEC/D3 (immortalised human",
      "cerebral microvascular endothelial cells) transwell assays with",
      "pig brain homogenate (Methods 2.2)."
    )
  )

  ini({
    # ---- Pefloxacin-specific in vivo parameters, fitted (Table 3) ----
    # Table 1 lists the initial estimates (marked '*', later adjusted); Table 3
    # holds the final fitted values, shared by all three cell-line fits.
    lvc <- log(524.3); label("Apparent volume of distribution of the plasma compartment Vd (mL)") # Table 3 Pefloxacin row: Vd = 524.3 cm^3
    lkel <- log(6.75e-5); label("First-order elimination rate constant from plasma kel (1/s)") # Table 3 Pefloxacin row: kel = 6.75 x 10^-5 s^-1

    # ---- Scaling factors for the hCMEC/D3 cell line, fitted (Table 3) ----
    # All three were initialised at 1 (Results, paragraph after Figure 2).
    sf_ps_in <- 7.59; label("Scaling factor SC1 on the in vitro influx permeability (unitless)") # Table 3 Pefloxacin row, hCMEC cell line, SC1 = 7.59
    sf_ps_out <- 14.09; label("Scaling factor SC2 on the in vitro efflux permeability (unitless)") # Table 3 Pefloxacin row, hCMEC cell line, SC2 = 14.09
    sf_fu_brain <- 0.81; label("Scaling factor SC3 on the in vitro unbound fraction in brain (unitless)") # Table 3 Pefloxacin row, hCMEC cell line, SC3 = 0.81

    # ---- hCMEC/D3 in vitro inputs, held fixed in the fit (Table 2) ----
    papp_ab <- fixed(24.95); label("In vitro apparent permeability apical-to-basolateral, Papp A-B (1e-6 cm/s)") # Table 2 Pefloxacin row, hCMEC cell line: Papp A-B = 24.95 x 10^-6 cm/s (footnote b, previously published in ref 12)
    papp_ba <- fixed(33.14); label("In vitro apparent permeability basolateral-to-apical, Papp B-A (1e-6 cm/s)") # Table 2 Pefloxacin row, hCMEC cell line: Papp B-A = 33.14 x 10^-6 cm/s (footnote b, previously published in ref 12)
    fu_brain <- fixed(0.642); label("In vitro unbound fraction in brain, fu,brain (unitless)") # Table 2 Pefloxacin row, hCMEC cell line: fu,brain = 0.642 (footnote b, previously published in ref 12)
    fu <- fixed(0.860); label("Unbound fraction in plasma, fu,plasma (unitless)") # Table 1 fu,plasma 0.860 (footnote b, ref 24)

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
    # Equation 9 (the zero-order input k0 is supplied as an infusion event
    # into central rather than written into the ODE)
    d/dt(central) <- - ps_bbb_in * Cc_unbound + ps_bbb_out * Cbrain_unbound -
      ps_bcsfb_in * Cc_unbound + ps_bcsfb_out * Ccsf + q_csf_plasma * Ccsf - kel * central
    # Equation 5
    d/dt(brain) <- ps_bbb_in * Cc_unbound - ps_bbb_out * Cbrain_unbound - q_brain_interstitial_csf * Cbrain_unbound
    # Equation 6
    d/dt(csf) <- ps_bcsfb_in * Cc_unbound - ps_bcsfb_out * Ccsf - q_csf_plasma * Ccsf + q_brain_interstitial_csf * Cbrain_unbound
  })
}
