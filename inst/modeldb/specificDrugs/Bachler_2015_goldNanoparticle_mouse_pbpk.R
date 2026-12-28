Bachler_2015_goldNanoparticle_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse, C57BL/6, female, 0.020 kg). PBPK (whole-body,",
    "capillary-permeability-limited) model for the pulmonary translocation and",
    "organ biodistribution of inhaled 20 nm gold nanoparticles (AuNP) in mice,",
    "using the mouse physiology of Additional file 1 Table S3 and the pulmonary",
    "translocation rate fitted to Schleh et al. (2013) 2-hour inhalation data.",
    "Twelve amount compartments in ng: pulmonary deposition depot (`depot_lung`),",
    "pulmonary deposition storage sink (`depot_lung_deep`), a single well-mixed",
    "blood pool (`a_blood`), seven organs (`a_liver`, `a_kidney`, `a_spleen`,",
    "`a_heart`, `a_brain`, `a_lung`, `a_remainder`), and cumulative biliary",
    "(`a_bile`) and urinary (`a_urine`) excretion sinks. Distribution and",
    "excretion constants are shared with the rat PBPK model (`Bachler_2015_goldNanoparticle_rat_pbpk`)",
    "under the assumption that capillary transport efficiency is conserved",
    "between mice and rats (Table S7). Deterministic typical-value model (the",
    "source propagates literature/calibrated parameter SDs via Monte Carlo rather",
    "than fitting individual-level IIV or residual error).",
    sep = " "
  )
  reference <- paste(
    "Bachler G, Losert S, Umehara Y, von Goetz N, Rodriguez-Lorenzo L,",
    "Petri-Fink A, Rothen-Rutishauser B, Hungerbuehler K. (2015).",
    "Translocation of gold nanoparticles across the lung epithelial tissue",
    "barrier: Combining in vitro and in silico methods to substitute in vivo",
    "experiments. Particle and Fibre Toxicology 12:18.",
    "doi:10.1186/s12989-015-0090-8. PMID:26116549; PMCID:PMC4483206.",
    "Model structure, parameters, and ODEs from Additional file 1 Chapter 4",
    "(Tables S3-S8, Equation S1); adapted from Bachler G, von Goetz N,",
    "Hungerbuehler K (2014/2015) TiO2 nanoparticle PBPK model (Nanotoxicology).",
    "In vivo mouse inhalation data from Schleh et al. (2013) Part Fibre Toxicol 10:6.",
    sep = " "
  )
  vignette <- "Bachler_2015_goldNanoparticle"
  dosing <- "depot_lung"
  units <- list(
    time = "min",
    dosing = "ng",
    concentration = "ng/mL",
    amount = "ng",
    weight = "kg"
  )

  paper_specific_parameters <- c(
    "b_trans_bile",
    "b_trans_ct1",
    "b_trans_ct2",
    "b_trans_ct3",
    "b_trans_ct4",
    "b_trans_urine",
    "f_bbb_return",
    "k_lung_blood",
    "k_organ_blood",
    "k_storage_lung"
  )

  compartmentData <- list(
    depot_lung = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_lung_deep = list(
      analyte = "gold nanoparticles (AuNP), lung deposition storage sink",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_blood = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_spleen = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_heart = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_brain = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_lung = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_remainder = list(
      analyte = "gold nanoparticles (AuNP)",
      units = "ng",
      specimen = "tissue",
      verified = TRUE
    ),
    a_bile = list(
      analyte = "gold nanoparticles (AuNP), cumulative biliary excretion",
      units = "ng",
      specimen = "bile",
      verified = TRUE
    ),
    a_urine = list(
      analyte = "gold nanoparticles (AuNP), cumulative urinary excretion",
      units = "ng",
      specimen = "urine",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57BL/6, female)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_median = "0.020 kg",
    sex_female_pct = 100,
    disease_state = "healthy",
    dose_range = paste(
      "Two-hour inhalation exposure of female C57BL/6 mice to 20 nm spark-generated",
      "AuNP (Schleh et al. 2013, Additional file 1 Table S1 & Table S8 footnote c):",
      "deposition rate 13.5 ng/min over 120 min (1620 ng; reported as 1.7 ug or",
      "3.31 ng/cm^2 total lung deposition; n = 4 mice).",
      sep = " "
    ),
    notes = paste(
      "Reference physiology for a 0.020 kg mouse from Additional file 1 Table S3",
      "(Brown et al. 1997, Davies & Morris 1993, Stott et al. 1983, Riches et al. 1973).",
      "No individual-level NLME fit was performed; only k_lung_blood was fitted to",
      "the 2 h mouse translocation fraction of Schleh et al. (2013), while all",
      "distribution, excretion, and lung storage parameters were carried from the",
      "rat calibration and propagated through a 1000-iteration log-normal Monte",
      "Carlo uncertainty analysis.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Additional file 1 Table S3, Mouse column
    # Literature constants (Brown et al. 1997; Davies & Morris 1993;
    # Stott et al. 1983; Riches et al. 1973). Blood density 1 kg/L.
    # =====================================================================
    bw <- fixed(0.020); label("Mouse reference body weight (kg)")                 # Additional file 1 Table S3, Mouse Body Weight = 0.02 kg (Davies & Morris 1993)
    qc <- fixed(0.0140); label("Mouse cardiac output (L/min)")                    # Additional file 1 Table S3, Mouse Cardiac Output = 0.0140 +/- 0.0029 L/min
    v_blood <- fixed(0.0018); label("Mouse total blood volume (L)")               # Additional file 1 Table S3, Mouse Blood = 0.0018 +/- 0.0001 kg (Riches et al. 1973; density 1 kg/L)

    # Organ weight fractions of total body weight (Table S3 Mouse Weight [%]/100)
    fvol_liver <- fixed(0.0549); label("Liver weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Mouse Liver Weight = 5.49 +/- 1.32%
    fvol_kidney <- fixed(0.0167); label("Kidneys weight fraction of body weight (fraction)")      # Additional file 1 Table S3, Mouse Kidneys Weight = 1.67 +/- 0.17%
    fvol_spleen <- fixed(0.0035); label("Spleen weight fraction of body weight (fraction)")       # Additional file 1 Table S3, Mouse Spleen Weight = 0.35 +/- 0.16%
    fvol_heart <- fixed(0.0050); label("Heart weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Mouse Heart Weight = 0.50 +/- 0.07%
    fvol_brain <- fixed(0.0165); label("Brain weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Mouse Brain Weight = 1.65 +/- 0.26%
    fvol_lung <- fixed(0.0073); label("Lung weight fraction of body weight (fraction)")           # Additional file 1 Table S3, Mouse Lung Weight = 0.73 +/- 0.08%
    fvol_remainder <- fixed(0.8961); label("Remainder weight fraction of body weight (fraction)") # Additional file 1 Table S3, Mouse Remainder Weight = 89.61 +/- 1.37%

    # Organ blood flow fractions of cardiac output (Table S3 Mouse Blood Flow [%]/100)
    fq_liver <- fixed(0.1610); label("Liver blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Mouse Liver Blood Flow = 16.10 +/- 0.20%
    fq_kidney <- fixed(0.0910); label("Kidneys blood flow fraction of cardiac output (fraction)")      # Additional file 1 Table S3, Mouse Kidneys Blood Flow = 9.10 +/- 2.90%
    fq_spleen <- fixed(0.0113); label("Spleen blood flow fraction of cardiac output (fraction)")       # Additional file 1 Table S3, Mouse Spleen Blood Flow = 1.13 +/- 0.34% (Davies & Morris 1993)
    fq_heart <- fixed(0.0660); label("Heart blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Mouse Heart Blood Flow = 6.60 +/- 0.90%
    fq_brain <- fixed(0.0330); label("Brain blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Mouse Brain Blood Flow = 3.30 +/- 0.30%
    fq_lung <- fixed(0.0192); label("Lung blood flow fraction of cardiac output (fraction)")           # Additional file 1 Table S3, Mouse Lung Blood Flow = 1.92 +/- 0.87% (Stott et al. 1983)
    fq_remainder <- fixed(0.7596); label("Remainder blood flow fraction of cardiac output (fraction)") # Additional file 1 Table S3, Mouse Remainder Blood Flow = 75.96 +/- 3.20%

    # =====================================================================
    # Compound-dependent distribution and excretion parameters
    # Additional file 1 Table S5. Shared across mice and rats (Table S7).
    # =====================================================================
    b_trans_ct1 <- fixed(0.622e-4); label("Translocation constant CT1 for brain, heart, lung (unitless)") # Additional file 1 Table S5, CT1 = 0.622 +/- 0.194 [10^-4]
    b_trans_ct2 <- fixed(4.97e-4); label("Translocation constant CT2 for kidneys (unitless)")             # Additional file 1 Table S5, CT2 = 4.97 +/- 2.31 [10^-4]
    b_trans_ct3 <- fixed(9.95e-4); label("Translocation constant CT3 for liver, spleen (unitless)")       # Additional file 1 Table S5, CT3 = 9.95 +/- 2.74 [10^-4]
    b_trans_ct4 <- fixed(34.2e-4); label("Translocation constant CT4 for remainder (unitless)")           # Additional file 1 Table S5, CT4 = 34.2 +/- 4.09 [10^-4]
    b_trans_bile <- fixed(61.3e-4); label("Translocation constant for biliary excretion (unitless)")      # Additional file 1 Table S5, Biliary excretion = 61.3 +/- 3.28 [10^-4]
    b_trans_urine <- fixed(1.55e-4); label("Translocation constant for urinary excretion (unitless)")     # Additional file 1 Table S5, Urinary excretion = 1.55 +/- 0.0830 [10^-4]

    k_organ_blood <- fixed(33.0e-4); label("Translocation rate from organs to blood, from rat calibration (1/min)") # Additional file 1 Table S5, k_trans_organ_blood = 33.0 +/- 11.3 [10^-4 min^-1]
    f_bbb_return <- fixed(0.1); label("Blood-brain barrier reduction factor on brain-to-blood return (unitless)")          # Additional file 1 Table S5 footnote c, decreased by factor of 10 for brain

    # =====================================================================
    # Pulmonary absorption parameters -- Additional file 1 Table S6
    # k_lung_blood fitted to Schleh et al. (2013) 20 nm mouse inhalation data;
    # k_storage_lung carried from the rat 18 nm calibration.
    # =====================================================================
    k_lung_blood <- 5.93e-4; label("Pulmonary translocation rate from lung deposition to blood, 20 nm (1/min)") # Additional file 1 Table S6, Schleh 20 nm k_trans_lung_blood = 5.93 +/- 0.570 [10^-4 min^-1]
    k_storage_lung <- fixed(300e-4); label("Storage rate of deposited gold in the lung, from rat calibration (1/min)") # Additional file 1 Table S6, k_storage_lung = 300 +/- 120 [10^-4 min^-1]
  })

  model({
    # ---------------------------------------------------------------------
    # 1. Organ blood flows (L/min) and masses (g; tissue density 1 g/mL)
    # ---------------------------------------------------------------------
    q_liver <- qc * fq_liver
    q_kidney <- qc * fq_kidney
    q_spleen <- qc * fq_spleen
    q_heart <- qc * fq_heart
    q_brain <- qc * fq_brain
    q_lung <- qc * fq_lung
    q_remainder <- qc * fq_remainder

    m_blood <- v_blood * 1000
    m_liver <- bw * 1000 * fvol_liver
    m_kidney <- bw * 1000 * fvol_kidney
    m_spleen <- bw * 1000 * fvol_spleen
    m_heart <- bw * 1000 * fvol_heart
    m_brain <- bw * 1000 * fvol_brain
    m_lung <- bw * 1000 * fvol_lung
    m_remainder <- bw * 1000 * fvol_remainder

    # ---------------------------------------------------------------------
    # 2. Translocation rate constants (1/min) -- Equation S1 and Table S5
    # ---------------------------------------------------------------------
    k_blood_liver <- b_trans_ct3 * q_liver / v_blood
    k_blood_kidney <- b_trans_ct2 * q_kidney / v_blood
    k_blood_spleen <- b_trans_ct3 * q_spleen / v_blood
    k_blood_heart <- b_trans_ct1 * q_heart / v_blood
    k_blood_brain <- b_trans_ct1 * q_brain / v_blood
    k_blood_lung <- b_trans_ct1 * q_lung / v_blood
    k_blood_remainder <- b_trans_ct4 * q_remainder / v_blood
    k_blood_bile <- b_trans_bile * q_liver / v_blood
    k_blood_urine <- b_trans_urine * q_kidney / v_blood

    k_brain_blood <- f_bbb_return * k_organ_blood

    # ---------------------------------------------------------------------
    # 3. Mass-balance ODE system (ng) -- Additional file 1 Table S8
    #    Dose enters `depot_lung` (e.g., 120 min zero-order inhalation at 13.5 ng/min).
    # ---------------------------------------------------------------------
    m_abs <- k_lung_blood * depot_lung

    d/dt(depot_lung) <- -k_storage_lung * depot_lung - m_abs
    d/dt(depot_lung_deep) <- k_storage_lung * depot_lung

    d/dt(a_blood) <- m_abs +
      k_organ_blood * (a_liver + a_kidney + a_spleen + a_heart + a_lung + a_remainder) +
      k_brain_blood * a_brain -
      (k_blood_liver + k_blood_kidney + k_blood_spleen + k_blood_heart +
       k_blood_brain + k_blood_lung + k_blood_remainder +
       k_blood_bile + k_blood_urine) * a_blood

    d/dt(a_liver) <- k_blood_liver * a_blood - k_organ_blood * a_liver
    d/dt(a_kidney) <- k_blood_kidney * a_blood - k_organ_blood * a_kidney
    d/dt(a_spleen) <- k_blood_spleen * a_blood - k_organ_blood * a_spleen
    d/dt(a_heart) <- k_blood_heart * a_blood - k_organ_blood * a_heart
    d/dt(a_brain) <- k_blood_brain * a_blood - k_brain_blood * a_brain
    d/dt(a_lung) <- k_blood_lung * a_blood - k_organ_blood * a_lung
    d/dt(a_remainder) <- k_blood_remainder * a_blood - k_organ_blood * a_remainder

    d/dt(a_bile) <- k_blood_bile * a_blood
    d/dt(a_urine) <- k_blood_urine * a_blood

    # ---------------------------------------------------------------------
    # 4. Outputs -- concentrations (ng/mL in blood, ng/g in tissues; identical
    #    numerically at 1 g/mL) and cumulative translocated amounts (ng).
    #    Total lung gold includes deposited, stored, and perfused lung tissue.
    # ---------------------------------------------------------------------
    Cc <- a_blood / m_blood
    Cliver <- a_liver / m_liver
    Ckidney <- a_kidney / m_kidney
    Cspleen <- a_spleen / m_spleen
    Cheart <- a_heart / m_heart
    Cbrain <- a_brain / m_brain
    Clung <- (depot_lung + depot_lung_deep + a_lung) / m_lung
    Cremainder <- a_remainder / m_remainder

    Atranslocated <- a_blood + a_liver + a_kidney + a_spleen + a_heart +
      a_brain + a_lung + a_remainder + a_bile + a_urine
    Asecondary <- Atranslocated - a_bile
  })
}
