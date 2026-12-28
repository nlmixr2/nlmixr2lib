Bachler_2015_goldNanoparticle_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat, Wistar-Kyoto, female, 0.250 kg). PBPK (whole-body,",
    "capillary-permeability-limited) model for the pulmonary translocation and",
    "organ biodistribution of inhaled or intratracheally instilled gold",
    "nanoparticles (AuNP) in rats, adapted from the Bachler et al. (2014) TiO2",
    "nanoparticle PBPK model. Twelve amount compartments in ng: pulmonary",
    "deposition depot (`depot_lung`), pulmonary deposition storage sink",
    "(`depot_lung_deep`), a single well-mixed blood pool (`a_blood`), seven",
    "organs (`a_liver`, `a_kidney`, `a_spleen`, `a_heart`, `a_brain`, `a_lung`,",
    "`a_remainder`), and cumulative biliary (`a_bile`) and urinary (`a_urine`)",
    "excretion sinks. Organ uptake is proportional to organ blood flow divided",
    "by blood volume times a capillary-wall-type translocation constant",
    "(CT1: brain, heart, lung; CT2: kidney; CT3: liver, spleen; CT4: remainder;",
    "plus biliary and urinary excretion from blood). Distribution and excretion",
    "are size-independent for 1.4-80 nm AuNPs at low internal doses (below the",
    "MPS uptake threshold), while `k_lung_blood` is size-specific; the default",
    "value is the 18 nm calibration reference from Kreyling et al. (2014).",
    "Mononuclear phagocyte system (MPS) compartments and particle dissolution",
    "are omitted per the source. Deterministic typical-value model (the source",
    "propagates literature/calibrated parameter SDs via Monte Carlo rather than",
    "fitting individual-level IIV or residual error).",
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
    "In vivo rat calibration data from Kreyling et al. (2014) ACS Nano 8:222-233.",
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
    species = "rat (Wistar-Kyoto, female)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_median = "0.250 kg",
    sex_female_pct = 100,
    disease_state = "healthy",
    dose_range = paste(
      "Intratracheal instillation (1 min deposition) of radiolabelled AuNP in",
      "female Wistar-Kyoto rats (Kreyling et al. 2014, Additional file 1 Table S1):",
      "1.4 nm (0.65 +/- 0.10 ng/cm^2), 2.8 nm (0.20 +/- 0.03 ng/cm^2),",
      "5 nm (8.63 +/- 0.50 ng/cm^2), 18 nm (0.63 +/- 0.05 ng/cm^2),",
      "80 nm (4.40 +/- 0.15 ng/cm^2) over 4000 cm^2 lung surface area",
      "(approx. 0.8-34.5 ug total; n = 4 rats per time point/size).",
      sep = " "
    ),
    notes = paste(
      "Reference physiology for a 0.250 kg rat from Additional file 1 Table S3",
      "(Brown et al. 1997, Davies & Morris 1993, Lee & Blaufox 1985). No",
      "individual-level NLME fit was performed; Bachler et al. (2015) calibrated",
      "three parameters (k_organ_blood, k_lung_blood, k_storage_lung) to the",
      "18 nm rat data of Kreyling et al. (2014) (n = 4 rats per time point) and",
      "propagated the tabulated mean +/- SD values through a 1000-iteration",
      "log-normal Monte Carlo uncertainty analysis.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Additional file 1 Table S3, Rat column
    # Literature constants (Brown et al. 1997; Davies & Morris 1993;
    # Lee & Blaufox 1985). Blood density taken as 1 kg/L (0.016 kg = 0.016 L).
    # =====================================================================
    bw <- fixed(0.250); label("Rat reference body weight (kg)")                  # Additional file 1 Table S3, Rat Body Weight = 0.250 kg (Davies & Morris 1993)
    qc <- fixed(0.110); label("Rat cardiac output (L/min)")                      # Additional file 1 Table S3, Rat Cardiac Output = 0.110 +/- 0.016 L/min
    v_blood <- fixed(0.016); label("Rat total blood volume (L)")                 # Additional file 1 Table S3, Rat Blood = 0.016 +/- 0.001 kg (Lee & Blaufox 1985; density 1 kg/L)

    # Organ weight fractions of total body weight (Table S3 Rat Weight [%]/100)
    fvol_liver <- fixed(0.0366); label("Liver weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Rat Liver Weight = 3.66 +/- 0.65%
    fvol_kidney <- fixed(0.0073); label("Kidneys weight fraction of body weight (fraction)")      # Additional file 1 Table S3, Rat Kidneys Weight = 0.73 +/- 0.11%
    fvol_spleen <- fixed(0.0020); label("Spleen weight fraction of body weight (fraction)")       # Additional file 1 Table S3, Rat Spleen Weight = 0.20 +/- 0.05%
    fvol_heart <- fixed(0.0033); label("Heart weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Rat Heart Weight = 0.33 +/- 0.04%
    fvol_brain <- fixed(0.0057); label("Brain weight fraction of body weight (fraction)")         # Additional file 1 Table S3, Rat Brain Weight = 0.57 +/- 0.14%
    fvol_lung <- fixed(0.0050); label("Lung weight fraction of body weight (fraction)")           # Additional file 1 Table S3, Rat Lung Weight = 0.50 +/- 0.09%
    fvol_remainder <- fixed(0.9401); label("Remainder weight fraction of body weight (fraction)") # Additional file 1 Table S3, Rat Remainder Weight = 94.01 +/- 0.68%

    # Organ blood flow fractions of cardiac output (Table S3 Rat Blood Flow [%]/100)
    fq_liver <- fixed(0.1830); label("Liver blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Rat Liver Blood Flow = 18.30 +/- 2.50%
    fq_kidney <- fixed(0.1410); label("Kidneys blood flow fraction of cardiac output (fraction)")      # Additional file 1 Table S3, Rat Kidneys Blood Flow = 14.10 +/- 1.90%
    fq_spleen <- fixed(0.0085); label("Spleen blood flow fraction of cardiac output (fraction)")       # Additional file 1 Table S3, Rat Spleen Blood Flow = 0.85 +/- 0.26% (Davies & Morris 1993)
    fq_heart <- fixed(0.0510); label("Heart blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Rat Heart Blood Flow = 5.10 +/- 0.10%
    fq_brain <- fixed(0.0200); label("Brain blood flow fraction of cardiac output (fraction)")         # Additional file 1 Table S3, Rat Brain Blood Flow = 2.00 +/- 0.30%
    fq_lung <- fixed(0.0210); label("Lung blood flow fraction of cardiac output (fraction)")           # Additional file 1 Table S3, Rat Lung Blood Flow = 2.10 +/- 0.40%
    fq_remainder <- fixed(0.7285); label("Remainder blood flow fraction of cardiac output (fraction)") # Additional file 1 Table S3, Rat Remainder Blood Flow = 72.85 +/- 3.19%

    # =====================================================================
    # Compound-dependent distribution and excretion parameters
    # Additional file 1 Table S5. Translocation constants CT1-CT4, biliary,
    # and urinary are taken unchanged from Bachler et al. (2014) TiO2 PBPK.
    # =====================================================================
    b_trans_ct1 <- fixed(0.622e-4); label("Translocation constant CT1 for brain, heart, lung (unitless)") # Additional file 1 Table S5, CT1 = 0.622 +/- 0.194 [10^-4]
    b_trans_ct2 <- fixed(4.97e-4); label("Translocation constant CT2 for kidneys (unitless)")             # Additional file 1 Table S5, CT2 = 4.97 +/- 2.31 [10^-4]
    b_trans_ct3 <- fixed(9.95e-4); label("Translocation constant CT3 for liver, spleen (unitless)")       # Additional file 1 Table S5, CT3 = 9.95 +/- 2.74 [10^-4]
    b_trans_ct4 <- fixed(34.2e-4); label("Translocation constant CT4 for remainder (unitless)")           # Additional file 1 Table S5, CT4 = 34.2 +/- 4.09 [10^-4]
    b_trans_bile <- fixed(61.3e-4); label("Translocation constant for biliary excretion (unitless)")      # Additional file 1 Table S5, Biliary excretion = 61.3 +/- 3.28 [10^-4]
    b_trans_urine <- fixed(1.55e-4); label("Translocation constant for urinary excretion (unitless)")     # Additional file 1 Table S5, Urinary excretion = 1.55 +/- 0.0830 [10^-4]

    # Calibrated on Kreyling et al. (2014) 18 nm rat instillation data (Section 4.1.5)
    k_organ_blood <- 33.0e-4; label("Translocation rate from organs to blood (1/min)")                    # Additional file 1 Table S5, k_trans_organ_blood = 33.0 +/- 11.3 [10^-4 min^-1]
    f_bbb_return <- fixed(0.1); label("Blood-brain barrier reduction factor on brain-to-blood return (unitless)") # Additional file 1 Table S5 footnote c, decreased by factor of 10 for brain

    # =====================================================================
    # Pulmonary absorption parameters -- Additional file 1 Table S6
    # Default k_lung_blood is the 18 nm calibration reference (Kreyling et al.).
    # Other Table S6 rat values [10^-4 min^-1]: 1.4 nm = 76.7 +/- 7.38;
    # 2.8 nm = 36.4 +/- 3.50; 5 nm = 2.29 +/- 0.220; 80 nm = 0.631 +/- 0.0606;
    # 200 nm (exploratory, above 150 nm domain) = 0.568 +/- 0.0546.
    # =====================================================================
    k_lung_blood <- 1.30e-4; label("Pulmonary translocation rate from lung deposition to blood, 18 nm (1/min)") # Additional file 1 Table S6, Kreyling 18 nm k_trans_lung_blood = 1.30 +/- 0.125 [10^-4 min^-1]
    k_storage_lung <- 300e-4; label("Storage rate of deposited gold in the lung (1/min)")                       # Additional file 1 Table S6, k_storage_lung = 300 +/- 120 [10^-4 min^-1]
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
    #    Dose enters `depot_lung` (e.g., 1 min zero-order instillation).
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
