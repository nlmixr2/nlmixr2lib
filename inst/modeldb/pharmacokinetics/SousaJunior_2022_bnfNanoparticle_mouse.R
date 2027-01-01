SousaJunior_2022_bnfNanoparticle_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Sousa-Junior 2022 six-compartment",
    "immune-cell-mediated tumor-retention model for systemically injected",
    "bionized nanoferrite (BNF) iron-oxide nanoparticles. The three major",
    "compartments (blood, peripheral tissue, tumor) are each split into a",
    "noninternalized extracellular pool (xi) and a macrophage-internalized",
    "pool (mi), giving six states (Eqs 7-12). First-order exchange constants",
    "move nanoparticles between the free pools (blood<->peripheral,",
    "blood<->tumor) and between each free pool and its macrophage pool",
    "(uptake / release), plus a blood elimination rate Kel; the dimensionless",
    "multiplication factors kb/kp/kt scale the in vitro-derived macrophage",
    "uptake up to the in vivo level. Blood and peripheral rates fitted to BNF",
    "in vivo PK/biodistribution (Natarajan 2008); macrophage rates from in",
    "vitro RAW264.7 internalization. Default parameterization: 100-nm",
    "BNF-Plain with kb=kp=kt=40 (the active immune-cell-dominated case).",
    "Amounts are in percent injected dose (%ID); X0 = 100 %ID bolus into the",
    "blood noninternalized pool. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Sousa-Junior AA, Mendanha SA, Carriao MS, Capistrano G, Proietti Silva",
    "RA, Bakuzis AF, Oliveira Junior OB (2022). A Predictive Pharmacokinetic",
    "Model for Immune Cell-Mediated Uptake and Retention of Nanoparticles in",
    "Tumors. Int J Mol Sci 23(24):15664. doi:10.3390/ijms232415664.",
    "PMCID: PMC9779081. ODEs from Eqs 7-12; blood/peripheral rate constants",
    "from Table 1 (100 nm); tumor-exchange constants from Section 4.5.2;",
    "macrophage rate constants from Table 2 (BNF-Plain mean-value fits);",
    "multiplication factors from Section 2.4.",
    sep = " "
  )
  vignette <- "SousaJunior_2022_bnfNanoparticle"

  units <- list(
    time = "h",
    dosing = "%ID (X0 = 100 %ID bolus into blood_free at t = 0)",
    concentration = "%ID"
  )

  covariateData <- list()

  # Six paper-mechanistic states (Eqs 7-12). `_free` = noninternalized
  # extracellular nanoparticles (paper's xi); `_mac` = nanoparticles
  # internalized by the compartment's macrophages (paper's mi). Total
  # nanoparticle in a compartment is the sum of the two.
  paper_specific_compartments <- c(
    "blood_noninternalized", # xb
    "peripheral_noninternalized", # xp
    "tumor_noninternalized", # xt
    "blood_mac", # mb
    "peripheral_mac", # mp
    "tumor_mac" # mt
  )

  # Intercompartment exchange rate constants and the dimensionless
  # multiplication factors kb/kp/kt. `k_<from>_<to>` names the free-pool
  # transfers; `k_<compartment>_uptake` / `_release` name the macrophage
  # internalization (Kin) / expulsion (Kout) within each compartment. Kel is
  # the canonical blood elimination rate (lkel in ini()).
  paper_specific_parameters <- c(
    "k_blood_peripheral", # Kbp
    "k_peripheral_blood", # Kpb
    "k_blood_tumor", # Kbt
    "k_tumor_blood", # Ktb
    "k_blood_uptake", # Kbm
    "k_blood_release", # Kmb
    "k_peripheral_uptake", # Kpm
    "k_peripheral_release", # Kmp
    "k_tumor_uptake", # Ktm
    "k_tumor_release", # Kmt
    "kmult_blood", # kb
    "kmult_peripheral", # kp
    "kmult_tumor" # kt
  )

  compartmentData <- list(
    blood_noninternalized = list(
      analyte = "noninternalized (extracellular) BNF nanoparticles in blood",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral_noninternalized = list(
      analyte = "noninternalized (extracellular) BNF nanoparticles in peripheral tissue",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor_noninternalized = list(
      analyte = "noninternalized (extracellular) BNF nanoparticles in tumor",
      units = "%ID",
      specimen = "tumor",
      verified = TRUE
    ),
    blood_mac = list(
      analyte = "BNF nanoparticles internalized by blood macrophages",
      units = "%ID",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral_mac = list(
      analyte = "BNF nanoparticles internalized by peripheral-tissue macrophages",
      units = "%ID",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor_mac = list(
      analyte = "BNF nanoparticles internalized by tumor-associated macrophages",
      units = "%ID",
      specimen = "tumor",
      verified = TRUE
    )
  )

  dosing <- "blood_noninternalized"

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Solid tumor-bearing mice. In vivo blood PK and ex vivo biodistribution",
      "(blood, peripheral organs, tumor) of BNF nanoparticles are from",
      "Natarajan et al. 2008; tumor biodistribution normalized with a mean",
      "tumor volume of 225 mm^3 and an assumed tumor density of 1 g/cm^3.",
      sep = " "
    ),
    dose_range = "Single IV bolus normalized to X0 = 100 %ID.",
    notes = paste(
      "A deterministic mechanistic / QSP framework, not a mixed-effects fit.",
      "Macrophage exchange rate constants were derived from in vitro",
      "internalization of BNF nanoparticles by RAW264.7 murine macrophages",
      "(M0 for blood, M1 for peripheral and tumor) and scaled to the in vivo",
      "level by the multiplication factors kb/kp/kt (= 40). No estimation",
      "uncertainty is propagated. The validity window is the first 48 h",
      "post-injection; nanoparticle biodegradation is neglected.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every value is a fixed constant of the published model. Time is in
    # HOURS, amounts in percent injected dose (%ID).
    # =====================================================================

    # --- Blood / peripheral exchange and elimination: Table 1, 100-nm row.
    lkel <- fixed(log(0.471)) # Table 1 (100 nm): Kel = 0.471 /h
    label("Blood elimination (clearance) rate constant Kel (1/h)")
    k_blood_peripheral <- fixed(17.613) # Table 1 (100 nm): Kbp = 17.613 /h
    label("Blood-to-peripheral exchange rate constant Kbp (1/h)")
    k_peripheral_blood <- fixed(2.241) # Table 1 (100 nm): Kpb = 2.241 /h
    label("Peripheral-to-blood exchange rate constant Kpb (1/h)")

    # --- Tumor exchange: Section 4.5.2 sets Kbt and Ktb to 0.05% of Kbp and
    #     Kpb respectively -> 0.0005*17.613 = 0.0088 and 0.0005*2.241 = 0.0011.
    #     (Section 2.2 lists '0.0011 and 0.0088' in the opposite order to the
    #     names; the 4.5.2 defining relation is used. See vignette Errata.)
    k_blood_tumor <- fixed(0.0088) # Section 4.5.2: Kbt = 0.05% of Kbp
    label("Blood-to-tumor exchange rate constant Kbt (1/h)")
    k_tumor_blood <- fixed(0.0011) # Section 4.5.2: Ktb = 0.05% of Kpb
    label("Tumor-to-blood exchange rate constant Ktb (1/h)")

    # --- Macrophage internalization (Kin) / expulsion (Kout): Table 2
    #     (BNF-Plain, mean values). Blood uses the M0 polarization state;
    #     peripheral and tumor use M1 (Section 2.3).
    k_blood_uptake <- fixed(0.00092) # Table 2 BNF-Plain M0 Kin = 0.00092 /h
    label("Blood free-to-macrophage internalization rate constant Kbm (1/h)")
    k_blood_release <- fixed(0.11562) # Table 2 BNF-Plain M0 Kout = 0.11562 /h
    label("Blood macrophage-to-free expulsion rate constant Kmb (1/h)")
    k_peripheral_uptake <- fixed(0.00101) # Table 2 BNF-Plain M1 Kin = 0.00101 /h
    label("Peripheral free-to-macrophage internalization rate constant Kpm (1/h)")
    k_peripheral_release <- fixed(0.0) # Table 2 BNF-Plain M1 Kout = 0.00000 /h
    label("Peripheral macrophage-to-free expulsion rate constant Kmp (1/h)")
    k_tumor_uptake <- fixed(0.00101) # Table 2 BNF-Plain M1 Kin = 0.00101 /h (same as Kpm)
    label("Tumor free-to-macrophage internalization rate constant Ktm (1/h)")
    k_tumor_release <- fixed(0.0) # Table 2 BNF-Plain M1 Kout = 0.00000 /h (same as Kmp)
    label("Tumor macrophage-to-free expulsion rate constant Kmt (1/h)")

    # --- Dimensionless multiplication factors (Section 2.4): set to 40 for the
    #     active immune-cell-dominated case; 1 makes macrophages negligible and
    #     0 gives the purely passive model.
    kmult_blood <- fixed(40) # Section 2.4: kb = 40
    label("Blood macrophage-uptake multiplication factor kb (unitless)")
    kmult_peripheral <- fixed(40) # Section 2.4: kp = 40
    label("Peripheral macrophage-uptake multiplication factor kp (unitless)")
    kmult_tumor <- fixed(40) # Section 2.4: kt = 40
    label("Tumor macrophage-uptake multiplication factor kt (unitless)")
  })
  model({
    # ===================================================================
    # Six-compartment immune-cell-mediated tumor-retention model,
    # Eqs 7-12. blood_free/peripheral_free/tumor_free = xb/xp/xt (paper),
    # blood_mac/peripheral_mac/tumor_mac = mb/mp/mt. The macrophage balance
    # equations are scaled by kmult_blood/peripheral/tumor (kb/kp/kt).
    # ===================================================================
    kel <- exp(lkel)
    d/dt(blood_noninternalized) <- -(kel + k_blood_peripheral + k_blood_tumor +
      kmult_blood * k_blood_uptake) * blood_noninternalized +
      k_peripheral_blood * peripheral_noninternalized + k_tumor_blood * tumor_noninternalized +
      kmult_blood * k_blood_release * blood_mac
    d/dt(peripheral_noninternalized) <- k_blood_peripheral * blood_noninternalized -
      (k_peripheral_blood + kmult_peripheral * k_peripheral_uptake) * peripheral_noninternalized +
      kmult_peripheral * k_peripheral_release * peripheral_mac
    d/dt(tumor_noninternalized) <- k_blood_tumor * blood_noninternalized -
      (k_tumor_blood + kmult_tumor * k_tumor_uptake) * tumor_noninternalized +
      kmult_tumor * k_tumor_release * tumor_mac
    d/dt(blood_mac) <- kmult_blood * (k_blood_uptake * blood_noninternalized - k_blood_release * blood_mac)
    d/dt(peripheral_mac) <- kmult_peripheral *
      (k_peripheral_uptake * peripheral_noninternalized - k_peripheral_release * peripheral_mac)
    d/dt(tumor_mac) <- kmult_tumor * (k_tumor_uptake * tumor_noninternalized - k_tumor_release * tumor_mac)

    # Total nanoparticle amount in each major compartment (%ID), the sum of
    # the noninternalized and macrophage-internalized pools (Section 4.5,
    # "total amount ... corresponds to the sum xit + mit"). These are the
    # quantities plotted as retention in Figures 1b and 3.
    blood_total <- blood_noninternalized + blood_mac
    peripheral_total <- peripheral_noninternalized + peripheral_mac
    tumor_total <- tumor_noninternalized + tumor_mac
  })
}
