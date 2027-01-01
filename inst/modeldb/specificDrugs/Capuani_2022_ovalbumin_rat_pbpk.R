Capuani_2022_ovalbumin_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (semi-mechanistic, 10 compartments with",
    "vascular/extravascular sub-compartments) of ovalbumin biodistribution",
    "following sustained local release from a subcutaneous 3D-printed",
    "implant (NICHE), developed by Capuani et al. 2022. Four NICHE",
    "compartments (drug reservoir, cell reservoir, fibrotic capsule,",
    "subcutaneous skin), three connective compartments (blood, lymph,",
    "lymph node) and three major organs (liver, spleen, kidney). The drug",
    "reservoir releases the molecule into the cell reservoir extravascular",
    "space across a nanoporous membrane (first-order k_mem); diffusion",
    "carries it outward through fibrotic capsule and skin; each vascularized",
    "compartment has a vascular sub-compartment exchanging with blood by",
    "permeability-surface-area extravasation and lymph convection; organs",
    "clear by size-gated (reflection-coefficient) lymph uptake and a",
    "first-order vascular degradation sink (k_deg). Deterministic",
    "typical-value model: the publication reports no IIV and no residual",
    "error (parameters fit to mean biodistribution data by genetic-algorithm",
    "+ least-squares). Model demonstrates orders-of-magnitude localization",
    "within the NICHE versus systemic circulation. The membrane release rate",
    "k_mem is set from the reported fractional reservoir release (the",
    "membrane exchange area A_mem needed by the paper's Eq. 8 is not",
    "reported); see vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Capuani S, Hernandez N, Paez-Mayorga J, Dogra P, Wang Z, Cristini V,",
    "Chua CYX, Nichols JE, Grattoni A. Localization of drug biodistribution",
    "in a 3D-bioengineered subcutaneous neovascularized microenvironment.",
    "Mater Today Bio. 2022 Aug 11;16:100390. doi:10.1016/j.mtbio.2022.100390.",
    "PMID:36033374; PMCID:PMC9403502.",
    "NICHE compartment parameters Table 1; blood/lymph/lymph-node Table 2;",
    "major-organ parameters Table 3; molecular parameters Table 4;",
    "estimated permeability and degradation Table 5; ODE system",
    "supplement Section 2 (Eqs. S9-S24).",
    sep = " "
  )
  vignette <- "Capuani_2022_niche_biodistribution"

  paper_specific_compartments <- c(
    "drugReservoir",
    "cellReservoir_e",
    "cellReservoir_v",
    "fibroticCapsule_e",
    "fibroticCapsule_v",
    "skin_e",
    "skin_v",
    "blood",
    "lymph",
    "lymphNode",
    "liver_e",
    "liver_v",
    "kidney_e",
    "kidney_v",
    "spleen_e",
    "spleen_v"
  )

  dosing <- "drugReservoir"

  paper_specific_parameters <- c(
    "thickness_cell_reservoir",
    "thickness_fibrotic_capsule",
    "thickness_skin",
    "sa_per_volume_cell_reservoir",
    "sa_per_volume_fibrotic_capsule",
    "sa_per_volume_skin",
    "diffusivity_cell_reservoir",
    "diffusivity_surrounding_tissue",
    "permeability_cell_reservoir",
    "permeability_fibrotic_capsule",
    "permeability_skin"
  )

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL",
    amount = "ug",
    weight = "kg"
  )

  compartmentData <- list(
    drugReservoir = list(
      analyte = "Ovalbumin, NICHE drug reservoir",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    cellReservoir_e = list(
      analyte = "Ovalbumin, NICHE cell reservoir extravascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    cellReservoir_v = list(
      analyte = "Ovalbumin, NICHE cell reservoir vascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    fibroticCapsule_e = list(
      analyte = "Ovalbumin, fibrotic capsule extravascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    fibroticCapsule_v = list(
      analyte = "Ovalbumin, fibrotic capsule vascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    skin_e = list(
      analyte = "Ovalbumin, subcutaneous skin extravascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    skin_v = list(
      analyte = "Ovalbumin, subcutaneous skin vascular",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    blood = list(analyte = "Ovalbumin", units = "ug", specimen = "whole blood", verified = TRUE),
    lymph = list(analyte = "Ovalbumin", units = "ug", specimen = "lymph", verified = TRUE),
    lymphNode = list(analyte = "Ovalbumin, axillary lymph node", units = "ug", specimen = "tissue", verified = TRUE),
    liver_e = list(analyte = "Ovalbumin, liver extravascular", units = "ug", specimen = "tissue", verified = TRUE),
    liver_v = list(analyte = "Ovalbumin, liver vascular", units = "ug", specimen = "tissue", verified = TRUE),
    kidney_e = list(analyte = "Ovalbumin, kidney extravascular", units = "ug", specimen = "tissue", verified = TRUE),
    kidney_v = list(analyte = "Ovalbumin, kidney vascular", units = "ug", specimen = "tissue", verified = TRUE),
    spleen_e = list(analyte = "Ovalbumin, spleen extravascular", units = "ug", specimen = "tissue", verified = TRUE),
    spleen_v = list(analyte = "Ovalbumin, spleen vascular", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (male F344)",
    n_subjects = 28L,
    n_studies = 1L,
    disease_state = "healthy (MSC-vascularized subcutaneous NICHE implant)",
    dose_range = paste(
      "NICHE drug reservoir (0.3 mL) loaded with a COMBO solution at",
      "10 mg/mL ovalbumin, i.e. 3000 ug (3 mg) loaded per device;",
      "biodistribution sampled at days 1, 3, 6, 10, 15, 22, 30",
      "(n = 4 rats per time point).",
      sep = " "
    ),
    notes = paste(
      "Deterministic PBPK, not a population fit (no IIV, no residual error).",
      "Ovalbumin (chicken egg albumin, hydrodynamic radius 3.05 nm) was",
      "co-delivered with CTLA4Ig and IgG as fluorescently labelled model",
      "immunomodulatory macromolecules; each molecule is modelled",
      "independently with the same structure and molecule-specific",
      "parameters. Physiological volumes, flows and surface areas are",
      "literature/derived values (Tables 1-3; Shah & Betts 2012 scaling,",
      "Dogra et al. 2020 surface-area model). Lymph flow per compartment",
      "assumed = blood flow / 500. Reflection coefficients (Table 4) were",
      "derived from molecule and pore radii via the paper's hydrodynamic",
      "functions (Eqs. 11, S6-S8) and are used here as tabulated.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Deterministic PBPK: every value is a literature / derived / fitted
    # constant with no reported uncertainty or IIV, so all are fixed().
    # Concentrations in ug/mL, volumes in mL, flows in mL/h, time in h.
    # =====================================================================

    # ---- NICHE compartment geometry (Table 1) ---------------------------
    v_drug_reservoir <- fixed(0.3)
    label("Drug reservoir volume (mL)") # Table 1, V drug reservoir = 0.3 mL
    thickness_cell_reservoir <- fixed(0.38)
    label("Cell reservoir thickness (cm)") # Table 1, thickness cell reservoir = 0.38 cm
    thickness_fibrotic_capsule <- fixed(0.0317)
    label("Fibrotic capsule thickness (cm)") # Table 1, thickness fibrotic capsule = 0.0317 cm
    thickness_skin <- fixed(0.1872)
    label("Subcutaneous tissue thickness (cm)") # Table 1, thickness subcutaneous = 0.1872 cm
    v_cell_reservoir <- fixed(0.386)
    label("Cell reservoir total volume (mL)") # Table 1, V cell reservoir = 0.386 mL
    v_cell_reservoir_extravascular <- fixed(0.128)
    label("Cell reservoir extravascular volume (mL)") # Table 1, Vi,e cell reservoir = 0.128 mL
    v_cell_reservoir_vascular <- fixed(0.035)
    label("Cell reservoir vascular volume (mL)") # Table 1, Vi,v cell reservoir = 0.035 mL
    q_cell_reservoir <- fixed(7.75)
    label("Cell reservoir blood flow (mL/h)") # Table 1, Qi cell reservoir = 7.75 mL/h
    sa_per_volume_cell_reservoir <- fixed(362.61)
    label("Cell reservoir vascular surface area (cm^2/cm^3)") # Table 1, Si cell reservoir = 362.61
    v_fibrotic_capsule <- fixed(0.364)
    label("Fibrotic capsule total volume (mL)") # Table 1, V fibrotic capsule = 0.364 mL
    v_fibrotic_capsule_extravascular <- fixed(0.12)
    label("Fibrotic capsule extravascular volume (mL)") # Table 1, Vi,e fibrotic capsule = 0.12 mL
    v_fibrotic_capsule_vascular <- fixed(0.013)
    label("Fibrotic capsule vascular volume (mL)") # Table 1, Vi,v fibrotic capsule = 0.013 mL
    q_fibrotic_capsule <- fixed(2.84)
    label("Fibrotic capsule blood flow (mL/h)") # Table 1, Qi fibrotic capsule = 2.84 mL/h
    sa_per_volume_fibrotic_capsule <- fixed(141.29)
    label("Fibrotic capsule vascular surface area (cm^2/cm^3)") # Table 1, Si fibrotic capsule = 141.29
    v_skin <- fixed(2.767)
    label("Subcutaneous tissue total volume (mL)") # Table 1, V subcutaneous = 2.767 mL
    v_skin_extravascular <- fixed(0.915)
    label("Subcutaneous tissue extravascular volume (mL)") # Table 1, Vi,e subcutaneous = 0.915 mL
    v_skin_vascular <- fixed(0.05)
    label("Subcutaneous tissue vascular volume (mL)") # Table 1, Vi,v subcutaneous = 0.05 mL
    q_skin <- fixed(1.09)
    label("Subcutaneous tissue blood flow (mL/h)") # Table 1, Qi subcutaneous = 1.09 mL/h
    sa_per_volume_skin <- fixed(72.43)
    label("Subcutaneous tissue vascular surface area (cm^2/cm^3)") # Table 1, Si subcutaneous = 72.43

    # ---- Blood, lymph, lymph node (Table 2) -----------------------------
    v_blood <- fixed(8.1)
    label("Blood volume (mL)") # Table 2, V blood = 8.1 mL
    v_lymph <- fixed(7)
    label("Lymph volume (mL)") # Table 2, V lymph = 7 mL
    q_lymph_total <- fixed(2.32)
    label("Lymph flow from lymph compartment (mL/h)") # Table 2, Li lymph = 2.32 mL/h
    v_lymph_node <- fixed(1)
    label("Lymph node volume (mL)") # Table 2, V lymph node = 1 mL
    q_lymph_lymph_node <- fixed(0.4)
    label("Lymph-node lymph flow (mL/h)") # Table 2, Li lymph node = 0.4 mL/h

    # ---- Major organs (Table 3) -----------------------------------------
    v_liver_extravascular <- fixed(2.3)
    label("Liver extravascular volume (mL)") # Table 3, Vi,e liver = 2.3 mL
    v_liver_vascular <- fixed(1.2)
    label("Liver vascular volume (mL)") # Table 3, Vi,v liver = 1.2 mL
    v_liver <- fixed(14)
    label("Liver total volume (mL)") # Table 3, Vi liver = 14 mL
    q_liver <- fixed(1044)
    label("Liver blood flow (mL/h)") # Table 3, Qi liver = 1044 mL/h
    v_kidney_extravascular <- fixed(0.32)
    label("Kidney extravascular volume (mL)") # Table 3, Vi,e kidney = 0.32 mL
    v_kidney_vascular <- fixed(0.12)
    label("Kidney vascular volume (mL)") # Table 3, Vi,v kidney = 0.12 mL
    v_kidney <- fixed(2.15)
    label("Kidney total volume (mL)") # Table 3, Vi kidney = 2.15 mL
    q_kidney <- fixed(325.89)
    label("Kidney blood flow (mL/h)") # Table 3, Qi kidney = 325.89 mL/h
    v_spleen_extravascular <- fixed(0.5)
    label("Spleen extravascular volume (mL)") # Table 3, Vi,e spleen = 0.5 mL
    v_spleen_vascular <- fixed(0.3)
    label("Spleen vascular volume (mL)") # Table 3, Vi,v spleen = 0.3 mL
    v_spleen <- fixed(2.5)
    label("Spleen total volume (mL)") # Table 3, Vi spleen = 2.5 mL
    q_spleen <- fixed(159.82)
    label("Spleen blood flow (mL/h)") # Table 3, Qi spleen = 159.82 mL/h

    # ---- Molecular parameters: ovalbumin (Table 4) ----------------------
    diffusivity_cell_reservoir <- fixed(11.28e-8)
    label("Diffusion coefficient in cell reservoir (cm^2/s)") # Table 4, Dj ovalbumin = 11.28e-8 cm2/s
    diffusivity_surrounding_tissue <- fixed(12.67e-8)
    label("Diffusion coefficient in surrounding tissue (cm^2/s)") # Table 4, Dfs,j ovalbumin = 12.67e-8 cm2/s
    reflection_vascular_liver <- fixed(0.0029)
    label("Liver reflection coefficient (unitless)") # Table 4, sigma_l ovalbumin = 0.0029
    reflection_vascular_spleen <- fixed(9.57e-6)
    label("Spleen reflection coefficient (unitless)") # Table 4, sigma_s ovalbumin = 9.57e-6
    reflection_vascular_kidney <- fixed(0.51)
    label("Kidney reflection coefficient (unitless)") # Table 4, sigma_k ovalbumin = 0.51

    # ---- Fitted permeability and degradation: ovalbumin (Table 5) -------
    permeability_cell_reservoir <- fixed(8e-5)
    label("Cell reservoir capillary permeability (cm/h)") # Table 5, Pcr,j ovalbumin = 8e-5 cm/h (fitted)
    permeability_fibrotic_capsule <- fixed(1e-7)
    label("Fibrotic capsule capillary permeability (cm/h)") # Table 5, Pfc,j ovalbumin = 1e-7 cm/h (fitted)
    permeability_skin <- fixed(3e-3)
    label("Subcutaneous tissue capillary permeability (cm/h)") # Table 5, Psk,j ovalbumin = 3e-3 cm/h (fitted)
    kdeg <- fixed(35)
    label("Vascular degradation coefficient (mL/h)") # Table 5, kdeg,j ovalbumin = 35 mL/h (fitted)

    # ---- Membrane release rate ------------------------------------------
    # Paper Eq. 8 sets k_mem = P_mem * A_mem / V_dr, but the membrane
    # exchange area A_mem is not reported. The measured ovalbumin reservoir
    # release was 1.98% of content per day (Results 4.2), which is the
    # physical meaning of the first-order k_mem; used here, converted to 1/h.
    krel_drug_reservoir <- fixed(0.0198 / 24)
    label("Membrane release rate constant (1/h)") # Results 4.2: ovalbumin reservoir release 1.98%/day (A_mem not reported); see Errata

  })

  model({
    # -------------------------------------------------------------------
    # Characteristic diffusion lengths (cm), supplement Eqs. S1-S2.
    # -------------------------------------------------------------------
    xfc <- (thickness_cell_reservoir + thickness_fibrotic_capsule) / 2
    xsk <- (thickness_fibrotic_capsule + thickness_skin) / 2

    # Tissue diffusion rates (1/h), Eqs. 9-10. D and Dfs are in cm2/s, so
    # multiply by 3600 to convert the resulting 1/s rate to 1/h.
    kfc <- diffusivity_cell_reservoir / (xfc * xfc) * 3600
    ksk <- diffusivity_surrounding_tissue / (xsk * xsk) * 3600

    # Per-compartment lymph flow = blood flow / 500 (Methods; Shah & Betts).
    Lcr <- q_cell_reservoir / 500
    Lfc <- q_fibrotic_capsule / 500
    Lsk <- q_skin / 500
    Ll <- q_liver / 500
    Lk <- q_kidney / 500
    Ls <- q_spleen / 500

    # -------------------------------------------------------------------
    # Compartment concentrations (ug/mL) from state amounts (ug).
    # -------------------------------------------------------------------
    Cdr <- drugReservoir / v_drug_reservoir
    Ccre <- cellReservoir_e / v_cell_reservoir_extravascular
    Ccrv <- cellReservoir_v / v_cell_reservoir_vascular
    Cfce <- fibroticCapsule_e / v_fibrotic_capsule_extravascular
    Cfcv <- fibroticCapsule_v / v_fibrotic_capsule_vascular
    Cske <- skin_e / v_skin_extravascular
    Cskv <- skin_v / v_skin_vascular
    Cb <- blood / v_blood
    Cly <- lymph / v_lymph
    Cln <- lymphNode / v_lymph_node
    Cle <- liver_e / v_liver_extravascular
    Clv <- liver_v / v_liver_vascular
    Cke <- kidney_e / v_kidney_extravascular
    Ckv <- kidney_v / v_kidney_vascular
    Cse <- spleen_e / v_spleen_extravascular
    Csv <- spleen_v / v_spleen_vascular

    # -------------------------------------------------------------------
    # Mass-balance ODE system (ug), supplement Eqs. S9-S24. Each state is
    # an amount; the paper writes V_i dC_i/dt = (flux), which is dA_i/dt.
    # -------------------------------------------------------------------
    # Drug reservoir (Eq. S9)
    d/dt(drugReservoir) <- -krel_drug_reservoir * Cdr * v_drug_reservoir
    # Cell reservoir extravascular / vascular (Eqs. S10-S11)
    d/dt(cellReservoir_e) <- krel_drug_reservoir * Cdr * v_drug_reservoir - permeability_cell_reservoir * sa_per_volume_cell_reservoir * Ccre * v_cell_reservoir_extravascular -
      Lcr * Ccre - kfc * Ccre * v_cell_reservoir_extravascular
    d/dt(cellReservoir_v) <- permeability_cell_reservoir * sa_per_volume_cell_reservoir * Ccre * v_cell_reservoir_extravascular - q_cell_reservoir * Ccrv +
      q_cell_reservoir * Cb - kdeg * Ccrv
    # Fibrotic capsule extravascular / vascular (Eqs. S12-S13)
    d/dt(fibroticCapsule_e) <- kfc * Ccre * v_cell_reservoir_extravascular - permeability_fibrotic_capsule * sa_per_volume_fibrotic_capsule * Cfce * v_fibrotic_capsule_extravascular -
      Lfc * Cfce - ksk * Cfce * v_fibrotic_capsule_extravascular
    d/dt(fibroticCapsule_v) <- permeability_fibrotic_capsule * sa_per_volume_fibrotic_capsule * Cfce * v_fibrotic_capsule_extravascular - q_fibrotic_capsule * Cfcv +
      q_fibrotic_capsule * Cb - kdeg * Cfcv
    # Subcutaneous skin extravascular / vascular (Eqs. S14-S15)
    d/dt(skin_e) <- ksk * Cfce * v_fibrotic_capsule_extravascular - permeability_skin * sa_per_volume_skin * Cske * v_skin_extravascular - Lsk * Cske
    d/dt(skin_v) <- permeability_skin * sa_per_volume_skin * Cske * v_skin_extravascular - q_skin * Cskv + q_skin * Cb -
      kdeg * Cskv
    # Blood (Eq. S16)
    d/dt(blood) <- q_lymph_total * Cly + q_cell_reservoir * Ccrv + q_fibrotic_capsule * Cfcv + q_skin * Cskv -
      q_liver * Cb - q_kidney * Cb - q_spleen * Cb - q_cell_reservoir * Cb - q_fibrotic_capsule * Cb - q_skin * Cb +
      (q_liver - Ll) * Clv + (q_kidney - Lk) * Ckv + (q_spleen - Ls) * Csv - kdeg * Cb
    # Lymph (Eq. S17)
    d/dt(lymph) <- Lcr * Ccre + Lfc * Cfce + Lsk * Cske + Ll * Cle +
      Lk * Cke + Ls * Cse - q_lymph_total * Cly - q_lymph_lymph_node * Cly + q_lymph_lymph_node * Cln
    # Lymph node (Eq. S18)
    d/dt(lymphNode) <- q_lymph_lymph_node * Cly - q_lymph_lymph_node * Cln
    # Liver extravascular / vascular (Eqs. S19-S20)
    d/dt(liver_e) <- Ll * (1 - reflection_vascular_liver) * Clv - Ll * Cle
    d/dt(liver_v) <- q_liver * Cb - (q_liver - Ll) * Clv - Ll * (1 - reflection_vascular_liver) * Clv -
      kdeg * Clv
    # Kidney extravascular / vascular (Eqs. S21-S22)
    d/dt(kidney_e) <- Lk * (1 - reflection_vascular_kidney) * Ckv - Lk * Cke
    d/dt(kidney_v) <- q_kidney * Cb - (q_kidney - Lk) * Ckv - Lk * (1 - reflection_vascular_kidney) * Ckv -
      kdeg * Ckv
    # Spleen extravascular / vascular (Eqs. S23-S24)
    d/dt(spleen_e) <- Ls * (1 - reflection_vascular_spleen) * Csv - Ls * Cse
    d/dt(spleen_v) <- q_spleen * Cb - (q_spleen - Ls) * Csv - Ls * (1 - reflection_vascular_spleen) * Csv -
      kdeg * Csv


    # -------------------------------------------------------------------
    # Observables (ug/mL). Cc is systemic (blood) concentration; tissue
    # outputs are whole-homogenate concentrations (vascular + extravascular
    # amount divided by total compartment volume), matching the ELISA of
    # homogenized tissue.
    # -------------------------------------------------------------------
    Cc <- Cb
    Cdrug_reservoir <- Cdr
    Ccell_reservoir <- (cellReservoir_e + cellReservoir_v) / v_cell_reservoir
    Cfibrotic_capsule <- (fibroticCapsule_e + fibroticCapsule_v) / v_fibrotic_capsule
    Cskin <- (skin_e + skin_v) / v_skin
    Clymph_node <- Cln
    Cliver <- (liver_e + liver_v) / v_liver
    Ckidney <- (kidney_e + kidney_v) / v_kidney
    Cspleen <- (spleen_e + spleen_v) / v_spleen
  })
}
