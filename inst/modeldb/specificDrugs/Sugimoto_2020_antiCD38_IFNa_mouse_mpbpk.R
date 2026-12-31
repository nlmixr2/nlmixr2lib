Sugimoto_2020_antiCD38_IFNa_mouse_mpbpk <- function() {
  description <- paste(
    "Preclinical (mouse, LP-1 human myeloma xenograft). mPBPK.",
    "Second-generation minimal physiologically based pharmacokinetic (mPBPK)",
    "model with an added linear tumor compartment for an investigational",
    "therapeutic fusion protein (TFP) comprising a human IgG4 anti-CD38",
    "monoclonal antibody fused to a modified human interferon alpha in",
    "female SCID mice bearing subcutaneous LP-1 human myeloma xenografts.",
    "Extends the Cao-Balthasar-Jusko (2013) mPBPK backbone (plasma, tight",
    "and leaky tissue interstitial fluid, and lymph) with first-order",
    "plasma-to-tumor and tumor-to-plasma exchange (kpt, ktp) and plasma",
    "clearance CLp; deterministic fit to mean plasma and tumor ligand-binding",
    "assay (LBA) concentration-time profiles after single 1 and 10 mg/kg IV",
    "bolus doses (no between-subject variability or residual-error parameters",
    "reported)."
  )
  reference <- paste(
    "Sugimoto H, Chen S, Qian MG. Pharmacokinetic Characterization and",
    "Tissue Distribution of Fusion Protein Therapeutics by Orthogonal",
    "Bioanalytical Assays and Minimal PBPK Modeling. Molecules.",
    "2020;25(3):535. doi:10.3390/molecules25030535. PMID 31991858.",
    "PMCID PMC7037219. Minimal PBPK backbone adapted from Cao Y,",
    "Balthasar JP, Jusko WJ. J Pharmacokinet Pharmacodyn.",
    "2013;40(5):597-607. doi:10.1007/s10928-013-9332-2.",
    sep = " "
  )
  vignette <- "Sugimoto_2020_antiCD38_IFNa_mouse_mpbpk"
  paper_specific_parameters <- c("llymphflow", "lvlymph")
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- "plasma"

  compartmentData <- list(
    plasma = list(
      analyte = "anti-CD38 IgG4-interferon alpha fusion protein",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    tight = list(
      analyte = "anti-CD38 IgG4-interferon alpha fusion protein",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    leaky = list(
      analyte = "anti-CD38 IgG4-interferon alpha fusion protein",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    lymph = list(
      analyte = "anti-CD38 IgG4-interferon alpha fusion protein",
      units = "ug",
      specimen = "lymph",
      verified = TRUE
    ),
    tumor = list(
      analyte = "anti-CD38 IgG4-interferon alpha fusion protein",
      units = "ug",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female SCID, LP-1 human myeloma xenograft)",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = paste(
      "Not reported in source text; absolute mouse volumes and flows in",
      "Table 3 (CLp = 0.0181 mL/h vs Table 2 LBA CL = 0.559-0.624 mL/h/kg",
      "and Vp = 1.74 mL vs 1 mg/kg Cmax = 17.3 ug/mL) imply ~30 g body weight"
    ),
    sex_female_pct = 100,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Female immunodeficient SCID mice subcutaneously inoculated in the",
      "flank with 5.0 x 10^6 LP-1 human myeloma cells (passage 8); dosed",
      "when tumor volume reached 300-800 mm^3 (Section 3.2)."
    ),
    dose_range = "1 and 10 mg/kg single IV bolus",
    regions = "Cambridge, MA, USA (Takeda Pharmaceuticals International Co.)",
    notes = paste(
      "Terminal destructive sampling at 5 min, 1, 6, 24, 72, 168, 240, and",
      "336 h post-dose (n = 3 mice per time point per dose level; 48 mice",
      "total across 2 doses x 8 time points; Section 3.2). Fitted to mean",
      "LBA plasma and tumor concentration-time profiles in Phoenix WinNonlin",
      "v7.0 (Sections 2.5 and 3.7, Table 3, Figure 4). Tumor concentrations",
      "are expressed in ug/mL (numerically equal to ug/g assuming 1 g/mL",
      "tissue density; Table 2 and Figure 4B)."
    )
  )

  ini({
    # Fitted structural and distribution parameters (Table 3, 'Fitted data')
    lcl <- log(0.0181); label("Plasma clearance CLp (mL/h)") # Table 3: CLp = 0.0181 mL/h (%CV 3.0%, Fitted data)
    lvc <- log(1.74); label("Plasma volume Vp (mL)") # Table 3: Vp = 1.74 mL (%CV 6.5%, Fitted data)
    lkin_tumor <- log(0.00269); label("Plasma-to-tumor transfer rate constant kpt (1/h)") # Table 3: kpt = 0.00269 1/h (%CV 0.85%, Fitted data)
    lkout_tumor <- log(0.0602); label("Tumor-to-plasma transfer rate constant ktp (1/h)") # Table 3: ktp = 0.0602 1/h (%CV 2.6%, Fitted data)
    reflection_vascular_leaky <- 0.475; label("Vascular reflection coefficient for leaky tissues S2 (unitless)") # Table 3: S2 = 0.475 (%CV 9.9%, Fitted data)

    # Literature and experimental physiological constants (Table 3)
    llymphflow <- fixed(log(0.12)); label("Total lymph flow rate L, from Cao 2013 (mL/h)") # Table 3: L = 0.12 mL/h (ref [12])
    lvisf <- fixed(log(4.35)); label("Total interstitial fluid volume ISF, from Cao 2013 (mL)") # Table 3: ISF = 4.35 mL (ref [12])
    lvlymph <- fixed(log(1.7)); label("Lymphatic volume Vlymph, from Cao 2013 (mL)") # Table 3: Vlymph = 1.7 mL (ref [12])
    lv_tumor <- fixed(log(0.5)); label("Tumor volume Vtumor, experimental mean (mL)") # Table 3: Vtumor = 0.5 mL (Experimental data)
    f_isf_available <- fixed(0.156); label("Tissue-to-plasma concentration ratio Kp, experimental (unitless)") # Table 3: Kp = 0.156 (Experimental data)
    reflection_vascular_tight <- fixed(0.950); label("Vascular reflection coefficient for tight tissues S1, from Cao 2013 (unitless)") # Table 3: S1 = 0.950 (ref [12])
    reflection_lymph <- fixed(0.2); label("Lymphatic capillary reflection coefficient SL, from Garg and Balthasar 2007 (unitless)") # Table 3: SL = 0.2 (ref [25])
  })

  model({
    # 1. Physiological and PK parameters
    cl <- exp(lcl)
    vc <- exp(lvc)
    kin_tumor <- exp(lkin_tumor)
    kout_tumor <- exp(lkout_tumor)
    lymphflow <- exp(llymphflow)
    visf <- exp(lvisf)
    vlymph <- exp(lvlymph)
    v_tumor <- exp(lv_tumor)

    # 2. Tissue volumes and lymph flows (Section 3.7, Equations FD8-FD9)
    vtight <- 0.65 * visf * f_isf_available
    vleaky <- 0.35 * visf * f_isf_available
    l1 <- 0.33 * lymphflow
    l2 <- 0.67 * lymphflow

    # 3. Compartment concentrations (Section 3.7, Equation FD7)
    cp <- plasma / vc
    ctight <- tight / vtight
    cleaky <- leaky / vleaky
    clymph <- lymph / vlymph
    ct <- tumor / v_tumor

    # 4. ODE system in amounts (ug; Section 3.7, Equations FD1/FD2-FD6)
    d/dt(plasma) <- -cl * cp -
      l1 * (1 - reflection_vascular_tight) * cp -
      l2 * (1 - reflection_vascular_leaky) * cp +
      clymph * lymphflow -
      kin_tumor * plasma +
      kout_tumor * tumor
    d/dt(tight) <- l1 * (1 - reflection_vascular_tight) * cp - ctight * l1 * (1 - reflection_lymph)
    d/dt(leaky) <- l2 * (1 - reflection_vascular_leaky) * cp - cleaky * l2 * (1 - reflection_lymph)
    d/dt(lymph) <- ctight * l1 * (1 - reflection_lymph) +
      cleaky * l2 * (1 - reflection_lymph) -
      clymph * lymphflow
    d/dt(tumor) <- kin_tumor * plasma - kout_tumor * tumor

    # 5. Observations (plasma in ug/mL; tumor in ug/mL == ug/g at 1 g/mL density)
    Cc <- cp
    Ctumor <- ct
  })
}
