Svoronos_2021_pHLIP_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Svoronos 2021 mechanistic pharmacokinetic",
    "model of the biodistribution of a pH-Low Insertion Peptide (pHLIP), an",
    "acid-triggered tumor-targeting peptide, after a single intravenous",
    "injection into a tumor-bearing mouse. Twelve ODEs over three physiologic",
    "compartments (blood, tumor, averaged normal tissue). Within each",
    "compartment pHLIP exists in up to four states: free in solution (state",
    "1), bound to serum protein, docked at the cell membrane (state 2) and",
    "inserted across the membrane as a transmembrane helix (state 3). The",
    "state 2 <-> state 3 transition rates are pH-dependent (Henderson-",
    "Hasselbalch with a Hill cooperativity coefficient), which is what makes",
    "pHLIP accumulate in the acidic tumor microenvironment. Protein-bound",
    "pHLIP is subject to the enhanced permeability and retention (EPR)",
    "effect; cell-bound pHLIP is eliminated by endolysosomal degradation.",
    "Deterministic: the source reports a single wild-type parameter set with",
    "no between-subject variability and no residual-error model. Every",
    "parameter was measured, taken from the literature, or derived; none was",
    "estimated by fitting the in vivo biodistribution data. The authors'",
    "MATLAB code (Zenodo doi:10.5281/zenodo.4119903) was consulted for the",
    "model structure and initial conditions.",
    sep = " "
  )
  reference <- paste(
    "Svoronos AA, Engelman DM (2021). Pharmacokinetic modeling reveals",
    "parameters that govern tumor targeting and delivery by a pH-Low",
    "Insertion Peptide (pHLIP). Proc Natl Acad Sci U S A 118(11):e2016605118.",
    "doi:10.1073/pnas.2016605118. PMCID: PMC7817199.",
    "Parameter values from SI Appendix Table S1; model equations from SI",
    "Appendix sections 3.1-3.6; initial conditions from SI Appendix section",
    "3.6 and the deposited MATLAB code (doi:10.5281/zenodo.4119903).",
    sep = " "
  )
  vignette <- "Svoronos_2021_pHLIP_qsp"

  # The model carries each pHLIP species as an AMOUNT (nmol). The source
  # writes every balance in the form V * dC/dt = sum(k * C * V), so each
  # transfer term k * C * V is k times an amount; modeling amounts directly
  # turns the system into simple first-order transfers and makes the 3 nmol
  # i.v. dose a plain bolus into free_plasma. Concentrations (nM) are derived
  # in model() as 1000 * amount(nmol) / volume(mL).
  #
  # Names are the lower-case snake_case forms of the SI section 3.5 state
  # variables (CFree^Plasma -> free_plasma, CState2^RBC -> state2_rbc, and so
  # on). None maps onto a canonical PK compartment role, so they are declared
  # paper-specific.
  paper_specific_compartments <- c(
    "plasma_unbound",
    "prot_plasma",
    "state2_rbc",
    "state3_rbc",
    "tumor_if_unbound",
    "prot_tumor_if",
    "state2_tumor_cell",
    "state3_tumor_cell",
    "normal_if_unbound",
    "prot_normal_if",
    "state2_normal_cell",
    "state3_normal_cell"
  )

  paper_specific_parameters <- c(
    "pHeTumor",
    "pHiTumor",
    "pHeNormal",
    "pHiNormal",
    "pHeBlood",
    "pHiBlood",
    "pKaIns",
    "pKaEx",
    "EPRPermeabilityFactor",
    "EPRRetentionFactor",
    "Hematocrit",
    "TumorIFFraction",
    "TumorBloodFraction",
    "VNormalIF",
    "VNormalCell",
    "fprot",
    "fcell",
    "k23max",
    "k32max",
    "k_phlip_blood_normal_unbound",
    "k_phlip_normal_blood_unbound",
    "k_phlip_blood_normal_bound",
    "k_phlip_normal_blood_bound"
  )

  dosing <- "plasma_unbound"
  units <- list(
    time = "h",
    dosing = "nmol (amount of pHLIP injected intravenously as a bolus into free_plasma)",
    concentration = "nM"
  )

  covariateData <- list()

  # SI section 3.5 state variables, carried here as amounts (nmol) rather than
  # the source's concentrations. "RBC" is the cell-bound blood fraction (pHLIP
  # docked/inserted at red-cell membranes); "cell" is the tissue parenchymal
  # cell fraction.
  compartmentData <- list(
    plasma_unbound = list(analyte = "free pHLIP", units = "nmol", specimen = "plasma", verified = TRUE),
    prot_plasma = list(analyte = "protein-bound pHLIP", units = "nmol", specimen = "plasma", verified = TRUE),
    state2_rbc = list(
      analyte = "state 2 (membrane-docked) pHLIP",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    state3_rbc = list(analyte = "state 3 (inserted) pHLIP", units = "nmol", specimen = "whole blood", verified = TRUE),
    tumor_if_unbound = list(analyte = "free pHLIP", units = "nmol", specimen = "tissue", verified = TRUE),
    prot_tumor_if = list(analyte = "protein-bound pHLIP", units = "nmol", specimen = "tissue", verified = TRUE),
    state2_tumor_cell = list(
      analyte = "state 2 (membrane-docked) pHLIP",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    state3_tumor_cell = list(
      analyte = "state 3 (inserted) pHLIP",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    normal_if_unbound = list(analyte = "free pHLIP", units = "nmol", specimen = "tissue", verified = TRUE),
    prot_normal_if = list(analyte = "protein-bound pHLIP", units = "nmol", specimen = "tissue", verified = TRUE),
    state2_normal_cell = list(
      analyte = "state 2 (membrane-docked) pHLIP",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    state3_normal_cell = list(
      analyte = "state 3 (inserted) pHLIP",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Tumor-bearing mouse. The default parameterization is for a mouse with a",
      "2 mL blood volume and a 1 mL solid tumor with bulk extracellular pH",
      "6.6; the in vivo validation data (SI ref 22) are from mice bearing",
      "LNCaP prostate tumors injected with Cu64-DOTA-labeled wild-type pHLIP.",
      sep = " "
    ),
    dose_range = "Single 3 nmol intravenous bolus (SI section 3.6).",
    notes = paste(
      "Not fit to individual-animal data: the model is a mechanistic",
      "construction whose parameters were measured in vitro (blood",
      "partitioning fractions), taken from the literature (pH values,",
      "insertion/exit pKa values, volumes, tissue fractions), or derived",
      "(blood<->tissue transport and elimination rate constants from",
      "biexponential fits to published radiotracer biodistribution of pHLIP",
      "and mouse serum albumin, SI refs 7 and 12). 'Normal tissue' is the",
      "mass-fraction-weighted average of all non-tumor tissues (including",
      "liver and kidneys) needed to close the whole-body mass balance, so its",
      "concentration exceeds that of the healthy tissue surrounding a tumor;",
      "muscle is approximately one-half of averaged normal tissue (SI",
      "Analysis of pHLIP Biodistribution).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All values are from SI Appendix Table S1 (Pharmacokinetic Model
    # Parameters) unless noted. Time is in HOURS. Nothing was estimated by
    # fitting the in vivo data, so every value is wrapped in fixed().
    # Derived quantities (volumes, partitioning rates, blood<->tumor rates
    # and the pH-dependent state 2 <-> state 3 rates) are computed in model()
    # from SI sections 3.1-3.3.
    # =====================================================================

    # --- pH values (Table S1, 'pH Values') ------------------------------
    pHeTumor <- fixed(6.6) ; label("Tumor extracellular pH (unitless)") # Table S1 pHeTumor = 6.6, refs 6,7
    pHiTumor <- fixed(7.4) ; label("Tumor intracellular pH (unitless)") # Table S1 pHiTumor = 7.4, refs 8-10
    pHeNormal <- fixed(7.35) ; label("Normal tissue extracellular pH (unitless)") # Table S1 pHeNormal = 7.35
    pHiNormal <- fixed(7.2) ; label("Normal tissue intracellular pH (unitless)") # Table S1 pHiNormal = 7.2
    pHeBlood <- fixed(7.4) ; label("Blood extracellular pH (unitless)") # Table S1 pHeBlood = 7.4
    pHiBlood <- fixed(7.2) ; label("Blood intracellular pH (unitless)") # Table S1 pHiBlood = 7.2

    # --- pHLIP insertion/exit parameters (Table S1) ---------------------
    pKaIns <- fixed(5.82) ; label("pKa of pHLIP transmembrane insertion (unitless)") # Table S1 pKaIns = 5.82, ref 11 (D14 residue)
    pKaEx <- fixed(6.34) ; label("pKa of pHLIP transmembrane exit (unitless)") # Table S1 pKaEx = 6.34, ref 11 (D33 residue)
    hill_insertion <- fixed(1.32) ; label("Hill cooperativity coefficient for pHLIP insertion (unitless)") # Table S1 nIns = 1.32, fit of state 2-3 model to ref 5
    hill_exit <- fixed(1.32) ; label("Hill cooperativity coefficient for pHLIP exit (unitless)") # Table S1 nEx = 1.32, fit of state 2-3 model to ref 5

    # --- EPR effect (Table S1) ------------------------------------------
    EPRPermeabilityFactor <- fixed(3.5) ; label("Tumor tissue permeability relative to normal tissue, EPR (unitless)") # Table S1 EPRPermeabilityFactor = 3.5, fit to ref 12
    EPRRetentionFactor <- fixed(1.2) ; label("Tumor tissue retention relative to normal tissue, EPR (unitless)") # Table S1 EPRRetentionFactor = 1.2, fit to ref 12

    # --- Volumes and tissue fractions (Table S1, 'Volumes') -------------
    v_blood <- fixed(2) ; label("Total blood volume (mL)") # Table S1 VBlood = 2 mL
    Hematocrit <- fixed(45) ; label("Hematocrit (%)") # Table S1 Hematocrit = 45%
    v_tumor <- fixed(1) ; label("Total tumor volume (mL)") # Table S1 VTumor = 1 mL
    TumorIFFraction <- fixed(0.3) ; label("Fraction of tumor that is interstitial fluid (fraction)") # Table S1 TumorIFFraction = 0.3, refs 13,14
    TumorBloodFraction <- fixed(0.05) ; label("Fraction of tumor that is blood (fraction)") # Table S1 TumorBloodFraction = 0.05, ref 13
    VNormalIF <- fixed(4) ; label("Normal tissue interstitial fluid volume (mL)") # Table S1 VNormalIF = 4 mL
    VNormalCell <- fixed(15.6) ; label("Normal tissue total cell volume (mL)") # Table S1 VNormalCell = 15.6 mL

    # --- Blood/interstitial-fluid partitioning fractions (Table S1) -----
    fu_blood <- fixed(0.5766) ; label("Free (unbound) pHLIP fraction in blood (fraction)") # Table S1 ffree = 0.5766, measured (Table S2)
    fprot <- fixed(0.3144) ; label("Protein-bound pHLIP fraction in blood (fraction)") # Table S1 fprot = 0.3144, measured (Table S2)
    fcell <- fixed(0.1089) ; label("Cell-bound pHLIP fraction in blood (fraction)") # Table S1 fcell = 0.1089, measured (Table S2)

    # --- Rate constants (Table S1, 'Rate Constants'), all 1/hr ----------
    k23max <- fixed(136.6) ; label("Max rate of pHLIP transmembrane insertion, state 2 to 3 (1/h)") # Table S1 k23 = 136.6, 37C data ref 1
    k32max <- fixed(136.6) ; label("Max rate of pHLIP transmembrane exit, state 3 to 2 (1/h)") # Table S1 k32 = 136.6, set equal to k23
    kel_phlip_unbound <- fixed(0.2086) ; label("Free pHLIP elimination rate from blood (1/h)") # Table S1 kEBF = 0.2086, derived from kEBP and ref 7
    kel_phlip_protein_bound <- fixed(0.0945) ; label("Protein-bound pHLIP elimination rate from blood (1/h)") # Table S1 kEBP = 0.0945, derived from ref 12
    kel_phlip_bound <- fixed(0.006) ; label("Elimination rate of cell-bound pHLIP, endolysosomal (1/h)") # Table S1 kE = 0.006, ref 15
    k_phlip_blood_normal_unbound <- fixed(1.777) ; label("Free pHLIP permeation, blood into normal tissue (1/h)") # Table S1 kFBN = 1.777, derived from kPBN and ref 7
    k_phlip_normal_blood_unbound <- fixed(0.2221) ; label("Free pHLIP permeation, normal tissue into blood (1/h)") # Table S1 kFNB = 0.2221, derived from kPNB and ref 7
    k_phlip_blood_normal_bound <- fixed(0.5575) ; label("Protein-bound pHLIP permeation, blood into normal tissue (1/h)") # Table S1 kPBN = 0.5575, derived from ref 12
    k_phlip_normal_blood_bound <- fixed(0.8331) ; label("Protein-bound pHLIP permeation, normal tissue into blood (1/h)") # Table S1 kPNB = 0.8331, derived from ref 12
  })

  model({
    # ===================================================================
    # 1. Derived volumes (SI section 3.1).
    # ===================================================================
    VRBC <- v_blood * Hematocrit / 100 # red blood cell volume (mL)
    VPlasma <- v_blood - VRBC # plasma volume (mL)
    VTumorIF <- v_tumor * TumorIFFraction # tumor interstitial fluid volume (mL)
    VTumorCell <- v_tumor * (1 - TumorIFFraction - TumorBloodFraction) # tumor total cell volume (mL)

    # ===================================================================
    # 2. Partitioning rate constants (SI section 3.1). The forward rates are
    #    scaled so the steady-state free:protein:cell ratio reproduces the
    #    measured fractions; the reverse rates are fixed at 1000/hr. Only the
    #    ratios matter above ~10/hr (SI section 4.1, Fig S3).
    # ===================================================================
    kFP <- fprot / fu_blood * 1000 # free -> protein-bound (1/h)
    kPF <- 1000 # protein-bound -> free (1/h)
    kF2 <- fcell / fu_blood * 1000 # free -> state 2 (cell-docked) (1/h)
    k2F <- 1000 # state 2 -> free (1/h)

    # ===================================================================
    # 3. Blood <-> tumor transfer rates (SI section 3.2). Blood flow is taken
    #    proportional to compartment volume, so the blood<->tumor rate is the
    #    blood<->normal rate times VTumor / VNormal; the 0.98 removes the 2%
    #    tumor blood fraction not in IF+cell. The EPR effect enters the
    #    protein-bound transfer only.
    # ===================================================================
    kFBT <- k_phlip_blood_normal_unbound * 0.98 * v_tumor / (VNormalIF + VNormalCell) # free, blood -> tumor (1/h)
    kFTB <- k_phlip_normal_blood_unbound # free, tumor -> blood (1/h)
    kPBT <- EPRPermeabilityFactor * k_phlip_blood_normal_bound * 0.98 * v_tumor / (VNormalIF + VNormalCell) # protein, blood -> tumor (1/h)
    kPTB <- k_phlip_normal_blood_bound / EPRRetentionFactor # protein, tumor -> blood (1/h)

    # ===================================================================
    # 4. pH-dependent state 2 <-> state 3 transition rates (SI section 3.3).
    #    k23 depends on extracellular pH (pHe) via pKaIns/nIns; k32 depends on
    #    intracellular pH (pHi) via pKaEx/nEx. Henderson-Hasselbalch with Hill
    #    cooperativity: the protonated fraction is
    #    10^(n*(pKa-pH)) / (1 + 10^(n*(pKa-pH))).
    # ===================================================================
    k23Tumor <- k23max * 10^(hill_insertion * (pKaIns - pHeTumor)) / (1 + 10^(hill_insertion * (pKaIns - pHeTumor)))
    k32Tumor <- k32max * 10^(hill_exit * (pKaEx - pHiTumor)) / (1 + 10^(hill_exit * (pKaEx - pHiTumor)))
    k23Normal <- k23max * 10^(hill_insertion * (pKaIns - pHeNormal)) / (1 + 10^(hill_insertion * (pKaIns - pHeNormal)))
    k32Normal <- k32max * 10^(hill_exit * (pKaEx - pHiNormal)) / (1 + 10^(hill_exit * (pKaEx - pHiNormal)))
    k23Blood <- k23max * 10^(hill_insertion * (pKaIns - pHeBlood)) / (1 + 10^(hill_insertion * (pKaIns - pHeBlood)))
    k32Blood <- k32max * 10^(hill_exit * (pKaEx - pHiBlood)) / (1 + 10^(hill_exit * (pKaEx - pHiBlood)))

    # ===================================================================
    # 5. Dynamic model equations (SI section 3.4). Each state is an amount
    #    (nmol); the source's V * dC/dt = sum(k * C * V) becomes
    #    dA/dt = sum(k * A). Blood holds free + protein-bound (plasma) and
    #    state 2 + state 3 (RBC-docked/inserted); tumor and normal tissue each
    #    hold free + protein-bound (interstitial fluid) and state 2 + state 3
    #    (cell). Cell-bound pHLIP in blood (RBC) is not eliminated (long RBC
    #    lifespan, SI section 4.2); cell-bound pHLIP in tissue is eliminated
    #    at kE.
    # ===================================================================
    d/dt(plasma_unbound) <- kPF * prot_plasma - kFP * plasma_unbound +
      k2F * state2_rbc - kF2 * plasma_unbound +
      kFTB * tumor_if_unbound - kFBT * plasma_unbound +
      k_phlip_normal_blood_unbound * normal_if_unbound - k_phlip_blood_normal_unbound * plasma_unbound -
      kel_phlip_unbound * plasma_unbound
    d/dt(prot_plasma) <- kFP * plasma_unbound - kPF * prot_plasma -
      kPBT * prot_plasma + kPTB * prot_tumor_if -
      k_phlip_blood_normal_bound * prot_plasma + k_phlip_normal_blood_bound * prot_normal_if -
      kel_phlip_protein_bound * prot_plasma
    d/dt(state2_rbc) <- kF2 * plasma_unbound - k2F * state2_rbc -
      k23Blood * state2_rbc + k32Blood * state3_rbc
    d/dt(state3_rbc) <- k23Blood * state2_rbc - k32Blood * state3_rbc

    d/dt(tumor_if_unbound) <- kPF * prot_tumor_if - kFP * tumor_if_unbound +
      k2F * state2_tumor_cell - kF2 * tumor_if_unbound -
      kFTB * tumor_if_unbound + kFBT * plasma_unbound
    d/dt(prot_tumor_if) <- kFP * tumor_if_unbound - kPF * prot_tumor_if +
      kPBT * prot_plasma - kPTB * prot_tumor_if
    d/dt(state2_tumor_cell) <- kF2 * tumor_if_unbound - k2F * state2_tumor_cell -
      k23Tumor * state2_tumor_cell + k32Tumor * state3_tumor_cell -
      kel_phlip_bound * state2_tumor_cell
    d/dt(state3_tumor_cell) <- k23Tumor * state2_tumor_cell -
      k32Tumor * state3_tumor_cell - kel_phlip_bound * state3_tumor_cell

    d/dt(normal_if_unbound) <- kPF * prot_normal_if - kFP * normal_if_unbound +
      k2F * state2_normal_cell - kF2 * normal_if_unbound -
      k_phlip_normal_blood_unbound * normal_if_unbound + k_phlip_blood_normal_unbound * plasma_unbound
    d/dt(prot_normal_if) <- kFP * normal_if_unbound - kPF * prot_normal_if +
      k_phlip_blood_normal_bound * prot_plasma - k_phlip_normal_blood_bound * prot_normal_if
    d/dt(state2_normal_cell) <- kF2 * normal_if_unbound - k2F * state2_normal_cell -
      k23Normal * state2_normal_cell + k32Normal * state3_normal_cell -
      kel_phlip_bound * state2_normal_cell
    d/dt(state3_normal_cell) <- k23Normal * state2_normal_cell -
      k32Normal * state3_normal_cell - kel_phlip_bound * state3_normal_cell

    # ===================================================================
    # 6. Derived concentrations (nM). amount(nmol)/volume(mL) is in nmol/mL;
    #    * 1000 converts to nM. Blood concentration is relative to total blood
    #    volume; total tissue concentrations are relative to cells + IF (SI
    #    Fig 4A); cell-bound and state 3 concentrations are relative to cell
    #    volume only, which excludes IF (SI Fig 4B). Muscle is approximately
    #    one-half of averaged normal tissue (SI Analysis of pHLIP
    #    Biodistribution), the common imaging reference tissue.
    # ===================================================================
    Cblood <- 1000 * (plasma_unbound + prot_plasma + state2_rbc + state3_rbc) / v_blood
    Ctumor <- 1000 * (tumor_if_unbound + prot_tumor_if + state2_tumor_cell + state3_tumor_cell) /
      (VTumorIF + VTumorCell)
    Cnormal <- 1000 * (normal_if_unbound + prot_normal_if + state2_normal_cell + state3_normal_cell) /
      (VNormalIF + VNormalCell)
    Cmuscle <- 0.5 * Cnormal
    Ctumor_cell_bound <- 1000 * (state2_tumor_cell + state3_tumor_cell) / VTumorCell
    Ctumor_state3 <- 1000 * state3_tumor_cell / VTumorCell
    Cnormal_cell_bound <- 1000 * (state2_normal_cell + state3_normal_cell) / VNormalCell
    Cnormal_state3 <- 1000 * state3_normal_cell / VNormalCell

    # No residual-error or between-subject-variability model: Svoronos 2021 is
    # a deterministic mechanistic construction with a single wild-type
    # parameter set and reports neither IIV nor residual-error magnitudes.
  })
}
