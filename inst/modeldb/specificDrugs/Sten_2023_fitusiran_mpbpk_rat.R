Sten_2023_fitusiran_mpbpk_rat <- function() {
  description <- paste(
    "Preclinical (rat). Minimal PBPK-PD model of GalNAc-conjugated siRNA disposition and gene silencing",
    "(Ayyar 2021 mPBPK-PD, developed on fitusiran data) in the corrected and unambiguously",
    "defined form published by Sten 2023 (ESM MATLAB implementation), rat parameter set.",
    "18 ODEs: SC depot, plasma, lumped remainder tissue, kidney vascular / tissue / bound pool,",
    "liver vascular / interstitial / bound pool, ASGPR receptor binding with internalization,",
    "endosomal cleavage and recycling, endosomal escape to the cytoplasm, RISC loading, and",
    "RISC-stimulated degradation of the target (antithrombin) mRNA driving plasma antithrombin",
    "protein through an indirect-response (power gamma) translation term. Deterministic",
    "typical-value simulator: no between-subject variability or residual error.",
    sep = " "
  )
  reference <- paste(
    "Sten S, Cardilin T, Antonsson M, Gennemark P. Plasma Pharmacokinetics of",
    "N-Acetylgalactosamine-Conjugated Small-Interfering Ribonucleic Acids",
    "(GalNAc-Conjugated siRNAs). Clin Pharmacokinet. 2023;62(12):1661-1672.",
    "doi:10.1007/s40262-023-01314-7. Original model: Ayyar VS, Song D, Zheng S, Carpenter T,",
    "Heald DL. Minimal Physiologically Based Pharmacokinetic-Pharmacodynamic (mPBPK-PD) Model",
    "of N-Acetylgalactosamine-Conjugated Small Interfering RNA Disposition and Gene Silencing",
    "in Preclinical Species and Humans. J Pharmacol Exp Ther. 2021;379(2):134-146.",
    "doi:10.1124/jpet.121.000805",
    sep = " "
  )
  vignette <- "Sten_2023_galnacSirna"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Sten 2023 writes every state except the depot and the two bound pools as a
  # concentration, so the states keep the paper's units rather than amounts.
  paper_specific_compartments <- c(
    "remainder",
    "is_liver",
    "complex_endo",
    "target_endo",
    "cyto",
    "risc",
    "protein"
  )
  paper_specific_parameters <- c(
    "k_recycling_asgpr",
    "risc_total",
    "k_cleavage_galnac",
    "kassk",
    "kdisk",
    "kassl",
    "kdisl",
    "f_endosomal_escape",
    "kdegc",
    "pow_prot",
    "mrna0",
    "protein0"
  )

  compartmentData <- list(
    depot = list(analyte = "GalNAc-conjugated siRNA", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GalNAc-conjugated siRNA", units = "ng/mL", specimen = "plasma", verified = TRUE),
    remainder = list(analyte = "GalNAc-conjugated siRNA", units = "ng/mL", specimen = "tissue", verified = TRUE),
    kidney_vas = list(analyte = "GalNAc-conjugated siRNA", units = "ng/mL", specimen = "plasma", verified = TRUE),
    kidney = list(analyte = "GalNAc-conjugated siRNA", units = "ng/g", specimen = "tissue", verified = TRUE),
    kidney_deep = list(analyte = "GalNAc-conjugated siRNA", units = "ng", specimen = "tissue", verified = TRUE),
    liver_vas = list(analyte = "GalNAc-conjugated siRNA", units = "ng/mL", specimen = "plasma", verified = TRUE),
    is_liver = list(analyte = "GalNAc-conjugated siRNA", units = "nmol/L", specimen = "tissue", verified = TRUE),
    liver_deep = list(analyte = "GalNAc-conjugated siRNA", units = "nmol", specimen = "tissue", verified = TRUE),
    target = list(analyte = "free ASGPR (cell surface)", units = "nmol/L", specimen = "tissue", verified = TRUE),
    complex = list(
      analyte = "GalNAc-siRNA - ASGPR complex (cell surface)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    complex_endo = list(
      analyte = "GalNAc-siRNA - ASGPR complex (endosomal)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    target_endo = list(analyte = "free ASGPR (endosomal)", units = "nmol/L", specimen = "tissue", verified = TRUE),
    liver_endo = list(analyte = "free siRNA (endosomal)", units = "nmol/L", specimen = "tissue", verified = TRUE),
    cyto = list(analyte = "free siRNA (cytoplasmic)", units = "nmol/L", specimen = "tissue", verified = TRUE),
    risc = list(analyte = "RISC-loaded siRNA", units = "nmol/L", specimen = "tissue", verified = TRUE),
    mrna_liver = list(
      analyte = "antithrombin mRNA",
      units = "percent of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    protein = list(
      analyte = "antithrombin protein",
      units = "percent of baseline",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rat",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    weight_range = "0.28 kg (single typical body weight used by the ESM code for allometric scaling and mg/kg dosing)",
    disease_state = "Not applicable (mechanistic parameterization; Ayyar 2021 calibrated it on published fitusiran data)",
    dose_range = "Validation simulations: Ayyar 2021 Fig. 3 as regenerated in the Sten 2023 ESM (1, 5 and 10 mg/kg SC in a 280 g rat)",
    notes = paste(
      "Parameter set of the rat branch of the ESM MATLAB function. The ESM marks kdeg_mrna, kdeg_protein, Smax, SC50 and gamma as not available in Ayyar 2021 for the rat (the rat fit carried no antithrombin PD data) and carries the mouse values.",
      "Sten 2023 made six corrections to the published Ayyar 2021 equations so that they",
      "regenerate Ayyar's figures: mRNA0 = protein0 = 100%; V_k,BC,vas = V_l,BC,vas = 0 in the",
      "tissue-concentration outputs; k_esc = k_deg,D * f_esc; k_syn = R_tot * k_deg;",
      "a corrected liver-interstitial equation with V_l,isf in mL; and k_deg,D = 0.012 1/h in all",
      "species. No parameter was re-estimated by Sten 2023; every value is carried from the",
      "corrected model, so all are fixed.",
      sep = " "
    )
  )

  ini({
    # ASGPR receptor kinetics - Sten 2023 ESM, MATLAB function Ayyar_mPBPKPD, branch species == 2 (rat)
    target_total <- fixed(513); label("Baseline ASGPR density in liver Rtot (nM)") # ESM code: Rtot = 513
    kdeg <- fixed(0.04); label("ASGPR degradation rate constant kdeg (1/h)") # ESM code: kdeg = 0.04 (correction 4: ksyn = Rtot*kdeg)
    koff <- fixed(1.32); label("GalNAc-ASGPR dissociation rate constant koff (1/h)") # ESM code: koff = 1.32
    kon <- fixed(0.53); label("GalNAc-ASGPR association rate constant kon (1/(nM*h))") # ESM code: kon = 0.53
    kint_ref <- fixed(2.4); label("Internalization rate constant of bound ASGPR in the 28 g reference mouse kint (1/h)") # ESM code: kint = 2.4 (mouse), scaled as 2.4/(28/BW_g)^-0.25 in the other species
    k_recycling_asgpr <- fixed(13.8); label("Endosomal ASGPR recycling rate constant krec (1/h)") # ESM code: krec = 13.8
    kdeg_rendo <- fixed(1.53); label("Endosomal ASGPR degradation rate constant kdegR (1/h)") # ESM code: kdegR = 1.53
    k_cleavage_galnac <- fixed(1.32); label("GalNAc cleavage rate constant from the siRNA in the endosome kcle (1/h)") # ESM code: kcle = 1.32

    # Absorption and plasma binding
    lka <- fixed(log(0.54)); label("Subcutaneous absorption rate constant ka (1/h)") # ESM code: ka = 0.54
    lfdepot <- fixed(log(50 / 100)); label("Apparent subcutaneous bioavailability F (fraction)") # ESM code: F = 50 (percent)
    fu <- fixed(0.15); label("Plasma fraction unbound fu (fraction)") # ESM code: fu = 0.15

    # Kidney
    ps_kidney_ref <- fixed(49.6); label("Kidney permeability-surface flow in the 28 g reference mouse PS (mL/h)") # ESM code: PS = 49.6 (mouse), scaled as 49.6/(28/BW_g)^0.75
    fu_kidney <- fixed(0.07); label("Kidney tissue fraction unbound fuk (fraction)") # ESM code: fuk = 0.07
    kassk <- fixed(9.9); label("Kidney binding association rate constant kassk (1/h)") # ESM code: kassk = 9.9
    kdisk <- fixed(0.026); label("Kidney binding dissociation rate constant kdisk (1/h)") # ESM code: kdisk = 0.026

    # Liver uptake, binding and intracellular processing
    cl_liver_interstitial_uptake_ref <- fixed(207.2); label("Liver uptake clearance into the interstitium in the 28 g reference mouse CLuplivin (mL/h)") # ESM code: CLuplivin = 207.2 (mouse), scaled as 207.2/(28/BW_g)^0.75
    cl_liver_interstitial_efflux_ref <- fixed(0.0025); label("Liver release clearance from the interstitium in the 28 g reference mouse CLupliveff (mL/h)") # ESM code: CLupliveff = 0.0025 (mouse), scaled as 0.0025/(28/BW_g)^0.75
    kassl <- fixed(0.0032); label("Liver binding association rate constant kassl (1/h)") # ESM code: kassl = 0.0032
    kdisl <- fixed(0.0034); label("Liver binding dissociation rate constant kdisl (1/h)") # ESM code: kdisl = 0.0034
    kp_remainder <- fixed(0.1); label("Partition coefficient of the remainder tissue Kprest (unitless)") # ESM code: Kprest = 0.1
    f_endosomal_escape <- fixed(0.01); label("Fraction of endosomal siRNA escaping into the cytosol fesc (fraction)") # ESM code: fesc = 0.01 (correction 3: kesc = kdegD*fesc)
    kdeg_endo <- fixed(0.012); label("Endosomal siRNA degradation rate constant kdegD (1/h)") # ESM code: kdegD = 0.012 (correction 6: same value in all species)
    kon_risc <- fixed(0.00016); label("siRNA-RISC association rate constant konRISC (1/(nM*h))") # ESM code: konRISC = 0.00016
    koff_risc <- fixed(1e-7); label("siRNA-RISC dissociation rate constant koffRISC (1/h)") # ESM code: koffRISC = 1E-7
    risc_total <- fixed(30); label("Total RISC concentration in hepatocytes RISCtot (nM)") # ESM code: RISCtot = 30
    kdeg_risc <- fixed(0.008); label("Degradation rate constant of loaded RISC kDR (1/h)") # ESM code: kDR = 0.008
    kdegc <- fixed(0.1); label("Degradation rate constant of free cytosolic siRNA kdegc (1/h)") # ESM code: kdegc = 0.1

    # Target (antithrombin) mRNA and protein
    kdeg_mrna <- fixed(0.06); label("Degradation rate constant of target mRNA kdegmRNA (1/h)") # ESM code: kdegmRNA = 0.06
    kdeg_protein <- fixed(0.05); label("Degradation rate constant of target protein kdegprotein (1/h)") # ESM code: kdegprotein = 0.05
    smax <- fixed(14.2); label("Maximal stimulation of target mRNA degradation Smax (unitless)") # ESM code: Smax = 14.2
    sc50 <- fixed(2.4); label("RISC-bound siRNA concentration at half-maximal stimulation SC50 (nM)") # ESM code: SC50 = 2.4; the code comment prints the unit as 'ng/M'; SC50 is compared with the RISC-bound concentration in nM, so nM is used
    pow_prot <- fixed(1.5); label("Power of relative mRNA on protein synthesis gamma (unitless)") # ESM code: gamma = 1.5
    mrna0 <- fixed(100); label("Baseline target mRNA (%)") # ESM code: mRNA0 = 100 (correction 1)
    protein0 <- fixed(100); label("Baseline target protein (%)") # ESM code: protein0 = 100

    # Physiology (rat)
    q_remainder <- fixed(1761); label("Plasma flow to the remainder tissue Qrest (mL/h)") # ESM code: Qrest = 1761
    v_remainder_extracellular <- fixed(52.6); label("Extracellular volume of the remainder tissue Vrest (mL)") # ESM code: Vrest = 52.6
    v_plasma <- fixed(9.1); label("Plasma volume in circulation Vp (mL)") # ESM code: Vp = 9.1
    q_kidney <- fixed(365); label("Plasma flow to the kidney Qkidney (mL/h)") # ESM code: Qkidney = 365
    v_kidney_extravascular <- fixed(2.2); label("Interstitial and cellular volume of the kidney Vk (mL)") # ESM code: Vk = 2.2
    v_kidney_vascular <- fixed(0.132); label("Plasma volume in the kidney vasculature Vkvas (mL)") # ESM code: Vkvas = 0.132
    q_liver <- fixed(820); label("Plasma flow to the liver Qliver (mL/h)") # ESM code: Qliver = 820
    v_liver_intracellular <- fixed(10.7); label("Cellular volume of the liver Vlc (mL)") # ESM code: Vlc = 10.7
    v_liver_interstitial <- fixed(2.6); label("Interstitial volume of the liver Vlisf (mL)") # ESM code: Vlisf = 2.6
    v_liver_vascular <- fixed(1.3); label("Plasma volume in the liver vasculature Vlvas (mL)") # ESM code: Vlvas = 1.3
    gfr <- fixed(168); label("Glomerular filtration rate GFR (mL/h)") # ESM code: GFR = 168
    bw <- fixed(0.28); label("Body weight of the simulated animal or human (kg)") # ESM figure scripts: BW = 0.28 kg
    bw_ref <- fixed(0.028); label("Body weight of the reference mouse for allometric scaling (kg)") # ESM code: the 28 (g) in the scaling factor (28/BW_g)
    cov_bw_cl <- fixed(0.75); label("Allometric exponent on PS, CLuplivin and CLupliveff (unitless)") # ESM code: ^0.75
    cov_bw_kint <- fixed(-0.25); label("Allometric exponent on kint (unitless)") # ESM code: ^-0.25
    mw <- fixed(15000); label("Molecular weight of the siRNA duplex MW (g/mol)") # ESM code: MW = 15000
  })

  model({
    # Allometric scaling from the 28 g reference mouse (ESM code, all non-mouse branches)
    kint <- kint_ref * (bw / bw_ref)^cov_bw_kint
    ps <- ps_kidney_ref * (bw / bw_ref)^cov_bw_cl
    clup_in <- cl_liver_interstitial_uptake_ref * (bw / bw_ref)^cov_bw_cl
    clup_eff <- cl_liver_interstitial_efflux_ref * (bw / bw_ref)^cov_bw_cl

    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    ksyn <- target_total * kdeg # correction 4
    kesc <- kdeg_endo * f_endosomal_escape # correction 3
    ksyn_mrna <- mrna0 * kdeg_mrna
    ksyn_protein <- protein0 * kdeg_protein
    fvol <- v_liver_intracellular * 0.8 / v_liver_interstitial # ESM code: Fvol = Vlc*0.8/Vlisf

    # The depot holds mg; the ESM code doses in ng (Aa = dose * 1e6), so the input
    # to plasma converts mg to ng before dividing by Vp in mL.
    d/dt(depot) <- -ka * depot
    # Plasma (ng/mL)
    d/dt(central) <- fdepot * ka * depot * 1e6 / v_plasma -
      (q_remainder + q_liver + q_kidney) * central / v_plasma +
      q_remainder * remainder / (kp_remainder * v_plasma) +
      q_liver * liver_vas / v_plasma + q_kidney * kidney_vas / v_plasma
    # Remainder tissue (ng/mL)
    d/dt(remainder) <- (q_remainder * central - q_remainder * remainder / kp_remainder) / v_remainder_extracellular
    # Kidney vascular (ng/mL)
    d/dt(kidney_vas) <- (q_kidney * (central - kidney_vas) - ps * (fu * kidney_vas - fu_kidney * kidney) -
      gfr * fu * kidney_vas) / v_kidney_vascular
    # Kidney tissue (ng/g)
    d/dt(kidney) <- ps * (fu * kidney_vas - fu_kidney * kidney) / v_kidney_extravascular - kassk * fu_kidney * kidney +
      kdisk * kidney_deep / v_kidney_extravascular
    # Kidney bound pool (ng)
    d/dt(kidney_deep) <- kassk * fu_kidney * kidney * v_kidney_extravascular - kdisk * kidney_deep
    # Liver vascular (ng/mL)
    d/dt(liver_vas) <- (q_liver * (central - liver_vas) - clup_in * fu * liver_vas +
      clup_eff * is_liver * mw / 1000) / v_liver_vascular
    # Liver interstitial fluid (nM); correction 5 (Vlisf in mL)
    d/dt(is_liver) <- (clup_in * fu * liver_vas / (mw / 1000) - clup_eff * is_liver) / v_liver_interstitial -
      kon * is_liver * target + koff * complex - kassl * is_liver +
      kdisl * liver_deep / (v_liver_interstitial / 1000)
    # Liver bound pool (nmol); correction 5
    d/dt(liver_deep) <- kassl * is_liver * (v_liver_interstitial / 1000) - kdisl * liver_deep
    # Free cell-surface ASGPR (nM)
    d/dt(target) <- ksyn - kdeg * target - kon * is_liver * target + koff * complex +
      k_recycling_asgpr * target_endo * fvol
    # siRNA-bound cell-surface ASGPR (nM)
    d/dt(complex) <- kon * is_liver * target - koff * complex - kint * complex
    # siRNA-bound endosomal ASGPR (nM)
    d/dt(complex_endo) <- kint * complex / fvol - k_cleavage_galnac * complex_endo
    # Free endosomal ASGPR (nM)
    d/dt(target_endo) <- k_cleavage_galnac * complex_endo - k_recycling_asgpr * target_endo - kdeg_rendo * target_endo
    # Free endosomal siRNA (nM)
    d/dt(liver_endo) <- k_cleavage_galnac * complex_endo - kesc * liver_endo - kdeg_endo * liver_endo
    # Free cytoplasmic siRNA (nM)
    d/dt(cyto) <- f_endosomal_escape * kdeg_endo * liver_endo - kdegc * cyto -
      kon_risc * cyto * (risc_total - risc) + koff_risc * risc
    # RISC-loaded siRNA (nM)
    d/dt(risc) <- kon_risc * cyto * (risc_total - risc) - koff_risc * risc - kdeg_risc * risc
    # Target mRNA in liver (percent of baseline)
    d/dt(mrna_liver) <- ksyn_mrna - kdeg_mrna * (1 + smax * risc / (sc50 + risc)) * mrna_liver
    # Target protein in plasma (percent of baseline)
    d/dt(protein) <- ksyn_protein * (mrna_liver / mrna0)^pow_prot - kdeg_protein * protein

    target(0) <- target_total
    mrna_liver(0) <- mrna0
    protein(0) <- protein0

    # Outputs of the ESM figure scripts. Correction 2 sets the blood-cell vascular
    # volumes V_k,BC,vas and V_l,BC,vas to 0 in the tissue-concentration denominators.
    Cc <- central
    Ckidney <- (kidney * v_kidney_extravascular + kidney_deep) / (v_kidney_vascular + v_kidney_extravascular)
    Cliver <- ((is_liver + complex) * v_liver_interstitial / 1000 +
      (complex_endo + liver_endo + cyto) * v_liver_intracellular * 0.8 / 1000 + liver_deep) * mw /
      (v_liver_interstitial + v_liver_intracellular + v_liver_vascular)
    # ESM: 6.65 kDa for the RISC-bound antisense strand converts nM to ng/g
    Crisc <- risc * 6.65
  })
}
