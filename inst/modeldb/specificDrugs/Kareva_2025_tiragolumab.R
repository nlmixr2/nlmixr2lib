Kareva_2025_tiragolumab <- function() {
  description <- paste(
    "Mechanistic receptor-occupancy (TMDD-type) model linking plasma",
    "concentration of an anti-TIGIT IgG to TIGIT target occupancy in the",
    "tumour microenvironment (TME), parameterised for tiragolumab in adults",
    "with advanced solid tumours (Kareva 2025). Two-compartment linear PK",
    "with drug distribution into a tumour compartment scaled by tumour",
    "volume; mass-action binding to a turnover target (zero-order synthesis,",
    "first-order internalisation of free and bound target) in plasma and in",
    "the TME, with a ten-fold slower association rate in the TME. The TME",
    "relationships were calibrated on mouse anti-PD-1 (pembrolizumab) data",
    "and carried to TIGIT; the same structure with the M6223 Biacore KD and",
    "clearances of 12-39 mL/h gives the paper's M6223 Q2W dose projections.",
    "Deterministic typical-value model with no variability."
  )
  reference <- paste(
    "Kareva I, Hu P, Pierre V, Kitzing T, Victor A, Richter E, Gao W,",
    "Venkatakrishnan K, Zutshi A. Model-Informed Selection of the Recommended",
    "Phase 2 Dosage for Anti-TIGIT Immunotherapy Leveraging co-Expressed PD-1",
    "Inhibitor Target Engagement. Clin Pharmacol Ther. 2025;117(5):1451-1459.",
    "doi:10.1002/cpt.3590. Equations and Table 1 of Supplementary Data S1;",
    "tiragolumab PK from the Results section 'Model validation for TIGIT:",
    "Case of tiragolumab'.",
    sep = " "
  )
  vignette <- "Kareva_2025_tiragolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  paper_specific_compartments <- c("drug_tumor", "target_tumor", "complex_tumor")
  paper_specific_parameters <- c("f_kon_tumor", "ratio_target_tumor", "ro_blood", "ro_tumor")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "tiragolumab (free)", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "tiragolumab (free)", units = "mg", specimen = "tissue", verified = TRUE),
    target = list(analyte = "free TIGIT", units = "nM", specimen = "serum", verified = TRUE),
    complex = list(analyte = "tiragolumab-TIGIT complex", units = "nM", specimen = "serum", verified = TRUE),
    drug_tumor = list(analyte = "tiragolumab (free)", units = "mg", specimen = "tumor", verified = TRUE),
    target_tumor = list(analyte = "free TIGIT", units = "nM", specimen = "tumor", verified = TRUE),
    complex_tumor = list(
      analyte = "tiragolumab-TIGIT complex",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Advanced solid tumours (tiragolumab phase 1a/1b, Kim 2023 JAMA Oncol)",
    dose_range = "30-1200 mg IV every 3 weeks (tiragolumab, simulated); 100-2400 mg IV every 2 weeks (M6223 projections)",
    regions = "not reported",
    notes = paste(
      "No subject-level fit. Tiragolumab V1, V2, CL and Q were calculated by",
      "the authors from published mean concentration-time curves (Kim 2023);",
      "the TME distribution rate constants, binding and target parameters",
      "come from the authors' calibration to mouse anti-PD-1 plasma PK and",
      "tumour PD-1 occupancy data (Lindauer 2017) and Supplementary Table 1.",
      "The paper's main application is M6223 (NCT04457778, 40 monotherapy",
      "participants with advanced solid tumours, 10-2400 mg Q2W and 2400 mg",
      "Q3W), whose V1, V2 and Q point values are not printed."
    )
  )

  ini({
    # Tiragolumab plasma PK (Results, 'Model validation for TIGIT'). The paper
    # prints 'Cl1 = 8.95 L/h and Cl2 = 34.9 L/h'; the unit is mL/h, as in
    # Supplementary Table 1 (Cl1, Cl2 = 10-45 mL/h) and Figure S2 (tiragolumab
    # Cl ~ 12-15 mL/h); 8.95 mL/h reproduces the Figure 3a plasma profiles.
    lcl <- fixed(log(0.00895)); label("Clearance from the central compartment Cl1 (L/h)") # Results: Cl1 = 8.95 (mL/h) = 0.00895 L/h
    lvc <- fixed(log(2.58)); label("Central volume of distribution V1 (L)") # Results: V1 = 2.58 L
    lq <- fixed(log(0.0349)); label("Intercompartmental clearance Cl2 (L/h)") # Results: Cl2 = 34.9 (mL/h) = 0.0349 L/h
    lvp <- fixed(log(1.84)); label("Peripheral volume of distribution V2 (L)") # Results: V2 = 1.84 L

    # Tumour compartment (Supplementary Table 1).
    lv_tumor <- fixed(log(0.065)); label("Tumour volume Vtum (L)") # Supp. Table 1: Vtum = 2-1383 mL, median 65 mL (Haseltine 2022)
    lkin_tumor <- fixed(log(0.01)); label("Drug distribution rate constant from plasma to the TME k1T (1/h)") # Supp. Table 1: k1T = 0.01 1/h (calculated to fit pembrolizumab data)
    lkout_tumor <- fixed(log(0.14)); label("Drug distribution rate constant from the TME to plasma kT1 (1/h)") # Supp. Table 1: kT1 = 0.14 1/h (Lindauer 2017)

    # Binding and target turnover (Supplementary Table 1).
    lkon <- fixed(log(1.1)); label("Association rate constant of drug and target in plasma kon (1/(nM*h))") # Supp. Table 1: kon = 1.1 (printed unit 'nM/h'; Foote & Eisen 1995)
    f_kon_tumor <- fixed(0.1); label("Ratio of the TME association rate constant to kon, konT/kon (unitless)") # Supp. Table 1: konT = kon1 = 0.1*kon
    lkd <- fixed(log(4.0)); label("Equilibrium dissociation constant KD (nM)") # Supp. Table 1: KD = 4.0 nM (Biacore); kept for tiragolumab per Results
    lkint <- fixed(log(0.002)); label("Internalisation rate constant of free and bound target kint (1/h)") # Supp. Table 1: kint = 0.002 1/h (estimated)
    lrbase_target <- fixed(log(1)); label("Baseline free target concentration in plasma Tp(0) (nM)") # Supp. Table 1: Tp(0) = 1 nM (Lindauer 2017)
    ratio_target_tumor <- fixed(4); label("Ratio of baseline TME target to baseline plasma target Ttme(0)/Tp(0) (unitless)") # Supp. Table 1: Ttme(0) = 4*Tp(0)

    # Not printed; standard IgG molecular weight for the mg-to-nmol conversion.
    mw <- fixed(150000); label("Molecular weight of the antibody (g/mol)") # Not in source: assumed IgG 150 kDa (see vignette)

    # Deterministic simulation model; no residual error was reported.
    propSd <- fixed(0); label("Proportional residual error on Cc; not reported in the source (fraction)")
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    v_tumor <- exp(lv_tumor)
    kin_tumor <- exp(lkin_tumor)
    kout_tumor <- exp(lkout_tumor)
    kon <- exp(lkon)
    kon_tumor <- f_kon_tumor * kon # Supp. Table 1: konT = 0.1*kon
    kd <- exp(lkd)
    koff <- kd * kon # Supp. Table 1: koff = KD*kon
    kint <- exp(lkint)

    target0 <- exp(lrbase_target)
    target_tumor0 <- ratio_target_tumor * target0
    ksyn <- target0 * kint # Supp. Table 1: ksyn = Tp(0)*kint
    ksyn_tumor <- target_tumor0 * kint # Supp. Table 1: ksynT = Ttme(0)*kint

    # Free drug in nM: (mg / L) / (g/mol) * 1e6.
    conc_nm <- central / vc / mw * 1e6
    conc_tumor_nm <- drug_tumor / v_tumor / mw * 1e6
    binding <- kon * conc_nm * target - koff * complex
    binding_tumor <- kon_tumor * conc_tumor_nm * target_tumor - koff * complex_tumor

    # Supplementary system (1), written for drug amounts (mg); the paper's
    # concentration form carries V2/V1, V1/V2, Vtum/V1 and V1/Vtum factors,
    # which become plain rate-constant times amount terms here. The printed
    # '+k10 Dp' in dDp/dt is elimination and enters with a minus sign.
    d/dt(central) <- -cl / vc * central - q / vc * central + q / vp * peripheral1 -
      kin_tumor * central + kout_tumor * drug_tumor - binding * vc * mw / 1e6
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(target) <- ksyn - kint * target - binding
    d/dt(complex) <- binding - kint * complex
    d/dt(drug_tumor) <- kin_tumor * central - kout_tumor * drug_tumor - binding_tumor * v_tumor * mw / 1e6
    d/dt(complex_tumor) <- binding_tumor - kint * complex_tumor
    d/dt(target_tumor) <- ksyn_tumor - kint * target_tumor - binding_tumor

    target(0) <- target0
    target_tumor(0) <- target_tumor0

    # Target occupancy (percent): DT/(DT + Tp) and DTtme/(DTtme + Ttme).
    ro_blood <- 100 * complex / (complex + target)
    ro_tumor <- 100 * complex_tumor / (complex_tumor + target_tumor)

    # Free drug concentration in plasma and in the TME (ug/mL).
    Ctumor <- drug_tumor / v_tumor
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
