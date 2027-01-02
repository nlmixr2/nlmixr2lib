Srinivasula_2023_tenofovir_lnmcuptake_monkey_pbpk <- function() {
  description <- paste(
    "PBPK. Preclinical (rhesus macaque). Reduced seven-compartment PBPK model",
    "of subcutaneous tenofovir (TFV) and its intracellular phosphorylation to",
    "TFV-monophosphate and the active TFV-diphosphate (TFV-dp) in peripheral",
    "blood mononuclear cells (PBMC) and lymph-node mononuclear cells (LNMC) of",
    "a typical 7.8 kg SIV-infected macaque on daily antiretroviral therapy:",
    "first-order subcutaneous absorption, perfusion-limited kidney (the only",
    "eliminating organ) and rest-of-body, lymph formation from rest-of-body",
    "draining through the lymph-node sinus back to plasma, linear TFV uptake",
    "into and release from PBMC and LNMC, reversible two-step phosphorylation",
    "in both cell pools, and mononuclear-cell migration between blood and lymph",
    "node that carries TFV, TFV-mp and TFV-dp. Not fitted: deterministic",
    "typical-animal simulation. Scenario ii of the paper: clearance, TFV uptake",
    "from the lymph-node sinus into LNMC kin,LNMC and both migration rate constants",
    "change over the first three months of therapy along a logistic curve in time",
    "(midpoint 45 days, slope 0.12 1/day); phosphorylation rates stay constant."
  )
  reference <- paste(
    "Srinivasula S, Degrange P, Perazzolo S, Bonvillain A, Tobery A, Kaplan J,",
    "Jang H, Turnier R, Davies M, Cottrell M, Ho RJY, Di Mascio M. Viral",
    "dissemination and immune activation modulate antiretroviral drug levels",
    "in lymph nodes of SIV-infected rhesus macaques. Front Immunol.",
    "2023;14:1213455. doi:10.3389/fimmu.2023.1213455"
  )
  vignette <- "Srinivasula_2023_tenofovir_monkey_pbpk"

  # Time is in minutes, as in the source (every rate constant in Supplementary
  # Table 5 is 1/min and every flow mL/min). Doses are mg of tenofovir into the
  # subcutaneous depot; all states are amounts in mg. Plasma and lymph-node
  # tissue tenofovir are reported in ng/mL; the TFV-dp outputs Cpbmc_tfvdp and
  # Cint_lnode_tfvdp are in fmol per million cells (see model()).
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  paper_specific_parameters <- c(
    "k_transition_art",
    "lk_int_lnode_pbmc",
    "lk_int_lnode_pbmc_late",
    "lk_pbmc_int_lnode",
    "lk_pbmc_int_lnode_late",
    "t50_transition",
    "lk_tfvmp_tfv",
    "lk_tfvdp_tfvmp"
  )

  compartmentData <- list(
    depot = list(analyte = "tenofovir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tenofovir", units = "mg", specimen = "plasma", verified = TRUE),
    a_kidney = list(analyte = "tenofovir", units = "mg", specimen = "tissue", verified = TRUE),
    a_remainder = list(analyte = "tenofovir", units = "mg", specimen = "tissue", verified = TRUE),
    pbmc = list(analyte = "tenofovir", units = "mg", specimen = "blood cell", verified = TRUE),
    pbmc_tfvmp = list(analyte = "tenofovir monophosphate", units = "mg", specimen = "blood cell", verified = TRUE),
    pbmc_tfvdp = list(analyte = "tenofovir diphosphate", units = "mg", specimen = "blood cell", verified = TRUE),
    is_lnode = list(analyte = "tenofovir", units = "mg", specimen = "lymph", verified = TRUE),
    int_lnode = list(analyte = "tenofovir", units = "mg", specimen = "tissue", verified = TRUE),
    int_lnode_tfvmp = list(analyte = "tenofovir monophosphate", units = "mg", specimen = "tissue", verified = TRUE),
    int_lnode_tfvdp = list(analyte = "tenofovir diphosphate", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta, Indian origin)",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "2.6-17.3 years at recruitment (median 5.4)",
    weight_range = "3.8-12.8 kg at recruitment (median 7.8); the model is parameterised for a typical 7.8 kg animal",
    sex_female_pct = 47.6,
    disease_state = "SIVmac239-nef-stop infection, five weeks after inoculation at the start of antiretroviral therapy",
    dose_range = "Tenofovir 20 mg/kg subcutaneously once daily for 91 days (with emtricitabine 30 mg/kg SC and L-870812 20 mg/kg orally, which the model does not represent)",
    regions = "United States (NIH Animal Center)",
    notes = paste(
      "The PBPK model was not fitted to these animals: its parameters were",
      "imported from Perazzolo 2022 (J Pharm Sci 111:529) for a typical",
      "non-human primate and the month-3 values were chosen by the authors to",
      "reproduce the observed month-1 and month-3 trough concentrations",
      "(plasma TFV and PBMC / LNMC TFV-dp in all 21 animals; lymph-node tissue",
      "TFV in 12-13 animals). Eleven animals also received three anti-alpha4beta7",
      "antibody infusions between months 1 and 3, with no effect on drug levels."
    )
  )

  ini({
    # Supplementary Table 5. All values were imported from Perazzolo 2022 or
    # chosen by the authors; none was estimated, so every value is fixed.
    lka <- fixed(log(0.03)); label("Subcutaneous absorption rate constant kabs (1/min)") # Suppl. Table 5 'kabs' = 0.03 min^-1
    lcl <- fixed(log(112)); label("Clearance CL at ART initiation (mL/min)") # Suppl. Table 5 'Clearance (CL)' at ART initiation = 112 mL/min
    lcl_late <- fixed(log(128)); label("Clearance CL at month 3 of ART (mL/min)") # Suppl. Table 5 'Clearance (CL)' at month 3, both scenarios = 128 mL/min
    lvc <- fixed(log(544)); label("Plasma volume Vplasma (mL)") # Suppl. Table 5 'Vplasma' = 544 mL
    lv_kidney <- fixed(log(42)); label("Kidney volume Vkidney (mL)") # Suppl. Table 5 'Vkidney' = 42 mL
    lv_lnode <- fixed(log(58)); label("Total lymph-node volume Vlymphnodes (mL)") # Suppl. Table 5 'Vlymphnodes' = 58 mL
    lq_kidney <- fixed(log(395)); label("Kidney blood flow Qkidney (mL/min)") # Suppl. Table 5 'Qkidney' = 395 mL/min
    lkp_kidney <- fixed(log(10)); label("Kidney-to-plasma partition coefficient Kkidney (unitless)") # Suppl. Table 5 'Kkidney' = 10
    lkp_rest <- fixed(log(3.32)); label("Rest-of-body-to-plasma partition coefficient Krob (unitless)") # Suppl. Table 5 'Krob' = 3.32

    # Plasma <-> PBMC and lymph-node sinus <-> LNMC exchange of parent TFV
    lkin_pbmc <- fixed(log(3e-5)); label("TFV uptake rate constant plasma to PBMC kin,PBMC (1/min)") # Suppl. Table 5 'kin_PBMC' = 3.00E-05 min^-1
    lkout_pbmc <- fixed(log(4e-4)); label("TFV release rate constant PBMC to plasma kout,PBMC (1/min)") # Suppl. Table 5 'kout_PBMC' = 4.00E-04 min^-1
    lkin_int_lnode <- fixed(log(2e-5)); label("TFV uptake rate constant sinus to LNMC kin,LNMC at ART initiation (1/min)") # Suppl. Table 5 'kin_LNMC' at ART initiation = 2.00E-05 min^-1
    lkin_int_lnode_late <- fixed(log(1.2e-3)); label("TFV uptake rate constant sinus to LNMC kin,LNMC at month 3 of ART (1/min)") # Suppl. Table 5 'kin_LNMC' at month 3, scenario ii = 1.20E-03 min^-1
    lkout_int_lnode <- fixed(log(4e-4)); label("TFV release rate constant LNMC to sinus kout,LNMC (1/min)") # Suppl. Table 5 'kout_LNMC' = 4.00E-04 min^-1

    # Reversible two-step phosphorylation, same rates in PBMC and LNMC
    lkmet_tfvmp <- fixed(log(0.0045)); label("Phosphorylation rate constant TFV to TFV-mp kf1 at ART initiation (1/min)") # Suppl. Table 5 'kf1' at ART initiation = 0.0045 min^-1
    lkmet_tfvmp_late <- fixed(log(0.0045)); label("Phosphorylation rate constant TFV to TFV-mp kf1 at month 3 of ART (1/min)") # Suppl. Table 5 'kf1' at month 3, scenario ii = 0.0045 min^-1 (unchanged)
    lk_tfvmp_tfv <- fixed(log(0.05)); label("Dephosphorylation rate constant TFV-mp to TFV kb1 (1/min)") # Suppl. Table 5 'kb1' = 0.05 min^-1
    lkmet_tfvdp <- fixed(log(0.25)); label("Phosphorylation rate constant TFV-mp to TFV-dp kf2 (1/min)") # Suppl. Table 5 'kf2' = 0.25 min^-1
    lk_tfvdp_tfvmp <- fixed(log(0.066)); label("Dephosphorylation rate constant TFV-dp to TFV-mp kb2 (1/min)") # Suppl. Table 5 'kb2' = 0.066 min^-1

    # Mononuclear-cell migration between blood (PBMC) and lymph node (LNMC)
    lk_pbmc_int_lnode <- fixed(log(4e-3)); label("Cell migration rate constant blood to lymph node kmigration,in at ART initiation (1/min)") # Suppl. Table 5 'kmigration_in' at ART initiation = 4.00E-03 min^-1
    lk_pbmc_int_lnode_late <- fixed(log(7.5e-3)); label("Cell migration rate constant blood to lymph node kmigration,in at month 3 of ART (1/min)") # Suppl. Table 5 'kmigration_in' at month 3, both scenarios = 7.50E-03 min^-1
    lk_int_lnode_pbmc <- fixed(log(1.75e-3)); label("Cell migration rate constant lymph node to blood kmigration,out at ART initiation (1/min)") # Suppl. Table 5 'kmigration_out' at ART initiation = 1.75E-03 min^-1
    lk_int_lnode_pbmc_late <- fixed(log(2.5e-3)); label("Cell migration rate constant lymph node to blood kmigration,out at month 3 of ART (1/min)") # Suppl. Table 5 'kmigration_out' at month 3, both scenarios = 2.50E-03 min^-1

    # Logistic-in-time transition shared by every time-varying parameter
    t50_transition <- fixed(45); label("Time at which the parameter change is halfway, HW (day)") # Supplement 'The halfway value of 45 days'
    k_transition_art <- fixed(0.12); label("Steepness S of the logistic transition (1/day)") # Supplement 'a slope of 0.12'
  })
  model({
    # Fixed physiology of the typical animal (Suppl. Table 5): body weight
    # 7.8 kg, total cardiac output 2081.4 mL/min (Qrob = 2081.4 - Qkidney),
    # tissue density 1.03 g/mL in the rest-of-body volume.
    wt_typ <- 7.8
    v_sinus <- 0.3 * exp(lv_lnode) # Suppl. Table 5 'Vsin' = 0.3 * Vlymphnodes
    v_lnmc <- 0.7 * exp(lv_lnode) # Suppl. Table 5 'VLNMC' = 0.7 * Vlymphnodes
    v_lnode <- exp(lv_lnode)
    vc <- exp(lvc)
    v_pbmc <- 0.01 * vc # Suppl. Table 5 'VPBMC' = 0.01 * Vplasma
    v_kidney <- exp(lv_kidney)
    v_remainder <- wt_typ * 1000 / 1.03 - v_kidney - vc # Suppl. Table 5 'Vrob'
    q_kidney <- exp(lq_kidney)
    q_remainder <- 2081.4 - q_kidney # Suppl. Table 5 'Qrob'
    q_lymph <- 3 * (wt_typ / 10)^0.75 # Suppl. Table 5 'Qlymph' (mL/min)

    ka <- exp(lka)
    kp_kidney <- exp(lkp_kidney)
    kp_rest <- exp(lkp_rest)
    kin_pbmc <- exp(lkin_pbmc)
    kout_pbmc <- exp(lkout_pbmc)
    kout_int_lnode <- exp(lkout_int_lnode)
    k_tfvmp_tfv <- exp(lk_tfvmp_tfv)
    kmet_tfvdp <- exp(lkmet_tfvdp)
    k_tfvdp_tfvmp <- exp(lk_tfvdp_tfvmp)

    # Empirical logistic time course (Supplement): Y = Bottom + (Top - Bottom)
    # / (1 + exp(-S * (t - HW))) with t in days, Bottom the value at ART
    # initiation and Top the value at month 3. Model time is in minutes.
    f_art <- expit(k_transition_art * (t / 1440 - t50_transition))
    cl <- exp(lcl) + (exp(lcl_late) - exp(lcl)) * f_art
    kin_int_lnode <- exp(lkin_int_lnode) + (exp(lkin_int_lnode_late) - exp(lkin_int_lnode)) * f_art
    kmet_tfvmp <- exp(lkmet_tfvmp) + (exp(lkmet_tfvmp_late) - exp(lkmet_tfvmp)) * f_art
    k_pbmc_int_lnode <- exp(lk_pbmc_int_lnode) + (exp(lk_pbmc_int_lnode_late) - exp(lk_pbmc_int_lnode)) * f_art
    k_int_lnode_pbmc <- exp(lk_int_lnode_pbmc) + (exp(lk_int_lnode_pbmc_late) - exp(lk_int_lnode_pbmc)) * f_art

    # Concentrations (mg/mL) driving the flow terms
    c_plasma <- central / vc
    c_kidney <- a_kidney / v_kidney
    c_remainder <- a_remainder / v_remainder
    c_sinus <- is_lnode / v_sinus

    # Supplement Eq. 1-11, multiplied through by each compartment volume so
    # that the states are amounts. Eq. 1: C_subQ * V_inj is the depot amount.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - q_kidney * c_plasma + q_kidney * c_kidney / kp_kidney -
      q_remainder * c_plasma + (q_remainder - q_lymph) * c_remainder / kp_rest +
      q_lymph * c_sinus - kin_pbmc * central + kout_pbmc * pbmc
    d/dt(a_kidney) <- q_kidney * c_plasma - q_kidney * c_kidney / kp_kidney - cl * c_kidney / kp_kidney
    d/dt(a_remainder) <- q_remainder * c_plasma - (q_remainder - q_lymph) * c_remainder / kp_rest -
      q_lymph * c_remainder / kp_rest
    d/dt(pbmc) <- kin_pbmc * central - kout_pbmc * pbmc - kmet_tfvmp * pbmc + k_tfvmp_tfv * pbmc_tfvmp +
      k_int_lnode_pbmc * int_lnode - k_pbmc_int_lnode * pbmc
    d/dt(pbmc_tfvmp) <- kmet_tfvmp * pbmc - k_tfvmp_tfv * pbmc_tfvmp - kmet_tfvdp * pbmc_tfvmp +
      k_tfvdp_tfvmp * pbmc_tfvdp + k_int_lnode_pbmc * int_lnode_tfvmp - k_pbmc_int_lnode * pbmc_tfvmp
    d/dt(pbmc_tfvdp) <- kmet_tfvdp * pbmc_tfvmp - k_tfvdp_tfvmp * pbmc_tfvdp +
      k_int_lnode_pbmc * int_lnode_tfvdp - k_pbmc_int_lnode * pbmc_tfvdp
    d/dt(is_lnode) <- q_lymph * c_remainder / kp_rest - q_lymph * c_sinus -
      kin_int_lnode * is_lnode + kout_int_lnode * int_lnode
    d/dt(int_lnode) <- kin_int_lnode * is_lnode - kout_int_lnode * int_lnode - kmet_tfvmp * int_lnode +
      k_tfvmp_tfv * int_lnode_tfvmp - k_int_lnode_pbmc * int_lnode + k_pbmc_int_lnode * pbmc
    d/dt(int_lnode_tfvmp) <- kmet_tfvmp * int_lnode - k_tfvmp_tfv * int_lnode_tfvmp - kmet_tfvdp * int_lnode_tfvmp +
      k_tfvdp_tfvmp * int_lnode_tfvdp - k_int_lnode_pbmc * int_lnode_tfvmp + k_pbmc_int_lnode * pbmc_tfvmp
    d/dt(int_lnode_tfvdp) <- kmet_tfvdp * int_lnode_tfvmp - k_tfvdp_tfvmp * int_lnode_tfvdp -
      k_int_lnode_pbmc * int_lnode_tfvdp + k_pbmc_int_lnode * pbmc_tfvdp

    # Outputs. mg/mL x 1e6 = ng/mL.
    Cc <- 1e6 * c_plasma # plasma TFV (ng/mL), Figure 1B
    # Lymph-node tissue TFV (ng/mL of tissue), Figure 1C: parent TFV in the
    # sinus and LNMC over the whole lymph-node volume. Phosphorylated TFV is
    # not included; the authors' Figure 1C curves are reproduced only by the
    # parent-only sum (see the vignette).
    Clnode <- 1e6 * (is_lnode + int_lnode) / v_lnode
    # TFV-dp in fmol per million cells (Supplement): ng/mL / 447.17 g/mol is
    # nmol/mL, x 1e6 fmol/nmol, x 282.9 fL per cell x 1e6 cells = 2.829e-4 mL.
    Cpbmc_tfvdp <- 1e6 * pbmc_tfvdp / v_pbmc / 447.17 * 1e6 * 2.829e-4 # Figure 1D
    Cint_lnode_tfvdp <- 1e6 * int_lnode_tfvdp / v_lnmc / 447.17 * 1e6 * 2.829e-4 # Figure 1E
  })
}
