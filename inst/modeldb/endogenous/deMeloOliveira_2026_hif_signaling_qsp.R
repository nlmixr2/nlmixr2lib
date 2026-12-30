deMeloOliveira_2026_hif_signaling_qsp <- function() {
  description <- paste(
    "In vitro (HUVEC, human umbilical vein endothelial cells). QSP.",
    "Intracellular oxygen-sensing PHD/HIF/VEGFA pathway (de Melo Oliveira",
    "2026): 14 ODEs and 31 reactions. Medium oxygen (covariate",
    "STIM_OXYGEN_UM, uM) drives a generic hypoxia-responsive transcription",
    "factor that induces HIF1A and EPAS1 (HIF2A) mRNA transcription and",
    "hypoxia-dependent mRNA decay, with a repressor of HIF1A mRNA and a",
    "regulator of EPAS1 mRNA downstream of it. HIF1alpha and HIF2alpha",
    "proteins are translated, degraded basally and by oxygen-dependent",
    "PHD2 (both isoforms) and PHD3 (HIF2alpha only) hydroxylation, shuttle",
    "to the nucleus and dimerise with constant HIF1beta. The HIF1 and HIF2",
    "dimers induce PHD2 / PHD3 (negative feedback) and jointly",
    "(multiplicatively) transcribe VEGFA mRNA. Three fractional PHD",
    "activity factors (default 1) simulate PHD inhibition. Deterministic,",
    "no IIV or residual error. Time in hours, species in uM. All states",
    "start at zero; the authors run 100 h at normoxia (209 uM) to steady",
    "state before any hypoxia step.",
    sep = " "
  )
  reference <- paste(
    "de Melo Oliveira RH, Pathak AP, Popel AS.",
    "A mechanistic computational model of the HIF signaling pathway in",
    "endothelial cells. iScience. 2026;29:116195.",
    "doi:10.1016/j.isci.2026.116195.",
    "Model deposited in SBML (Data S1; Zenodo doi:10.5281/zenodo.19501562).",
    sep = " "
  )
  vignette <- "deMeloOliveira_2026_hif_signaling_qsp"
  units <- list(
    time = "h",
    dosing = "uM",
    concentration = "uM"
  )

  covariateData <- list(
    STIM_OXYGEN_UM = list(
      description = paste(
        "Oxygen concentration in the culture medium surrounding the",
        "endothelial cells. Enters the HypoxiaTF formation rate as",
        "Ko2 / (Ko2 + O2) and each PHD-mediated HIFalpha degradation rate as",
        "O2 / (O2 + kox).",
        sep = " "
      ),
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; a step change of this column is a hypoxia or",
        "reoxygenation event. The authors convert gas-phase percent to uM with",
        "an O2 solubility of 1.3 uM/mmHg at 37 degrees C: 21% O2 (160 mmHg)",
        "= 209 uM (normoxia), 1% O2 (7.6 mmHg) = 9.9 uM (hypoxia); the SBML",
        "file also carries a 50 uM level labelled O2_hpx5pct (Methods,",
        "'Modeled oxygen concentration'; SBML parameters O2_nmx, O2_hpx).",
        sep = " "
      ),
      source_name = "O2"
    )
  )

  # One state per molecular species, named and ordered as the SBML species
  # list (Data S1, model 'HIF_mRNA_commited'; Supplementary Table S5). The
  # constant species HIF1b_n is a parameter here, as it has no ODE.
  compartmentData <- local({
    analyte <- c(
      mHIF1a = "HIF1A mRNA",
      mHIF2a = "EPAS1 (HIF2A) mRNA",
      Rep_mHIF1a = "generic repressor of HIF1A mRNA expression",
      Reg_mHIF2a = "generic regulator of EPAS1 mRNA expression",
      HypoxiaTF = "generic hypoxia-responsive transcription factor",
      PHD2 = "prolyl hydroxylase domain protein 2 (EGLN1)",
      PHD3 = "prolyl hydroxylase domain protein 3 (EGLN3)",
      HIF1a = "cytoplasmic HIF1alpha protein",
      HIF2a = "cytoplasmic HIF2alpha protein",
      HIF1a_n = "nuclear HIF1alpha protein",
      HIF2a_n = "nuclear HIF2alpha protein",
      HIF1ab = "nuclear HIF1alpha:HIF1beta dimer (HIF1)",
      HIF2ab = "nuclear HIF2alpha:HIF1beta dimer (HIF2)",
      mVEGFa = "VEGFA mRNA"
    )
    Map(
      list,
      analyte = as.list(analyte),
      units = "uM",
      # In vitro cell culture: every state is an intracellular species of
      # the cultured HUVEC.
      specimen = "not applicable",
      verified = TRUE
    )
  })
  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "ktransc_base_mHIF1a",
    "kdeg_mHIF1a",
    "ktransc_base_mHIF2a",
    "kdeg_mHIF2a",
    "kactHtf",
    "kdeg_TF",
    "Ko2",
    "ksynR1",
    "kdeg_R1",
    "ksynR2",
    "kdeg_R2",
    "ktranscHyp",
    "ktranscHyp2",
    "Kh1",
    "Kh2",
    "Kr1",
    "Kr2",
    "Kd1",
    "Kd2",
    "kdeghyp_mHIF1a",
    "kdeghyp_mHIF2a",
    "kform_phd2hif1",
    "delta_p2",
    "kform_phd3hif1",
    "kform_phd3hif2",
    "delta_p3",
    "kdegH1_basal",
    "kdegH2_basal",
    "delta_ox12",
    "delta_ox22",
    "delta_ox23",
    "km_phd2_hif1",
    "km_phd2_hif2",
    "km_phd3_hif2",
    "kox12",
    "kox22",
    "kox23",
    "ktransl_mHIF1",
    "ktransl_mHIF2",
    "k_cytoplasm_nucleus",
    "k_nucleus_cytoplasm",
    "kdim",
    "kr_dim",
    "hif1b_nucleus",
    "kdeg_mVEGFA",
    "kp_mVEGFA",
    "ktransc_mVEGFA",
    "f_active_phd2_hif1",
    "f_active_phd2_hif2",
    "f_active_phd3_hif2"
  )

  population <- list(
    species = "in vitro (HUVEC)",
    n_subjects = NA_integer_,
    n_studies = 7,
    disease_state = paste(
      "Human umbilical vein endothelial cells cultured at normoxia (21% O2)",
      "and exposed to hypoxia (1% O2; 0.2% O2 in one validation set). No",
      "subjects."
    ),
    dose_range = paste(
      "Oxygen 0.5-21% (about 5-209 uM) in the paper's simulations;",
      "calibrated at 21% -> 1% O2 over 0-48 h."
    ),
    notes = paste(
      "Calibrated (particle swarm optimisation, then lsqnonlin refinement of",
      "the most influential parameters, SimBiology R2026a) to digitised",
      "literature time courses in HUVECs at 1% O2: HIF1alpha and HIF2alpha",
      "protein and HIF1A / EPAS1 mRNA (Jaskiewicz 2022, Bartoszewski 2019),",
      "VEGFA mRNA (Bartoszewska 2015), PHD2 and PHD3 protein (Sun 2015);",
      "validated against Tudisco 2014 (VEGFA mRNA), Liang 2019 (HIF1alpha,",
      "HIF2alpha at 0.2% O2) and Yang 2014 (HIF1alpha) (Table S8). 15 of the",
      "46 structurally identifiable parameters were estimated (Table S9);",
      "the rest are fixed. Observables are normalised: HIF proteins and",
      "VEGFA mRNA to their maximum in the window, PHDs and HIF mRNAs to the",
      "normoxic steady state.",
      sep = " "
    )
  )

  ini({
    # Values are the SBML deposit (Data S1) at full precision; the paper
    # prints them rounded in Supplementary Table S4 (pre-fitting values) and
    # Table S7 (the 15 calibrated parameters, 'Local Refinement Value' where
    # one is given, otherwise 'Global Calibration Value'). The 15 calibrated
    # parameters are unfixed; every other value was held constant during
    # calibration (Table S9) and is fixed().

    # --- HIF1A mRNA ---
    ktransc_base_mHIF1a <- 0.0398754852116312; label("Basal transcription rate of HIF1A mRNA (uM/h)") # Table S7 local 0.039875485
    kdeg_mHIF1a <- 0.504957960409923; label("Basal degradation rate of HIF1A mRNA (1/h)") # Table S7 local 0.50495796
    ktranscHyp <- fixed(0.35); label("Hypoxia-induced transcription rate of HIF1A mRNA (uM/h)") # Table S4 0.35
    Kh1 <- fixed(0.05); label("Half-saturation constant of HypoxiaTF on HIF1A mRNA transcription (uM)") # Table S4 0.05
    Kr1 <- fixed(0.22); label("Repression constant of Rep_mHIF1a on HIF1A mRNA transcription (uM)") # Table S4 0.22
    kdeghyp_mHIF1a <- 0.0706401938357966; label("Hypoxia-induced degradation rate of HIF1A mRNA (1/h)") # Table S7 global 0.070640194
    Kd1 <- 0.149999829914135; label("Half-saturation constant of HypoxiaTF on HIF1A mRNA decay (uM)") # Table S7 global 0.14999983

    # --- EPAS1 (HIF2A) mRNA ---
    ktransc_base_mHIF2a <- 0.101065512141173; label("Basal transcription rate of EPAS1 mRNA (uM/h)") # Table S7 local 0.101065512
    kdeg_mHIF2a <- fixed(0.087); label("Basal degradation rate of EPAS1 mRNA (1/h)") # Table S4 0.087
    ktranscHyp2 <- fixed(0.12877273093194); label("Hypoxia-induced transcription rate of EPAS1 mRNA (uM/h)") # Table S4 0.129
    Kh2 <- fixed(0.15); label("Half-saturation constant of HypoxiaTF on EPAS1 mRNA transcription (uM)") # Table S4 0.15
    Kr2 <- fixed(0.15); label("Regulation constant of Reg_mHIF2a on EPAS1 mRNA transcription (uM)") # Table S4 0.15
    kdeghyp_mHIF2a <- fixed(0.0436557593363075); label("Hypoxia-induced degradation rate of EPAS1 mRNA (1/h)") # Table S4 0.044
    Kd2 <- 0.0155022061833874; label("Half-saturation constant of HypoxiaTF on EPAS1 mRNA decay (uM)") # Table S7 global 0.015502206

    # --- Generic hypoxia-responsive regulators ---
    kactHtf <- 1.08354003569811; label("Maximal formation rate of HypoxiaTF (uM/h)") # Table S7 local 1.083540036
    kdeg_TF <- 0.541777977126561; label("Degradation rate of HypoxiaTF (1/h)") # Table S7 global 0.541777977
    Ko2 <- 5.00000151958737; label("Oxygen half-inhibition constant of HypoxiaTF formation (uM)") # Table S7 global 5.00000152
    ksynR1 <- fixed(1.08442462264351); label("Synthesis rate constant of Rep_mHIF1a per unit HypoxiaTF (1/h)") # Table S4 1.084
    kdeg_R1 <- fixed(0.4); label("Degradation rate of Rep_mHIF1a (1/h)") # Table S4 0.4
    ksynR2 <- fixed(0.203531894626196); label("Synthesis rate constant of Reg_mHIF2a per unit HypoxiaTF (1/h)") # Table S4 0.204
    kdeg_R2 <- fixed(0.05); label("Degradation rate of Reg_mHIF2a (1/h)") # Table S4 0.05

    # --- PHD2 / PHD3 ---
    kform_phd2hif1 <- 0.9; label("PHD2 production rate constant per unit HIF1 dimer (1/h)") # Table S7 global 0.9
    delta_p2 <- fixed(0.036); label("Degradation rate of PHD2 (1/h)") # Table S4 0.036
    kform_phd3hif1 <- fixed(0.025); label("PHD3 production rate constant per unit HIF1 dimer (1/h)") # Table S4 0.025
    kform_phd3hif2 <- fixed(0.177648723953531); label("PHD3 production rate constant per unit HIF2 dimer (1/h)") # Table S4 0.178
    delta_p3 <- 0.0436403432283699; label("Degradation rate of PHD3 (1/h)") # Table S7 global 0.043640343

    # --- HIFalpha proteins ---
    ktransl_mHIF1 <- 0.0155392832203648; label("Translation rate constant of HIF1alpha protein (1/h)") # Table S7 local 0.015539283
    ktransl_mHIF2 <- 0.089999999999997; label("Translation rate constant of HIF2alpha protein (1/h)") # Table S7 local 0.09
    kdegH1_basal <- fixed(0.07); label("Basal degradation rate of HIF1alpha protein (1/h)") # Table S4 0.07
    kdegH2_basal <- fixed(0.06); label("Basal degradation rate of HIF2alpha protein (1/h)") # Table S4 0.06
    delta_ox12 <- fixed(100); label("Maximal PHD2-mediated degradation rate constant of HIF1alpha (1/h)") # Table S4 100; Methods: fixed, excluded from calibration
    delta_ox22 <- fixed(100); label("Maximal PHD2-mediated degradation rate constant of HIF2alpha (1/h)") # Table S4 100
    delta_ox23 <- fixed(300); label("Maximal PHD3-mediated degradation rate constant of HIF2alpha (1/h)") # Table S4 300
    km_phd2_hif1 <- fixed(0.05); label("Michaelis constant of the PHD2-HIF1alpha reaction (uM)") # Table S4 'k12' 0.05
    km_phd2_hif2 <- fixed(0.08); label("Michaelis constant of the PHD2-HIF2alpha reaction (uM)") # Table S4 'k22' 0.08
    km_phd3_hif2 <- fixed(5); label("Michaelis constant of the PHD3-HIF2alpha reaction (uM)") # Table S4 'k23' 5
    kox12 <- fixed(100); label("Oxygen half-saturation constant of the PHD2-HIF1alpha reaction (uM)") # Table S4 100
    kox22 <- fixed(50); label("Oxygen half-saturation constant of the PHD2-HIF2alpha reaction (uM)") # Table S4 50
    kox23 <- fixed(15); label("Oxygen half-saturation constant of the PHD3-HIF2alpha reaction (uM)") # Table S4 15
    f_active_phd2_hif1 <- fixed(1); label("Fraction of PHD2 activity toward HIF1alpha remaining, 1 = no inhibition (fraction)") # Methods 'PHD activity inhibition simulations' 'deact_PHD2hif1'; SBML 1
    f_active_phd2_hif2 <- fixed(1); label("Fraction of PHD2 activity toward HIF2alpha remaining, 1 = no inhibition (fraction)") # Methods 'deact_PHD2hif2'; SBML 1
    f_active_phd3_hif2 <- fixed(1); label("Fraction of PHD3 activity toward HIF2alpha remaining, 1 = no inhibition (fraction)") # Methods 'deactPHD3hif2'; SBML 1

    # --- Nuclear shuttling and dimerisation ---
    k_cytoplasm_nucleus <- 0.314453306861707; label("Nuclear import rate of HIFalpha proteins (1/h)") # Table S7 'kint' local 0.314453307
    k_nucleus_cytoplasm <- fixed(1.08); label("Nuclear export rate of HIFalpha proteins (1/h)") # Table S4 'kext' 1.08
    kdim <- fixed(0.36); label("HIFalpha:HIF1beta association rate constant (1/(uM*h))") # Table S4 0.36
    kr_dim <- fixed(0.600000000002774); label("HIFalpha:HIF1beta dissociation rate (1/h)") # Table S4 0.6
    hif1b_nucleus <- fixed(0.1); label("Nuclear HIF1beta, constant (uM)") # SBML species HIF1b_n initialAmount 0.1, constant; Methods: HIF1beta assumed constant

    # --- VEGFA mRNA ---
    ktransc_mVEGFA <- fixed(0.5); label("Maximal transcription rate of VEGFA mRNA (uM/h)") # Table S4 0.5
    kp_mVEGFA <- 0.030000000000001; label("Half-saturation constant of HIF1 and HIF2 on VEGFA mRNA transcription (uM)") # Table S7 local 0.03
    kdeg_mVEGFA <- fixed(0.6); label("Degradation rate of VEGFA mRNA (1/h)") # Table S4 0.6
  })
  model({
    # Medium oxygen concentration (uM), the model input.
    O2 <- STIM_OXYGEN_UM

    # Saturable regulator terms (Supplementary Tables S5 / S6; SBML
    # Reaction_2, 11, 12, 14).
    tf_decay1 <- HypoxiaTF / (Kd1 + HypoxiaTF)
    tf_decay2 <- HypoxiaTF / (Kd2 + HypoxiaTF)
    tf_transc1 <- HypoxiaTF / (Kh1 + HypoxiaTF) / (1 + Rep_mHIF1a / Kr1)
    tf_transc2 <- HypoxiaTF / (Kh2 + HypoxiaTF) / (1 + Reg_mHIF2a / Kr2)

    # Oxygen-dependent PHD-mediated HIFalpha degradation fluxes (uM/h;
    # SBML Reaction_29, 31, 20).
    deg_phd2_hif1 <- f_active_phd2_hif1 * delta_ox12 * O2 / (O2 + kox12) *
      HIF1a / (km_phd2_hif1 + HIF1a) * PHD2
    deg_phd2_hif2 <- f_active_phd2_hif2 * delta_ox22 * O2 / (O2 + kox22) *
      HIF2a / (km_phd2_hif2 + HIF2a) * PHD2
    deg_phd3_hif2 <- f_active_phd3_hif2 * delta_ox23 * O2 / (O2 + kox23) *
      HIF2a / (km_phd3_hif2 + HIF2a) * PHD3

    # Reversible nuclear shuttling and dimerisation fluxes (uM/h; SBML
    # Reaction_23 to 26). HIF1beta is constant and is not consumed.
    shuttle1 <- k_cytoplasm_nucleus * HIF1a - k_nucleus_cytoplasm * HIF1a_n
    shuttle2 <- k_cytoplasm_nucleus * HIF2a - k_nucleus_cytoplasm * HIF2a_n
    dimer1 <- kdim * HIF1a_n * hif1b_nucleus - kr_dim * HIF1ab
    dimer2 <- kdim * HIF2a_n * hif1b_nucleus - kr_dim * HIF2ab

    d/dt(mHIF1a) <- ktransc_base_mHIF1a - kdeghyp_mHIF1a * mHIF1a * tf_decay1 +
      ktranscHyp * tf_transc1 - kdeg_mHIF1a * mHIF1a
    d/dt(mHIF2a) <- ktransc_base_mHIF2a - kdeg_mHIF2a * mHIF2a +
      ktranscHyp2 * tf_transc2 - kdeghyp_mHIF2a * mHIF2a * tf_decay2
    d/dt(Rep_mHIF1a) <- ksynR1 * HypoxiaTF - kdeg_R1 * Rep_mHIF1a
    d/dt(Reg_mHIF2a) <- ksynR2 * HypoxiaTF - kdeg_R2 * Reg_mHIF2a
    d/dt(HypoxiaTF) <- kactHtf * Ko2 / (Ko2 + O2) - kdeg_TF * HypoxiaTF
    d/dt(PHD2) <- kform_phd2hif1 * HIF1ab - delta_p2 * PHD2
    d/dt(PHD3) <- kform_phd3hif1 * HIF1ab + kform_phd3hif2 * HIF2ab - delta_p3 * PHD3
    d/dt(HIF1a) <- -kdegH1_basal * HIF1a + ktransl_mHIF1 * mHIF1a - shuttle1 -
      deg_phd2_hif1
    d/dt(HIF2a) <- -deg_phd3_hif2 + ktransl_mHIF2 * mHIF2a - shuttle2 -
      kdegH2_basal * HIF2a - deg_phd2_hif2
    d/dt(HIF1a_n) <- shuttle1 - dimer1
    d/dt(HIF2a_n) <- shuttle2 - dimer2
    d/dt(HIF1ab) <- dimer1
    d/dt(HIF2ab) <- dimer2
    d/dt(mVEGFa) <- -kdeg_mVEGFA * mVEGFa + ktransc_mVEGFA *
      HIF1ab / (HIF1ab + kp_mVEGFA) * HIF2ab / (HIF2ab + kp_mVEGFA)
  })
}
