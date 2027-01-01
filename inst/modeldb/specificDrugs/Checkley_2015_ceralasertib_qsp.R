Checkley_2015_ceralasertib_qsp <- function() {
  description <- paste(
    "QSP. In vitro (LoVo colorectal carcinoma cell line). Checkley 2015",
    "mechanistic cell-cycle model of the ATR inhibitor ceralasertib",
    "(AZD6738), with optional ionizing radiation (IR). A population of",
    "cells moves through G1, (undamaged) S and G2/M phases. Replication",
    "stress sends a fraction of G1 cells into a parallel 'S damaged' phase",
    "(the gamma-H2AX-positive state); ATR-mediated repair returns damaged",
    "cells to S and is inhibited by free-ATR depletion when drug binds ATR,",
    "so prolonged damage drives cells into apoptosis. IR instantaneously",
    "places cells into IR-damaged copies of each phase (dosed into the",
    "*_ir compartments) that either repair back into the cycle or undergo",
    "IR-apoptosis. Drug (ceralasertib) binds ATR by reversible mass action;",
    "in vitro the exposure concentration is held constant. Deterministic",
    "typical-value model (no IIV, no residual error). Cell states are cell",
    "counts (normalised seed density); ATR species are in umol/L; drug is",
    "the in vitro exposure concentration in umol/L. Time in hours. The in",
    "vivo tumour-growth extension (proliferating-shell / quiescent-core)",
    "reuses the Evans 2014 structural model and is not included here (see",
    "the vignette)."
  )
  reference <- paste(
    "Checkley S, MacCallum L, Yates J, Jasper P, Luo H, Tolsma J, Bendtsen C.",
    "(2015). Bridging the gap between in vitro and in vivo: Dose and schedule",
    "predictions for the ATR inhibitor AZD6738. Sci Rep 5:13545.",
    "doi:10.1038/srep13545. Corrigendum Sci Rep 6:16545 (2016),",
    "doi:10.1038/srep16545 (adds parameter k6 to Supplementary Table 2 and",
    "deposits the model source code). Structure, the corrected parameter",
    "table and the in vitro initial conditions follow the authors' deposited",
    "MATLAB code (ATR_model.m / ATR_simulation.m) and Supplementary",
    "Information equations 1-14; cell-cycle phase fractions follow Shi 2008",
    "(LoVo, doi:10.1016/j.cbi.2008.05.008)."
  )
  vignette <- "Checkley_2015_ceralasertib"

  # Ceralasertib (AZD6738) exposure enters the constant-exposure `atri`
  # compartment; in vitro the concentration is held constant (the model fixes
  # d/dt(atri) = 0) and a wash-out is a negative bolus into `atri` (vignette).
  # IR is simulated by instantaneously placing cells into the IR-damaged
  # phases: dose into the *_ir compartments (Methods; Supp Table 1).
  dosing <- c("atri", "g1_ir", "s_ir", "s_damaged_ir", "g2m_ir")

  # Mechanistic cell-cycle states of the Checkley 2015 model; none has a
  # canonical analogue in the compartment register. Mapping to the paper /
  # deposited code: g1=G1, s_phase=S (undamaged), s_damaged=Sd (nDD, the
  # S-damaged / gamma-H2AX+ phase), g2m=G2, apoptosis=apoptosis;
  # *_ir = IR-damaged copy of each phase (G1_IR, S_IR, nDD_IR=s_damaged_ir,
  # G2_IR), apoptosis_ir=apop_IR; atr_free=free ATR, atr_bound=ATR_ATRi
  # (drug-bound ATR), atri=ceralasertib exposure concentration.
  paper_specific_compartments <- c(
    "g1",
    "s_phase",
    "s_damaged",
    "g2m",
    "apoptosis",
    "g1_ir",
    "s_ir",
    "s_damaged_ir",
    "g2m_ir",
    "apoptosis_ir",
    "atr_unbound",
    "atr_bound",
    "atri"
  )

  # Cell-cycle rate constants, the ATR-repair Hill term, the drug-binding
  # constants, the IR repair/apoptosis rates, the gamma-H2AX scaling factor and
  # the in vitro initial-condition inputs are all specific to this publication.
  # kon / koff are canonical binding constants and are not declared here.
  paper_specific_parameters <- c(
    "k_g1exit",
    "fr_damage",
    "k_repair",
    "k_apop",
    "k_mitosis",
    "k_s_to_g2",
    "atr_half",
    "sf_gh2ax_pan_invitro",
    "k_ir_repair",
    "k_ir_apop",
    "cellseed"
  )

  units <- list(
    time = "h",
    dosing = "umol/L",
    concentration = "umol/L"
  )

  compartmentData <- list(
    g1 = list(analyte = "cells in G1 phase", units = "cell count", specimen = "culture medium", verified = TRUE),
    s_phase = list(
      analyte = "cells in undamaged S phase",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    s_damaged = list(
      analyte = "cells in damaged S phase (gamma-H2AX positive)",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    g2m = list(analyte = "cells in G2/M phase", units = "cell count", specimen = "culture medium", verified = TRUE),
    apoptosis = list(
      analyte = "cells removed by replication-stress apoptosis",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    g1_ir = list(analyte = "IR-damaged G1 cells", units = "cell count", specimen = "culture medium", verified = TRUE),
    s_ir = list(
      analyte = "IR-damaged undamaged-S cells",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    s_damaged_ir = list(
      analyte = "IR-damaged damaged-S cells",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    g2m_ir = list(
      analyte = "IR-damaged G2/M cells",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    apoptosis_ir = list(
      analyte = "cells removed by IR apoptosis",
      units = "cell count",
      specimen = "culture medium",
      verified = TRUE
    ),
    atr_unbound = list(analyte = "free ATR", units = "umol/L", specimen = "culture medium", verified = TRUE),
    atr_bound = list(
      analyte = "ceralasertib-bound ATR",
      units = "umol/L",
      specimen = "culture medium",
      verified = TRUE
    ),
    atri = list(
      analyte = "ceralasertib exposure concentration",
      units = "umol/L",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (LoVo colorectal carcinoma cell line; ATM-deficient via MRE11 mutation)",
    n_subjects = "Deterministic typical-value model; no individuals. Calibrated to high-content in vitro assays (gamma-H2AX and total cell count), 6 replicates per concentration (Checkley 2015 Figures 2-4).",
    disease_state = "ATM-pathway-deficient colorectal adenocarcinoma cell line (LoVo)",
    dose_range = "Ceralasertib (AZD6738) 0.3-30 umol/L constant exposure; +/- 2 Gy ionizing radiation",
    regions = "AstraZeneca, Alderley Park, UK (model development)",
    notes = paste(
      "Cell-cycle phase fractions at seeding (G1 0.47, total S 0.32, damaged S",
      "0.0184, G2/M 0.21) are from Shi 2008 for untreated LoVo cells. The",
      "normalised seed density (1100 cell-count units) and all rate constants",
      "follow the authors' deposited MATLAB code and the corrected Supplementary",
      "Table 2. gamma-H2AX signal is the damaged-S fraction scaled by zpan;",
      "the in vitro scaling factor zpan = 2.95487 is used here. Supplementary",
      "Table 2 reports an in vivo scaling factor z = 0.906667 for the xenograft",
      "layer, which is not part of this in vitro model."
    )
  )

  ini({
    # ==================================================================
    # Cell-cycle rate constants (1/h). Checkley 2015 Supplementary Table 2
    # (corrected by the 2016 corrigendum) and the deposited ATR_simulation.m.
    # ==================================================================
    hill_repair <- fixed(2.60217)
    label("Hill coefficient of the ATR-repair inhibition term; paper 'h' (unitless)") # Supp Table 2 'h' = 2.60217
    k_g1exit <- fixed(0.0811185)
    label("G1 exit rate; paper 'k1' (1/h)") # Supp Table 2 'k1' = 0.0811185 1/h
    fr_damage <- fixed(0.757926)
    label("Fraction of G1 exit entering the damaged S phase; paper 'k2' (fraction)") # Supp Table 2 'k2' = 0.757926
    k_repair <- fixed(1766.78)
    label("Damaged-S repair rate, inhibited by ATR binding; paper 'k3' (1/h)") # Supp Table 2 'k3' = 1766.78 1/h
    k_apop <- fixed(0.130153)
    label("Damaged-S apoptosis rate; paper 'k4' (1/h)") # Supp Table 2 'k4' = 0.130153 1/h
    k_mitosis <- fixed(0.110204)
    label("G2/M mitosis rate, each division yields 2 G1; paper 'k5' (1/h)") # Supp Table 2 'k5' = 0.110204 1/h
    k_s_to_g2 <- fixed(0.0903928)
    label("S to G2/M transition rate; paper 'k6', added by the 2016 corrigendum (1/h)") # Supp Table 2 'k6' = 0.0903928 1/h
    atr_half <- fixed(0.153196)
    label("Free-ATR level at half-maximal repair; paper 'ki' (umol/L)") # Supp Table 2 'ki' = 0.153196

    # ==================================================================
    # gamma-H2AX scaling and drug-ATR binding.
    # ==================================================================
    sf_gh2ax_pan_invitro <- fixed(2.95487)
    label("gamma-H2AX pan-nuclear scaling factor, in vitro; paper 'z in vitro' (unitless)") # Supp Table 2 'z (in vitro)' = 2.95487
    kon <- fixed(0.117798)
    label("ATR + ceralasertib association rate; paper 'kon' (1/h)") # Supp Table 2 'kon' = 0.117798 1/h
    koff <- fixed(0.0290027)
    label("ATR-ceralasertib dissociation rate; paper 'koff' (1/h)") # Supp Table 2 'koff' = 0.0290027 1/h

    # ==================================================================
    # Ionizing-radiation damage repair and apoptosis (1/h).
    # ==================================================================
    k_ir_repair <- fixed(0.018)
    label("IR-damage repair rate; paper 'kIRrepair' (1/h)") # Supp Table 2 'kIRrepair' = 0.018 1/h
    k_ir_apop <- fixed(0.039)
    label("IR-damage apoptosis rate; paper 'kIRapop' (1/h)") # Supp Table 2 'kIRapop' = 0.039 1/h

    # ==================================================================
    # In vitro initial conditions. Phase fractions from Shi 2008 (LoVo);
    # seed density and free-ATR level from ATR_simulation.m.
    # ==================================================================
    cellseed <- fixed(1100)
    label("Normalised total cell seed density (count)") # ATR_simulation.m seed density = 1100
    frac_g1 <- fixed(0.47)
    label("Fraction of cells in G1 at seeding (fraction)") # Supp Table 1 / Shi 2008 'fraction of cells in G1' = 0.47
    frac_g2 <- fixed(0.21)
    label("Fraction of cells in G2/M at seeding (fraction)") # Supp Table 1 / Shi 2008 'fraction of cells in G2/M' = 0.21
    frac_stot <- fixed(0.32)
    label("Total fraction of cells in S, undamaged plus damaged, at seeding (fraction)") # Supp Table 1 / Shi 2008 'total S' = 0.32
    frac_sd <- fixed(0.0184)
    label("Fraction of cells in damaged S at seeding (fraction)") # Supp Table 1 / Shi 2008 'fraction of cells in Sd' = 0.0184
    rbase_atr_unbound <- fixed(0.01)
    label("Initial free-ATR level (umol/L)") # Supp Table 1 / ATR_simulation.m initial ATR = 0.01 umol/L
  })
  model({
    # Free-ATR repair-competence term: full repair when ATR is abundant,
    # inhibited to zero as drug binding depletes free ATR (Supp eq 2-3).
    repair_active <- 1 - 1 / (1 + (atr_unbound / atr_half)^hill_repair)

    # --- Undamaged cell cycle (Supp eq 1, 2, 4; the deposited code uses the
    #     S->G2/M rate in the dS/dt loss term, correcting the printed '-k5*S'
    #     in Supp eq 2). ---
    d/dt(g1) <- 2 * k_mitosis * g2m - k_g1exit * fr_damage * g1 -
      k_g1exit * (1 - fr_damage) * g1 + 2 * k_ir_repair * g2m_ir
    d/dt(s_phase) <- k_g1exit * (1 - fr_damage) * g1 + k_repair * s_damaged * repair_active -
      k_s_to_g2 * s_phase + (1 - fr_damage) * k_ir_repair * g1_ir
    d/dt(s_damaged) <- k_g1exit * fr_damage * g1 - k_apop * s_damaged -
      k_repair * s_damaged * repair_active + fr_damage * k_ir_repair * g1_ir
    d/dt(g2m) <- k_s_to_g2 * s_phase - k_mitosis * g2m +
      k_ir_repair * s_ir + k_ir_repair * s_damaged_ir
    d/dt(apoptosis) <- k_apop * s_damaged

    # --- IR-damaged phases: repair back into the cycle or IR-apoptosis
    #     (Supp eq 6-10). Populated by dosing cells into the *_ir states. ---
    d/dt(g1_ir) <- -k_ir_repair * g1_ir - k_ir_apop * g1_ir
    d/dt(s_damaged_ir) <- -k_ir_repair * s_damaged_ir - k_ir_apop * s_damaged_ir
    d/dt(s_ir) <- -k_ir_repair * s_ir - k_ir_apop * s_ir
    d/dt(g2m_ir) <- -k_ir_repair * g2m_ir - k_ir_apop * g2m_ir
    d/dt(apoptosis_ir) <- k_ir_apop * (g1_ir + s_damaged_ir + s_ir + g2m_ir)

    # --- Reversible drug-ATR binding, mass action (Supp eq 11-12 / eq 50-51;
    #     in vitro the drug exposure `atri` is constant). ---
    d/dt(atr_unbound) <- koff * atr_bound - kon * atr_unbound * atri
    d/dt(atr_bound) <- kon * atr_unbound * atri - koff * atr_bound
    d/dt(atri) <- 0

    # --- Initial conditions (ATR_simulation.m). ---
    g1(0) <- frac_g1 * cellseed
    g2m(0) <- frac_g2 * cellseed
    s_phase(0) <- (frac_stot - frac_sd) * cellseed
    s_damaged(0) <- frac_sd * cellseed
    atr_unbound(0) <- rbase_atr_unbound

    # --- Outputs. ---
    # Total viable cells (Supp eq 13, extended to the IR-damaged phases as in
    # ATR_simulation.m totalcells).
    totalcells <- g1 + s_phase + s_damaged + g2m +
      g1_ir + s_ir + s_damaged_ir + g2m_ir
    # gamma-H2AX positive (%): the damaged-S fraction scaled by zpan (pan-
    # nuclear signal, Supp eq 14) plus the IR-foci fraction (ATR_simulation.m
    # yH2AXfoci); for monotherapy the IR phases are zero and only the pan term
    # contributes.
    gh2ax_pan <- (s_damaged + s_damaged_ir) / totalcells * 100 * sf_gh2ax_pan_invitro
    gh2ax_foci <- (g1_ir + s_damaged_ir + s_ir + g2m_ir) / totalcells * 100
    gh2ax <- gh2ax_pan + gh2ax_foci
  })
}
