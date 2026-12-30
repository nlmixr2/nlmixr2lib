Wang_2015_adenovirusVaccine_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Wang 2015 multi-scale impulsive-ODE model of",
    "the cytotoxic CD8+ T cell response to an adenovirus-vectored tumor-antigen",
    "vaccine (rHuAd5-hDCT) and the subsequent control of B16F10 melanoma growth.",
    "Nine mechanistic states across three physiological compartments (lymph",
    "node, blood, tumor microenvironment): naive CD8+ T cells (tn), effector",
    "CD8+ T cells in lymph node (te1), blood (te2) and tumor (te3), the",
    "adenovirus-induced antigen (lv), MHC class I positive and negative tumor",
    "cells (cpos, cneg) and the tumor cytokines interferon-gamma (ifng) and",
    "tumor necrosis factor-alpha (tnfa). Vaccination enters as an impulsive",
    "bolus into the lv state. The model was calibrated against published",
    "B16F10 experimental data (Yang and McGray) with a genetic algorithm.",
    "Deterministic mechanism model: the authors reported no inter-subject",
    "variability and no residual-error magnitude, so no etas and no error",
    "model are encoded and the states are observed directly. Two quantities",
    "the ODEs need but the paper does not print numerically -- the small-volume",
    "regularizer epsilon and the observation-scaling constant beta1's exact",
    "equation -- are handled as described in the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Wang J, Zhang L, Jing C, Ye G, Wu H, Miao H, Wu Y, Zhou X (2015).",
    "CD8(+) T cell response to adenovirus vaccination and subsequent",
    "suppression of tumor growth: modeling, simulation and analysis.",
    "BMC Syst Biol 9:27. doi:10.1186/s12918-015-0168-9. PMCID: PMC4458046.",
    "Calibrated parameter values from Table 1; model equations from Results",
    "equations (1)-(10); fixed physiological constants, initial conditions and",
    "the first vaccination dose from the 'Model calibration' section text.",
    sep = " "
  )
  vignette <- "Wang_2015_adenovirusVaccine_mouse_qsp"

  # Nine paper-mechanistic immunological / tumor-cell / cytokine states; none
  # maps onto a canonical PK compartment role. Names are lower-case forms of
  # the paper's state symbols (TN -> tn, T_E1 -> te1, LV -> lv, C_MHCI+ ->
  # cpos, C_MHCI- -> cneg, IFNgamma -> ifng, TNFalpha -> tnfa).
  paper_specific_compartments <- c(
    "tn",
    "te1",
    "lv",
    "te2",
    "cpos",
    "cneg",
    "te3",
    "ifng",
    "tnfa"
  )

  # Adenovirus vaccination enters as an impulsive bolus into the lv state
  # (Results eq. (10): Delta LV(t) = LV_k at t = t_k). Declaring it here
  # exempts lv (whose d/dt has only the -kd2*lv decay term and a zero initial
  # condition) from the dead-state check and tells buildModelDb()'s solve
  # probe which state to dose.
  dosing <- "lv"

  paper_specific_parameters <- c(
    "kdeath_tn",
    "kdeg_lv",
    "kdeath_tumor",
    "kdeath_te3",
    "kdeg_tnfa",
    "kgrow_te1",
    "kgrow_tumor",
    "k_te2_te3",
    "k_te3_te2",
    "k_tn_te1",
    "k_cneg_cpos",
    "kkill_cpos",
    "alpha_sat",
    "ksyn_tnfa_constitutive",
    "ksyn_ifng",
    "ksyn_tnfa_autocrine",
    "k_crowding_cneg",
    "volb",
    "st",
    "vi",
    "k_te1_te2",
    "k_te2_te1",
    "sf_tcr_expression"
  )

  units <- list(
    time = "day",
    dosing = "RLU/mm^3 (adenovirus antigen, impulsive vaccination into lv)",
    concentration = paste(
      "cells/mm^3 (tn, te1, te2, te3), RLU/mm^3 (lv), cell number (cpos, cneg),",
      "moles/mm^3 (ifng, tnfa); derived tumor_vol in mm^3",
      sep = " "
    )
  )

  covariateData <- list()

  # Issue #482: what each ODE state holds, its amount units, and the
  # biological matrix. Verified against the Results state-variable
  # descriptions, Table 1 units and Fig. 1/Fig. 2. "not applicable" is used
  # for the latent antigen and cytokine pools that are not sampled matrices.
  compartmentData <- list(
    tn = list(
      analyte = "naive CD8+ T cells (tumor-antigen-specific clone)",
      units = "cells/mm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    te1 = list(
      analyte = "effector CD8+ T cells in the draining lymph node",
      units = "cells/mm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    lv = list(
      analyte = "adenovirus-induced tumor-antigen expression",
      units = "RLU/mm^3",
      specimen = "administration site",
      verified = TRUE
    ),
    te2 = list(
      analyte = "effector CD8+ T cells in blood",
      units = "cells/mm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    cpos = list(
      analyte = "MHC class I positive B16F10 tumor cells",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    cneg = list(
      analyte = "MHC class I negative B16F10 tumor cells",
      units = "cell",
      specimen = "tissue",
      verified = TRUE
    ),
    te3 = list(
      analyte = "effector CD8+ T cells in the tumor microenvironment",
      units = "cells/mm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    ifng = list(
      analyte = "interferon-gamma in the tumor microenvironment",
      units = "moles/mm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    tnfa = list(
      analyte = "tumor necrosis factor-alpha in the tumor microenvironment",
      units = "moles/mm^3",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57BL/6, B16F10 transplantable melanoma)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "B16F10 syngeneic transplantable mouse model of metastatic melanoma.",
      "2 x 10^6 tumor cells implanted on day 0; adenovirus-vectored",
      "tumor-antigen vaccine (rHuAd5-hDCT) administered on day 5.",
      sep = " "
    ),
    dose_range = paste(
      "First vaccination 1.100 x 10^6 RLU/mm^3 adenovirus antigen on day 5;",
      "multiple-vaccination scenarios explore 1e6 to 1e10 RLU/mm^3 every 5-30",
      "days.",
      sep = " "
    ),
    notes = paste(
      "Not an individual-level fit. Parameters were calibrated by a genetic",
      "algorithm against pooled B16F10 experimental data digitized from Yang",
      "2013 (lymph-node and blood CD8+ T cells, adenovirus antigen) and McGray",
      "2014 (tumor-infiltrating CD8+ T cells, tumor volume, IFN-gamma and",
      "TNF-alpha gene expression); 93 data points, 27 parameters. No per-animal",
      "demographics and no inter-subject variability were reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Wang 2015 Table 1: 27 genetic-algorithm-calibrated parameters. Time is
    # in DAYS. All parameters are fixed() -- they are point estimates from a
    # deterministic calibration with no reported uncertainty usable as an
    # estimation prior and no IIV.
    #
    # The paper's Greek saturation constant alpha is renamed alpha_sat here to
    # avoid collision with the canonical disposition-hybrid parameter alpha;
    # every other name is the Table 1 symbol verbatim.
    # =====================================================================

    # --- Natural death / degradation rate constants (Table 1, "day^-1") ---
    kdeath_tn <- fixed(3.809e-3); label("Naive CD8+ T cell natural death rate constant (1/day)")       # Table 1 k_d1 = 3.809e-3
    kdeg_lv <- fixed(0.364)   ; label("Adenovirus antigen natural death rate constant (1/day)")      # Table 1 k_d2 = 0.364
    kdeath_te2 <- fixed(1.80e-2) ; label("Blood effector T cell natural death rate constant (1/day)")   # Table 1 k_d3 = 1.80e-2
    kdeath_tumor <- fixed(2.08e-6) ; label("Tumor cell natural death rate constant (1/day)")              # Table 1 k_d4 = 2.08e-6
    kdeath_te3 <- fixed(0.800)   ; label("Tumor effector T cell natural death rate constant (1/day)")   # Table 1 k_d5 = 0.800
    kdeg_ifng <- fixed(0.082)   ; label("Interferon-gamma natural degradation rate constant (1/day)")  # Table 1 k_d6 = 0.082
    kdeg_tnfa <- fixed(3.10e-6) ; label("TNF-alpha natural degradation rate constant (1/day)")         # Table 1 k_d7 = 3.10e-6

    # --- Proliferation rate constants (Table 1, "day^-1") ---
    kgrow_te1 <- fixed(12.017)  ; label("Lymph-node effector T cell proliferation rate constant from vaccination (1/day)") # Table 1 k_p1 = 12.017
    kgrow_tumor <- fixed(0.5)     ; label("Tumor cell proliferation rate constant (1/day)")              # Table 1 k_p2 = 0.5
    kgrow_te3 <- fixed(5.73e-6) ; label("Tumor effector T cell proliferation rate constant from tumor growth (1/day)") # Table 1 k_p3 = 5.73e-6

    # --- T cell inter-compartment flow rate constants (Table 1, "day^-1") ---
    k_te1_te2 <- fixed(5.706)   ; label("Effector T cell flow, lymph node to blood (1/day)")           # Table 1 a_12 = 5.706
    k_te2_te1 <- fixed(3.540e-3); label("Effector T cell flow, blood to lymph node (1/day)")           # Table 1 a_21 = 3.540e-3
    k_te2_te3 <- fixed(5.546e-2); label("Effector T cell flow, blood to tumor (1/day)")                # Table 1 a_23 = 5.546e-2
    k_te3_te2 <- fixed(6.89e-18); label("Effector T cell flow, tumor to blood (1/day)")                # Table 1 a_32 = 6.89e-18

    # --- Production / transfer rate constants ---
    ksyn_tn <- fixed(2.719e-4) ; label("Naive T cell natural production rate (cells/mm^3/day)")       # Table 1 c_1 = 2.719e-4
    k_tn_te1 <- fixed(0.5263)   ; label("Naive T cell to lymph-node effector transfer rate constant (1/day)") # Table 1 c_2 = 0.5263
    k_cneg_cpos <- fixed(0.8759)   ; label("MHC I negative to positive tumor cell transfer rate constant (1/day)") # Table 1 c_3 = 0.8759
    kkill_cpos <- fixed(2.49e-13) ; label("MHC I positive tumor death rate from tumor effector lysis (mm^3/day)") # Table 1 c_4 = 2.49e-13

    # --- Saturation constants ---
    alpha_sat <- fixed(6.520e10); label("Lymph-node effector T cell saturation constant ((cells/mm^3)^2)") # Table 1 alpha = 6.520e10
    ec50_ifng  <- fixed(3.69e-9) ; label("Interferon-gamma saturation constant (mol/mm^3)")           # Table 1 k_1 = 3.69e-9
    ec50_tnfa  <- fixed(6.924e6) ; label("TNF-alpha saturation constant (mol/mm^3)")                  # Table 1 k_2 = 6.924e6
    km_adenovirus_antigen <- fixed(2.905e3); label("Adenovirus antigen saturation constant, RLU per mm^3 (1/mm^3)")          # Table 1 gamma = 2.905e3

    # --- Cytokine production rate constants ---
    ksyn_tnfa_constitutive  <- fixed(2.634e-4); label("Constitutive TNF-alpha production rate constant (mol/day/cell)") # Table 1 k_3 = 2.634e-4
    ksyn_ifng <- fixed(7.295e8) ; label("Cellular interferon-gamma production rate constant (mol/day/cell)") # Table 1 k_c1 = 7.295e8
    ksyn_tnfa_autocrine <- fixed(9.939e8) ; label("Autocrine TNF-alpha production rate constant (mol/day/cell)") # Table 1 k_c2 = 9.939e8

    # --- Tumor logistic-growth / gene-expression constants ---
    k_crowding_cneg <- fixed(3.34e-10) ; label("Tumor logistic-growth constant, (k_p2 - k_d4) / carrying capacity (1/cell/day)") # Table 1 r_2 = 3.34e-10
    sf_tcr_expression <- fixed(8.79e-6); label("Proportionality constant for TCR-alpha gene expression, arbitrary units (unitless)") # Table 1 beta_1 = 8.79e-6

    # =====================================================================
    # Fixed physiological constants (Results text, NOT Table 1).
    # =====================================================================
    volb  <- fixed(1.4e3) ; label("Blood compartment volume (mm^3)")   # Results: Vol_b = 1.4e3 mm^3 (ref 39)
    v_lymph_node <- fixed(0.25)  ; label("Lymph-node compartment volume (mm^3)") # Results: Vol_ln = 0.25 mm^3 (ref 40)
    st    <- fixed(6e-7)  ; label("Average size of a B16F10 tumor cell (mm^3)") # Results: s_t = 6e-7 mm^3 (ref 41)
    vi    <- fixed(1e-7)  ; label("Average size of a T effector cell (mm^3)")   # Results: V_i = 1e-7 mm^3 (ref 42)
    # Small-volume regularizer epsilon. The paper describes it only as "a
    # small positive constant" and uses epsilon ~= 0 in the stability
    # analysis; it prints no numeric value. It guards the tumor-fraction
    # denominators (epsilon + C) and the tumor volume (Vol_t = epsilon + s_t*C
    # + V_i*te3) against division by zero when the tumor is eliminated. In the
    # calibrated single-vaccination simulation the tumor never approaches
    # zero, so epsilon is numerically inert; it is fixed here at a value far
    # below the operative cell / volume magnitudes. See vignette Errata.
    eps   <- fixed(1e-6)  ; label("Small-volume regularizer epsilon, guards the cells and mm^3 denominators (not stated)") # Results: epsilon "a small positive constant", epsilon ~= 0; value assumed (see Errata)
  })

  model({
    # ===================================================================
    # Composite tumor burden and compartment volume (Results narrative).
    #   C(t)   = cpos + cneg             total tumor cell number
    #   Vol_t  = eps + st*C + vi*te3     tumor compartment volume (mm^3)
    # ===================================================================
    c_total <- cpos + cneg
    volt <- eps + st * c_total + vi * te3

    # Saturable adenovirus-antigen activation term, shared by eqs (1)-(2).
    lvsat <- lv / (lv + km_adenovirus_antigen)

    # ===================================================================
    # Impulsive ODE system, Results equations (1)-(9). States in the units
    # of compartmentData. The adenovirus impulse of eq. (10) is supplied by
    # the event table as a bolus into lv.
    # ===================================================================

    # (1) Naive CD8+ T cells in blood.
    d/dt(tn) <- ksyn_tn - kdeath_tn * tn - k_tn_te1 * tn * lvsat

    # (2) Effector CD8+ T cells in the lymph node. Activation influx from
    #     blood naive cells, vaccination-driven proliferation gated by the
    #     immune-checkpoint saturation term alpha_sat/(alpha_sat + te1^2),
    #     influx from blood and efflux to blood.
    d/dt(te1) <- k_tn_te1 * (tn * volb / v_lymph_node) * lvsat +
      kgrow_te1 * te1 * lvsat * (alpha_sat / (alpha_sat + te1^2)) +
      k_te2_te1 * (te2 * volb / v_lymph_node) - k_te1_te2 * te1

    # (3) Adenovirus-induced antigen. Exponential decay between impulses
    #     (eq. (10) adds LV_k at each vaccination time via the event table).
    d/dt(lv) <- -kdeg_lv * lv

    # (4) Effector CD8+ T cells in blood.
    d/dt(te2) <- -kdeath_te2 * te2 + k_te1_te2 * (te1 * v_lymph_node / volb) - k_te2_te1 * te2 +
      k_te3_te2 * (cneg / (eps + c_total)) * (te3 * volt / volb) - k_te2_te3 * te2

    # (5) MHC class I positive tumor cells.
    d/dt(cpos) <- k_cneg_cpos * (ifng / (ec50_ifng + ifng)) * cneg - kgrow_tumor * cpos -
      kdeath_tumor * cpos - kkill_cpos * te3 * (cpos / (eps + c_total))

    # (6) MHC class I negative tumor cells (logistic growth in the absence of
    #     vaccination; converts to MHC I positive with IFN-gamma assistance).
    d/dt(cneg) <- -k_cneg_cpos * (ifng / (ec50_ifng + ifng)) * cneg - kdeath_tumor * cneg +
      kgrow_tumor * cneg - k_crowding_cneg * cneg^2 + 2 * kgrow_tumor * cpos

    # (7) Effector CD8+ T cells in the tumor microenvironment.
    d/dt(te3) <- k_te2_te3 * (te2 * volb / volt) - k_te3_te2 * te3 * (cneg / (eps + c_total)) +
      kgrow_te3 * (cpos / (eps + c_total)) * te3 - kdeath_te3 * te3

    # (8) Interferon-gamma in the tumor.
    d/dt(ifng) <- -kdeg_ifng * ifng + ksyn_ifng * te3

    # (9) Tumor necrosis factor-alpha in the tumor.
    d/dt(tnfa) <- -kdeg_tnfa * tnfa + ksyn_tnfa_autocrine * (tnfa / (ec50_tnfa + tnfa)) * te3 + ksyn_tnfa_constitutive * te3

    # ===================================================================
    # Initial conditions (Results "Model calibration").
    #   tn(0)   = 0.0714 cells/mm^3 (100 naive clones / 1.4e3 mm^3 blood)
    #   cneg(0) = 2e6   cells (implanted tumor, MHC I negative)
    #   all other states start at 0 (rxode2 default; lv rises on the day-5
    #   vaccination impulse).
    # ===================================================================
    tn(0) <- 0.0714
    cneg(0) <- 2e6

    # ===================================================================
    # Derived outputs (non-state). tumor_vol is the clinical endpoint of
    # Fig. 2e; tcr_ln and tcr_blood are the model TCR-alpha gene-expression
    # read-outs that the lymph-node (te1) and blood (te2) CD8+ T cell data
    # were quantified by, scaled by the Table 1 proportionality constant
    # beta1. The exact gene-expression equation is not printed; the
    # proportional reading is documented in the vignette Errata.
    # ===================================================================
    tumor_vol <- st * c_total
    tumor_cells <- c_total
    tcr_ln <- sf_tcr_expression * te1
    tcr_blood <- sf_tcr_expression * te2
    # Deterministic mechanism model: Wang 2015 reports no inter-subject
    # variability and tabulates no residual-error magnitude, so no eta and
    # no residual-error endpoint are encoded. The states are observed
    # directly from rxSolve().
  })
}
