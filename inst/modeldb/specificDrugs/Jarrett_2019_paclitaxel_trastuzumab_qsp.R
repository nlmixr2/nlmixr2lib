Jarrett_2019_paclitaxel_trastuzumab_qsp <- function() {
  description <- paste(
    "In vitro (BT474 HER2+ breast cancer cell line). QSP.",
    "Three-state mechanistic ODE model of tumor cell count and confluence",
    "dynamics under trastuzumab, paclitaxel, and sequential or simultaneous",
    "combination therapy (Equations 5-7 and rhsinvitro.m of Jarrett 2019).",
    "Logistic tumor growth is modulated by delayed antiproliferative signaling",
    "from HER2-bound trastuzumab (Ab) and carrying-capacity reduction from",
    "internalized paclitaxel (Pi) with decaying acute toxicity and a synergy",
    "multiplier S. Default ini() values are the Table 2 medians across single-drug",
    "calibrations (S = 1, control exposure); individual dose calibrations",
    "(Tables S.1-S.3) and regimen synergy values (Table 5) are supplied via",
    "rxSolve(params = ...). Deterministic: no IIV or residual error reported.",
    sep = " "
  )
  reference <- paste(
    "Jarrett AM, Shah A, Bloom MJ, McKenna MT, Hormuth DA II, Yankeelov TE,",
    "Sorace AG. Experimentally-driven mathematical modeling to improve",
    "combination targeted and cytotoxic therapy for HER2+ breast cancer.",
    "Sci Rep. 2019;9:12830. doi:10.1038/s41598-019-49073-5.",
    "PMID: 31492947; PMCID: PMC6731321.",
    "Official MATLAB code: https://github.com/OncologyModelingGroup/InVitroPacandTmAbSynergy",
    "(rhsinvitro.m, invitroMultiGuessTmAbOnly.m).",
    sep = " "
  )
  vignette <- "Jarrett_2019_paclitaxel_trastuzumab_qsp"

  # Paper-specific in-vitro drug-binding / uptake states (Equations 5-7;
  # tumor is already a canonical compartment).
  paper_specific_compartments <- c(
    "trastuzumab_bound",
    "internalized_paclitaxel"
  )

  paper_specific_parameters <- c(
    "af_unbound",
    "area_well",
    "her2_exp",
    "pf_unbound",
    "t0_cells",
    "t_delay_a",
    "t_delay_p",
    "t_start_a",
    "t_start_p"
  )
  units <- list(
    time = "day",
    dosing = "dimensionless",
    concentration = "cells"
  )

  compartmentData <- list(
    tumor = list(
      analyte = "BT474 tumor cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    trastuzumab_bound = list(
      analyte = "trastuzumab-HER2 bound antibody",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    internalized_paclitaxel = list(
      analyte = "paclitaxel (internalized)",
      units = "pmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (BT474 HER2+ breast cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    cell_line = "BT474 human HER2-positive breast cancer cells (1.94e6 HER2 receptors/cell)",
    culture_format = "96-well plates (0.32 cm^2 well area), 100 uL media (10% FBS, penicillin-streptomycin, plasmocin, fungizone, insulin); initial seeding density 3.5e4 cells/well",
    imaging = "Incucyte Zoom phase-contrast microscopy every 3 h over 4 days (8 replicates per treatment condition); average cell radius 1.25e-3 cm",
    disease_state = "HER2+ breast cancer (in vitro cell-line model)",
    dose_range = "Trastuzumab 10, 25, 50 ug/mL (24 h); paclitaxel 10, 25, 50, 100, 250, 500 nM (24 h); combinations of trastuzumab 25 ug/mL with paclitaxel 25 or 100 nM (simultaneous, TmAb -> Pac, Pac -> TmAb)",
    regions = "in vitro",
    notes = "Deterministic ODE model calibrated to replicate-mean longitudinal confluence converted to cell counts via areaofdish / (pi * cellradius^2) = 65189.86 cells at 100% confluence using MATLAB ode45 and multi-start fmincon (100 random guesses) minimizing 95%-CI-weighted L2 error (Methods, Tables 1-5, Supplement Tables S.1-S.7)."
  )

  ini({
    # =========================================================================
    # Calibrated biological and drug-response parameters (Table 2 medians;
    # calibrated on natural scale via MATLAB fmincon with box constraints)
    # =========================================================================
    kgrow <- 0.83
    label("Tumor cell logistic growth rate k (1/day)") # Table 2 & Table S.1 median across 7 control sets (range 0.36-1.12)

    popmax_confluence <- 0.67
    label("Tumor cell carrying capacity theta in fractionated confluence (fraction)") # Table 2 & Table S.1 median across 7 control sets (range 0.44-0.91); scaled by cell_num_convert in rhsinvitro.m

    slope_trastuzumab_bound <- 2.51
    label("Antiproliferative effect per scaled bound trastuzumab eta_A (unitless)") # Table 2 & Table S.3 median (25 ug/mL; range 1.82-4.29); multiplied by 100 / her2_exp in rhsinvitro.m

    t_delay_a <- 1.93
    label("Time of onset for bound trastuzumab signaling delay t_A* (day)") # Table 2 & Table S.3 median (50 ug/mL; range 1.80-1.99)

    kon_trastuzumab <- 8.78
    label("Trastuzumab HER2 binding rate beta_A, scaled by 1e-19 in ODE (1/day)") # Table 2 & Table S.3 median (25 ug/mL; range 6.62-9.26)

    slope_paclitaxel_popmax <- 23
    label("Carrying capacity reduction per internalized paclitaxel delta_P (1/pmol)") # Table 2 median (0.23 x 10^2; Table S.2 range 0.04e2-1.36e2)

    kdecay_toxicity_paclitaxel <- 6.35
    label("Decay rate of initial acute paclitaxel toxicity gamma_P (1/day)") # Table 2 & Table S.2 median (range 5.37-9.63)

    t_delay_p <- 1.48
    label("Time at which acute paclitaxel toxicity factor passes unity t_P* (day)") # Table 2 & Table S.2 median (range 1.38-1.58)

    kint_paclitaxel <- 0.68
    label("Paclitaxel internalization rate alpha_P per fractional confluence (1/day)") # Table 2 & Table S.2 median (range 0.58-0.75)

    interaction_paclitaxel_trastuzumab <- 1
    label("Paclitaxel-trastuzumab drug synergy parameter S (unitless)") # Table 2 nominal = 1 (monotherapy / no synergy); Table 5 calibrated 0.09-1.47

    # =========================================================================
    # Assigned biological and plate-geometry constants (Methods & rhsinvitro.m)
    # =========================================================================
    her2_exp <- fixed(1.94e6)
    label("Average HER2 receptor expression per BT474 cell (receptors/cell)") # Table 2 (assigned) & rhsinvitro.m ExpressionPerCell

    rcell <- fixed(0.00125)
    label("Average BT474 cell radius (cm)") # Methods (1.25 x 10^-3 cm) & rhsinvitro.m cellradius

    area_well <- fixed(0.32)
    label("96-well plate well surface area (cm^2)") # Methods (0.32 cm^2) & rhsinvitro.m areaofdish

    # =========================================================================
    # Experimental-design inputs (user-overridable via rxSolve params = ...)
    # =========================================================================
    t0_cells <- fixed(3.5e4)
    label("Initial tumor cell count at simulation start; user-overridable (cells)") # Methods seeding density 3.5 x 10^4 cells/well

    af_unbound <- fixed(0)
    label("Free trastuzumab antibody amount during 24-h exposure window; user-overridable (molecules)") # Default 0 (control); invitroMultiGuessTmAbOnly.m Af = Dose_ug_mL * 0.003125 / ((145531.5 / 6.02e23) * 1e6)

    t_start_a <- fixed(1)
    label("Trastuzumab administration start time; user-overridable (day)") # Table 1 & rhsinvitro.m af(2)

    pf_unbound <- fixed(0)
    label("Free paclitaxel amount during 24-h exposure window; user-overridable (pmol)") # Default 0 (control); rhsinvitro.m pf(1)

    t_start_p <- fixed(1)
    label("Paclitaxel administration start time; user-overridable (day)") # Table 1 & rhsinvitro.m pf(2)
  })

  model({
    # Confluence-to-cell-number conversion (Methods & rhsinvitro.m lines 73-77)
    area_cell <- 3.141592653589793 * rcell * rcell
    cell_num_convert <- area_well / area_cell

    # 24-hour drug exposure windows; free drug removed after 1 day via media wash
    # (Methods & rhsinvitro.m lines 79-90)
    a_on <- (af_unbound > 0) * (time >= t_start_a) * (time < t_start_a + 1)
    p_on <- (pf_unbound > 0) * (time >= t_start_p) * (time < t_start_p + 1)

    # Trastuzumab antiproliferative modifier (Eq. 1 & rhsinvitro.m line 94)
    # Delayed onset at t_delay_a + t_start_a - 1; scaling factor 100 / her2_exp
    # follows the authors' rhsinvitro.m implementation.
    ab_active <- (time >= (t_delay_a + t_start_a - 1))
    ab_adjust <- 1 - ab_active * slope_trastuzumab_bound * 100 * trastuzumab_bound / her2_exp

    # Paclitaxel carrying-capacity modifier (Eqs. 3, 5 & rhsinvitro.m lines 95-101)
    # Effective carrying capacity in cells; floored at 1 cell if negative
    # (rhsinvitro.m line 99). Gated by (time >= t_start_p) because Pi = 0 prior
    # to paclitaxel administration.
    pi_effect <- (time >= t_start_p) * slope_paclitaxel_popmax *
      (exp(-kdecay_toxicity_paclitaxel * (time - (t_delay_p + t_start_p - 1))) + interaction_paclitaxel_trastuzumab) *
      internalized_paclitaxel
    pi_adjust_raw <- (popmax_confluence - pi_effect) * cell_num_convert
    pi_adjust <- ifelse(pi_adjust_raw < 0, 1, pi_adjust_raw)

    # Sign guard preventing spurious positive tumor growth when both ab_adjust
    # and (1 - tumor / pi_adjust) are simultaneously negative (rhsinvitro.m
    # lines 105-115; note uploaded rhsinvitro.m wrote g0 for k).
    cc_term <- 1 - tumor / pi_adjust
    eff_ab_adjust <- ifelse(ab_adjust < 0 & cc_term < 0, abs(ab_adjust), ab_adjust)

    # Initial conditions
    tumor(0) <- t0_cells
    trastuzumab_bound(0) <- 0
    internalized_paclitaxel(0) <- 0

    # Coupled 3-ODE system (Eqs. 5-7 & rhsinvitro.m lines 107-115)
    d/dt(tumor) <- kgrow * eff_ab_adjust * cc_term * tumor
    d/dt(trastuzumab_bound) <- kon_trastuzumab * 1e-19 *
      (af_unbound - trastuzumab_bound) *
      (tumor * her2_exp - trastuzumab_bound) * a_on
    d/dt(internalized_paclitaxel) <- (kint_paclitaxel *
      (pf_unbound - internalized_paclitaxel) *
      tumor / cell_num_convert) * p_on

    # Derived observables
    tumor_cells <- tumor
    confluence <- tumor / cell_num_convert
  })
}
