Kareva_2024_checkpointInhibitor_antigen_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, conceptual). Theoretical model of non-genetic resistance to an",
    "immune checkpoint inhibitor (ICI, an anti-PD-1 antibody) driven by inflammation-triggered",
    "transitions between three T-cell states: fully functional cytotoxic cells, reversibly",
    "exhausted cells and terminally exhausted cells. The tumour grows logistically and is",
    "killed ratio-dependently by cytotoxic and (less efficiently) terminally exhausted cells;",
    "tumour kill expands the cytotoxic pool and raises the transition signal that, above a",
    "first threshold, moves cytotoxic cells into reversible exhaustion and, above a second",
    "threshold, moves reversibly exhausted cells into irreversible terminal exhaustion. In",
    "this antigen-driven variant (Methods System 3) the transition signal F represents the",
    "level of tumour antigen and increases in proportion to the tumour volume itself (b2bar *",
    "x) rather than to immune cell kill, with b2bar recalibrated to 2.7027e-4 so the",
    "drug-free case matches the inflammation-driven model. The",
    "drug acts only on reversibly exhausted cells, returning them to the cytotoxic state at",
    "a rate proportional to plasma concentration. Drug PK is a two-compartment model with",
    "first-order subcutaneous absorption and typical mouse anti-PD-1 values. Deterministic,",
    "uncalibrated model (no data were fitted; no between-subject variability or residual",
    "error). Time is in hours, as in the authors' published code and figures. Base",
    "inflammation-driven model: modellib('Kareva_2024_checkpointInhibitor_qsp')."
  )
  reference <- paste(
    "Kareva I, Gevertz JL. Mitigating non-genetic resistance to checkpoint inhibition based",
    "on multiple states of immune exhaustion. NPJ Syst Biol Appl. 2024;10:14.",
    "doi:10.1038/s41540-024-00336-6.",
    "Equations: Methods, Systems (2) and (3); parameter values: Table 1 with the modified",
    "antigen-stimulation rate b2bar = 2.7027e-4 from the Methods 'Sensitivity to model",
    "assumptions' paragraph. The authors' MATLAB",
    "implementation (https://github.com/jgevertz/T_Cell_Exhaustion,",
    "exhaustion_stages_model_protocol_sweeps_antigen.m) was used for time units, dose scaling and the",
    "y1 death rate, which differ from the printed Table 1 (see the vignette)."
  )
  vignette <- "Kareva_2024_checkpointInhibitor"

  # Time is hours. The published code integrates every rate constant of Table 1
  # against time in hours (dosing interval = 24 * spacing in days; every figure
  # is plotted against 'Time (hours)'), although Table 1 labels them 1/day.
  # Doses are in the paper's arbitrary dose 'units'. The code puts dose * 1000 /
  # V1 into the subcutaneous compartment as a concentration ('dose
  # recalculations from to ng/ml'), i.e. a dose in ug/kg over V1 in mL/kg gives
  # ng/mL. Here the depot holds the dose as an amount and V1 is expressed in
  # L/kg, which reproduces the same concentration: Cc = central / vc.
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL", tumor = "volume (arbitrary units)")
  dosing <- "depot"

  paper_specific_compartments <- c(
    "tcell_cytotoxic",
    "tcell_exhausted_reversible",
    "tcell_exhausted_terminal",
    "inflammatory_signal"
  )

  paper_specific_parameters <- c(
    "kill_cytotoxic",
    "kill_terminal",
    "xi_cytotoxic",
    "xi_terminal",
    "kexp_cytotoxic",
    "kexp_terminal",
    "kdeath_cytotoxic",
    "ktr_cytotoxic_reversible",
    "thresh_reversible",
    "thresh_terminal",
    "kdrug_reversion",
    "ktr_reversible_cytotoxic",
    "ktr_reversible_terminal",
    "kdeath_terminal",
    "kprod_inflammation",
    "kel_inflammation",
    "tcell_cytotoxic0",
    "kill_rate",
    "sw_reversible",
    "sw_recover",
    "sw_terminal"
  )

  compartmentData <- list(
    depot = list(
      analyte = "checkpoint inhibitor (Methods D_SC)",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "checkpoint inhibitor (Methods D_p)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "checkpoint inhibitor (Methods D_t)",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor = list(
      analyte = "tumour volume (System 1 x)",
      units = "volume (arbitrary units)",
      specimen = "tumor",
      verified = TRUE
    ),
    tcell_cytotoxic = list(
      analyte = "fully functional cytotoxic T cells (System 1 y1)",
      units = "volume (arbitrary units)",
      specimen = "tumor",
      verified = TRUE
    ),
    tcell_exhausted_reversible = list(
      analyte = "reversibly exhausted T cells (System 1 y2)",
      units = "volume (arbitrary units)",
      specimen = "tumor",
      verified = TRUE
    ),
    tcell_exhausted_terminal = list(
      analyte = "terminally exhausted T cells (System 1 y3)",
      units = "volume (arbitrary units)",
      specimen = "tumor",
      verified = TRUE
    ),
    inflammatory_signal = list(
      analyte = "tumour-antigen transition signal (System 3 F)",
      units = "(arbitrary units)",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (conceptual; uncalibrated)",
    n_subjects = NA_integer_,
    disease_state = "Theoretical ICI-responsive solid tumour (no primary resistance)",
    dose_range = paste(
      "Arbitrary dose units, SC, first dose at 100 h: 6 units x 25 doses Q6D or Q7D (Figure 2);",
      "3 units x 8 doses Q1D, Q2D or Q4D (Figure 4); cumulative doses of 40-70 split into 2-12",
      "doses spaced 1-10 days apart (Figures 3, 5 and 6)."
    ),
    notes = paste(
      "No data were fitted. PK values were chosen to reflect a typical mouse anti-PD-1 antibody",
      "(the paper quotes a half-life of about 2.6 days, ln(2) * V1 / Cl1); all other values were",
      "chosen for a qualitative study and are not calibrated to experimental data. Simulated",
      "patients in Figure 6 differ only in thresh_terminal (F2), taking each integer value in",
      "15-35 with equal probability. Treatment success is defined as a final tumour volume < 1."
    )
  )

  ini({
    # PK (Table 1; mouse anti-PD-1). Table 1 gives mL/kg and mL/kg/d; volumes
    # are converted to L/kg (divide by 1000) so that Cc = central / vc equals
    # the code's dose * 1000 / V1 scaling. Rates are applied per hour (code).
    lka <- fixed(log(0.11)); label("SC absorption rate constant k01 (1/h)") # Table 1 k01 = 0.11; code p.k01_1 = 0.11
    lcl <- fixed(log(0.020)); label("Clearance Cl1 (L/kg/h)") # Table 1 Cl1 = 20 mL/kg = 0.020 L/kg
    lvc <- fixed(log(0.070)); label("Central volume V1 (L/kg)") # Table 1 V1 = 70 mL/kg = 0.070 L/kg
    lq <- fixed(log(0.022)); label("Intercompartmental clearance Cl2 (L/kg/h)") # Table 1 Cl2 = 22 mL/kg = 0.022 L/kg
    lvp <- fixed(log(0.033)); label("Peripheral volume V2 (L/kg)") # Table 1 V2 = 33 mL/kg = 0.033 L/kg

    # Tumour (Table 1)
    lkgrow <- fixed(log(0.025)); label("Tumour logistic growth rate lambda (1/h)") # Table 1 lambda = 0.025
    tsmax <- fixed(3000); label("Tumour carrying capacity K (not stated)") # Table 1 K = 3000
    tumor0 <- fixed(50); label("Initial tumour volume x(0) (not stated)") # Table 1 x(0) = 50

    # Immune (Table 1)
    kill_cytotoxic <- fixed(0.09); label("Rate of tumour kill by cytotoxic T cells b (1/h)") # Table 1 b = 0.09
    kill_terminal <- fixed(0.01); label("Rate of tumour kill by terminally exhausted T cells c (1/h)") # Table 1 c = 0.01
    xi_cytotoxic <- fixed(1); label("Ratio-dependent kill scaling for cytotoxic T cells xi1 (unitless)") # Table 1 xi1 = 1
    xi_terminal <- fixed(1); label("Ratio-dependent kill scaling for terminally exhausted T cells xi3 (unitless)") # Table 1 xi3 = 1
    kexp_cytotoxic <- fixed(0.1); label("Cytotoxic T-cell expansion from kill by cytotoxic cells b1 (1/h)") # Table 1 b1 = 0.1
    kexp_terminal <- fixed(0.001); label("Cytotoxic T-cell expansion from kill by terminally exhausted cells c1 (1/h)") # Table 1 c1 = 0.001
    kdeath_cytotoxic <- fixed(0.045); label("Natural clearance rate of cytotoxic T cells d1 (1/h)") # code p.d1 = 0.045 (Table 1 prints d1 = 0.044; the code's 0.044 line is commented out)
    ktr_cytotoxic_reversible <- fixed(0.045); label("Transition rate cytotoxic -> reversibly exhausted when F > F1, g1 (1/h)") # Table 1 g1 = 0.045
    ktr_reversible_cytotoxic <- fixed(0.01); label("Reversion rate reversibly exhausted -> cytotoxic when F < F1, g2 (1/h)") # Table 1 g2 = 0.01
    ktr_reversible_terminal <- fixed(0.05); label("Transition rate reversibly -> terminally exhausted when F > F2, g3 (1/h)") # Table 1 g3 = 0.05
    kdeath_terminal <- fixed(0.01); label("Natural death rate of terminally exhausted T cells d3 (1/h)") # Table 1 d3 = 0.01
    kdrug_reversion <- fixed(0.001); label("Drug-mediated reversion rate reversibly exhausted -> cytotoxic kd (1/(ng/mL)/h)") # Table 1 kd = 0.001; code p.pd1 = 0.001
    thresh_reversible <- fixed(10); label("Inflammation threshold for cytotoxic -> reversible exhaustion F1 (not stated)") # Table 1 F1 = 10
    thresh_terminal <- fixed(25); label("Inflammation threshold for reversible -> terminal exhaustion F2 (not stated)") # Table 1 F2 = 25
    tcell_cytotoxic0 <- fixed(0.1); label("Initial cytotoxic T cells y1(0) (not stated)") # Table 1 y1(0) = 0.1

    # Antigen stimulation (Methods System 3)
    kprod_inflammation <- fixed(2.7027e-4); label("Antigen-signal production per unit tumour volume b2bar (1/h)") # Methods 'Sensitivity to model assumptions': b2bar = 2.7027e-4, calibrated so control case matches System 1
    kel_inflammation <- fixed(0.01); label("Natural clearance rate of inflammatory factors d4 (1/h)") # Table 1 d4 = 0.01
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kgrow <- exp(lkgrow)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # System (2) is written for concentrations; in amounts it is the standard
    # two-compartment model with first-order absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # (z)^+ / z in System (1) is a unit step: 1 when z > 0, 0 when z < 0.
    sw_reversible <- 0
    if (inflammatory_signal > thresh_reversible) sw_reversible <- 1
    sw_recover <- 0
    if (inflammatory_signal < thresh_reversible) sw_recover <- 1
    sw_terminal <- 0
    if (inflammatory_signal > thresh_terminal) sw_terminal <- 1

    # Ratio-dependent per-capita tumour kill by y1 and y3
    kill_rate <- kill_cytotoxic * tcell_cytotoxic / (xi_cytotoxic * tumor + tcell_cytotoxic) +
      kill_terminal * tcell_exhausted_terminal / (xi_terminal * tumor + tcell_exhausted_terminal)

    d/dt(tumor) <- kgrow * tumor * (1 - tumor / tsmax) - kill_rate * tumor
    d/dt(tcell_cytotoxic) <- tumor * (kexp_cytotoxic * tcell_cytotoxic / (xi_cytotoxic * tumor + tcell_cytotoxic) +
      kexp_terminal * tcell_exhausted_terminal / (xi_terminal * tumor + tcell_exhausted_terminal)) +
      kdrug_reversion * Cc * tcell_exhausted_reversible +
      ktr_reversible_cytotoxic * tcell_exhausted_reversible * sw_recover -
      ktr_cytotoxic_reversible * tcell_cytotoxic * sw_reversible -
      kdeath_cytotoxic * tcell_cytotoxic
    d/dt(tcell_exhausted_reversible) <- ktr_cytotoxic_reversible * tcell_cytotoxic * sw_reversible -
      ktr_reversible_cytotoxic * tcell_exhausted_reversible * sw_recover -
      ktr_reversible_terminal * tcell_exhausted_reversible * sw_terminal -
      kdrug_reversion * Cc * tcell_exhausted_reversible
    d/dt(tcell_exhausted_terminal) <- ktr_reversible_terminal * tcell_exhausted_reversible * sw_terminal -
      kdeath_terminal * tcell_exhausted_terminal
    # System (3): antigen signal rises with tumour volume, not with cell kill.
    d/dt(inflammatory_signal) <- kprod_inflammation * tumor - kel_inflammation * inflammatory_signal

    tumor(0) <- tumor0
    tcell_cytotoxic(0) <- tcell_cytotoxic0
  })
}
