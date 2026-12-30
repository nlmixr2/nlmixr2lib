Ghomlaghi_2021_pi3k_mtor_qsp <- function() {
  description <- paste(
    "QSP. In vitro (mouse embryonic fibroblast, MEF). Mechanistic PI3K/mTOR",
    "signalling network model (Model 4 of Ghomlaghi et al. 2021) incorporating",
    "the TRAF2/OTUD7B-controlled MLST8 (GbetaL) ubiquitination switch that",
    "coordinates mTORC1 and mTORC2 assembly and produces a biphasic dependence",
    "of mTORC1 activity (pS6K1) on the mTORC2 subunit SIN1. Twenty-two ODEs",
    "governed by 14 mass-action and Michaelis-Menten rate laws: insulin",
    "receptor (INSR) activation with pmTORC1-mediated negative feedback,",
    "IRS1/2 phosphorylation with pS6K1 negative feedback, IRS1/2-driven",
    "OTUD7B activation, reversible MLST8 (de)ubiquitination by OTUD7B and",
    "TRAF2, competitive sequestration of ubiquitinated MLST8 by Raptor",
    "(mTORC1) versus unubiquitinated MLST8 by SIN1 (mTORC2), dual AKT",
    "phosphorylation (Thr308 by pIRS1/2, Ser473 by pmTORC2), AKT-to-mTORC2",
    "positive feedback, TSC2 phosphorylation releasing mTORC1 inhibition, and",
    "S6K1 phosphorylation by active pmTORC1. Time in minutes, concentrations",
    "in nM. Deterministic: no IIV and no residual error. Default ini() values",
    "are the lowest-OFV best-fitted parameter set (Set 1 of 13, OFV = 0.0914)",
    "from S1 File Sheet 'Model 4'; all 13 best-fitted sets are evaluated in",
    "the validation vignette.",
    sep = " "
  )
  reference <- paste(
    "Ghomlaghi M, Yang G, Shin SY, James DE, Nguyen LK (2021).",
    "Dynamic modelling of the PI3K/MTOR signalling network uncovers biphasic",
    "dependence of mTORC1 activity on the mTORC2 subunit SIN1.",
    "PLoS Comput Biol 17(9):e1008513.",
    "doi:10.1371/journal.pcbi.1008513. PMID: 34529665. PMCID: PMC8478217.",
    "Reactions and ODEs in S1 Table and S2 Table, best-fitted parameter sets",
    "in S1 File (Parameter Sets.xlsx, Sheet 'Model 4'); equations and initial",
    "conditions cross-checked against the authors' IQM model deposit",
    "Model 4.txtbc at",
    "https://github.com/NguyenLab-IntegratedNetworkModeling/mTORC2_mTORC1_biphasic.",
    sep = " "
  )
  vignette <- "Ghomlaghi_2021_pi3k_mtor_qsp"

  # Every state is an intracellular protein species or signalling complex of
  # the PI3K/mTOR pathway; none maps onto a canonical PK compartment role.
  # Names are lowercase snake_case equivalents of Model 4.txtbc states
  # (GBL -> mlst8, GBLubi -> ubi_mlst8, otud -> otud7b, aotud -> aotud7b,
  # pAkt308473 -> ppakt).
  paper_specific_compartments <- c(
    "insr",
    "pinsr",
    "irs",
    "pirs",
    "otud7b",
    "aotud7b",
    "mlst8",
    "ubi_mlst8",
    "raptor",
    "sin1",
    "mtorc2",
    "pmtorc2",
    "mtorc1",
    "pmtorc1",
    "akt",
    "pakt473",
    "pakt308",
    "ppakt",
    "s6k1",
    "ps6k1",
    "tsc2",
    "ptsc2"
  )

  paper_specific_parameters <- c(
    "vmax_insr_pinsr",
    "k_pinsr_insr",
    "slope_inhibition_pmtorc1_insr",
    "k_irs_pirs",
    "km_irs_pirs",
    "slope_inhibition_ps6k1_irs",
    "k_pirs_irs",
    "k_otud7b_aotud7b",
    "k_aotud7b_otud7b",
    "k_ubi_mlst8_mlst8",
    "k_mlst8_ubi_mlst8",
    "kon_raptor_ubi_mlst8",
    "koff_raptor_ubi_mlst8",
    "kon_mlst8_sin1",
    "koff_mlst8_sin1",
    "k_akt_pakt308",
    "km_akt_pakt308",
    "k_pakt308_akt",
    "k_akt_pakt473",
    "km_akt_pakt473",
    "k_pakt473_akt",
    "km_pakt473_ppakt",
    "k_mtorc2_pmtorc2_pakt308",
    "k_mtorc2_pmtorc2_ppakt",
    "km_mtorc2_pmtorc2",
    "k_pmtorc2_mtorc2",
    "k_tsc2_ptsc2_pakt308",
    "k_tsc2_ptsc2_ppakt",
    "k_ptsc2_tsc2",
    "k_mtorc1_pmtorc1",
    "slope_inhibition_tsc2_mtorc1",
    "k_pmtorc1_mtorc1",
    "k_s6k1_ps6k1",
    "k_ps6k1_s6k1",
    "ins_basal",
    "ins_stim",
    "traf2",
    "t_stim_start",
    "t_stim_dur"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "none (no drug is administered; insulin stimulation enters as the",
      "built-in step forcing function ins = ins_stim on top of basal",
      "ins_basal for t_stim_start <= time < t_stim_start + t_stim_dur)",
      sep = " "
    ),
    concentration = "nM"
  )

  covariateData <- list()

  compartmentData <- list(
    insr = list(
      analyte = "unphosphorylated insulin receptor (INSR)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    pinsr = list(
      analyte = "phosphorylated insulin receptor (pINSR)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    irs = list(analyte = "unphosphorylated IRS1/2", units = "nM", specimen = "tissue", verified = TRUE),
    pirs = list(analyte = "phosphorylated IRS1/2 (pIRS1/2)", units = "nM", specimen = "tissue", verified = TRUE),
    otud7b = list(analyte = "inactive OTUD7B deubiquitinase", units = "nM", specimen = "tissue", verified = TRUE),
    aotud7b = list(analyte = "activated OTUD7B deubiquitinase", units = "nM", specimen = "tissue", verified = TRUE),
    mlst8 = list(analyte = "free unubiquitinated MLST8 (GbetaL)", units = "nM", specimen = "tissue", verified = TRUE),
    ubi_mlst8 = list(analyte = "free ubiquitinated MLST8", units = "nM", specimen = "tissue", verified = TRUE),
    raptor = list(analyte = "free Raptor subunit", units = "nM", specimen = "tissue", verified = TRUE),
    sin1 = list(analyte = "free SIN1 subunit", units = "nM", specimen = "tissue", verified = TRUE),
    mtorc2 = list(analyte = "inactive assembled mTORC2 complex", units = "nM", specimen = "tissue", verified = TRUE),
    pmtorc2 = list(
      analyte = "active phosphorylated mTORC2 complex",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    mtorc1 = list(analyte = "inactive assembled mTORC1 complex", units = "nM", specimen = "tissue", verified = TRUE),
    pmtorc1 = list(
      analyte = "active phosphorylated mTORC1 complex",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    akt = list(analyte = "unphosphorylated AKT", units = "nM", specimen = "tissue", verified = TRUE),
    pakt473 = list(analyte = "Ser473-monophosphorylated AKT", units = "nM", specimen = "tissue", verified = TRUE),
    pakt308 = list(analyte = "Thr308-monophosphorylated AKT", units = "nM", specimen = "tissue", verified = TRUE),
    ppakt = list(
      analyte = "Thr308/Ser473-diphosphorylated AKT (ppAKT)",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    s6k1 = list(analyte = "unphosphorylated S6K1", units = "nM", specimen = "tissue", verified = TRUE),
    ps6k1 = list(analyte = "Thr389-phosphorylated S6K1 (pS6K1)", units = "nM", specimen = "tissue", verified = TRUE),
    tsc2 = list(analyte = "unphosphorylated active TSC2", units = "nM", specimen = "tissue", verified = TRUE),
    ptsc2 = list(analyte = "phosphorylated inactive TSC2 (pTSC2)", units = "nM", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "in vitro (mouse embryonic fibroblast, MEF)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "In vitro mouse embryonic fibroblasts (WT, TRAF2-/-, and SIN1-/- MEF",
      "cells) and C2C12 myoblasts under serum starvation followed by acute",
      "insulin stimulation; additionally customized in silico to 342 human",
      "cancer cell lines from the Cancer Cell Line Encyclopedia (CCLE)",
      "using Geiger iBAQ absolute proteomics.",
      sep = " "
    ),
    dose_range = paste(
      "No drug dosing; acute insulin stimulation (100 nM in experiments,",
      "represented by ins_stim = 1 on top of basal ins_basal = 0.01 after",
      "5000 min pre-equilibration) with time-course readouts over 0-90 min.",
      sep = " "
    ),
    notes = paste(
      "Mechanistic intracellular signalling ODE model. Calibrated by",
      "genetic-algorithm optimization (500 independent runs; 13 best-fitted",
      "parameter sets selected for Model 4, OFV 0.0914-0.1495) against",
      "ImageJ-quantified Western blot time-course data (0-90 min, 100 nM",
      "insulin) in WT MEF cells from Wang et al. (2017) (Fig 1D, S1 Fig),",
      "and independently validated against TRAF2-/- MEF time-course data",
      "and WT unubiquitinated MLST8 dynamics (Fig 2), IRS1/2 siRNA",
      "knockdown in C2C12 myoblasts (Fig 3), and graded SIN1 re-expression",
      "in SIN1-/- MEFs (Fig 4D). Nominal total abundance of each protein",
      "pool is 100 nM (Materials and Methods; Model 4.txtbc).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Genetic-algorithm (GA) fitted kinetic parameters of Model 4.
    # Values are Row 1 (Set 1, lowest OFV = 0.09140494 of 13 best-fitted
    # parameter sets) from S1 File (Parameter Sets.xlsx, Sheet 'Model 4').
    # All 40 kinetic parameters were estimated by GA over [1e-4, 1e4];
    # no standard errors are reported (ensemble non-identifiability is
    # represented by the 13 sets in S1 File). Time is in min, protein
    # concentrations in nM, and insulin signal (ins + ins_basal) is unitless.
    # =====================================================================

    # --- R1: InsR <-> pInsR (with pmTORC1 negative feedback via Grb10) ---
    vmax_insr_pinsr   <- 801.67806      ; label("INSR phosphorylation maximal rate constant kf1 (nM/min)")               # S1 File Model 4 Set 1 'kf1'
    km_insr_pinsr   <- 1.8492686      ; label("INSR phosphorylation Michaelis constant km1 (nM)")                      # S1 File Model 4 Set 1 'km1'
    k_pinsr_insr   <- 0.13835664     ; label("pINSR dephosphorylation rate constant kr1 (1/min)")                      # S1 File Model 4 Set 1 'kr1'
    slope_inhibition_pmtorc1_insr   <- 0.00091201084  ; label("pmTORC1 feedback inhibition constant on INSR ki1 (1/nM)")               # S1 File Model 4 Set 1 'ki1'

    # --- R2: IRS <-> pIRS (with pS6K1 negative feedback) -----------------
    k_irs_pirs   <- 6.0394863      ; label("IRS1/2 phosphorylation catalytic rate constant kf2 (1/min)")            # S1 File Model 4 Set 1 'kf2'
    km_irs_pirs   <- 13.031668      ; label("IRS1/2 phosphorylation Michaelis constant km2 (nM)")                    # S1 File Model 4 Set 1 'km2'
    slope_inhibition_ps6k1_irs   <- 550.8077       ; label("pS6K1 feedback inhibition constant on IRS1/2 ki2 (1/nM)")               # S1 File Model 4 Set 1 'ki2'
    k_pirs_irs   <- 0.053210826    ; label("pIRS1/2 dephosphorylation rate constant kr2 (1/min)")                   # S1 File Model 4 Set 1 'kr2'

    # --- R3: OTUD7B <-> act.OTUD7B (activated by pIRS1/2 in Model 4) -----
    k_otud7b_aotud7b   <- 10000          ; label("OTUD7B activation catalytic rate constant by pIRS1/2 kf3 (1/min)")      # S1 File Model 4 Set 1 'kf3'
    km_otud7b_aotud7b   <- 154.52544      ; label("OTUD7B activation Michaelis constant km3 (nM)")                         # S1 File Model 4 Set 1 'km3'
    k_aotud7b_otud7b   <- 165.19618      ; label("OTUD7B inactivation rate constant kr3 (1/min)")                         # S1 File Model 4 Set 1 'kr3'

    # --- R4: Ubi.MLST8 <-> MLST8 (OTUD7B deubiquitination / TRAF2 E3) ----
    k_ubi_mlst8_mlst8   <- 296.48314      ; label("MLST8 deubiquitination catalytic rate constant by OTUD7B kf4 (1/min)")  # S1 File Model 4 Set 1 'kf4'
    km_ubi_mlst8_mlst8   <- 554.62571      ; label("MLST8 deubiquitination Michaelis constant km4 (nM)")                    # S1 File Model 4 Set 1 'km4'
    k_mlst8_ubi_mlst8   <- 0.7014553      ; label("MLST8 ubiquitination rate constant by TRAF2 kr4 (1/(nM*min))")          # S1 File Model 4 Set 1 'kr4'

    # --- R5: Ubi.MLST8 + Raptor <-> mTORC1 (Model 3 & 4) -----------------
    kon_raptor_ubi_mlst8   <- 731.13908      ; label("Ubi.MLST8-Raptor association rate constant kf5 (1/(nM*min))")           # S1 File Model 4 Set 1 'kf5'
    koff_raptor_ubi_mlst8   <- 287.07806      ; label("mTORC1 dissociation rate constant kr5 (1/min)")                         # S1 File Model 4 Set 1 'kr5'

    # --- R6: MLST8 + SIN1 <-> mTORC2 -------------------------------------
    kon_mlst8_sin1   <- 2558.5859      ; label("MLST8-SIN1 association rate constant kf6 (1/(nM*min))")                 # S1 File Model 4 Set 1 'kf6'
    koff_mlst8_sin1   <- 1479.1084      ; label("mTORC2 dissociation rate constant kr6 (1/min)")                         # S1 File Model 4 Set 1 'kr6'

    # --- R7-R10: Dual AKT phosphorylation (Thr308 by pIRS, Ser473 by pmTORC2)
    k_akt_pakt308   <- 0.44157045     ; label("AKT Thr308 phosphorylation rate constant by pIRS1/2 kf7 (1/min)")       # S1 File Model 4 Set 1 'kf7'
    km_akt_pakt308   <- 10.914403      ; label("AKT Thr308 phosphorylation Michaelis constant km7 (nM)")                # S1 File Model 4 Set 1 'km7'
    k_pakt308_akt   <- 0.19906733     ; label("AKT Thr308 dephosphorylation rate constant kr7 (1/min)")                # S1 File Model 4 Set 1 'kr7'
    k_akt_pakt473   <- 303.38912      ; label("AKT Ser473 phosphorylation rate constant by pmTORC2 kf8 (1/min)")       # S1 File Model 4 Set 1 'kf8'
    km_akt_pakt473   <- 29.785164      ; label("AKT Ser473 phosphorylation Michaelis constant km8 (nM)")                # S1 File Model 4 Set 1 'km8'
    k_pakt473_akt   <- 2654.6056      ; label("AKT Ser473 dephosphorylation rate constant kr8 (1/min)")                # S1 File Model 4 Set 1 'kr8'
    km_pakt473_ppakt   <- 1059.2537      ; label("pAKT-S473 Thr308 phosphorylation Michaelis constant km9 (nM)")          # S1 File Model 4 Set 1 'km9'
    km_pakt308_ppakt  <- 0.083368118    ; label("pAKT-T308 Ser473 phosphorylation Michaelis constant km10 (nM)")         # S1 File Model 4 Set 1 'km10'

    # --- R11: mTORC2 <-> pmTORC2 (positive feedback from pAKT308 & ppAKT)
    k_mtorc2_pmtorc2_pakt308 <- 9354.0567      ; label("mTORC2 activation rate constant by pAKT-T308 kf11a (1/min)")            # S1 File Model 4 Set 1 'kf11a'
    k_mtorc2_pmtorc2_ppakt <- 0.13182567     ; label("mTORC2 activation rate constant by ppAKT kf11b (1/min)")                # S1 File Model 4 Set 1 'kf11b'
    km_mtorc2_pmtorc2  <- 257.03958      ; label("mTORC2 activation Michaelis constant km11 (nM)")                        # S1 File Model 4 Set 1 'km11'
    k_pmtorc2_mtorc2  <- 1757.9236      ; label("pmTORC2 inactivation rate constant kr11 (1/min)")                       # S1 File Model 4 Set 1 'kr11'

    # --- R12: TSC2 <-> pTSC2 (inhibited by pAKT308 & ppAKT) --------------
    k_tsc2_ptsc2_pakt308 <- 3.3884416      ; label("TSC2 phosphorylation rate constant by pAKT-T308 kf12a (1/min)")         # S1 File Model 4 Set 1 'kf12a'
    k_tsc2_ptsc2_ppakt <- 25.468303      ; label("TSC2 phosphorylation rate constant by ppAKT kf12b (1/min)")             # S1 File Model 4 Set 1 'kf12b'
    km_tsc2_ptsc2  <- 1.2246162      ; label("TSC2 phosphorylation Michaelis constant km12 (nM)")                     # S1 File Model 4 Set 1 'km12'
    k_ptsc2_tsc2  <- 0.47752927     ; label("pTSC2 dephosphorylation rate constant kr12 (1/min)")                    # S1 File Model 4 Set 1 'kr12'

    # --- R13: mTORC1 <-> pmTORC1 (inhibited by unphosphorylated TSC2) ----
    k_mtorc1_pmtorc1  <- 0.1599558      ; label("mTORC1 activation rate constant kf13 (1/min)")                          # S1 File Model 4 Set 1 'kf13'
    slope_inhibition_tsc2_mtorc1  <- 3.8370725      ; label("TSC2 inhibition constant on mTORC1 activation ki13 (1/nM)")             # S1 File Model 4 Set 1 'ki13'
    k_pmtorc1_mtorc1  <- 0.015100802    ; label("pmTORC1 inactivation rate constant kr13 (1/min)")                       # S1 File Model 4 Set 1 'kr13'

    # --- R14: S6K1 <-> pS6K1 (phosphorylated by pmTORC1) -----------------
    k_s6k1_ps6k1  <- 59.84116       ; label("S6K1 phosphorylation catalytic rate constant by pmTORC1 kf14 (1/min)")  # S1 File Model 4 Set 1 'kf14'
    km_s6k1_ps6k1  <- 0.013273945    ; label("S6K1 phosphorylation Michaelis constant km14 (nM)")                     # S1 File Model 4 Set 1 'km14'
    k_ps6k1_s6k1  <- 88.511561      ; label("pS6K1 dephosphorylation rate constant kr14 (1/min)")                    # S1 File Model 4 Set 1 'kr14'

    # --- Experimental input / forcing parameters (held constant across all
    #     GA runs in S1 File and Model 4.txtbc) ---------------------------
    ins_basal    <- fixed(0.01) ; label("Basal insulin input signal InsB0 (unitless)")                       # S1 File Model 4 'InsB0' = 0.01
    ins_stim     <- fixed(1)    ; label("Acute insulin stimulation step amplitude Ins0 (unitless)")          # S1 File Model 4 'Ins0' = 1
    traf2        <- fixed(100)  ; label("Total TRAF2 E3 ligase concentration traf (nM)")                     # S1 File Model 4 'traf' = 100; reduced to 10 (90% loss) for TRAF2-/-
    t_stim_start <- fixed(5000) ; label("Insulin stimulation onset after pre-equilibration Timeinput1 (min)") # Model 4.txtbc Timeinput1 = 5000
    t_stim_dur   <- fixed(2000) ; label("Insulin stimulation duration Tinfinput1 (min)")                     # Model 4.txtbc Tinfinput1 = 2000
  })

  model({
    # ===================================================================
    # 1. Insulin step input (Model 4.txtbc MODEL VARIABLES: Ins).
    #    Pre-equilibration runs from t = 0 to t_stim_start under ins_basal;
    #    acute stimulation adds ins_stim on [t_stim_start, t_stim_start + t_stim_dur).
    # ===================================================================
    if (time >= t_stim_start && time < t_stim_start + t_stim_dur) {
      ins <- ins_stim
    } else {
      ins <- 0
    }

    # ===================================================================
    # 2. Reaction rates R1-R14 (nM/min), following the authors' executable
    #    IQM deposit Model 4.txtbc (which resolves typos in S1 Table: the
    #    pmTORC1 feedback factor 1 + ki1*pmtorc1 in R1, pIRS activation of
    #    OTUD7B in R3, the R9/R10 km9/km10 pairing, and pmTORC1 catalysis
    #    in R14; see vignette Assumptions and deviations).
    # ===================================================================
    r1  <- vmax_insr_pinsr * insr * (ins + ins_basal) / ((km_insr_pinsr + insr) * (1 + slope_inhibition_pmtorc1_insr * pmtorc1)) - k_pinsr_insr * pinsr
    r2  <- k_irs_pirs * irs * pinsr / ((km_irs_pirs + irs) * (1 + slope_inhibition_ps6k1_irs * ps6k1)) - k_pirs_irs * pirs
    r3  <- k_otud7b_aotud7b * pirs * otud7b / (km_otud7b_aotud7b + otud7b) - k_aotud7b_otud7b * aotud7b
    r4  <- k_ubi_mlst8_mlst8 * aotud7b * ubi_mlst8 / (km_ubi_mlst8_mlst8 + ubi_mlst8) - k_mlst8_ubi_mlst8 * mlst8 * traf2
    r5  <- kon_raptor_ubi_mlst8 * ubi_mlst8 * raptor - koff_raptor_ubi_mlst8 * mtorc1
    r6  <- kon_mlst8_sin1 * sin1 * mlst8 - koff_mlst8_sin1 * mtorc2
    r7  <- k_akt_pakt308 * pirs * akt / (km_akt_pakt308 + akt) - k_pakt308_akt * pakt308
    r8  <- k_akt_pakt473 * pmtorc2 * akt / (km_akt_pakt473 + akt) - k_pakt473_akt * pakt473
    r9  <- k_akt_pakt308 * pirs * pakt473 / (km_pakt473_ppakt + pakt473) - k_pakt308_akt * ppakt
    r10 <- k_akt_pakt473 * pmtorc2 * pakt308 / (km_pakt308_ppakt + pakt308) - k_pakt473_akt * ppakt
    r11 <- (k_mtorc2_pmtorc2_pakt308 * pakt308 + k_mtorc2_pmtorc2_ppakt * ppakt) * mtorc2 / (km_mtorc2_pmtorc2 + mtorc2) - k_pmtorc2_mtorc2 * pmtorc2
    r12 <- tsc2 * (k_tsc2_ptsc2_pakt308 * pakt308 + k_tsc2_ptsc2_ppakt * ppakt) / (km_tsc2_ptsc2 + tsc2) - k_ptsc2_tsc2 * ptsc2
    r13 <- k_mtorc1_pmtorc1 * mtorc1 / (1 + slope_inhibition_tsc2_mtorc1 * tsc2) - k_pmtorc1_mtorc1 * pmtorc1
    r14 <- k_s6k1_ps6k1 * pmtorc1 * (s6k1 / (km_s6k1_ps6k1 + s6k1)) - k_ps6k1_s6k1 * ps6k1

    # ===================================================================
    # 3. Balance equations (22 ODEs, Model 4.txtbc reactions / S2 Table
    #    with +r6 restored on d/dt(mtorc2); 9 exact moiety conservation laws).
    # ===================================================================
    d/dt(insr)      <- -r1
    d/dt(pinsr)     <-  r1
    d/dt(irs)       <- -r2
    d/dt(pirs)      <-  r2
    d/dt(otud7b)    <- -r3
    d/dt(aotud7b)   <-  r3
    d/dt(mlst8)     <-  r4 - r6
    d/dt(ubi_mlst8) <- -r4 - r5
    d/dt(raptor)    <- -r5
    d/dt(sin1)      <- -r6
    d/dt(mtorc2)    <-  r6 - r11
    d/dt(pmtorc2)   <-  r11
    d/dt(mtorc1)    <-  r5 - r13
    d/dt(pmtorc1)   <-  r13
    d/dt(akt)       <- -r7 - r8
    d/dt(pakt473)   <-  r8 - r9
    d/dt(pakt308)   <-  r7 - r10
    d/dt(ppakt)     <-  r9 + r10
    d/dt(s6k1)      <- -r14
    d/dt(ps6k1)     <-  r14
    d/dt(tsc2)      <- -r12
    d/dt(ptsc2)     <-  r12

    # ===================================================================
    # 4. Initial conditions (nM), Model 4.txtbc MODEL STATE INFORMATION.
    #    States not listed start at rxode2's default of 0. Nominal total
    #    abundance of every conserved protein pool is 100 nM; MLST8 and
    #    Raptor start complexed in mTORC1(0) = 100 nM and equilibrate
    #    during the 5000 min pre-stimulation window.
    # ===================================================================
    insr(0)   <- 100
    irs(0)    <- 100
    otud7b(0) <- 100
    sin1(0)   <- 100
    mtorc1(0) <- 100
    akt(0)    <- 100
    s6k1(0)   <- 100
    tsc2(0)   <- 100

    # ===================================================================
    # 5. Composite observables matching Model 4.txtbc MODEL VARIABLES
    #    (total Western-blot readouts in nM; ps6k1, ptsc2 and mlst8 are
    #    direct ODE states).
    # ===================================================================
    ubi_mlst8_total <- ubi_mlst8 + mtorc1 + pmtorc1
    pakt473_total   <- pakt473 + ppakt
    pakt308_total   <- pakt308 + ppakt
    mtorc2_total    <- mtorc2 + pmtorc2
    mtorc1_total    <- mtorc1 + pmtorc1
  })
}
