Bendell_2015_onatasertib <- function() {
  description <- paste(
    "Direct inhibitory (Imax) concentration-effect models for five",
    "peripheral-blood phosphoprotein biomarkers of mTORC1 / mTORC2",
    "inhibition by onatasertib (CC-223), an oral dual mTORC1/mTORC2 kinase",
    "inhibitor, in adults with advanced solid tumors or multiple myeloma",
    "(first-in-human phase 1 dose escalation, 7.5-60 mg once daily). Each",
    "endpoint is the percent change from the patient's predose baseline in",
    "the phosphorylated biomarker measured by flow cytometry after ex vivo",
    "stimulation of whole blood: pS6RP in B cells and in monocytes, p4EBP1",
    "in T cells, and pAKT in B cells and in monocytes. Each is a separate",
    "direct-effect fit of the form",
    "cfb = -imax * C / (ec50 + C),",
    "so the change is 0 at zero concentration and falls towards -imax",
    "percentage points at saturating concentration. PD-only model:",
    "onatasertib plasma concentration is supplied as the time-varying",
    "covariate CP_ONATASERTIB_NGML (ng/mL); the source reports its PK",
    "parameters only as summary (noncompartmental-type) statistics, so no PK",
    "model is packaged. The EC50 values are printed in the paper; the",
    "maximal inhibitions are not, and were recovered by the maintainers",
    "from the plateau of each population-prediction (PRED) line of",
    "Figure 4 with the printed EC50 held fixed. No inter-individual",
    "variability or residual error was reported.",
    sep = " "
  )

  reference <- paste(
    "Bendell JC, Kelley RK, Shih KC, Grabowsky JA, Bergsland E, Jones S,",
    "Martin T, Infante JR, Mischel PS, Matsutani T, Xu S, Wong L, Liu Y,",
    "Wu X, Mortensen DS, Chopra R, Hege K, Munster PN.",
    "A phase I dose-escalation study to assess safety, tolerability,",
    "pharmacokinetics, and preliminary efficacy of the dual",
    "mTORC1/mTORC2 kinase inhibitor CC-223 in patients with advanced",
    "solid tumors or multiple myeloma.",
    "Cancer 2015;121(19):3481-3490. doi:10.1002/cncr.29422.",
    sep = " "
  )

  vignette <- "Bendell_2015_onatasertib"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external onatasertib plasma-concentration covariate)",
    concentration = "(each observation is the percent change from predose baseline in a stimulated-blood phosphoprotein, %; driving covariate CP_ONATASERTIB_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_ONATASERTIB_NGML = list(
      description = "Instantaneous onatasertib (CC-223) plasma concentration at the time of each biomarker blood sample, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives every term",
        "-imax * C / (ec50 + C).",
        "In Bendell 2015 the x-axis of Figure 4 is the CC-223 plasma",
        "concentration ('CC-223 (ng/mL)') paired with each biomarker",
        "sample on day -1 (single dose) and day 15 (repeated daily",
        "dosing), measured by a validated chiral LC-MS method",
        "(Methods, Pharmacokinetic Evaluation). Observed range in the",
        "Figure 4 data: 0 to about 1300 ng/mL. Geometric mean Cmax",
        "188, 269 and 319 ng/mL after a single 30, 45 and 60 mg dose",
        "and 293, 417 and 480 ng/mL on day 15 (Supporting Table S1).",
        "Set to 0 outside the drug-exposure window (every predicted",
        "change is then exactly 0)."
      ),
      source_name = "CC-223 plasma concentration (Figure 4 x-axis)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "25-80 years (mean 50)",
    sex_female_pct = round(100 * 19 / 28, 1),
    disease_state = paste(
      "Adults with advanced solid tumors (colorectal 21%, breast 11%,",
      "pancreatic 11%, non-small cell lung, glioblastoma,",
      "hepatocellular and salivary gland 7% each, other 29%) or",
      "multiple myeloma, progressed on or intolerant of standard",
      "therapy; ECOG 0 (57%), 1 (39%) or 2 (4%); 50% had received more",
      "than 3 prior regimens (Bendell 2015 Table 1). Diabetes",
      "requiring treatment was an exclusion criterion."
    ),
    dose_range = "CC-223 7.5, 15, 30, 45 or 60 mg orally: a single dose on day -1 followed by once-daily dosing from day 1 in 28-day cycles, fasted",
    regions = "United States (multicentre)",
    notes = paste(
      "Part A (dose escalation) of a phase 1/2 study (NCT01177397).",
      "28 patients enrolled and dosed, 27 evaluable for PK. The number",
      "of patients contributing to each concentration-effect fit is not",
      "reported; the single-dose biomarker summaries of Supporting",
      "Table S2 have 6-9 patients per cohort at 30, 45 and 60 mg."
    )
  )

  # The five observations are paper-specific endpoints (first sighting);
  # they are declared here rather than minted as register canonicals.
  paper_specific_compartments <- c(
    "ps6rp_bcell_cfb",
    "ps6rp_monocyte_cfb",
    "p4ebp1_tcell_cfb",
    "pakt_bcell_cfb",
    "pakt_monocyte_cfb"
  )

  ini({
    # ==================================================================
    # Direct inhibitory model of the percent change from baseline in each
    # stimulated-blood phosphoprotein against the CC-223 plasma
    # concentration, fitted in NONMEM 7.2 (Bendell 2015 Results,
    # 'Exposure-Response Analysis and PK/PD Correlation'; Figure 4).
    #
    # EC50: printed in the Results text and in each Figure 4 panel title.
    # Imax: NOT printed. Recovered by the maintainers from the red PRED
    # line of each Figure 4 panel (the journal's 600 x 673 px raster):
    # the line was isolated by colour (legend swatch excluded), the axes
    # calibrated on the 200 ng/mL x ticks and the 25 / 50 %-point y
    # ticks, and -imax * C / (ec50 + C) refit with ec50 held at the
    # printed value to the traced points at C >= 400 ng/mL, where the
    # line is the plateau that imax sets. The recovered imax moves by at
    # most 0.3 percentage points between 200 and 600 ng/mL cut-offs
    # (1.9 for pAKT in B cells). See the vignette 'Digitisation'.
    # ==================================================================

    # ---- pS6RP in stimulated B cells (Figure 4A) ----
    limax_ps6rp_bcell <- log(80.6)
    label("Log maximal decrease in stimulated B-cell pS6RP (%)")
    # Figure 4A PRED plateau, digitised; no printed value.
    lec50_ps6rp_bcell <- log(20.3)
    label("Log CC-223 concentration for half-maximal B-cell pS6RP inhibition (ng/mL)")
    # Results text and Figure 4A: EC50 = 20.3 ng/mL.

    # ---- pS6RP in stimulated monocytes (Figure 4B) ----
    limax_ps6rp_monocyte <- log(87.4)
    label("Log maximal decrease in stimulated monocyte pS6RP (%)")
    # Figure 4B PRED plateau, digitised; no printed value.
    lec50_ps6rp_monocyte <- log(174)
    label("Log CC-223 concentration for half-maximal monocyte pS6RP inhibition (ng/mL)")
    # Results text and Figure 4B: EC50 = 174 ng/mL.

    # ---- p4EBP1 in stimulated T cells (Figure 4C) ----
    limax_p4ebp1_tcell <- log(66.5)
    label("Log maximal decrease in stimulated T-cell p4EBP1 (%)")
    # Figure 4C PRED plateau, digitised; no printed value.
    lec50_p4ebp1_tcell <- log(113)
    label("Log CC-223 concentration for half-maximal T-cell p4EBP1 inhibition (ng/mL)")
    # Results text and Figure 4C: EC50 = 113 ng/mL.

    # ---- pAKT in stimulated B cells (Figure 4D) ----
    limax_pakt_bcell <- log(80.0)
    label("Log maximal decrease in stimulated B-cell pAKT (%)")
    # Figure 4D PRED plateau, digitised; no printed value. This panel's
    # line is not reproduced by a hyperbolic curve with the printed
    # EC50 below about 600 ng/mL (vignette 'Assumptions').
    lec50_pakt_bcell <- log(50.4)
    label("Log CC-223 concentration for half-maximal B-cell pAKT inhibition (ng/mL)")
    # Results text and Figure 4D: EC50 = 50.4 ng/mL.

    # ---- pAKT in stimulated monocytes (Figure 4E) ----
    limax_pakt_monocyte <- log(70.3)
    label("Log maximal decrease in stimulated monocyte pAKT (%)")
    # Figure 4E PRED plateau, digitised; no printed value.
    lec50_pakt_monocyte <- log(85.0)
    label("Log CC-223 concentration for half-maximal monocyte pAKT inhibition (ng/mL)")
    # Results text and Figure 4E: EC50 = 85.0 ng/mL.

    # ==================================================================
    # The fits were nonlinear mixed-effects models, but no variance
    # component is reported. Residual SDs are fixed at 0 so the model
    # returns the typical (PRED) curves.
    # ==================================================================
    addSd_ps6rp_bcell_cfb <- fixed(0)
    label("Additive residual error on B-cell pS6RP change; ZERO - not reported in source (%)")
    addSd_ps6rp_monocyte_cfb <- fixed(0)
    label("Additive residual error on monocyte pS6RP change; ZERO - not reported in source (%)")
    addSd_p4ebp1_tcell_cfb <- fixed(0)
    label("Additive residual error on T-cell p4EBP1 change; ZERO - not reported in source (%)")
    addSd_pakt_bcell_cfb <- fixed(0)
    label("Additive residual error on B-cell pAKT change; ZERO - not reported in source (%)")
    addSd_pakt_monocyte_cfb <- fixed(0)
    label("Additive residual error on monocyte pAKT change; ZERO - not reported in source (%)")
  })

  model({
    imax_ps6rp_bcell <- exp(limax_ps6rp_bcell)
    ec50_ps6rp_bcell <- exp(lec50_ps6rp_bcell)
    imax_ps6rp_monocyte <- exp(limax_ps6rp_monocyte)
    ec50_ps6rp_monocyte <- exp(lec50_ps6rp_monocyte)
    imax_p4ebp1_tcell <- exp(limax_p4ebp1_tcell)
    ec50_p4ebp1_tcell <- exp(lec50_p4ebp1_tcell)
    imax_pakt_bcell <- exp(limax_pakt_bcell)
    ec50_pakt_bcell <- exp(lec50_pakt_bcell)
    imax_pakt_monocyte <- exp(limax_pakt_monocyte)
    ec50_pakt_monocyte <- exp(lec50_pakt_monocyte)

    conc <- CP_ONATASERTIB_NGML

    # Percent change from the predose baseline; negative = inhibition of
    # phosphorylation (the sign convention of the Figure 4 y-axes).
    ps6rp_bcell_cfb <- -imax_ps6rp_bcell * conc / (ec50_ps6rp_bcell + conc)
    ps6rp_monocyte_cfb <- -imax_ps6rp_monocyte * conc / (ec50_ps6rp_monocyte + conc)
    p4ebp1_tcell_cfb <- -imax_p4ebp1_tcell * conc / (ec50_p4ebp1_tcell + conc)
    pakt_bcell_cfb <- -imax_pakt_bcell * conc / (ec50_pakt_bcell + conc)
    pakt_monocyte_cfb <- -imax_pakt_monocyte * conc / (ec50_pakt_monocyte + conc)

    ps6rp_bcell_cfb ~ add(addSd_ps6rp_bcell_cfb)
    ps6rp_monocyte_cfb ~ add(addSd_ps6rp_monocyte_cfb)
    p4ebp1_tcell_cfb ~ add(addSd_p4ebp1_tcell_cfb)
    pakt_bcell_cfb ~ add(addSd_pakt_bcell_cfb)
    pakt_monocyte_cfb ~ add(addSd_pakt_monocyte_cfb)
  })
}
