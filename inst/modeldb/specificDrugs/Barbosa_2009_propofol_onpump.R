Barbosa_2009_propofol_onpump <- function() {
  description <- paste0(
    "Pharmacodynamic sigmoid Emax model of the Bispectral Index (BIS) versus ",
    "measured plasma propofol concentration during emergence from on-pump ",
    "(cardiopulmonary-bypass, CPB) coronary artery bypass graft surgery ",
    "(Barbosa 2009). BIS falls from a drug-free baseline to a minimum plateau ",
    "as the measured plasma concentration rises. The off-pump (OPCAB) arm was ",
    "fitted as a separate sigmoid Emax curve (see Barbosa_2009_propofol_offpump). ",
    "Naive-pooled GraphPad fit of per-sample concentration-BIS pairs: typical-value ",
    "only, no between-subject variability, with a placeholder additive residual ",
    "error (see vignette Assumptions and deviations)."
  )
  reference <- paste(
    "Barbosa RAG, Jorge Santos SR, White PF, Pereira VA, Silva Filho CR,",
    "Malbouisson LMS, Carmona MJC. Effects of cardiopulmonary bypass on",
    "propofol pharmacokinetics and bispectral index during coronary surgery.",
    "Clinics (Sao Paulo). 2009;64(3):215-221.",
    "doi:10.1590/S1807-59322009000300012.",
    sep = " "
  )
  vignette <- "Barbosa_2009_propofol"
  units <- list(
    time = "min",
    dosing = "(none; PD driven by measured plasma propofol concentration)",
    concentration = "ug/mL (measured plasma propofol)"
  )

  covariateData <- list(
    CP_PROPOFOL_UGML = list(
      description = paste0(
        "Measured plasma propofol concentration (HPLC assay) supplied per ",
        "observation record as the time-varying driver of the BIS Emax model."
      ),
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Unlike the founding GarrazaObaldia 2024 use, where this column is the ",
        "TCI-controller-predicted concentration, here it is an assayed value: ",
        "Barbosa 2009 measured plasma propofol by high-performance liquid ",
        "chromatography (limit of quantification 0.10 mg/L) and plotted BIS ",
        "against those measurements (Figure 4). 1 ug/mL = 1 mg/L, so the ",
        "Table 3 EC50 in mg/L is used directly. Set to 0 before induction and ",
        "after washout."
      ),
      source_name = "plasma propofol concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    age_range = "52-75 years",
    age_median = "62 years (mean; SD 8)",
    weight_range = "75 kg (mean; SD 11)",
    sex_female_pct = 10,
    disease_state = paste0(
      "Adults scheduled for elective on-pump coronary artery bypass graft ",
      "surgery with cardiopulmonary bypass (CPB); left ventricular ejection ",
      "fraction > 50% and normal hepatic function."
    ),
    dose_range = paste0(
      "Propofol target-controlled infusion (Diprifusor, Marsh model) to a ",
      "predicted plasma concentration of 2 ug/mL during surgery, reduced to ",
      "1 ug/mL at end of surgery; total 1452 +/- 256 mg infused. Sufentanil ",
      "0.5 ug/kg/h co-administered. No propofol dose is modelled here."
    ),
    regions = "Brazil (University of Sao Paulo)",
    notes = paste0(
      "Mean CPB duration 79 +/- 23 min, core temperature 32-34 C. BIS values ",
      "were paired with simultaneous arterial plasma propofol samples (290 ",
      "samples in this arm). The sigmoid Emax PD model was fitted by GraphPad ",
      "Prism v3.0 (R^2 = 0.96; Barbosa 2009 Table 3, CABG column). Because ",
      "the fit is a naive pool of concentration-BIS pairs, the reported 95% ",
      "CIs are curve-fit uncertainties, not between-subject variability."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Sigmoid Emax parameters, Barbosa 2009 Table 3, CABG (on-pump /
    # CPB) column. "Best-fit values (Mean (95% CI))" from a GraphPad
    # Prism v3.0 sigmoid Emax fit (R^2 = 0.96) of BIS against measured
    # plasma propofol concentration (Figure 4, solid curve). Naive
    # pooled fit: the CIs are fit uncertainty, so no IIV is encoded.
    #
    # The printed model equation (Methods) reads
    #   Y = EMAX + (E0 - EMAX) * X^h / (EC50^h + X^h),
    # which is INCREASING in X (Y = EMAX at X = 0, Y = E0 as X -> inf) and
    # so contradicts both its own prose ("Y starts at the top E0 ... goes
    # to the bottom EMAX") and Figure 4 (BIS falls as concentration rises).
    # It is encoded here in the figure- and prose-consistent decreasing
    # (inhibitory) form; see vignette Assumptions and deviations.
    # ------------------------------------------------------------------

    le0 <- log(93)
    label("Log of baseline (drug-free) Bispectral Index (unitless)")
    # Table 3 CABG 'Baseline (BIS)' = 93 (95% CI 86 to 100).

    lrmax_bis <- log(30.4)
    label("Log of minimum (maximal-effect plateau) Bispectral Index (unitless)")
    # Table 3 CABG 'Emax (minimum BIS value)' = 30.4 (95% CI 20.0 to 40.8).

    lec50 <- log(0.6)
    label("Log of plasma propofol concentration at half-maximal BIS effect (ug/mL)")
    # Table 3 CABG 'EC50 (mg L-1)' printed '06' = 0.6 (95% CI 0.4 to 0.8);
    # mg/L is numerically equal to ug/mL.

    hill <- 1.4
    label("Hill coefficient of the BIS concentration-response curve (unitless)")
    # Table 3 CABG 'Hillslope' = 1.4 (95% CI 0.8 to 2.1). GraphPad
    # natural-scale estimate, so the bare (un-logged) canonical is used.

    # Residual-error placeholder. Barbosa 2009 reports only the GraphPad
    # goodness of fit (R^2 = 0.96) and no residual-error magnitude, so this
    # additive SD is a placeholder for simulation, not a source value;
    # see the vignette Assumptions and deviations section.
    addSd_BIS <- 5
    label("Placeholder additive residual error on BIS; not from the source (unitless)")
  })

  model({
    # Measured plasma propofol concentration (ug/mL = mg/L), supplied per
    # record as the PD driver.
    conc <- CP_PROPOFOL_UGML

    # Back-transform the log-scale structural parameters.
    e0 <- exp(le0)
    rmax_bis <- exp(lrmax_bis)
    ec50 <- exp(lec50)

    # Inhibitory sigmoid Emax: BIS declines from the baseline e0 (at
    # conc = 0) to the minimum plateau rmax_bis (as conc -> inf), half-way
    # at conc = ec50. Equivalent to Barbosa 2009's intended form
    #   BIS = EMAX + (E0 - EMAX) * EC50^h / (EC50^h + conc^h).
    BIS <- rmax_bis + (e0 - rmax_bis) * ec50^hill / (ec50^hill + conc^hill)

    BIS ~ add(addSd_BIS)
  })
}
