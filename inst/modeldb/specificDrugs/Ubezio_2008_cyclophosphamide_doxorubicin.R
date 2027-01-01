Ubezio_2008_cyclophosphamide_doxorubicin <- function() {
  description <- "Individual-patient mechanistic tumour cell-kill and resistance model of pre-operative cyclophosphamide + doxorubicin (AC) chemotherapy in large operable breast cancer (Ubezio 2008). Tumour cells are split into drug-sensitive cycling and quiescent pools and drug-resistant cycling and quiescent pools that grow by the Bertuzzi-Gandolfi balanced-growth theory with natural cell loss from quiescence only (doubling time Td, cell-cycle time Tc, growth fraction GF from %Ki67+, recycling rate gamma); each AC cycle kills a fixed fraction (1 - Sp) of sensitive cycling and (1 - Sq) of sensitive quiescent cells, and killed cells pass through three dying stages at rate k before they are lost. Options cover the paper's Level I (no resistance), Level II (initial resistant fraction IniR = 1 - fsen, or the alternative drug-induced resistance Rind) and Level III (sensitivity shift to Sp2 / Sq2 after time tshift). The paper fitted each of 35 patients separately with no population model; ini() holds the complete parameter set of the patient deposited with the authors' simulation program (patient 6B, the Figure 2B case, a Level II fit). Each AC cycle is a unit bolus into the depot_kpd pulse compartment; the observation is total tumour volume in cm^3 (1 cm^3 = 1e9 cells)."
  reference <- paste(
    "Ubezio P, Cameron D.",
    "Cell killing and resistance in pre-operative breast cancer chemotherapy.",
    "BMC Cancer. 2008;8:201. doi:10.1186/1471-2407-8-201.",
    "Parameter values from Additional file 1 (PAOTherapyA Excel program,",
    "worked example patient 6B; sheets 'data', 'growth' and 'drugs').",
    sep = " "
  )
  vignette <- "Ubezio_2008_cyclophosphamide_doxorubicin"
  paper_specific_compartments <- c(
    "quiescent_cells",
    "cycling_cells_resistant",
    "quiescent_cells_resistant"
  )
  paper_specific_parameters <- c(
    "growth_fraction",
    "k_quiescent_cells_cycling_cells",
    "lf_survival_cycling_shifted",
    "lf_survival_quiescent",
    "lf_survival_quiescent_shifted",
    "lt_cell_cycle",
    "f_resistance_induced",
    "tshift",
    "lf_survival_cycling"
  )

  units <- list(
    time = "day",
    dosing = "relative AC dose (1 = one full cycle of cyclophosphamide 1 g/m^2 + doxorubicin 50 mg/m^2) into the depot_kpd pulse compartment",
    concentration = "cm^3 (tumour volume; 1 cm^3 = 1e9 tumour cells; not a drug concentration)"
  )
  dosing <- "depot_kpd"

  compartmentData <- list(
    depot_kpd = list(
      analyte = "cyclophosphamide + doxorubicin (relative dose pulse)",
      units = "relative dose",
      specimen = "not applicable",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "drug-sensitive cycling tumour cells",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    quiescent_cells = list(
      analyte = "drug-sensitive quiescent tumour cells",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    cycling_cells_resistant = list(
      analyte = "drug-resistant cycling tumour cells",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    quiescent_cells_resistant = list(
      analyte = "drug-resistant quiescent tumour cells",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "killed tumour cells, first dying stage",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "killed tumour cells, second dying stage",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "killed tumour cells, third dying stage",
      units = "cm^3 (1e9 cells)",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "Large operable (T2 or T3) primary breast cancer treated with pre-operative (neoadjuvant) chemotherapy; 11 of 35 patients had up to three months of prior hormone therapy without tumour shrinkage",
    dose_range = "Cyclophosphamide 1 g/m^2 + doxorubicin 50 mg/m^2 every three weeks (model schedule days 0, 22, 43, 64 and 85)",
    regions = "Not stated (clinical co-author at Edinburgh University, UK)",
    tumor_volume_range = "22-204 cm^3 at day 0 (mean 70, median 58)",
    ki67_mean_sd = "37% (SD 24%) Ki67-positive cells at the start of treatment",
    notes = "Tumour volume measured weekly for at least six weeks by calliper (ellipsoid formula, third dimension the mean of the other two); detection limit 0.1 cm^3. Each patient was fitted separately by maximum likelihood on log volume over a grid of 18 tumour-growth types (Td = 30, 150 or 10000 days; Tc = 2, 5 or 8 days; gamma = 0 or 0.01 per day; GF fixed to the patient's %Ki67+). Best-fit levels: Level I 17/35, Level II 9/35, Level III 9/35 (Table 1). The packaged parameters are those of one patient (6B), not a population typical value."
  )

  ini({
    # Patient 6B as deposited in Additional file 1 (PAOTherapyA, the
    # authors' Excel program). Its data are the Figure 2B time course.
    # Estimated per patient in the paper: V0, Sp, Sq, k, IniR (or Rind),
    # Sp2 / Sq2 for Level III, and the log-scale residual SD. Td, Tc, GF and
    # gamma are fixed per patient (growth-type grid; GF from %Ki67+).
    lrbase_tumor <- log(182.83035656237173)
    label("Tumour volume at the start of treatment V0 (cm^3)") # Additional file 1, sheet 'data': 'Start vol (cm3): 182.83'; sheet 'growth': 'Start Volume: 182.83'

    ltdoubling_tumor <- fixed(log(30))
    label("Unperturbed tumour doubling time Td (day)") # Additional file 1, sheet 'growth': 'Td 30'; Appendix 2 grid value Td = 30 (fast tumour)
    lt_cell_cycle <- fixed(log(8))
    label("Cell-cycle time of cycling cells Tc (day)") # Additional file 1, sheet 'growth': 'Tc 8'; Appendix 2 grid value Tc = 8 days
    growth_fraction <- fixed(0.37)
    label("Growth fraction GF, the patient's %Ki67+ (fraction)") # Additional file 1, sheet 'growth': 'GF 0.37'; Methods: GF estimated by %Ki67+
    k_quiescent_cells_cycling_cells <- fixed(0)
    label("Recycling rate gamma, quiescent to cycling (1/day)") # Additional file 1, sheet 'growth': 'g 0'; Appendix 2 grid value gamma = 0

    lf_survival_cycling <- log(0.071680137771371152)
    label("Fraction of sensitive cycling cells surviving one AC cycle Sp (fraction)") # Additional file 1, sheet 'drugs': 'Fraction of cells surviving ... proliferant 0.0717'
    lf_survival_quiescent <- log(0.83322729063981427)
    label("Fraction of sensitive quiescent cells surviving one AC cycle Sq (fraction)") # Additional file 1, sheet 'drugs': 'quiescent 0.8332'
    # Level III second-phase surviving fractions. Patient 6B is a Level II
    # fit with no sensitivity shift, so Sp2 = Sp and Sq2 = Sq and tshift is
    # inert; for a Level I or II fit keep lsp2 = lsp and lsq2 = lsq.
    lf_survival_cycling_shifted <- fixed(log(0.071680137771371152))
    label("Level III fraction of sensitive cycling cells surviving one AC cycle after tshift Sp2 (fraction)") # Table 1 Level III; equal to Sp for the Level II patient 6B
    lf_survival_quiescent_shifted <- fixed(log(0.83322729063981427))
    label("Level III fraction of sensitive quiescent cells surviving one AC cycle after tshift Sq2 (fraction)") # Table 1 Level III; equal to Sq for the Level II patient 6B
    tshift <- fixed(60)
    label("Level III time of the sensitivity shift (day)") # Results: shift after 20 (5 patients) or 60 days (4 patients); Figure 2C caption 'up to day 60'

    lfsen <- log(1 - 0.0081185461778048775)
    label("Fraction of cells drug-sensitive at the start of treatment, 1 - IniR (fraction)") # Additional file 1, sheet 'drugs': 'Initial fraction of resistant cells 0.00812' (IniR)
    f_resistance_induced <- fixed(0)
    label("Fraction of surviving sensitive cells becoming resistant at each AC cycle Rind (fraction)") # Additional file 1, sheet 'drugs': 'Frequency of resistant mutations induced by treat. 0'

    ldamage_transit <- log(0.51453754771340121)
    label("Dying-stage transit rate constant k (1/day)") # Additional file 1, sheet 'drugs': 'Cell loss delay 0.5145'; Methods constraint 0.5 <= k < 1

    lkel <- fixed(log(100))
    label("Decay rate of the AC kill pulse, a numerical device for the instantaneous kill (1/day)") # not a paper parameter: 99% of each pulse acts within 0.05 day

    expSd <- 0.0787399861495055
    label("Residual SD of natural-log tumour volume (unitless)") # Additional file 1, sheet 'data': 'sigma 0.0787'; Methods: Gaussian errors on log volume, SD a fitted parameter
  })

  model({
    v0 <- exp(lrbase_tumor)
    tdoubling_tumor <- exp(ltdoubling_tumor)
    t_cell_cycle <- exp(lt_cell_cycle)
    f_survival_cycling <- exp(lf_survival_cycling)
    f_survival_quiescent <- exp(lf_survival_quiescent)
    f_survival_cycling_shifted <- exp(lf_survival_cycling_shifted)
    f_survival_quiescent_shifted <- exp(lf_survival_quiescent_shifted)
    fsen <- exp(lfsen)
    damageTransit <- exp(ldamage_transit)
    kel <- exp(lkel)

    # Bertuzzi-Gandolfi balanced growth with natural loss from quiescent
    # cells only (Appendix 1 eq. 4; Appendix 2). b = ln(2)/Td is the growth
    # rate, u the division rate per cycling cell, muq the natural loss rate
    # of quiescent cells and theta the probability that a newborn cell
    # re-enters the cycle.
    kgrow <- log(2) / tdoubling_tumor
    ebtc <- exp(kgrow * t_cell_cycle)
    udiv <- kgrow / (ebtc - 1)
    tpot <- tdoubling_tumor / growth_fraction * (ebtc - 1)
    muq <- log(2) * (1 / tpot - 1 / tdoubling_tumor) / (1 - growth_fraction)
    theta <- 0.5 * ebtc - 0.5 * k_quiescent_cells_cycling_cells * (2 - ebtc) / (muq + kgrow)

    # Level III sensitivity shift: cycles given at or after tshift use
    # Sp2 / Sq2.
    spt <- f_survival_cycling
    sqt <- f_survival_quiescent
    if (t >= tshift) {
      spt <- f_survival_cycling_shifted
      sqt <- f_survival_quiescent_shifted
    }

    # Each AC cycle is a unit bolus into depot_kpd that decays at kel; the
    # integrated hazard of a unit bolus is -log(surviving fraction), so a
    # full cycle leaves Sp (cycling) and Sq (quiescent) of the sensitive
    # cells. With induced resistance, a fraction Rind of the survivors
    # moves to the resistant pools: the total hazard leaves Sp * (1 - Rind)
    # sensitive and fkill_p sends exactly (1 - Sp) to the dying stages and
    # Sp * Rind to the resistant pool (Appendix 1 treatment equations).
    pulse <- kel * depot_kpd
    hkill_p <- -log(spt * (1 - f_resistance_induced))
    hkill_q <- -log(sqt * (1 - f_resistance_induced))
    fkill_p <- (1 - spt) / (1 - spt * (1 - f_resistance_induced))
    fkill_q <- (1 - sqt) / (1 - sqt * (1 - f_resistance_induced))

    d/dt(depot_kpd) <- -pulse
    d/dt(cycling_cells) <- (2 * theta - 1) * udiv * cycling_cells + k_quiescent_cells_cycling_cells * quiescent_cells - hkill_p * pulse * cycling_cells
    d/dt(quiescent_cells) <- 2 * (1 - theta) * udiv * cycling_cells - (muq + k_quiescent_cells_cycling_cells) * quiescent_cells - hkill_q * pulse * quiescent_cells
    d/dt(cycling_cells_resistant) <- (2 * theta - 1) * udiv * cycling_cells_resistant + k_quiescent_cells_cycling_cells * quiescent_cells_resistant + (1 - fkill_p) * hkill_p * pulse * cycling_cells
    d/dt(quiescent_cells_resistant) <- 2 * (1 - theta) * udiv * cycling_cells_resistant - (muq + k_quiescent_cells_cycling_cells) * quiescent_cells_resistant + (1 - fkill_q) * hkill_q * pulse * quiescent_cells
    d/dt(damaged_cells1) <- fkill_p * hkill_p * pulse * cycling_cells + fkill_q * hkill_q * pulse * quiescent_cells - damageTransit * damaged_cells1
    d/dt(damaged_cells2) <- damageTransit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- damageTransit * (damaged_cells2 - damaged_cells3)

    # Initial pools (Appendix 1): GF of the cells are cycling and a
    # fraction IniR = 1 - fsen is resistant.
    cycling_cells(0) <- v0 * growth_fraction * fsen
    quiescent_cells(0) <- v0 * (1 - growth_fraction) * fsen
    cycling_cells_resistant(0) <- v0 * growth_fraction * (1 - fsen)
    quiescent_cells_resistant(0) <- v0 * (1 - growth_fraction) * (1 - fsen)

    # Total tumour cells (sensitive, resistant and dying-not-yet-lost) in
    # cm^3 (1 cm^3 = 1e9 cells, Appendix 1).
    tumor_vol <- cycling_cells + quiescent_cells + cycling_cells_resistant + quiescent_cells_resistant + damaged_cells1 + damaged_cells2 + damaged_cells3
    tumor_vol ~ lnorm(expSd)
  })
}
