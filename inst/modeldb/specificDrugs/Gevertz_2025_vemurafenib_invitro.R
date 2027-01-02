Gevertz_2025_vemurafenib_invitro <- function() {
  description <- "In vitro (COLO858 BRAF V600E melanoma cell line). Two-population model of drug-induced resistance to vemurafenib: normalized counts of drug-sensitive cells S and drug-resistant cells R grow exponentially; vemurafenib kills both populations and induces sensitive cells to become resistant, with the kill and induction rates switching on through first-order rate-tracking states (gamma1 = gamma2 = 0.01 per hour fixed). The five rate parameters (sensitive and resistant growth, sensitive and resistant drug-induced death, resistance induction) were fitted separately at 0.032, 0.32 and 3.2 uM and are interpolated piecewise linearly in log10(concentration) between those three concentrations, as the authors did to predict the withheld 0.1 and 1 uM experiments and to pose their optimal-control problem. The applied medium concentration is the covariate CONC_VEMURAFENIB_UM, which may vary in time; held constant from time 0 the model reduces exactly to the closed two-equation form fitted in the paper. Deterministic: no between-experiment variability or residual error was estimated (the fit minimized the L1 distance to the replicate-mean normalized cell count)."
  reference <- paste(
    "Gevertz JL, Greene JM, Prosperi S, Comandante-Lou N, Sontag ED.",
    "Understanding therapeutic tolerance through a mathematical model of",
    "drug-induced resistance. NPJ Syst Biol Appl. 2025;11:30.",
    "doi:10.1038/s41540-025-00511-3. PMID: 40204801. PMCID: PMC11982405.",
    "Model structure: Results Eqs 1-2 and Methods Eqs 10-19; best-fit",
    "parameters: Table 1; parameter interpolation: Methods 'Computational",
    "methods' and Supplementary Information S.1; authors' code:",
    "https://github.com/sontaglab/Induced_Resistance.",
    "Author Correction: NPJ Syst Biol Appl. 2026;12:175,",
    "doi:10.1038/s41540-026-00854-5 (removes a duplicated Introduction",
    "paragraph; no model equation or parameter value changed).",
    "Cell-count data: Comandante-Lou N et al. PLoS Comput Biol.",
    "2020;16:e1007688, doi:10.1371/journal.pcbi.1007688.",
    sep = " "
  )
  vignette <- "Gevertz_2025_vemurafenib"
  units <- list(
    time = "h",
    dosing = "none (the applied medium concentration is the covariate CONC_VEMURAFENIB_UM)",
    concentration = "umol/L"
  )

  # S and R of Eqs 1-2 hold normalized cell counts (count / initial count);
  # v_kill_sens, v_kill_resist and v_mut are the rate-tracking states
  # v_{d,S}, v_{d,R} and v_alpha of Eqs 10-14. None is a canonical
  # compartment.
  paper_specific_compartments <- c(
    "sensitive_cells",
    "resistant_cells",
    "v_kill_sens",
    "v_kill_resist",
    "v_mut"
  )

  compartmentData <- list(
    sensitive_cells = list(
      analyte = "drug-sensitive COLO858 melanoma cells (S)",
      units = "(fraction of the initial cell count)",
      specimen = "not applicable",
      verified = TRUE
    ),
    resistant_cells = list(
      analyte = "drug-induced resistant COLO858 melanoma cells (R)",
      units = "(fraction of the initial cell count)",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_kill_sens = list(
      analyte = "effective drug-induced death rate of sensitive cells (v_d,S)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_kill_resist = list(
      analyte = "effective drug-induced death rate of resistant cells (v_d,R)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_mut = list(
      analyte = "effective resistance-induction rate (v_alpha)",
      units = "1/h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_VEMURAFENIB_UM = list(
      description = "Vemurafenib concentration applied to the culture medium (the control input u(t) of the paper)",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects the growth, kill and induction rates by piecewise-linear",
        "interpolation in log10(concentration) between the fitted",
        "concentrations 0.032, 0.32 and 3.2 uM (Methods 'Computational",
        "methods'; Supplementary Information S.1). Values outside",
        "[0.032, 3.2] uM are held at the nearest end (numpy.interp in the",
        "authors' code behaves the same way; the paper restricts its control",
        "set to this interval). In particular a drug-free control (0 uM) is",
        "NOT modelled: it is treated as 0.032 uM. May change over time;",
        "growth rates follow it instantly and the kill and induction rates",
        "follow it through the first-order tracking states (Eqs 10-14)."
      ),
      source_name = "u"
    )
  )

  population <- list(
    species = "in vitro (COLO858 human melanoma cell line, BRAF V600E)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste(
      "COLO858 cells cultured with vemurafenib and imaged by time-lapse",
      "microscopy for 100 h; cell number counted algorithmically",
      "(Comandante-Lou 2020). Four replicate wells per concentration; the",
      "model was fitted to the replicate-mean cell count normalized to its",
      "initial value."
    ),
    concentration_range = "0.032, 0.1, 0.32, 1 and 3.2 uM vemurafenib (continuous exposure); 0.032, 0.32 and 3.2 uM used for fitting, 0.1 and 1 uM withheld for validation",
    n_replicates = 4L,
    observation_window = "0-100 h",
    disease_state = "BRAF V600E-mutant melanoma (cell line)",
    notes = "Results section 'Two-population model adequately captures dynamics over a range of doses'; data from Comandante-Lou N et al., PLoS Comput Biol 2020;16:e1007688."
  )

  ini({
    # Best-fit values at each fitted concentration: Table 1 (rows rS, dS,
    # alpha, rR, dR), all in 1/h. The same values are hard-coded in the
    # authors' final_fits_subplotting_data_2population.m, where dR is
    # parameterized as e * dS (e = 0.4052, 0.1742, 0.0198).
    lkgrow_sens_c0p032 <- log(0.0532); label("Sensitive cell growth rate rS at 0.032 uM (1/h)") # Table 1, 0.032 uM
    lkgrow_sens_c0p32 <- log(0.0722); label("Sensitive cell growth rate rS at 0.32 uM (1/h)") # Table 1, 0.32 uM
    lkgrow_sens_c3p2 <- log(0.0880); label("Sensitive cell growth rate rS at 3.2 uM (1/h)") # Table 1, 3.2 uM

    lkkill_sens_c0p032 <- log(0.1855); label("Drug-induced sensitive cell death rate dS at 0.032 uM (1/h)") # Table 1, 0.032 uM
    lkkill_sens_c0p32 <- log(0.4012); label("Drug-induced sensitive cell death rate dS at 0.32 uM (1/h)") # Table 1, 0.32 uM
    lkkill_sens_c3p2 <- log(0.6924); label("Drug-induced sensitive cell death rate dS at 3.2 uM (1/h)") # Table 1, 3.2 uM

    lkmut_c0p032 <- log(0.2520); label("Rate of drug-induced resistance alpha at 0.032 uM (1/h)") # Table 1, 0.032 uM
    lkmut_c0p32 <- log(0.1963); label("Rate of drug-induced resistance alpha at 0.32 uM (1/h)") # Table 1, 0.32 uM
    lkmut_c3p2 <- log(0.1048); label("Rate of drug-induced resistance alpha at 3.2 uM (1/h)") # Table 1, 3.2 uM

    lkgrow_resist_c0p032 <- log(0.0532); label("Resistant cell growth rate rR at 0.032 uM (1/h)") # Table 1, 0.032 uM (at the fitting bound rR <= rS)
    lkgrow_resist_c0p32 <- log(0.0415); label("Resistant cell growth rate rR at 0.32 uM (1/h)") # Table 1, 0.32 uM
    lkgrow_resist_c3p2 <- log(0.0070); label("Resistant cell growth rate rR at 3.2 uM (1/h)") # Table 1, 3.2 uM

    lkkill_resist_c0p032 <- log(0.0751); label("Drug-induced resistant cell death rate dR at 0.032 uM (1/h)") # Table 1, 0.032 uM
    lkkill_resist_c0p32 <- log(0.0699); label("Drug-induced resistant cell death rate dR at 0.32 uM (1/h)") # Table 1, 0.32 uM
    lkkill_resist_c3p2 <- log(0.0137); label("Drug-induced resistant cell death rate dR at 3.2 uM (1/h)") # Table 1, 3.2 uM

    # Delay (rate-tracking) constants, not estimated: Methods 'Computational
    # methods' ('we decided to fix gamma1 = gamma2 = 0.01') and
    # Supplementary Information S.1 ('fixed at a value of 0.01 per hour').
    lke0_kill <- fixed(log(0.01)); label("Tracking rate gamma1 of the drug-induced death rates (1/h)") # Methods, gamma1 = 0.01 fixed
    lke0_mut <- fixed(log(0.01)); label("Tracking rate gamma2 of the resistance-induction rate (1/h)") # Methods, gamma2 = 0.01 fixed
  })

  model({
    # Piecewise-linear interpolation of each rate on log10(concentration)
    # through the fitted concentrations 0.032, 0.32 and 3.2 uM (Methods
    # 'Computational methods'; Supplementary Information S.1). The three
    # concentrations are exactly one decade apart, so with
    # xdec = log10(conc / 0.032) in [0, 2] the first segment carries weight
    # min(xdec, 1) and the second max(xdec - 1, 0). The interpolation is on
    # the rates themselves, not on their logarithms. Concentrations outside
    # [0.032, 3.2] uM are held at the nearest end, as numpy.interp does in
    # the authors' smoothed_rates.ipynb.
    conc_vem <- min(max(CONC_VEMURAFENIB_UM, 0.032), 3.2)
    xdec <- log10(conc_vem / 0.032)
    wseg1 <- min(xdec, 1)
    wseg2 <- max(xdec - 1, 0)

    p_sens <- exp(lkgrow_sens_c0p032) +
      wseg1 * (exp(lkgrow_sens_c0p32) - exp(lkgrow_sens_c0p032)) +
      wseg2 * (exp(lkgrow_sens_c3p2) - exp(lkgrow_sens_c0p32))
    kkill_sens <- exp(lkkill_sens_c0p032) +
      wseg1 * (exp(lkkill_sens_c0p32) - exp(lkkill_sens_c0p032)) +
      wseg2 * (exp(lkkill_sens_c3p2) - exp(lkkill_sens_c0p32))
    kmut <- exp(lkmut_c0p032) +
      wseg1 * (exp(lkmut_c0p32) - exp(lkmut_c0p032)) +
      wseg2 * (exp(lkmut_c3p2) - exp(lkmut_c0p32))
    p_resist <- exp(lkgrow_resist_c0p032) +
      wseg1 * (exp(lkgrow_resist_c0p32) - exp(lkgrow_resist_c0p032)) +
      wseg2 * (exp(lkgrow_resist_c3p2) - exp(lkgrow_resist_c0p32))
    kkill_resist <- exp(lkkill_resist_c0p032) +
      wseg1 * (exp(lkkill_resist_c0p32) - exp(lkkill_resist_c0p032)) +
      wseg2 * (exp(lkkill_resist_c3p2) - exp(lkkill_resist_c0p32))

    ke0_kill <- exp(lke0_kill)
    ke0_mut <- exp(lke0_mut)

    # Eqs 10-14 (= Eq 19): growth responds to the applied concentration
    # instantly; the death and induction rates track their concentration-
    # dependent targets at gamma1 and gamma2. With a constant concentration
    # from time 0 and zero initial tracking states, v_kill_sens(t) =
    # dS * (1 - exp(-gamma1 * t)) etc. (Eqs 16-18), which is Eqs 1-2.
    d/dt(sensitive_cells) <- p_sens * sensitive_cells - v_kill_sens * sensitive_cells - v_mut * sensitive_cells
    d/dt(resistant_cells) <- p_resist * resistant_cells + v_mut * sensitive_cells - v_kill_resist * resistant_cells
    d/dt(v_kill_sens) <- ke0_kill * (kkill_sens - v_kill_sens)
    d/dt(v_kill_resist) <- ke0_kill * (kkill_resist - v_kill_resist)
    d/dt(v_mut) <- ke0_mut * (kmut - v_mut)

    # All cells initially sensitive and no drug effect yet: x0 = (1, 0, 0, 0, 0)
    # (Methods 'Computational methods' and 'Optimal control formulation').
    sensitive_cells(0) <- 1

    # Model-predicted normalized cell count N = S + R (Eq 3) and the
    # resistant share of it.
    cell_count <- sensitive_cells + resistant_cells
    frac_resist <- resistant_cells / cell_count
  })
}
