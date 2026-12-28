Deshpande_2016_thioridazine <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of Mycobacterium avium complex,",
    "HFS-MAC). Inhibitory sigmoid Emax exposure-response model of",
    "thioridazine against intracellular Mycobacterium avium complex, driven",
    "by the peak-concentration-to-MIC ratio (Cmax/MIC), the PK/PD index the",
    "paper selected by Akaike information criterion (Deshpande 2016 Figure 3",
    "and Results). Day-14 burden in the peripheral compartment of the",
    "HFS-MAC (MAC ATCC 700898 in THP-1 macrophages; thioridazine MIC 25",
    "mg/L). Algebraic model with no ODE and no time dependence: exposure",
    "enters as a covariate and the prediction refers to day 14 of daily",
    "thioridazine dosing. No residual error was reported (only r^2), so",
    "addSd is fixed at 0. The paper's two-compartment comodel of",
    "extracellular and intracellular thioridazine concentrations reports",
    "only per-compartment elimination rate constants and volumes (no",
    "inter-compartmental transfer rates), so it cannot be reproduced as an",
    "ODE and is not included; see the vignette."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Pasipanodya JG, Gumbo T. Thioridazine as",
    "Chemotherapy for Mycobacterium avium Complex Diseases. Antimicrob Agents",
    "Chemother. 2016;60(8):4652-4658. doi:10.1128/AAC.02985-15.",
    "PMCID: PMC4958214. Day-14 inhibitory sigmoid Emax estimates printed in",
    "Results (Figure 3); MIC from Results."
  )
  vignette <- "Deshpande_2016_thioridazine"
  units <- list(
    time = "day (day-14 readout; the model has no time dependence)",
    dosing = "mg/L (thioridazine Cmax, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CMAX_THIORIDAZINE")

  covariateData <- list(
    CMAX_THIORIDAZINE = list(
      description = "Thioridazine peak concentration (Cmax) of one dosing interval, numerator of the Cmax/MIC PK/PD index",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Deshpande 2016 targeted HFS-MAC central-compartment peak concentrations of 0, 3.5, 7, 10.5, 14, 17.5, 35 and 70 mg/L (10-fold range, 14 daily doses at a 17 h half-life) and reports the exposure-response only as Cmax/MIC (Figure 3 x-axis, 0 to about 3). The ratio is split into the absolute Cmax and the model parameter mic = 25 mg/L, the MIC of MAC. Set to 0 for non-treated controls.",
      source_name = "thioridazine peak/MIC (Figure 3) x MIC"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system model of Mycobacterium avium complex, HFS-MAC; MAC ATCC 700898 in THP-1 macrophages, ATCC TIB-202)",
    n_subjects = 8L,
    n_studies = 1L,
    organism = "Mycobacterium avium complex (ATCC 700898), log-phase growth, as an intracellular infection of THP-1 human macrophages; thioridazine MIC 25 mg/L by agar dilution (two occasions); no MAC resistant to 3x MIC isolated from up to about 12 log10 CFU in mutation-frequency studies",
    system = paste(
      "Hollow-fiber cartridges (FiberCell) inoculated with 20 mL of",
      "MAC-infected THP-1 monocytes in the peripheral compartment, in RPMI",
      "1640 with 2% fetal bovine serum (reduced from 10% because of high",
      "thioridazine protein binding). Thioridazine was given once daily for 14",
      "days under a computerised syringe pump to mimic the drug's highly",
      "variable late disappearance half-life in patients (17-25 h; a 17 h",
      "half-life was used), with central-compartment peaks targeted at 0, 3.5,",
      "7, 10.5, 14, 17.5, 35 and 70 mg/L. Central-compartment concentrations",
      "were sampled 0, 1, 5, 8, 16 and 24 h after the last dose and the",
      "infected macrophages sampled simultaneously; bacterial burden in the",
      "peripheral compartment was cultured on days 0, 3, 5, 7 and 14."
    ),
    disease_state = "in vitro model of pulmonary Mycobacterium avium complex disease (intracellular, macrophage-resident bacilli)",
    dose_range = "central-compartment thioridazine peak concentrations of 0, 3.5, 7, 10.5, 14, 17.5, 35 and 70 mg/L (Cmax/MIC 0 to 2.8)",
    notes = paste(
      "Day-14 exposure-response fit only: the paper fitted an inhibitory",
      "sigmoid Emax model on each sampling day and reports the full parameter",
      "set (Econ, Emax, H, EC50) only for day 14 (r^2 = 0.996), which it used",
      "to set the EC20/EC50/EC80 exposures for the dose-fractionation study.",
      "Earlier days report only an Emax point estimate (day 3, 3.55; day 5,",
      "4.58; day 7, 5.20 log10 CFU/mL). n_subjects counts the 8 targeted peak",
      "concentrations plotted in Figure 3. Comodelling and exposure-response",
      "analyses in ADAPT 5."
    )
  )

  ini({
    # Thioridazine MIC of MAC; a measured design constant, not estimated.
    mic <- fixed(25)
    label("Thioridazine MIC of Mycobacterium avium complex (mg/L)") # Results, 'The thioridazine MIC for MAC was 25 mg/liter'

    # Day-14 inhibitory sigmoid Emax parameters (Results, Figure 3 day-14 fit).
    le0 <- log(6.96)
    label("Day-14 bacterial burden in non-treated systems Econ (log10 CFU/mL)") # Results, 'Econ of 6.96 +/- 0.17 log10 CFU/ml'
    lemax <- log(7.19)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Results, 'Emax of 7.19 +/- 0.30 log10 CFU/ml'
    lhill <- log(2.75)
    label("Hill coefficient H (unitless)") # Results, 'H of 2.75 +/- 0.33'
    lec50 <- log(0.53)
    label("Cmax/MIC at half-maximal effect EC50 (unitless)") # Results, 'an EC50 that was a Cmax/MIC of 0.53 +/- 0.022'

    # No residual error was reported (only r^2 = 0.996), so the model is for
    # typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (unitless)") # Results report r^2 = 0.996 only; no residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # PK/PD index Cmax/MIC (unitless).
    cmaxmic <- CMAX_THIORIDAZINE / mic

    # Inhibitory sigmoid Emax model of the day-14 bacterial burden; e0 - emax
    # is the burden at saturating exposure.
    log_cfu <- e0 - emax * cmaxmic^hill / (cmaxmic^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
