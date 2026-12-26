Deshpande_2018_benzylpenicillin_mtb_intracellular <- function() {
  description <- paste(
    "In vitro (static 12-well plate study, intracellular M. tuberculosis",
    "H37Ra in THP-1 monocytes). Inhibitory sigmoid Emax concentration-effect",
    "model of the day-7 bacterial burden against a static benzylpenicillin",
    "concentration without a beta-lactamase inhibitor (Deshpande 2018 Figure",
    "1C). Emax and EC50 are from the Results; the untreated-control burden",
    "Econ and the Hill slope are from the equation printed on Figure 1C.",
    "Algebraic model with no ODE: the concentration enters as a covariate. No",
    "residual error was reported, so addSd is fixed at 0. Siblings:",
    "Deshpande_2018_benzylpenicillin_mtb_extracellular_avibactam and",
    "Deshpande_2018_benzylpenicillin_mtb_intracellular_avibactam."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Bendet P, Martin KR, Cirrincione KN, Lee PS,",
    "Pasipanodya JG, Dheda K, Gumbo T. Antibacterial and sterilizing effect of",
    "benzylpenicillin in tuberculosis. Antimicrob Agents Chemother.",
    "2018;62(2):e02232-17. doi:10.1128/AAC.02232-17. PMID 29180526.",
    "PMCID PMC5786797. Emax and EC50 from the Results; Econ and Hill slope",
    "from the Figure 1C equation."
  )
  vignette <- "Deshpande_2018_benzylpenicillin"
  units <- list(
    time = "day (day-7 readout; the model has no time dependence)",
    dosing = "mg/L (static benzylpenicillin concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CONC_BENZYLPENICILLIN_MGL")

  covariateData <- list(
    CONC_BENZYLPENICILLIN_MGL = list(
      description = "Static in-vitro benzylpenicillin concentration in the culture medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested concentrations 0 to 64 mg/L (Figure 1C x-axis), benzylpenicillin alone. Set to 0 for drug-free controls.",
      source_name = "Penicillin concentration (mg/L) (Figure 1C x-axis); C in the Figure 1 equation"
    )
  )

  population <- list(
    species = "in vitro (static 12-well plate concentration-effect study; Mycobacterium tuberculosis H37Ra, ATCC 25177, in THP-1 cells)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Ra (ATCC 25177), intracellular in human-derived THP-1 monocytes (ATCC TIB-202)",
    system = paste(
      "Adherent THP-1 monocytes infected with M. tuberculosis H37Ra (3-h",
      "coincubation) in RPMI 1640 plus 10% fetal bovine serum, in 12-well",
      "plates, exposed to static benzylpenicillin concentrations in triplicate",
      "for 7 days at 37 C under 5% CO2."
    ),
    disease_state = "in vitro tuberculosis concentration-effect study",
    dose_range = "benzylpenicillin 0 to 64 mg/L static, no avibactam",
    notes = "The number of wells is not stated beyond the concentrations tested in triplicate plus untreated controls."
  )

  ini({
    # Inhibitory sigmoid Emax model, Figure 1 legend: 'E = Econ - Emax x C^H/(C^H + EC50^H), where
    # Econ is M. tuberculosis burden in nontreated controls'.
    le0 <- log(5.17)
    label("Day-7 bacterial burden in untreated controls Econ (log10 CFU/mL)") # Figure 1C equation, 'E = 5.17 - 1.42 * ...'
    lemax <- log(1.43)
    label("Maximal kill Emax (log10 CFU/mL)") # Results, 'Maximal microbial kill by the penicillin alone was 1.43 +/- 0.29 log10 CFU/ml (Fig. 1C)'; the Figure 1C equation prints 1.42
    lhill <- log(1.9)
    label("Hill slope H (unitless)") # Figure 1C equation, exponent 1.9
    lec50 <- log(22.26)
    label("Benzylpenicillin concentration at half-maximal kill EC50 (mg/L)") # Results, 'with an EC50 of 22.26 +/- 6.22 mg/liter'; the Figure 1C equation and legend print 22.2

    # No residual error was reported (r^2 only), so the model is for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (unitless)") # Figure 1C reports r^2 = 0.880 only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    conc <- CONC_BENZYLPENICILLIN_MGL

    # Inhibitory sigmoid Emax model of the day-7 burden; e0 - emax is the
    # burden at saturating concentration.
    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
