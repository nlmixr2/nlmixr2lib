Deshpande_2018_benzylpenicillin_mtb_extracellular_avibactam <- function() {
  description <- paste(
    "In vitro (static 12-well plate study, extracellular log-phase M.",
    "tuberculosis H37Ra). Inhibitory sigmoid Emax concentration-effect model",
    "of the day-7 bacterial burden against a static benzylpenicillin",
    "concentration with avibactam held at 15 mg/L (Deshpande 2018 Figure 1B).",
    "Emax and EC50 are from the Results; the untreated-control burden Econ and",
    "the Hill slope are from the equation printed on Figure 1B. Algebraic",
    "model with no ODE: the concentration enters as a covariate. No residual",
    "error was reported, so addSd is fixed at 0. Siblings:",
    "Deshpande_2018_benzylpenicillin_mtb_intracellular and",
    "Deshpande_2018_benzylpenicillin_mtb_intracellular_avibactam."
  )
  reference <- paste(
    "Deshpande D, Srivastava S, Bendet P, Martin KR, Cirrincione KN, Lee PS,",
    "Pasipanodya JG, Dheda K, Gumbo T. Antibacterial and sterilizing effect of",
    "benzylpenicillin in tuberculosis. Antimicrob Agents Chemother.",
    "2018;62(2):e02232-17. doi:10.1128/AAC.02232-17. PMID 29180526.",
    "PMCID PMC5786797. Emax and EC50 from the Results and Abstract; Econ and",
    "Hill slope from the Figure 1B equation."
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
      notes = "Tested concentrations 0 to 64 mg/L (Figure 1B x-axis), each in the presence of 15 mg/L avibactam. Set to 0 for drug-free controls.",
      source_name = "Penicillin concentration (mg/L) (Figure 1B x-axis); C in the Figure 1 equation"
    )
  )

  population <- list(
    species = "in vitro (static 12-well plate concentration-effect study; Mycobacterium tuberculosis H37Ra, ATCC 25177)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Ra (ATCC 25177), extracellular log-phase growth",
    system = paste(
      "Log-phase M. tuberculosis H37Ra coincubated in 12-well plates with",
      "7 benzylpenicillin concentrations plus 15 mg/L avibactam in Middlebrook",
      "7H9 broth with 10% OADC, in triplicate, for 7 days at 37 C under 5% CO2",
      "without shaking."
    ),
    disease_state = "in vitro tuberculosis concentration-effect study",
    dose_range = "benzylpenicillin 0 to 64 mg/L static, with avibactam 15 mg/L",
    notes = "The number of wells is not stated beyond 7 concentrations in triplicate plus untreated controls. Penicillin alone against extracellular bacilli (Figure 1A) did not converge (r^2 = 0.61, EC50 16,027 mg/L, no equation printed) and is not packaged."
  )

  ini({
    # Inhibitory sigmoid Emax model, Figure 1 legend: 'E = Econ - Emax x C^H/(C^H + EC50^H), where
    # Econ is M. tuberculosis burden in nontreated controls'.
    le0 <- log(5.67)
    label("Day-7 bacterial burden in untreated controls Econ (log10 CFU/mL)") # Figure 1B equation, 'E = 5.67 - 6.88 * ...'
    lemax <- log(6.80)
    label("Maximal kill Emax (log10 CFU/mL)") # Results and Abstract, 'Penicillin maximal kill was 6.80 +/- 0.45 log10 CFU/ml'; the Figure 1B equation prints 6.88
    lhill <- log(0.89)
    label("Hill slope H (unitless)") # Figure 1B equation, exponent 0.89
    lec50 <- log(15.11)
    label("Benzylpenicillin concentration at half-maximal kill EC50 (mg/L)") # Results and Abstract, 'EC50 of 15.11 +/- 2.31 mg/liter (r2 = 0.988)'; the Figure 1B equation prints 6.80 in the EC50 slot, see the vignette

    # No residual error was reported (r^2 only), so the model is for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (unitless)") # Figure 1B reports r^2 = 0.988 only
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
