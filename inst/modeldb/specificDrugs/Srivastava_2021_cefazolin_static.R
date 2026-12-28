Srivastava_2021_cefazolin_static <- function() {
  description <- paste(
    "In vitro (static test-tube study, M. tuberculosis H37Ra). Inhibitory",
    "sigmoid Emax concentration-effect model of the day-7 burden of",
    "Mycobacterium tuberculosis against a static cefazolin concentration",
    "without a beta-lactamase inhibitor (Srivastava 2021 Figure 1,",
    "'Cefazolin alone'). EC50 is from the Results. The 'Emax' of 3.01 log10",
    "CFU/mL printed in the Results equals the observed kill at the highest",
    "concentration tested, not the asymptote of the fitted curve, which",
    "keeps falling past 256 mg/L; the asymptote, E0 and the Hill",
    "coefficient were digitised by the maintainers from the fitted curve in",
    "Figure 1. Algebraic model with no ODE: the concentration enters as a",
    "covariate. No residual error was reported, so addSd is fixed at 0.",
    "Sibling with 15 mg/L avibactam: Srivastava_2021_cefazolin_avibactam_static."
  )
  reference <- paste(
    "Srivastava S, Gumbo T, Thomas T. Repurposing cefazolin-avibactam for",
    "the treatment of drug resistant Mycobacterium tuberculosis. Front",
    "Pharmacol. 2021;12:776969. doi:10.3389/fphar.2021.776969.",
    "EC50 from Results; E0, Emax and Hill coefficient digitised from",
    "Figure 1."
  )
  vignette <- "Srivastava_2021_cefazolin"
  units <- list(
    time = "day (day-7 readout; the model has no time dependence)",
    dosing = "mg/L (static cefazolin concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CONC_CEFAZOLIN_MGL")

  covariateData <- list(
    CONC_CEFAZOLIN_MGL = list(
      description = "Static in-vitro cefazolin concentration in the growth medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Srivastava 2021 Figure 1 x-axis, 'Cefazolin concentration [mg/L]'; tested 2-256 mg/L in two-fold steps plus drug-free control, without avibactam. Set to 0 for drug-free controls.",
      source_name = "Cefazolin concentration [mg/L] (Figure 1)"
    )
  )

  population <- list(
    species = "in vitro (static test-tube concentration-effect study; Mycobacterium tuberculosis H37Ra, ATCC 25177)",
    n_subjects = 27L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Ra (ATCC 25177); cefazolin MIC 64 mg/L alone",
    system = paste(
      "Static test tubes in triplicate: log-phase H37Ra in Middlebrook 7H9",
      "broth with 10% OADC at about 5 log10 CFU/mL, co-incubated with each",
      "cefazolin concentration for 7 days at 37 C with shaking, then plated",
      "on Middlebrook 7H10 agar with 10% OADC and counted after 21 days. The",
      "experiment was performed twice."
    ),
    disease_state = "in vitro tuberculosis concentration-effect study",
    dose_range = "cefazolin 0 and 2-256 mg/L (two-fold steps), static",
    notes = "n_subjects counts the 9 concentrations x triplicate tubes of one run. Fitted with the inhibitory sigmoid Emax model (r^2 = 0.968, Figure 1)."
  )

  ini({
    # Figure 1 curve fitted by least squares to its pixels with EC50 fixed at
    # the printed value; with EC50 also free the same digitisation returns
    # E0 5.48, Emax 5.61, EC50 216, H 0.62. Fixing Emax at the printed 3.01
    # cannot follow the curve (the fitted E0 drops to 4.25).
    le0 <- log(5.44)
    label("Day-7 bacterial burden at zero cefazolin concentration E0 (log10 CFU/mL)") # Digitised by the maintainers from the 'Cefazolin alone' curve in Figure 1 (E0 not printed)
    lemax <- log(5.42)
    label("Maximal reduction in bacterial burden Emax, curve asymptote (log10 CFU/mL)") # Digitised by the maintainers from the 'Cefazolin alone' curve in Figure 1; the Results' 'Emax 3.01' is the observed kill at 256 mg/L
    lec50 <- log(202.3)
    label("Cefazolin concentration at half-maximal effect EC50 (mg/L)") # Results, 'EC50 was calculated as 202.3 mg/L'
    hill <- 0.64
    label("Hill coefficient H (unitless)") # Digitised by the maintainers from the 'Cefazolin alone' curve in Figure 1 (H not printed)

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (log10 CFU/mL)") # Figure 1 reports r^2 only; no residual SD or standard errors
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    conc <- CONC_CEFAZOLIN_MGL

    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
