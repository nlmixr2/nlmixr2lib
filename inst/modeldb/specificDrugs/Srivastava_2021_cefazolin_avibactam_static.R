Srivastava_2021_cefazolin_avibactam_static <- function() {
  description <- paste(
    "In vitro (static test-tube study, M. tuberculosis H37Ra). Inhibitory",
    "sigmoid Emax concentration-effect model of the day-7 burden of",
    "Mycobacterium tuberculosis against a static cefazolin concentration",
    "with avibactam held at 15 mg/L (Srivastava 2021 Figure 1, 'Cefazolin +",
    "Avibactam'). Emax and EC50 are from the Results; the paper does not",
    "print E0 or the Hill coefficient, which were digitised by the",
    "maintainers from the fitted curve in Figure 1. Algebraic model with no",
    "ODE: the concentration enters as a covariate. No residual error was",
    "reported, so addSd is fixed at 0. Sibling without avibactam:",
    "Srivastava_2021_cefazolin_static."
  )
  reference <- paste(
    "Srivastava S, Gumbo T, Thomas T. Repurposing cefazolin-avibactam for",
    "the treatment of drug resistant Mycobacterium tuberculosis. Front",
    "Pharmacol. 2021;12:776969. doi:10.3389/fphar.2021.776969.",
    "Emax and EC50 from Results; E0 and Hill coefficient digitised from",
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
      notes = "Srivastava 2021 Figure 1 x-axis, 'Cefazolin concentration [mg/L]'; tested 2-256 mg/L in two-fold steps plus drug-free control, each with 15 mg/L avibactam. Set to 0 for drug-free controls.",
      source_name = "Cefazolin concentration [mg/L] (Figure 1)"
    )
  )

  population <- list(
    species = "in vitro (static test-tube concentration-effect study; Mycobacterium tuberculosis H37Ra, ATCC 25177)",
    n_subjects = 27L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Ra (ATCC 25177); cefazolin MIC 2 mg/L with 15 mg/L avibactam (64 mg/L alone)",
    system = paste(
      "Static test tubes in triplicate: log-phase H37Ra in Middlebrook 7H9",
      "broth with 10% OADC at about 5 log10 CFU/mL, co-incubated with each",
      "cefazolin concentration plus 15 mg/L avibactam for 7 days at 37 C with",
      "shaking, then plated on Middlebrook 7H10 agar with 10% OADC and counted",
      "after 21 days. The experiment was performed twice."
    ),
    disease_state = "in vitro tuberculosis concentration-effect study",
    dose_range = "cefazolin 0 and 2-256 mg/L (two-fold steps), static, with avibactam 15 mg/L",
    notes = "n_subjects counts the 9 concentrations x triplicate tubes of one run. Fitted with the inhibitory sigmoid Emax model (r^2 = 0.966, Figure 1)."
  )

  ini({
    # Figure 1 curve fitted by least squares to its pixels with Emax and EC50
    # fixed at the printed values; with all four parameters free the same
    # digitisation returns E0 5.74, Emax 5.81, EC50 6.12, H 0.87.
    le0 <- log(5.40)
    label("Day-7 bacterial burden at zero cefazolin concentration E0 (log10 CFU/mL)") # Digitised by the maintainers from the 'Cefazolin + Avibactam' curve in Figure 1 (E0 not printed)
    lemax <- log(5.49)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Results, 'in combination of 15 mg/L avibactam, Emax was 5.49 log10 CFU/mL'
    lec50 <- log(6.44)
    label("Cefazolin concentration at half-maximal effect EC50 (mg/L)") # Results, 'EC50 was calculated as 6.44 mg/L'
    hill <- 0.84
    label("Hill coefficient H (unitless)") # Digitised by the maintainers from the 'Cefazolin + Avibactam' curve in Figure 1 (H not printed)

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
