Shrivastava_2025_amoxicillin_sulbactam_durlobactam <- function() {
  description <- paste(
    "In vitro (static 72-h concentration-response study, Mycobacterium",
    "abscessus ATCC 19977, Middlebrook 7H9 broth). Inhibitory sigmoid Emax",
    "concentration-effect model of the 72-h M. abscessus burden against",
    "a static amoxicillin concentration in the presence of a fixed 4 mg/L 1:1 sulbactam-durlobactam combination",
    "(Shrivastava 2025 Table 1, Figure 1D). The model is",
    "log_cfu = Econ - Emax * C^H / (C^H + EC50^H), with Econ the drug-free",
    "burden and Emax the maximal reduction (both log10 CFU/mL), H the Hill",
    "coefficient (unitless) and EC50 the concentration at half-maximal",
    "effect (mg/L). Algebraic model with no ODE: the amoxicillin concentration",
    "enters as a covariate. No residual error was reported (Table 1 gives",
    "r^2 and parameter SDs only), so addSd is fixed at 0 and the model is",
    "for typical-value simulation.",
    "Sibling (amoxicillin alone): Shrivastava_2025_amoxicillin."
  )
  reference <- paste(
    "Shrivastava A, Boorgula GD, Singh S, Stiles D, McShane PJ, Devine M,",
    "Gumbo T, Srivastava S. Sulbactam-durlobactam improves cephalosporin and",
    "carbapenem susceptibility and time-kill effect against Mycobacterium",
    "abscessus. Microbiol Spectr. 2025;13(10):e01492-25.",
    "doi:10.1128/spectrum.01492-25. PMID: 40928226. PMCID: PMC12502692.",
    "Inhibitory sigmoid Emax parameters from Table 1."
  )
  vignette <- "Shrivastava_2025_sulbactam_durlobactam"
  units <- list(
    time = "h (72-h readout; the model has no time dependence)",
    dosing = "mg/L (static amoxicillin concentration, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("CONC_AMOXICILLIN_MGL")

  covariateData <- list(
    CONC_AMOXICILLIN_MGL = list(
      description = "Static in-vitro amoxicillin concentration in the growth medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Concentration range as for the MIC experiments, 0.06 to 256 mg/L in two-fold dilutions (Methods). Set to 0 for drug-free controls. Tested in the presence of a fixed 4 mg/L 1:1 sulbactam-durlobactam combination (a design constant, not a model covariate).",
      source_name = "'amoxicillin' (Methods, Table 1)"
    )
  )

  population <- list(
    species = "in vitro (static 72-h concentration-response study; Mycobacterium abscessus reference strain ATCC 19977)",
    n_studies = 1L,
    organism = "Mycobacterium abscessus ATCC 19977, log-phase growth, starting burden ~10^5 CFU/mL",
    system = paste(
      "Log-phase M. abscessus co-incubated with drug for 72 h at 30 C with gentle",
      "shaking in Middlebrook 7H9 broth with 10% OADC in a 5 mL volume, then washed",
      "twice in saline, serially diluted and plated on 7H10 agar; CFU read after 72 h."
    ),
    disease_state = "in vitro concentration-response study of amoxicillin combined with a fixed 4 mg/L 1:1 sulbactam-durlobactam combination",
    dose_range = "drug concentration range as for the MIC experiments (0.06 to 256 mg/L, two-fold dilutions); two replicates per concentration",
    notes = "Abbreviated time-kill design with two readouts (t = 0 inoculum and 72 h). Parameters fitted in GraphPad Prism v10.4.2 with an inhibitory sigmoid Emax model. One reference strain; no between-subject variability or residual error reported."
  )

  ini({
    # Inhibitory sigmoid Emax model, GraphPad Prism v10.4.2 (Methods, Data analysis):
    # log_cfu = Econ - Emax * C^H / (C^H + EC50^H).
    le0 <- log(6.26)
    label("72-h M. abscessus burden at zero concentration Econ (log10 CFU/mL)") # Table 1, 'Amoxycillin + Sul/Dur' row, Econ = 6.26 +/- 0.25
    lemax <- log(2.28)
    label("Maximal reduction in bacterial burden Emax (log10 CFU/mL)") # Table 1, 'Amoxycillin + Sul/Dur' row, Emax = 2.28 +/- 0.28
    lhill <- log(0.18)
    label("Hill coefficient H (unitless)") # Table 1, 'Amoxycillin + Sul/Dur' row, H = 0.18 +/- 0.36
    lec50 <- log(239.5)
    label("Concentration at half-maximal effect EC50 (mg/L)") # Table 1, 'Amoxycillin + Sul/Dur' row, EC50 = 239.5 +/- 9737

    # No residual error was reported (Table 1 gives r^2 and parameter SDs only),
    # so the model is for typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported (unitless)") # Table 1 reports r^2 = 0.91 and parameter SDs only; no residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # Static applied concentration (mg/L) entering as a covariate.
    conc <- CONC_AMOXICILLIN_MGL

    # Inhibitory sigmoid Emax model of the 72-h bacterial burden;
    # e0 - emax is the burden at saturating concentration.
    log_cfu <- e0 - emax * conc^hill / (conc^hill + ec50^hill)
    log_cfu ~ add(addSd)
  })
}
