Wen_2018_enrofloxacin_Mhaemolytica2 <- function() {
  description <- "In vitro (Mannheimia haemolytica, bovine respiratory disease field isolate M. haemolytica-2, enrofloxacin MIC = 0.05 ug/mL). Additive inhibitory sigmoidal Emax pharmacodynamic model for the rate of growth/decline of the bacterial population under constant exposure to enrofloxacin. Wen 2018 Eq (1) parameterises the rate of change of log10(CFU/mL) as E(C) = E0 - Emax * C^H / (EC50^H + C^H), with C the enrofloxacin concentration in the broth. The packaged model encodes the bacterial density bact (linear CFU/mL) with d/dt(bact) = ln(10) * E(C) * bact so a constant drug exposure yields the linear log10-CFU-vs-time slope that Wen 2018 fit in Phoenix NLME. This isolate shows a low sensitivity to increasing enrofloxacin, with a sharply S-shaped, shallow-Hill (0.53) concentration-response and the largest Emax (3.45) of any isolate; its Table 1 estimates are Emax = 3.45, EC50 = 0.75 ug/mL, Hill = 0.53, E0 = 0.26 log10(CFU/mL)/h. The enrofloxacin concentration is an external time-varying covariate Cenrofloxacin (no PK component); the experimental design holds it constant for 8 h at 0, 0.5, 0.75, 1, 2, 3, 5, or 10 multiples of the isolate MIC. Random effects are NOT included -- the paper added the time-kill experiment date as a random effect (Methods, Pharmacodynamic modeling) but did not report the variance, so the packaged model is intended for typical-value / parametric-uncertainty simulation. The packaged additive residual SD on log10(CFU/mL) is FIXED at 0 because Wen 2018 did not report a density-scale residual SD (their residual was on the growth-rate regression)."
  reference <- paste(
    "Wen X, Gehring R, Riviere JE, Lubbers BV, Gaire TN, Wyche B, Fox B,",
    "Quichocho V, Volkova VV. (2018).",
    "Variation in fluoroquinolone pharmacodynamic parameter values among",
    "isolates of two bacterial pathogens of bovine respiratory disease.",
    "Scientific Reports 8:10553.",
    "doi:10.1038/s41598-018-28602-8.",
    sep = " "
  )
  vignette <- "Wen_2018_enrofloxacin_BRD"
  units <- list(
    time = "h",
    dosing = "ug/mL (enrofloxacin in broth)",
    concentration = "log10 CFU/mL (observation); ug/mL (drug covariate)"
  )

  # Cenrofloxacin is the static enrofloxacin concentration in the broth,
  # an experimentally-controlled in-vitro input (NOT a host PK output).
  # Declared in depends so the canonical-covariate register does not apply
  # (the register is for human pop-PK covariates; this in-vitro PD model
  # documents the input in covariateData for provenance). Mirrors the
  # sibling Wen_2016_enrofloxacin_* models.
  depends <- c("Cenrofloxacin")

  # bact is a paper-mechanistic bacterial-population compartment (linear
  # CFU/mL) and is not in the canonical compartment register.
  paper_specific_compartments <- c("bact")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix.
  compartmentData <- list(
    bact = list(
      analyte = "Mannheimia haemolytica",
      units = NA_character_,
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list(
    Cenrofloxacin = list(
      description = "Enrofloxacin concentration in the broth",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Static enrofloxacin concentration in BHI broth held constant for the time-kill experiment. Wen 2018 Methods (Time-kill experiments paragraph): seven concentrations per isolate normalised as 0 (control), 0.5, 0.75, 1, 2, 3, 5, and 10 multiples of the isolate MIC. For this isolate (MIC = 0.05 ug/mL), the studied concentrations were     0, 0.025, 0.0375,  0.05,   0.1,  0.15,  0.25,   0.5 ug/mL. In-vitro experimental input -- not in inst/references/covariate-columns.md.",
      source_name = "Enrofloxacin concentration (Wen 2018 Methods, Time-kill experiments paragraph)"
    )
  )

  population <- list(
    species = "in vitro (Mannheimia haemolytica, bovine-lung field isolate)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Mannheimia haemolytica (field isolate M. haemolytica-2 from bovine lungs, Kansas State Veterinary Diagnostic Laboratory, 2015-2016); enrofloxacin MIC = 0.05 ug/mL (broth microdilution per CLSI; refined by E-test)",
    system = "Static time-kill experiments at 37 C in brain heart infusion (BHI) broth with shaking (200 rpm)",
    medium = "BHI broth (Remel)",
    duration = "8 h (initial linear growth/decline phase) with sampling at 0, 1, 2, 3, 4, 5, 6, 7, and 8 h",
    starting_inoculum = "~10^6 CFU/mL (read from Figs 1-2 at t = 0; 1:20 dilution from an exponential-phase sub-culture)",
    mic = "0.05 ug/mL (broth microdilution per CLSI; E-test refined)",
    isolate_source = "Bovine lung",
    regimens = "Static enrofloxacin concentrations equal to 0 (control), 0.5, 0.75, 1, 2, 3, 5, and 10 multiples of the isolate MIC = 0.05 ug/mL (i.e.     0, 0.025, 0.0375,  0.05,   0.1,  0.15,  0.25,   0.5 ug/mL); five to eight time-kill experiments per isolate, at least two replicates per concentration",
    notes = "Field isolate M. haemolytica-2 in Wen 2018 (Table 1); it shows a low sensitivity to increasing enrofloxacin, with a sharply S-shaped, shallow-Hill (0.53) concentration-response and the largest Emax (3.45) of any isolate. The companion isolates (three further M. haemolytica and two further P. multocida) are packaged separately as sibling Wen_2018_enrofloxacin_* models."
  )

  ini({
    # =============================================================
    # Wen 2018 Eq (1) parameters (Mannheimia haemolytica, MIC = 0.05 ug/mL)
    # =============================================================
    # E(C) = E0 - Emax * C^H / (EC50^H + C^H) is the rate of change
    # (slope) of log10(CFU/mL) under constant enrofloxacin exposure C
    # (Methods, Pharmacodynamic modeling). Parameter values come from
    # Wen 2018 Table 1, row M. haemolytica-2.
    le0 <- log(0.26)
    label("Bacterial growth rate in absence of drug E0 (log10 CFU/mL/h)")  # Wen 2018 Table 1, M. haemolytica-2, E0 = 0.26 (CV 11%, CI 0.2-0.32)
    lemax <- log(3.45)
    label("Maximum drug-induced inhibition of growth rate Emax (log10 CFU/mL/h)")  # Wen 2018 Table 1, M. haemolytica-2, Emax = 3.45 (CV 24%, CI 1.68-5.23)
    lec50 <- log(0.75)
    label("Enrofloxacin concentration giving 50% of Emax; EC50 (ug/mL)")  # Wen 2018 Table 1, M. haemolytica-2, EC50 = 0.75 (CV 31%, CI 0.24-1.26)
    lhill <- log(0.53)
    label("Hill coefficient H (unitless)")  # Wen 2018 Table 1, M. haemolytica-2, H = 0.53 (CV 13%, CI 0.38-0.68)

    # =============================================================
    # Initial inoculum
    # =============================================================
    # Wen 2018 Methods (Time-kill experiments): starting bacterial
    # densities are plotted in Figs 1 and 2; the t = 0 points sit at
    # roughly 10^6 CFU/mL. The inoculum only sets the intercept of the
    # simulated log10-density line; the fitted rate parameters above
    # are independent of it.
    log10_cfu0 <- log10(1e6)
    label("log10 initial inoculum; default 1e6 CFU/mL read from Figs 1-2 at t=0 (log10 CFU/mL)")  # Wen 2018 Figs 1-2, t = 0 density ~10^6 CFU/mL

    # =============================================================
    # Residual error
    # =============================================================
    # Wen 2018 did NOT report a residual SD on the log10(CFU/mL)
    # observations -- the regression residual was on the rates E(C),
    # whose magnitude is captured by the per-parameter CV% reported
    # in Table 1. The packaged model holds the density-scale residual
    # SD at zero for deterministic typical-value simulation; see the
    # vignette Assumptions and deviations section for details.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Wen 2018 (unitless)")  # Wen 2018 did not report a density-scale residual SD
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Wen 2018 Eq (1): rate of change of log10(CFU/mL) under constant
    # enrofloxacin exposure Cenrofloxacin.
    growth_rate <- e0 - emax * Cenrofloxacin^hill / (ec50^hill + Cenrofloxacin^hill)

    # Linear-space first-order growth on CFU/mL. d(log10 N)/dt =
    # growth_rate implies d(N)/dt = ln(10) * growth_rate * N at constant
    # drug exposure, so the slope of the log10-density vs. time line is
    # exactly growth_rate.
    d/dt(bact) <- log(10) * growth_rate * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL observation with a 1-CFU/mL floor so the log10 stays
    # finite if bact is driven below 1 CFU/mL.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
