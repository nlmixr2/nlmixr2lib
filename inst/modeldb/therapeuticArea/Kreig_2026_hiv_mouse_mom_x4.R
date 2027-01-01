Kreig_2026_hiv_mouse_mom_x4 <- function() {
  description <- paste(
    "Preclinical (humanized mouse). Biphasic (biexponential) decay of plasma",
    "HIV-1 RNA under potent antiretroviral therapy (daily intraperitoneal",
    "emtricitabine + tenofovir disoproxil fumarate + raltegravir) in",
    "myeloid-only mice (MOM; NOD/SCID mice reconstituted with human CD34+",
    "haematopoietic stem cells, no human T cells) infected with X4-tropic",
    "HIV-1 (Kreig 2026). Closed-form reduction of the standard two-cell",
    "viral-dynamics model under fully effective therapy and fast virion",
    "clearance: viral_load = v0 * (A * exp(-delta * t) + (1 - A) * exp(-mu_m * t)),",
    "with t the time since the start of therapy. Fitted by nonlinear",
    "mixed effects in Monolix to log10 viral load with a constant (additive)",
    "error model and left-censoring at the detection limit; each mouse group",
    "was fitted separately. Typical values only: the final model carried",
    "random effects on mu_m and v0, but their variances and the residual-error SD are not",
    "reported. Sibling files hold the R5-tropic MOM, TOM and BLT fits.",
    sep = " "
  )

  reference <- paste(
    "Kreig JAF, Wahl A, Fernandes E, Honeycutt JB, Garcia JV, Ribeiro RM.",
    "The decay of HIV under anti-retroviral therapy is biphasic even in",
    "humanized mice with just T cells.",
    "J Virol. 2026;100(2):e01321-25. doi:10.1128/jvi.01321-25. PMID 41467837.",
    "PMCID PMC12911914.",
    "Model equations: Methods 'Model'; parameter estimates: Table 1",
    "(biphasic rows, X4 column); alternative random-effect structures: Table 2;",
    "individual fits not shown in the paper.",
    sep = " "
  )

  vignette <- "Kreig_2026_hiv_mouse"

  units <- list(
    time = "week",
    dosing = "not applicable (no dose events; therapy is assumed fully effective from t = 0, the start of antiretroviral therapy)",
    concentration = "copies/mL (plasma HIV-1 RNA; the observed output log10_viral_load is log10 copies/mL)"
  )

  covariateData <- list()

  paper_specific_parameters <- c("logitfphase1")

  population <- list(
    species = "mouse (humanized myeloid-only mouse, MOM; NOD/SCID background; X4-tropic HIV-1)",
    n_subjects = 19L,
    n_studies = 1L,
    disease_state = "HIV-1 infection with an X4-tropic virus (360,000 TCIU inoculum), treated with antiretroviral therapy",
    dose_range = "Daily intraperitoneal emtricitabine 211 mg/kg, tenofovir disoproxil fumarate 205 mg/kg and raltegravir 56 mg/kg",
    regions = "University of North Carolina at Chapel Hill (data previously published by the Garcia laboratory)",
    notes = paste(
      "MOM: NOD.CB17-Prkdcscid/J mice transplanted with about 1e6 cord-blood or liver-derived human CD34+ haematopoietic stem cells; flow cytometry confirmed no human T cells.",
      "Plasma HIV-1 RNA was measured roughly weekly by one-step RT-qPCR (assay sensitivity 668 copies/mL; the fitting section gives LoD = 688 copies/mL).",
      "Values below the detection limit after the first such value were dropped; the first was handled as left-censored."
    )
  )

  ini({
    # Table 1, biphasic model, X4 (N = 19) column. The final random-effect
    # structure (Table 1 'Random effects' row) was on mu_M and V0; Kreig 2026
    # does not report their variances, so no eta is carried and the model returns the
    # typical-value curve.
    logitfphase1 <- qlogis(0.999); label("Fraction A of the initial viral load decaying in the first (fast) phase; logit scale (unitless)") # Table 1 biphasic X4 'A' = 0.999 (0.998, 1)
    lkdeath_infected <- log(3.6); label("First-phase decay rate delta, loss rate of short-lived infected cells (1/week)") # Table 1 biphasic X4 'delta (/week)' = 3.6 (3.1, 4.1); t1/2 = log(2)/delta = 1.4 days
    lkdeath_infected_long_lived <- log(3.83e-05); label("Second-phase decay rate mu_M, loss rate of long-lived infected cells (1/week)") # Table 1 biphasic X4 'mu_M (/week)' = 3.83e-5 (5.24e-14, 2.8e+4); t1/2 = 18,098 weeks
    lvirus0 <- log(10^4.8); label("Viral load at the start of therapy V0 (copies/mL)") # Table 1 biphasic X4 'V0' = 4.8 (4.5, 5.2) log10 copies/mL

    addSd <- fixed(0); label("Additive residual SD on log10 viral load; not reported (log10 copies/mL)") # Methods 'Data fitting' constant error model on log10 VL; SD not reported
  })

  model({
    fphase1 <- expit(logitfphase1)
    kdeath_infected <- exp(lkdeath_infected)
    kdeath_infected_long_lived <- exp(lkdeath_infected_long_lived)
    virus0 <- exp(lvirus0)

    # Methods 'Model': V(t) = V0 * (A exp(-delta t) + (1 - A) exp(-mu_M t)),
    # the eps = 1, large-c limit of the T*/M*/V system (B = 1 - A).
    viral_load <- virus0 * (fphase1 * exp(-kdeath_infected * t) + (1 - fphase1) * exp(-kdeath_infected_long_lived * t))
    log10_viral_load <- log10(viral_load)
    log10_viral_load ~ add(addSd)
  })
}
