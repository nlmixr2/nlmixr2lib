Strydom_2024_tbi223_monotherapy <- function() {
  description <- paste(
    "Translational PK-PD model of the oxazolidinone TBI-223 given alone in adults with",
    "pulmonary tuberculosis: the Phase 1 one-compartment population PK model with",
    "Michaelis-Menten (CLint/Km) elimination and transit-compartment absorption for an",
    "immediate-release (IR, dosed into depot_ir) and a sustained-release (SR, dosed into",
    "depot_sr) formulation, driving an effect-compartment sigmoidal Emax kill of",
    "Mycobacterium tuberculosis estimated in the acute (6-day incubation) BALB/c mouse",
    "monotherapy dose-fractionation study, translated to humans through the human/mouse",
    "unbound fraction ratio with no net untreated bacterial growth (Eq. 6).",
    "Typical-value model (no between-subject variability reported)."
  )
  reference <- paste(
    "Strydom N, Ernest JP, Imperial M, Solans BP, Wang Q, Tasneen R, Tyagi S, Soni H,",
    "Garcia A, Bigelow K, Gengenbacher M, Zimmerman M, Xie M, Sarathy JP, Yang TJ,",
    "Dartois V, Nuermberger EL, Savic RM. Dose optimization of TBI-223 for enhanced",
    "therapeutic benefit compared to linezolid in antituberculosis regimen.",
    "Nat Commun. 2024;15:7311. doi:10.1038/s41467-024-50781-4"
  )
  vignette <- "Strydom_2024_tbi223_linezolid_tuberculosis"
  units <- list(
    time = "h",
    dosing = "mg (depot_ir, depot_sr); CFU (bacteria baseline)",
    concentration = "mg/L (Cc); log10 CFU (log_cfu)"
  )
  dosing <- c("depot_ir", "depot_sr", "bacteria")
  compartmentData <- list(
    depot_ir = list(analyte = "TBI-223", units = "mg", specimen = "administration site", verified = TRUE),
    depot_sr = list(analyte = "TBI-223", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "TBI-223", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "TBI-223", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "human",
    disease_state = paste(
      "PK: healthy adult volunteers of the TBI-223 Phase 1 trial (NCT03758612). PD:",
      "translated from aerosol-infected BALB/c mice (acute model, 6-day incubation) to",
      "adults with pulmonary tuberculosis receiving TBI-223 alone."
    ),
    dose_range = paste(
      "Phase 1 single doses of 50 to 2600 mg as capsule, IR tablet, three SR tablets and",
      "suspension, fasted or fed (Figure S1). Mouse monotherapy study: total weekly doses",
      "of 300, 1000 and 3000 mg/kg for 4 weeks, each fractionated twice daily 7 days per",
      "week, twice daily 5 days per week, once daily 5 days per week and once daily 3 days",
      "per week (Methods)."
    ),
    regions = "Phase 1 trial NCT03758612; mouse studies Johns Hopkins University",
    notes = paste(
      "Clinical PK estimates are from Table 1 (IR1 and SR1 formulations, the two the paper",
      "carries forward); the Phase 1 subject count and the PK variability and residual-error",
      "estimates are not reported. Monotherapy PK-PD estimates are from Table 2",
      "(Mono-therapy rows, acute mouse model)."
    )
  )

  paper_specific_compartments <- c("depot_ir", "depot_sr")

  ini({
    # Clinical population PK, Table 1 (TBI-223 column) and Figure S1.
    lclint <- log(32.8); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 'Intrinsic clearance, Clint (L/h)' = 32.8 (17.6)
    lkm <- log(18.5); label("Michaelis-Menten constant Km (mg/L)") # Table 1 'Michaelis-Menten Constant, Km (mg/L)' = 18.5 (20.3)
    lvc <- log(110); label("Central volume (L)") # Table 1 'Central volume, Vc (L)' = 110 (7.24)
    lmtt_ir <- log(0.508); label("IR formulation mean transit time (h)") # Table 1 'IR Mean transit time, Mtt (h)' = 0.508 (40.5)
    lktr_ir <- log(3.51); label("IR formulation transit rate constant (1/h)") # Table 1 'IR Rate of transit, Ktr (h-1)' = 3.51 (30.0)
    lka_ir <- log(2.24); label("IR formulation absorption rate constant (1/h)") # Table 1 'IR Rate of absorption, ka (h-1)' = 2.24 (68.6)
    lmtt_sr <- log(5.32); label("SR formulation mean transit time (h)") # Table 1 'SR Mean transit time, Mtt (h)' = 5.32 (21.9)
    lktr_sr <- log(0.639); label("SR formulation transit rate constant (1/h)") # Table 1 'SR Rate of transit, Ktr (h-1)' = 0.639 (29.6)
    lka_sr <- log(0.548); label("SR formulation absorption rate constant (1/h)") # Table 1 'SR Rate of absorption, ka (h-1)' = 0.548 (72.6)

    # Monotherapy PK-PD (acute mouse model), Table 2 'Mono-therapy'.
    lemax <- log(0.444); label("Maximal kill rate (1/day)") # Table 2 Mono 'Emax (day-1)' TBI-223 = 0.444 (0.9)
    lec50 <- log(2.86); label("Effect-compartment concentration at half-maximal kill, mouse plasma scale (mg/L)") # Table 2 Mono 'EC50 (mg/L)' TBI-223 = 2.86 (1.1)
    lke0 <- log(98.1); label("Effect-compartment rate constant (1/day)") # Table 2 Mono 'Rate to effect compartment (day-1)' TBI-223 = 98.1 (0.1)
    hill <- 0.623; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 Mono 'Gamma' TBI-223 = 0.623 (2.9)
    fu_human <- fixed(0.634); label("Fraction unbound in human plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' TBI-223 = 0.634/0.671
    fu_mouse <- fixed(0.671); label("Fraction unbound in mouse plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' TBI-223 = 0.634/0.671

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    mtt_ir <- exp(lmtt_ir)
    ktr_ir <- exp(lktr_ir)
    ka_ir <- exp(lka_ir)
    mtt_sr <- exp(lmtt_sr)
    ktr_sr <- exp(lktr_sr)
    ka_sr <- exp(lka_sr)

    # Mtt and Ktr are both estimated, so the number of transit compartments of
    # the Savic transit model is n = Mtt * Ktr - 1 (non-integer; 0.78 IR, 2.40
    # SR). rxode2's transit(n, mtt) uses ktr = (n + 1) / mtt, which returns the
    # printed Ktr. f() <- 0 suppresses the ordinary dose bolus so transit() is
    # the only input; transit() reads the most recent dose into its own depot.
    ntr_ir <- mtt_ir * ktr_ir - 1
    ntr_sr <- mtt_sr * ktr_sr - 1
    d/dt(depot_ir) <- transit(ntr_ir, mtt_ir) - ka_ir * depot_ir
    d/dt(depot_sr) <- transit(ntr_sr, mtt_sr) - ka_sr * depot_sr
    f(depot_ir) <- 0
    f(depot_sr) <- 0

    # Michaelis-Menten elimination, Vmax = CLint * Km (Appendix B 'Vm =
    # CLint*Km'; Appendix A Eq. 1-2).
    Cc <- central / vc
    d/dt(central) <- ka_ir * depot_ir + ka_sr * depot_sr - clint * km / (km + Cc) * Cc

    # Effect compartment and Emax kill (Eq. 3-4). The EC50 was estimated on
    # total mouse plasma concentrations; equal unbound concentrations are
    # assumed to give equal effect, so it is rescaled to total human plasma
    # concentrations by fu_mouse / fu_human. Rates are per day, the solver runs in h.
    emax <- exp(lemax)
    ec50 <- exp(lec50) * fu_mouse / fu_human
    ke0 <- exp(lke0)
    d/dt(effect) <- ke0 / 24 * (Cc - effect)
    eff <- emax * max(effect, 0)^hill / (ec50^hill + max(effect, 0)^hill)

    # Bacterial burden, Eq. 6 with Knet = 0 (no net untreated growth in
    # patients); dose the baseline CFU into bacteria at time zero.
    d/dt(bacteria) <- -eff / 24 * bacteria
    log_cfu <- log10(max(bacteria, 1e-6))

    Cc ~ prop(propSd)
  })
}
