Strydom_2024_linezolid_monotherapy <- function() {
  description <- paste(
    "Translational PK-PD model of linezolid given alone in adults with pulmonary",
    "tuberculosis: the published two-compartment population PK model with first-order",
    "absorption and Michaelis-Menten (CLint/Km) elimination (Imperial 2022, typical values",
    "as reproduced in Table 1), driving an effect-compartment sigmoidal Emax kill of",
    "Mycobacterium tuberculosis estimated in the acute (6-day incubation) BALB/c mouse",
    "monotherapy dose-fractionation study, translated to humans through the human/mouse",
    "unbound fraction ratio with no net untreated bacterial growth (Eq. 6). Typical-value",
    "model (the PK variability is in the cited PK paper and is not reproduced here)."
  )
  reference <- paste(
    "Strydom N, Ernest JP, Imperial M, Solans BP, Wang Q, Tasneen R, Tyagi S, Soni H,",
    "Garcia A, Bigelow K, Gengenbacher M, Zimmerman M, Xie M, Sarathy JP, Yang TJ,",
    "Dartois V, Nuermberger EL, Savic RM. Dose optimization of TBI-223 for enhanced",
    "therapeutic benefit compared to linezolid in antituberculosis regimen.",
    "Nat Commun. 2024;15:7311. doi:10.1038/s41467-024-50781-4.",
    "PK model: Imperial MZ, Nedelman JR, Conradie F, Savic RM. Proposed linezolid dosing",
    "strategies to minimize adverse events for treatment of extensively drug-resistant",
    "tuberculosis. Clin Infect Dis. 2022;74:1736-1747. doi:10.1093/cid/ciab699"
  )
  vignette <- "Strydom_2024_tbi223_linezolid_tuberculosis"
  units <- list(
    time = "h",
    dosing = "mg (depot); CFU (bacteria baseline)",
    concentration = "mg/L (Cc); log10 CFU (log_cfu)"
  )
  dosing <- c("depot", "bacteria")
  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "linezolid", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "human",
    disease_state = paste(
      "PK: adults with extensively drug-resistant tuberculosis in the Nix-TB trial",
      "(Imperial 2022). PD: translated from aerosol-infected BALB/c mice (acute model,",
      "6-day incubation) to adults with pulmonary tuberculosis receiving linezolid alone."
    ),
    dose_range = paste(
      "Mouse monotherapy study (Bigelow 2021): 12 doses from 7.2 to 335 mg/kg in a dose",
      "fractionation design. Clinical validation: linezolid 600 mg once or twice daily in",
      "the phase 2a early bactericidal activity trial of Dietze 2008 (Figure 3A)."
    ),
    regions = "Mouse studies Johns Hopkins University",
    notes = paste(
      "Clinical PK typical values are the Imperial 2022 estimates reproduced in Table 1",
      "(footnote a); its variability and covariate effects are not reproduced in this paper.",
      "Monotherapy PK-PD estimates are the acute mouse model rows of Table 2 / Table S1;",
      "the chronic mouse model set of Table S1 (second kill phase) is not included because",
      "the paper does not state how the two sets are combined in time."
    )
  )

  ini({
    # Clinical population PK (Imperial 2022), Table 1 (LZD column, footnote a).
    lka <- log(1.1); label("Absorption rate constant (1/h)") # Table 1 LZD 'Rate of absorption, ka (h-1)' = 1.1 (22)
    lclint <- log(7.9); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 LZD 'Intrinsic clearance, Clint (L/h)' = 7.9 (38)
    lkm <- log(16); label("Michaelis-Menten constant Km (mg/L)") # Table 1 LZD 'Michaelis-Menten Constant, Km (mg/L)' = 16 (90)
    lvc <- log(49); label("Central volume (L)") # Table 1 LZD 'Central volume, Vc (L)' = 49 (11)
    lq <- log(0.8); label("Intercompartmental clearance (L/h)") # Table 1 LZD 'Intercompartment clearance, Q (L/h)' = 0.8 (90)
    lvp <- log(14); label("Peripheral volume (L)") # Table 1 LZD 'Peripheral Volume, Vp (L)' = 14 (40)

    # Monotherapy PK-PD (acute mouse model), Table 2 'Mono-therapy' / Table S1.
    lemax <- log(0.999); label("Maximal kill rate (1/day)") # Table 2 Mono 'Emax (day-1)' LZD = 0.999 (2.3); Table S1 acute = 0.999 (2.30)
    lec50 <- log(2.87); label("Effect-compartment concentration at half-maximal kill, mouse plasma scale (mg/L)") # Table 2 Mono 'EC50 (mg/L)' LZD = 2.87 (9.7); Table S1 acute = 2.87 (9.72)
    lke0 <- log(6.44); label("Effect-compartment rate constant (1/day)") # Table 2 Mono 'Rate to effect compartment (day-1)' LZD = 6.44 (0.01); Table S1 acute 'Rate of delay' = 6.44
    hill <- 0.215; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 Mono 'Gamma' LZD = 0.215 (3.12)
    fu_human <- fixed(0.790); label("Fraction unbound in human plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' LZD = 0.790/0.805 (footnote b, Andes 2002)
    fu_mouse <- fixed(0.805); label("Fraction unbound in mouse plasma (fraction)") # Table 2 'Protein binding (fuhuman/fumouse)' LZD = 0.790/0.805 (footnote b, Andes 2002)

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
  })
  model({
    ka <- exp(lka)
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Michaelis-Menten elimination, Vmax = CLint * Km (Appendix B 'Vm = CLint*Km').
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp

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
