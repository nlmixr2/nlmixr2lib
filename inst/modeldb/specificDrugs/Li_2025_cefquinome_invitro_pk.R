Li_2025_cefquinome_invitro_pk <- function() {
  description <- "In vitro (peristaltic-pump one-compartment open dynamic PK/PD apparatus; Streptococcus uberis S0 culture). One-compartment intravenous-bolus pharmacokinetic model for cefquinome in the in vitro dynamic model of Li 2025, an apparatus of a central chamber (800 mL sterile Todd-Hewitt broth external compartment holding a 20 mL semipermeable cellulose-membrane internal compartment that carries the bacterial culture), fed with fresh medium from a 2 L storage chamber and drained to a waste bottle by a peristaltic pump at 0.7 mL/min, so that the drug injected into the central chamber at time 0 declines mono-exponentially. Li 2025 fitted the one-compartment open model separately to each of seven dose groups in DAS 2.1 (Table 2, R^2 > 0.99); the packaged typical values are the across-group means printed in the Table 2 mean column (elimination half-life 15.62 h, central volume 817.14 mL). Doses are the in vitro amounts injected into the central chamber: the dose groups are named by the target initial medium concentration (0.28, 0.5, 1, 1.13 and 1.5 mg/L single doses; 0.25 mg/L x 4 and 0.5 mg/L x 2 at 24 h intervals), and Figure 5 starts each curve at that concentration, so the amount is the named concentration times the central volume (for example 1 mg/L x 0.81714 L = 0.817 mg). No between-replicate variability or residual error magnitude was reported, so no eta parameters are present and propSd is FIXED at 0. Sibling models from the same paper: Li_2025_cefquinome_killrate (static time-kill sigmoid Emax kill-rate model), Li_2025_cefquinome_tmbc and Li_2025_cefquinome_aucmbc (sigmoid Emax PK/PD-index models fitted to the dynamic-model kill data)."
  reference <- paste(
    "Li C, Wang J, Guo F, Zhang F, Chen B, Wang Z, Cao D, Yu Z. (2025).",
    "Pharmacokinetic and pharmacodynamic integration and resistance analysis",
    "of cefquinome against Streptococcus uberis in vitro dynamic model.",
    "Frontiers in Microbiology 16:1533892. doi:10.3389/fmicb.2025.1533892.",
    "PMCID: PMC12325258.",
    "Apparatus: Materials and methods, 'Description of the model' and Figure 1.",
    "Dose groups: 'In vitro model and dosing regimens'. Fitted PK parameters:",
    "Table 2. Concentration-time curves: Figure 5.",
    sep = " "
  )
  vignette <- "Li_2025_cefquinome"
  units <- list(
    time = "h",
    dosing = "mg (cefquinome injected into the central chamber of the in vitro apparatus)",
    concentration = "ug/mL (= mg/L, cefquinome in the central-chamber medium)"
  )

  # In vitro apparatus: the central chamber holds culture medium, not a
  # biological matrix.
  compartmentData <- list(
    central = list(
      analyte = "cefquinome",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (dynamic PK/PD apparatus; Streptococcus uberis S0 culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "One-compartment open in vitro dynamic model driven by a multichannel peristaltic pump at 0.7 mL/min: a storage chamber of 2 L sterile medium, a central chamber (800 mL sterile Todd-Hewitt broth external compartment containing a 20 mL semipermeable cellulose-membrane internal compartment with the bacteria) and a waste bottle; contents kept at 37 C in a thermostatic water bath with magnetic stirring",
    target_pk = "The drug concentrations were designed from 'previous pharmacokinetic Cmax data' and laboratory parameters described as unpublished; the target dairy-cow PK is not reported",
    dose_range = "Five single doses targeting initial medium concentrations of 0.28, 0.5, 1, 1.13 and 1.5 mg/L, and three multiple-dose regimens at 24 h intervals (0.09 mg/L x 3, 0.5 mg/L x 2, 0.25 mg/L x 4); the 0.09 mg/L x 3 regimen was below the HPLC limit of quantification and has no PK fit",
    sampling = "0.5 mL samples from the external compartment at 0.15, 2, 4, 6, 8, 10, 12, 24, 36, 48, 72, 96 and 120 h; cefquinome by HPLC (UV 270 nm)",
    disease_state = "not applicable (in vitro)",
    regions = "China (Nanjing Agricultural University)",
    notes = "Li 2025 Table 2 reports per-dose-group DAS 2.1 estimates of the elimination half-life (12.18-18.05 h) and central volume (800-850 mL); the packaged model uses the mean column. The Table 2 row 'Total dose (mg)' equals 15 x the named concentration (4.2 mg for 0.28 mg/L) and is not the amount injected into the 817 mL central chamber, which would have given 5.1 mg/L; it is not used. The pump flow of 0.7 mL/min over the 820 mL central chamber implies a half-life of 13.5 h, 14% below the fitted mean of 15.62 h."
  )

  ini({
    # Li 2025 Table 2, mean column (X-bar) across the seven dose groups.
    # The paper reports the half-life; the rate constant is log(2)/t1/2.
    lkel <- log(log(2) / 15.62)
    label("Log first-order elimination rate constant from the central chamber (1/h)") # Li 2025 Table 2, t1/2beta mean = 15.62 h
    lvc <- log(817.14 / 1000)
    label("Log central-chamber volume (L)") # Li 2025 Table 2, V(central) mean = 817.14 mL

    # Li 2025 reports only R^2 > 0.99 for the PK fits, no residual SD.
    propSd <- fixed(0)
    label("Proportional residual SD on cefquinome concentration; not reported in Li 2025 (fraction)") # Li 2025 Results 'In vitro simulated pharmacokinetics' reports R^2 > 0.99 only
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)

    d/dt(central) <- -kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
