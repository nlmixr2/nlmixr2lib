Yu_2026_miRNA55_rabbit_nonpoint <- function() {
  description <- "Preclinical (rabbit, New Zealand, rheumatoid-arthritis model). One-compartment first-order-absorption PK plus three parallel effect-compartment Emax models for miRNA55 delivered transdermally by hyaluronic-acid microneedle at a NON-ACUPOINT control site above the knee joint (avoiding ST35). miRNA55 was encapsulated in cationic liposomes and loaded into a 1.5 cm x 1.5 cm microneedle patch (33.3 ug per patch); joint-cavity (articular-cavity) dialysate concentrations were measured hourly for 14 h by microdialysis and ELISA (Yu 2026 Table 1). WinNonlin 8.1 selected a one-compartment model by AIC/SBC (Table 3) with parameters in Table 2; the effect-compartment Emax PD parameters for IL-1beta, TNF-alpha and IL-6 inhibition rate are in Table 4. Yu 2026 reports neither apparent volume nor apparent clearance, so V/F is recovered here as Dose/(AUC*K10) and Cl/F as Dose/AUC (one 33.3 ug patch per rabbit), the same construction used in Li_2025_doxycycline_duck_liver; see the vignette source trace and Errata. For this arm the recovered V/F reproduces AUC0-t exactly but overpredicts Cmax (simulated 118 vs reported 160 ng/mL): the reported Non-point profile (Table 1) peaks early and declines faster than the single K01/K10 pair fits, so the one-compartment fit trades Cmax accuracy for AUC; see Errata. No between-subject variability or residual error was reported (mean-profile fits, n = 6), so there are no eta parameters and every propSd is FIXED at 0; the model is intended for typical-value simulation. Companion site models are Yu_2026_miRNA55_rabbit_st36 (classical acupoint ST36) and Yu_2026_miRNA55_rabbit_gb34 (non-classical acupoint GB34)."
  reference <- paste(
    "Yu Z, Yang J, Zhang J, He Y, Liu M, Ren P, Meng J, Wang R. (2026).",
    "Experimental verification and PK/PD modeling of selective drug absorption",
    "via acupoint administration in rabbit model of rheumatoid arthritis.",
    "Frontiers in Neurology 17:1754856.",
    "doi:10.3389/fneur.2026.1754856.",
    sep = " "
  )
  vignette <- "Yu_2026_miRNA55"
  units <- list(
    time = "h",
    dosing = "ng (miRNA55; one 33.3 ug microneedle patch per rabbit)",
    concentration = "ng/mL (miRNA55 in articular-cavity dialysate)"
  )

  compartmentData <- list(
    depot = list(
      analyte = "miRNA55",
      units = "ng",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "miRNA55", units = "ng", specimen = "synovial fluid", verified = TRUE),
    effect1 = list(
      analyte = "miRNA55 (effect site, IL-1beta)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "miRNA55 (effect site, TNF-alpha)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect3 = list(
      analyte = "miRNA55 (effect site, IL-6)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit (New Zealand, male)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "2.5-3.0 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Rheumatoid arthritis induced by subcutaneous ovalbumin (20 mg/mL) in",
      "Freund's complete adjuvant (10 mg/mL) emulsion, sensitised weekly for",
      "3 weeks then challenged intra-articularly in week 4 (Yu 2026 Methods)."
    ),
    dose_range = paste(
      "Single 1.5 cm x 1.5 cm hyaluronic-acid microneedle patch containing",
      "33.3 +/- 2.98 ug miRNA55 (cationic-liposome encapsulated), applied at a",
      "non-acupoint site above the knee joint (avoiding ST35) and secured for 14 h."
    ),
    sampling = "Articular-cavity microdialysate every hour for 14 h; miRNA55 and cytokines by ELISA.",
    regions = "China (Heilongjiang University of Chinese Medicine).",
    notes = paste(
      "Route: non-acupoint control. PK one-compartment extravascular fit",
      "(WinNonlin 8.1): K01 = 0.68 1/h, K10 = 0.06 1/h, AUC0-t = 2492.79",
      "h*ng/mL, Cmax = 159.63 ng/mL, Tmax = 4.33 h (Table 2). Effect-compartment",
      "Emax PD for inhibition rate of IL-1beta, TNF-alpha and IL-6 (Table 4)."
    )
  )

  ini({
    # =================================================================
    # Pharmacokinetics -- Yu 2026 Table 2 (Non-point column), one-compartment
    # extravascular fit. V/F and Cl/F recovered from AUC0-t and K10 for a
    # single 33.3 ug (= 33300 ng) patch per rabbit. This arm's recovered V/F
    # reproduces AUC exactly but overpredicts the reported Cmax -- see Errata.
    # =================================================================
    lka <- log(0.68)
    label("Log first-order absorption rate constant ka (1/h)") # Yu 2026 Table 2, Non-point: K01 = 0.68 +/- 0.09 1/h

    lcl <- log(33300 / 2492.79)
    label("Log apparent clearance Cl/F (mL/h)") # derived Cl/F = Dose/AUC = 33300 ng / (Yu 2026 Table 2 Non-point AUC0-t 2492.79 h*ng/mL) = 13.358 mL/h

    lvc <- log(33300 / (2492.79 * 0.06))
    label("Log apparent volume of distribution V/F (mL)") # derived V/F = Dose/(AUC*K10) = 33300 / (2492.79 * 0.06) = 222.64 mL (Yu 2026 Table 2 Non-point); kel = Cl/F / V/F reproduces K10 = 0.06 1/h

    # =================================================================
    # Pharmacodynamics -- Yu 2026 Table 4 (Non-point rows). Effect-compartment
    # Emax: dCe/dt = ke0*(Cc - Ce); E = Emax*Ce/(ECe50 + Ce) (inhibition rate %).
    # =================================================================
    lemax_IL1B <- log(55.92)
    label("Log maximal inhibition of IL-1beta Emax (%)") # Yu 2026 Table 4, IL-1beta Non-point: Emax = 55.92%
    lec50_IL1B <- log(119.88)
    label("Log half-maximal effect-site concentration for IL-1beta ECe50 (ng/mL)") # Yu 2026 Table 4, IL-1beta Non-point: ECe50 = 119.88 ng/mL
    lke0_IL1B <- log(0.54)
    label("Log effect-compartment equilibration rate for IL-1beta ke0 (1/h)") # Yu 2026 Table 4, IL-1beta Non-point: keo = 0.54 1/h

    lemax_TNFA <- log(43.52)
    label("Log maximal inhibition of TNF-alpha Emax (%)") # Yu 2026 Table 4, TNF-alpha Non-point: Emax = 43.52%
    lec50_TNFA <- log(102.15)
    label("Log half-maximal effect-site concentration for TNF-alpha ECe50 (ng/mL)") # Yu 2026 Table 4, TNF-alpha Non-point: ECe50 = 102.15 ng/mL
    lke0_TNFA <- log(0.54)
    label("Log effect-compartment equilibration rate for TNF-alpha ke0 (1/h)") # Yu 2026 Table 4, TNF-alpha Non-point: keo = 0.54 1/h

    lemax_IL6 <- log(49.20)
    label("Log maximal inhibition of IL-6 Emax (%)") # Yu 2026 Table 4, IL-6 Non-point: Emax = 49.20%
    lec50_IL6 <- log(108.52)
    label("Log half-maximal effect-site concentration for IL-6 ECe50 (ng/mL)") # Yu 2026 Table 4, IL-6 Non-point: ECe50 = 108.52 ng/mL
    lke0_IL6 <- log(0.66)
    label("Log effect-compartment equilibration rate for IL-6 ke0 (1/h)") # Yu 2026 Table 4, IL-6 Non-point: keo = 0.66 1/h

    # =================================================================
    # Residual error -- none reported (mean-profile fits, n = 6); held at zero.
    # =================================================================
    propSd <- fixed(0)
    label("Proportional residual error on articular-cavity miRNA55 Cc; 0; not reported (fraction)") # Yu 2026 reported no residual error
    propSd_IL1B <- fixed(0)
    label("Proportional residual error on IL-1beta inhibition rate; 0; not reported (fraction)") # Yu 2026 reported no residual error
    propSd_TNFA <- fixed(0)
    label("Proportional residual error on TNF-alpha inhibition rate; 0; not reported (fraction)") # Yu 2026 reported no residual error
    propSd_IL6 <- fixed(0)
    label("Proportional residual error on IL-6 inhibition rate; 0; not reported (fraction)") # Yu 2026 reported no residual error
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    emax_IL1B <- exp(lemax_IL1B)
    ec50_IL1B <- exp(lec50_IL1B)
    ke0_IL1B <- exp(lke0_IL1B)
    emax_TNFA <- exp(lemax_TNFA)
    ec50_TNFA <- exp(lec50_TNFA)
    ke0_TNFA <- exp(lke0_TNFA)
    emax_IL6 <- exp(lemax_IL6)
    ec50_IL6 <- exp(lec50_IL6)
    ke0_IL6 <- exp(lke0_IL6)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    d/dt(effect1) <- ke0_IL1B * (Cc - effect1)
    d/dt(effect2) <- ke0_TNFA * (Cc - effect2)
    d/dt(effect3) <- ke0_IL6 * (Cc - effect3)

    IL1B <- emax_IL1B * effect1 / (ec50_IL1B + effect1)
    TNFA <- emax_TNFA * effect2 / (ec50_TNFA + effect2)
    IL6 <- emax_IL6 * effect3 / (ec50_IL6 + effect3)

    Cc ~ prop(propSd)
    IL1B ~ prop(propSd_IL1B)
    TNFA ~ prop(propSd_TNFA)
    IL6 ~ prop(propSd_IL6)
  })
}
