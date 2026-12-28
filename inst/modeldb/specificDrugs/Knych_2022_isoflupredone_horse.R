Knych_2022_isoflupredone_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Population PK model for isoflupredone in",
    "synovial fluid and plasma after a single 8 mg intra-articular dose of",
    "isoflupredone acetate into the antebrachiocarpal joint, fitted jointly in",
    "Phoenix NLME to horses with lipopolysaccharide (LPS)-induced synovitis and",
    "to horses dosed into a non-inflamed joint. One synovial-fluid compartment",
    "(receives the dose; volume Vsyn; first-order clearance CLsyn to a sink) is",
    "linked to one plasma compartment (volume Vplasma; clearance Cl) by an",
    "irreversible first-order transfer Kap from synovial fluid to plasma. LPS",
    "challenge raises Kap exponentially (0.077 to 0.107 1/h); it has no effect",
    "on either clearance. Multiplicative (proportional) residual error on each",
    "matrix. The paper retained random effects on every structural parameter",
    "but did not report their variances, so the model is typical-value only.",
    "Doses are mg of isoflupredone acetate; Cc and Csynovial are isoflupredone",
    "in ng/mL."
  )
  reference <- paste(
    "Knych HK, Weiner D, Harrison L, McKemie DS. (2022).",
    "Pharmacokinetics and pharmacodynamics of intra-articular isoflupredone",
    "following administration to horses with lipopolysaccharide-induced",
    "synovitis. BMC Veterinary Research 18:436.",
    "doi:10.1186/s12917-022-03537-5.",
    sep = " "
  )
  vignette <- "Knych_2022_isoflupredone_horse"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "synovial"

  compartmentData <- list(
    synovial = list(
      analyte = "isoflupredone acetate",
      units = "mg",
      specimen = "synovial fluid",
      verified = TRUE
    ),
    central = list(analyte = "isoflupredone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LIPOPOLYSACCHARIDE_CHALLENGE = list(
      description = "Joint challenged with intra-articular lipopolysaccharide before dosing (1 = LPS synovitis model, 0 = non-inflamed joint)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Knych 2022 Methods: 100 ng LPS (E. coli O55:B5) injected into the right",
        "antebrachiocarpal joint 12 h before isoflupredone acetate, with further LPS",
        "doses on days 4 and 9. The 8 horses of the current study are 1; the 12",
        "horses of the earlier non-inflamed-joint study (Knych 2016, Drug Test Anal,",
        "doi:10.1002/dta.1834), whose plasma data were pooled into the fit, are 0.",
        "Enters Kap as exp(dKapdLPS1 * LIPOPOLYSACCHARIDE_CHALLENGE); time-fixed per",
        "horse.",
        sep = " "
      ),
      source_name = "LPS (covariate; effect 'dKapdLPS1')"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 20L,
    n_studies = 2L,
    age_range = "4-7 years (current study)",
    sex_female_pct = 50,
    disease_state = paste(
      "Healthy exercised Thoroughbred horses; current study: LPS-induced acute",
      "synovitis of the right antebrachiocarpal joint. Pooled earlier study:",
      "non-inflamed joint."
    ),
    dose_range = "Single 8 mg intra-articular dose of isoflupredone acetate (Predef 2X) into the right antebrachiocarpal joint.",
    regions = "United States (University of California, Davis)",
    notes = paste(
      "Current study: 16 horses (8 mares, 8 geldings), 8 dosed with isoflupredone",
      "acetate and 8 with saline (pharmacodynamic controls only). PK fit pooled the",
      "8 dosed LPS horses (plasma 0.25-72 h; synovial fluid 24-96 h) with plasma",
      "data from 12 horses dosed into a non-inflamed joint in Knych 2016. Body",
      "weights were not reported and no weight scaling was used. Phoenix NLME",
      "8.3.5.340.",
      sep = " "
    )
  )

  ini({
    # Knych 2022 Table 3 final estimates (estimate, CV% = precision of the
    # estimate). Volumes are printed in mL and clearances in mL/h (the table's
    # 'ng*h/mL' unit label is a misprint: HLplasma = ln(2) * Vplasma / Cl =
    # 0.869 h and Syn_HL = ln(2) * Vsyn / CLsyn = 17.1 h reproduce only with
    # mL/h). The values are kept in the printed units and converted in model().
    lvc <- log(423442.6); label("Plasma volume Vplasma (mL)") # Table 3 'tvVplasma (mL)' = 423,442.6 (CV 19.7%)
    lcl <- log(337682.9); label("Plasma clearance Cl (mL/h)") # Table 3 'tvCl' = 337,682.9 (CV 11.2%)
    lv_synovial <- log(557.5); label("Synovial-fluid volume Vsyn (mL)") # Table 3 'tvVsyn (mL)' = 557.5 (CV 24.3%)
    lcl_synovial <- log(22.5); label("Clearance from synovial fluid to a sink CLsyn (mL/h)") # Table 3 'tvCLsyn' = 22.5 (CV 33.2%)
    lk_synovial_central <- log(0.077); label("Synovial-fluid-to-plasma transfer rate constant Kap, no LPS (1/h)") # Table 3 'tvKap (1/h)' = 0.077 (CV 10.7%)

    # Methods: 'the effect of LPS on Kap was also modeled via an exponential
    # function'; Table 3 derived 'Kap_LPS (1/h)' = 0.107 = 0.077 * exp(0.333).
    cov_lipopolysaccharide_challenge_k_synovial_central <- 0.333; label("Exponential effect of LPS challenge on Kap (unitless)") # Table 3 'dKapdLPS1' = 0.333 (CV 38.5%)

    # Multiplicative residual error for both matrices (Methods; Results).
    propSd <- 0.249; label("Proportional residual error, plasma (fraction)") # Table 3 'stdev0' = 0.249 (CV 4.67%)
    propSd_Csynovial <- 0.584; label("Proportional residual error, synovial fluid (fraction)") # Table 3 'stdev1' = 0.584 (CV 22.0%)
  })
  model({
    # Volumes mL -> L and clearances mL/h -> L/h, so mg / L * 1000 = ng/mL.
    vc <- exp(lvc) / 1000
    cl <- exp(lcl) / 1000
    v_synovial <- exp(lv_synovial) / 1000
    cl_synovial <- exp(lcl_synovial) / 1000
    k_synovial_central <- exp(lk_synovial_central +
      cov_lipopolysaccharide_challenge_k_synovial_central * LIPOPOLYSACCHARIDE_CHALLENGE)

    # Figure 1: CSyn -> Kap -> Cp (irreversible), CL_CSyn out of CSyn, Cl out of Cp.
    d/dt(synovial) <- -k_synovial_central * synovial - cl_synovial / v_synovial * synovial
    d/dt(central) <- k_synovial_central * synovial - cl / vc * central

    Cc <- central / vc * 1000
    Csynovial <- synovial / v_synovial * 1000

    Cc ~ prop(propSd)
    Csynovial ~ prop(propSd_Csynovial)
  })
}
