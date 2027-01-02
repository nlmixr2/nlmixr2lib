Song_2026_ticagrelor <- function() {
  description <- paste(
    "Preclinical (beagle dog). Population PK/PD model for oral",
    "sustained-release ticagrelor tablets with site-dependent absorption",
    "(Song 2026). Dose-normalised Michaelis-Menten in vivo tablet",
    "dissolution (scaled by the bioavailable pool Fabs*Dose) feeds a gut",
    "compartment; absorption into a two-compartment disposition uses a",
    "time-dependent rate constant that rises sigmoidally from its basal",
    "value ka' to ka'*(1 + Absmax) as the tablet transits the gut (Eqs 3-7,",
    "Table 5). The antiplatelet effect is a direct Hill inhibition of",
    "relative platelet aggregation (Eq 8). The maximum in vivo dissolution",
    "rate Vmax,in vivo is formulation-specific; the three fitted values for",
    "the fast (V1), medium (V3) and slow (V5) validation tablets are",
    "selected with the FORM_TICAGRELOR_V1 / FORM_TICAGRELOR_V5 indicators",
    "(V3 is the reference when both are 0). The in vitro -> in vivo",
    "correlation (Eq 11) and the design-of-experiments composition -> in",
    "vitro dissolution map (Eq 10) are deterministic regressions the paper",
    "layers on top of this fitted model; they are reproduced in the",
    "validation vignette rather than in the ODEs. Residual error is not",
    "reported (zero placeholder)."
  )
  reference <- paste(
    "Song J, Kim MG, Shin S, et al.",
    "Linking formulation composition to pharmacokinetic and pharmacodynamic",
    "responses: a predictive framework for sustained-release tablets.",
    "Drug Deliv. 2026. doi:10.1080/10717544.2026.2752652"
  )
  vignette <- "Song_2026_ticagrelor"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE_TICAGRELOR_MG = list(
      description = "Nominal administered ticagrelor dose per oral tablet (mg); sets the bioavailable dissolution pool Fabs*Dose",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Required because the Michaelis-Menten dissolution (Eqs 3-4) is",
        "normalised by the bioavailable pool Fabs*Dose; carry the tablet's",
        "nominal strength (10 mg in the source) on the oral dose records and",
        "0 on the IV records (which bypass dissolution)."
      ),
      source_name = "Dose"
    ),
    FORM_TICAGRELOR_V1 = list(
      description = "1 = V1 (fast-releasing) validation tablet, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (V3 medium tablet when both FORM_TICAGRELOR_* indicators are 0)",
      notes = paste(
        "Selects the V1 fast in vivo maximum dissolution rate and its",
        "between-subject variability (Table 5). Mutually exclusive with",
        "FORM_TICAGRELOR_V5."
      ),
      source_name = "V1 (fast)"
    ),
    FORM_TICAGRELOR_V5 = list(
      description = "1 = V5 (slow-releasing) validation tablet, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (V3 medium tablet when both FORM_TICAGRELOR_* indicators are 0)",
      notes = paste(
        "Selects the V5 slow in vivo maximum dissolution rate and its",
        "between-subject variability (Table 5). Mutually exclusive with",
        "FORM_TICAGRELOR_V1."
      ),
      source_name = "V5 (slow)"
    )
  )

  dosing <- c("depot", "central")

  # The per-formulation in vivo maximum dissolution rate is selected by the
  # FORM_TICAGRELOR_* indicators; each formulation carries its own Table 5
  # between-subject variability on that rate.
  paper_specific_etas <- c("etalvmax", "etalvmax_v1", "etalvmax_v5")

  paper_specific_parameters <- c("labsmax", "ltad50_ka")

  compartmentData <- list(
    depot = list(
      analyte = "ticagrelor (undissolved, in the tablet)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    gut = list(
      analyte = "ticagrelor (dissolved, awaiting absorption)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "ticagrelor", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ticagrelor", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "11-12 months",
    weight_range = "8.3-12.8 kg",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single dose after overnight fasting: oral sustained-release tablet",
      "10 mg/dog (V1 fast, V3 medium or V5 slow; n = 4 per formulation for PK,",
      "n = 3 for PD) or intravenous injection 3 mg/dog (n = 4, PK only)."
    ),
    regions = "Korea (KNOTUS Co., Ltd.)",
    notes = paste(
      "Male beagle dogs (Orient Bio). Plasma sampled at pre-dose and 0.25, 0.5,",
      "0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 12 and 24 h; LC-MS/MS assay, LLOQ",
      "0.5 ng/mL. Platelet aggregation by whole-blood impedance aggregometry",
      "(ADP 10 uM), expressed as % relative to baseline. Model fitted jointly",
      "to plasma concentration and platelet aggregation in S-ADAPT."
    )
  )

  ini({
    # ---- Systemic disposition (Table 5) ----------------------------------
    lcl <- log(12.6); label("Systemic clearance CL (L/h)") # Table 5 CL = 12.6 L/h
    lq <- log(28.0); label("Distribution clearance CLd (L/h)") # Table 5 CLd = 28 L/h
    lvc <- log(13.2); label("Central volume of distribution Vc (L)") # Table 5 Vc = 13.2 L
    lvp <- log(27.8); label("Peripheral volume of distribution Vp (L)") # Table 5 Vp = 27.8 L

    # ---- Dissolution and bioavailability (Eqs 3-4, Table 5) --------------
    lfdepot <- log(0.268); label("Oral bioavailability Fabs (fraction)") # Table 5 Fabs = 0.268
    ltlag <- log(0.0594); label("Lag time before tablet dissolution Tlag (h)") # Table 5 Tlag = 0.0594 h
    lkm_dissolution <- log(0.0351); label("Undissolved-drug amount at half-maximal in vivo dissolution rate, as a fraction of the bioavailable pool AM50 (fraction)") # Table 5 AM50 = 0.0351

    # In vivo maximum dissolution rate, one fitted value per validation
    # formulation (Table 5). V3 (medium) is the reference.
    lvmax <- log(0.230); label("Maximum in vivo dissolution rate, V3 medium tablet Vmax,in vivo (1/h)") # Table 5 Vmax,med = 0.230 1/h
    lvmax_v1 <- log(0.483); label("Maximum in vivo dissolution rate, V1 fast tablet (1/h)") # Table 5 Vmax,fast = 0.483 1/h
    lvmax_v5 <- log(0.178); label("Maximum in vivo dissolution rate, V5 slow tablet (1/h)") # Table 5 Vmax,slow = 0.178 1/h

    # ---- Time-dependent absorption (Eq 5, Table 5) -----------------------
    lka <- log(0.365); label("Basal absorption rate constant ka' (1/h)") # Table 5 ka' = 0.365 1/h
    labsmax <- log(5.48); label("Relative increment in the absorption rate constant at the absorption site Absmax (unitless)") # Table 5 Absmax = 5.48
    ltad50_ka <- log(2.47); label("Time to the midpoint of absorption enhancement Tget (h)") # Table 5 Tget = 2.47 h
    lhill_abs <- log(18.1); label("Hill coefficient of the sigmoidal absorption enhancement (unitless)") # Table 5 gamma = 18.1

    # ---- Direct-inhibition PD (Eq 8, Table 5) ----------------------------
    limax <- log(0.998); label("Maximum fractional inhibition of platelet aggregation Imax (fraction)") # Table 5 Imax = 0.998
    lec50 <- log(9.68); label("Plasma concentration at half-maximal inhibition IC50 (ng/mL)") # Table 5 IC50 = 9.68 ng/mL
    hill <- 1.91; label("Hill coefficient of the inhibition n (unitless)") # Table 5 n = 1.91

    # ---- Between-subject variability (Table 5 BSV column) ----------------
    # S-ADAPT exponential model; the BSV column is the SD of the log-scale
    # random effect (apparent CV), so omega^2 = BSV^2 (same convention as the
    # sibling Kim 2019 sildenafil dog models).
    etalcl ~ 0.0289 # Table 5 CL BSV 0.17 -> 0.17^2
    etalq ~ 0.257049 # Table 5 CLd BSV 0.507 -> 0.507^2
    etalvc ~ 0.042849 # Table 5 Vc BSV 0.207 -> 0.207^2
    etalvp ~ 0.535824 # Table 5 Vp BSV 0.732 -> 0.732^2
    etalfdepot ~ 0.053824 # Table 5 Fabs BSV 0.232 -> 0.232^2
    etaltlag ~ 0.172225 # Table 5 Tlag BSV 0.415 -> 0.415^2
    etalkm_dissolution ~ 0.055696 # Table 5 AM50 BSV 0.236 -> 0.236^2
    etalka ~ 0.6724 # Table 5 ka' BSV 0.82 -> 0.82^2
    etalabsmax ~ 0.014884 # Table 5 Absmax BSV 0.122 -> 0.122^2
    etaltad50_ka ~ 0.108241 # Table 5 Tget BSV 0.329 -> 0.329^2
    etalhill_abs ~ 0.212521 # Table 5 gamma BSV 0.461 -> 0.461^2
    etalimax ~ 0.00000001 # Table 5 Imax BSV 0.0001 -> 0.0001^2
    etalec50 ~ 0.00005055 # Table 5 IC50 BSV 0.00711 -> 0.00711^2
    etahill ~ 0.00069169 # Table 5 n BSV 0.0263 -> 0.0263^2
    # Per-formulation BSV on the in vivo dissolution rate (Table 5).
    etalvmax ~ 0.00113569 # Table 5 Vmax,med BSV 0.0337 -> 0.0337^2
    etalvmax_v1 ~ 0.015129 # Table 5 Vmax,fast BSV 0.123 -> 0.123^2
    etalvmax_v5 ~ 0.00159201 # Table 5 Vmax,slow BSV 0.0399 -> 0.0399^2

    # ---- Residual error --------------------------------------------------
    propSd <- fixed(0); label("Proportional residual error on plasma concentration; ZERO - not reported in source (fraction)") # not reported: Table 5 and Methods give no residual-error estimate
    addSd_aggregation <- fixed(0); label("Additive residual error on platelet aggregation; ZERO - not reported in source (%)") # not reported: Table 5 and Methods give no residual-error estimate
  })

  model({
    # Individual disposition and bioavailability parameters
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    fabs <- exp(lfdepot + etalfdepot)
    tlag <- exp(ltlag + etaltlag)
    km_dissolution <- exp(lkm_dissolution + etalkm_dissolution)

    # Formulation-specific in vivo maximum dissolution rate; V3 (medium) is
    # the reference selected when both indicators are 0.
    form_v3 <- 1 - FORM_TICAGRELOR_V1 - FORM_TICAGRELOR_V5
    vmax <- form_v3 * exp(lvmax + etalvmax) +
      FORM_TICAGRELOR_V1 * exp(lvmax_v1 + etalvmax_v1) +
      FORM_TICAGRELOR_V5 * exp(lvmax_v5 + etalvmax_v5)

    # Time-dependent absorption rate constant (Eq 5): rises sigmoidally from
    # the basal ka' to ka'*(1 + Absmax) with a midpoint at Tget. 'Time' is
    # the time since the tablet was given.
    kabasal <- exp(lka + etalka)
    absmax <- exp(labsmax + etalabsmax)
    tad50_ka <- exp(ltad50_ka + etaltad50_ka)
    hill_abs <- exp(lhill_abs + etalhill_abs)
    tdose <- tad(depot)
    if (is.na(tdose)) tdose <- 0
    ka <- kabasal * (1 + absmax * tdose^hill_abs / (tad50_ka^hill_abs + tdose^hill_abs))

    # Dose-normalised Michaelis-Menten tablet dissolution (Eqs 3-4). The
    # bioavailable pool is Fabs*Dose (f(depot) = fabs deposits exactly that
    # amount), and AM50 is a fraction of that pool, so
    #   rdiss = Vmax * depot / (AM50 + depot / (Fabs*Dose))
    # reproduces d(Xtablet)/dt = -Dose*Fabs*Vmax*Xtablet/(Dose*Fabs*AM50 + Xtablet).
    d0 <- fabs * DOSE_TICAGRELOR_MG
    rdiss <- 0
    if (d0 > 0) rdiss <- vmax * depot / (km_dissolution + depot / d0)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -rdiss
    d/dt(gut) <- rdiss - ka * gut
    d/dt(central) <- ka * gut - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fabs
    alag(depot) <- tlag

    # mg / L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc

    # Direct-inhibition PD (Eq 8): relative platelet aggregation (%). At
    # Cc = 0 the aggregation equals 100%.
    imax <- exp(limax + etalimax)
    ec50 <- exp(lec50 + etalec50)
    hilln <- hill * exp(etahill)
    aggregation <- 100 * (1 - imax * Cc^hilln / (ec50^hilln + Cc^hilln))

    Cc ~ prop(propSd)
    aggregation ~ add(addSd_aggregation)
  })
}
