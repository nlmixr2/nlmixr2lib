Alhadab_2020_venetoclax_ritonavir <- function() {
  description <- paste(
    "Semimechanistic drug-drug interaction model of oral ritonavir (CYP3A",
    "inhibitor, sibling-drug suffix _rtv) on oral venetoclax in healthy",
    "female volunteers (Alhadab 2020, RTV-VEN model). Venetoclax:",
    "two-compartment with a time-dependent first-order absorption rate that",
    "rises sigmoidally with time after the venetoclax dose (Hill form, Kamax",
    "4.76 1/day, T50 0.13 day, shape fixed at 5); venetoclax apparent",
    "clearance is reduced by ritonavir plasma concentration through an Imax",
    "function (Imax 0.892, IC50 0.0008 mg/L), and venetoclax relative",
    "bioavailability is 1.19 when co-administered with ritonavir.",
    "Ritonavir: one-compartment with first-order absorption whose clearance",
    "is auto-inhibited by its own plasma concentration (Imax fixed at 1,",
    "IC50 0.056 mg/L), describing its nonlinear PK. Time in days."
  )
  reference <- paste(
    "Alhadab AA, Salem AH, Freise KJ. Semimechanistic Modeling to Guide",
    "Venetoclax Coadministration with Ritonavir and Digoxin.",
    "Clin Transl Sci. 2020;13(3):555-562. doi:10.1111/cts.12739."
  )
  vignette <- "Alhadab_2020_venetoclax_ddi"
  dosing <- c("depot", "depot_rtv")
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CONMED_RTV = list(
      description = "Venetoclax dose given during ritonavir co-administration (1) or alone (0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (venetoclax alone)",
      notes = paste(
        "Selects the relative bioavailability of venetoclax: 1 alone, 1.19",
        "(Table 2 'F1') when co-administered with ritonavir. In the authors'",
        "control stream this is coded as F1 = THETA(13) for records with",
        "TIME >= 7 days, i.e. study period 2, which in every cohort was the",
        "ritonavir co-administration period (Figure S1). The ritonavir",
        "clearance interaction itself is driven by the simulated ritonavir",
        "concentration, not by this flag; set CONMED_RTV = 1 whenever",
        "ritonavir is being given."
      ),
      source_name = "TIME >= 7 (period 2)"
    )
  )

  paper_specific_parameters <- c("ic50_rtv")

  compartmentData <- list(
    depot = list(analyte = "venetoclax", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE),
    depot_rtv = list(analyte = "ritonavir", units = "mg", specimen = "administration site", verified = TRUE),
    central_rtv = list(analyte = "ritonavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 828L,
    sex_female_pct = 100,
    disease_state = "Healthy female volunteers.",
    dose_range = paste(
      "Venetoclax 10 mg single oral dose alone (period 1) and again with",
      "ritonavir (period 2) after a >= 7-day washout: cohort 1 (n = 8)",
      "ritonavir 50 mg single dose; cohort 2 (n = 6) ritonavir 100 mg single",
      "dose; cohort 3 (n = 6) ritonavir 50 mg once daily for 14 days with",
      "venetoclax 10 mg on period-2 days 1 and 11 (Figure S1A)."
    ),
    regions = "Not reported in this paper (study described in its reference 21).",
    notes = paste(
      "327 ritonavir and 501 venetoclax plasma concentrations (Results).",
      "LLOQ 2.11 ng/mL venetoclax, 9.73 ng/mL ritonavir; BLQ records",
      "ignored (control stream IGNORE(BLQ.EQ.1)). Age and weight are not",
      "reported in this paper. Fitted in NONMEM 7.3 (FOCE-I)."
    )
  )

  ini({
    # Venetoclax (Table 2, 'Venetoclax pharmacokinetics'; units L, day)
    lcl <- log(304); label("Venetoclax apparent clearance without ritonavir, CL/F (L/day)") # Table 2 CL = 304 L/day (RSE 9%)
    lvc <- log(26.8); label("Venetoclax apparent central volume V2/F (L)") # Table 2 V2 = 26.8 L (RSE 35%)
    lq <- log(124); label("Venetoclax apparent intercompartmental clearance Q/F (L/day)") # Table 2 Q = 124 L/day (RSE 15%)
    lvp <- log(83.5); label("Venetoclax apparent peripheral volume V3/F (L)") # Table 2 V3 = 83.5 L (RSE 7%)
    lkamax <- log(4.76); label("Venetoclax maximum absorption rate constant Kamax (1/day)") # Table 2 Kamax = 4.76 1/day (RSE 16%)
    lka_t50 <- log(0.13); label("Time after the venetoclax dose at which ka reaches half of Kamax, T50 (day)") # Table 2 T50 = 0.13 day (RSE 7%)
    ka_time_hill <- fixed(5); label("Shape factor of the sigmoidal ka-versus-time function (unitless)") # Table 2 gamma = 5 fixed (footnote: estimated 5.29 but covariance step failed); control stream VTAD**5
    e_rtv_f <- 1.19; label("Venetoclax relative bioavailability during ritonavir co-administration, as a multiple of F alone (fraction)") # Table 2 F1 = 1.19 (RSE 13%); control stream F1 = THETA(13) for TIME >= 7

    # Ritonavir effect on venetoclax clearance (Table 2; Results 'Ritonavir')
    imax <- 0.892; label("Maximum fractional inhibition of venetoclax CL by ritonavir (unitless)") # Table 2 Imax = 0.892 (RSE 2%); Results: 'estimates (Imax and IC50) for venetoclax were 0.892 and 0.0008'
    ic50 <- 0.0008; label("Ritonavir plasma concentration giving half of Imax on venetoclax CL, V_IC50 (mg/L)") # Table 2 V_IC50 = 0.0008 mg/L (RSE 36%)

    # Ritonavir (Table 2, 'Ritonavir pharmacokinetics')
    lcl_rtv <- log(1560); label("Ritonavir apparent clearance without auto-inhibition, CL/F (L/day)") # Table 2 ritonavir CL = 1560 L/day (RSE 12%)
    lvc_rtv <- log(30.7); label("Ritonavir apparent volume V2/F (L)") # Table 2 ritonavir V2 = 30.7 L (RSE 17%)
    lka_rtv <- log(1.17); label("Ritonavir absorption rate constant (1/day)") # Table 2 ritonavir Ka = 1.17 1/day (RSE 5%)
    ic50_rtv <- 0.056; label("Ritonavir plasma concentration giving half-maximal auto-inhibition of its own CL, R_IC50 (mg/L)") # Table 2 R_IC50 = 0.056 mg/L (RSE 16%)
    imax_rtv <- fixed(1); label("Maximum fractional auto-inhibition of ritonavir CL (unitless)") # Table 2 ritonavir Imax = 1 (fixed)

    # Between-subject variability, Table 2 %CV converted as omega^2 = log(1 + CV^2)
    etalcl ~ 0.10099 # Table 2 venetoclax CL BSV 32.6 %CV
    etalvc ~ 0.34330 # Table 2 venetoclax V2 BSV 64 %CV
    etalka_t50 ~ 0.065902 # Table 2 venetoclax T50 BSV 26.1 %CV (control stream ETA(3) on KA50)
    etalcl_rtv ~ 0.031538 # Table 2 ritonavir CL BSV 17.9 %CV
    etalvc_rtv ~ 0.26176 # Table 2 ritonavir V2 BSV 54.7 %CV

    # Residual error: proportional for both analytes (Results, Figure 1a); magnitudes not reported
    propSd <- fixed(0); label("Venetoclax proportional residual error; ZERO, magnitude not reported (fraction)") # Results: 'venetoclax proportional residual error model'; SIGMA estimate not reported in Table 2 or the supplement
    propSd_rtv <- fixed(0); label("Ritonavir proportional residual error; ZERO, magnitude not reported (fraction)") # Results: 'ritonavir proportional residual error model'; SIGMA estimate not reported
  })

  model({
    # Individual parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kamax <- exp(lkamax)
    ka_t50 <- exp(lka_t50 + etalka_t50)

    cl_rtv <- exp(lcl_rtv + etalcl_rtv)
    vc_rtv <- exp(lvc_rtv + etalvc_rtv)
    ka_rtv <- exp(lka_rtv)

    # Venetoclax absorption rate rises sigmoidally with time after the
    # venetoclax dose: ka(t) = Kamax * TAD^gamma / (T50^gamma + TAD^gamma)
    # (Figure 1a; control stream WB). tad(depot) is NA before the first
    # venetoclax dose, when the depot is empty.
    tad_ven <- tad(depot)
    ka <- 0
    if (tad_ven >= 0) {
      ka <- kamax * tad_ven^ka_time_hill / (ka_t50^ka_time_hill + tad_ven^ka_time_hill)
    }

    # Ritonavir plasma concentration drives both clearance interactions
    Cc_rtv <- central_rtv / vc_rtv
    cl_ven_i <- cl * (1 - imax * Cc_rtv / (ic50 + Cc_rtv))
    cl_rtv_i <- cl_rtv * (1 - imax_rtv * Cc_rtv / (ic50_rtv + Cc_rtv))

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl_ven_i / vc * central - q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(depot_rtv) <- -ka_rtv * depot_rtv
    d/dt(central_rtv) <- ka_rtv * depot_rtv - cl_rtv_i / vc_rtv * central_rtv

    f(depot) <- 1 + (e_rtv_f - 1) * CONMED_RTV

    Cc <- central / vc
    Cc ~ prop(propSd)
    Cc_rtv ~ prop(propSd_rtv)
  })
}
