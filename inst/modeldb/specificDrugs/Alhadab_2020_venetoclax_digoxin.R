Alhadab_2020_venetoclax_digoxin <- function() {
  description <- paste(
    "Semimechanistic drug-drug interaction model of oral venetoclax",
    "(intestinal P-gp inhibitor, perpetrator suffix _venetoclax) on oral",
    "digoxin (P-gp substrate, victim) in healthy female volunteers (Alhadab",
    "2020, VEN-DIG model). Digoxin: two-compartment with lagged first-order",
    "absorption and a cumulative urine compartment (fraction excreted",
    "unchanged 0.438). Venetoclax: two-compartment with lagged first-order",
    "absorption and absolute bioavailability fixed at 0.3363. The digoxin",
    "absorption rate constant is increased by the venetoclax gut-lumen",
    "concentration (venetoclax depot amount / 0.25 L) through a",
    "multiplicative Imax function, ka_eff = ka * (1 + Imax * Cgut / (IC50 +",
    "Cgut)) with Imax 2.96 and IC50 0.327 mg/L, for 13 h after each",
    "venetoclax dose (stomach plus small-intestine transit time); digoxin",
    "relative bioavailability is 1.08 when given with venetoclax."
  )
  reference <- paste(
    "Alhadab AA, Salem AH, Freise KJ. Semimechanistic Modeling to Guide",
    "Venetoclax Coadministration with Ritonavir and Digoxin.",
    "Clin Transl Sci. 2020;13(3):555-562. doi:10.1111/cts.12739."
  )
  vignette <- "Alhadab_2020_venetoclax_ddi"
  dosing <- c("depot", "depot_venetoclax")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CONMED_VENETOCLAX = list(
      description = "Digoxin dose given together with venetoclax (1) or alone (0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (digoxin alone)",
      notes = paste(
        "Selects the relative bioavailability of digoxin: 1 alone, 1.08",
        "(Table 3 digoxin 'F1') when given with venetoclax (control stream",
        "F4 = THETA(14) on the venetoclax occasion). The absorption-rate",
        "interaction is driven by the simulated venetoclax gut amount, not",
        "by this flag."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "digoxin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "digoxin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "digoxin", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "digoxin", units = "mg", specimen = "urine", verified = TRUE),
    depot_venetoclax = list(analyte = "venetoclax", units = "mg", specimen = "administration site", verified = TRUE),
    central_venetoclax = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_venetoclax = list(analyte = "venetoclax", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 562L,
    sex_female_pct = 100,
    disease_state = "Healthy female volunteers.",
    dose_range = paste(
      "Digoxin 0.5 mg single oral dose alone and with a single oral dose of",
      "venetoclax 100 mg, two-sequence crossover with a >= 14-day washout",
      "(n = 5 per sequence; Figure S1B)."
    ),
    regions = "Not reported in this paper (study described in its reference 20).",
    notes = paste(
      "341 digoxin plasma, 130 digoxin urine and 91 venetoclax plasma",
      "observations (Results). LLOQ 0.01 ng/mL digoxin plasma, 2.00 ng/mL",
      "digoxin urine, 2.11 ng/mL venetoclax. Age and weight are not",
      "reported in this paper. Fitted in NONMEM 7.3 (FOCE-I)."
    )
  )

  ini({
    # Digoxin (Table 3, 'Digoxin pharmacokinetics'; units L, h)
    lcl <- log(15.7); label("Digoxin apparent total clearance CL/F (L/h)") # Table 3 digoxin CL = 15.7 L/h (RSE 4%)
    lvc <- log(150); label("Digoxin apparent central volume V2/F (L)") # Table 3 digoxin V2 = 150 L (RSE 18%)
    lq <- log(87.8); label("Digoxin apparent intercompartmental clearance Q/F (L/h)") # Table 3 digoxin Q = 87.8 L/h (RSE 9%)
    lvp <- log(592); label("Digoxin apparent peripheral volume V3/F (L)") # Table 3 digoxin V3 = 592 L (RSE 5%)
    lka <- log(0.777); label("Digoxin absorption rate constant without venetoclax (1/h)") # Table 3 digoxin Ka = 0.777 1/h (RSE 19%)
    ltlag <- log(0.536); label("Digoxin absorption lag time (h)") # Table 3 D_ALAG = 0.536 h (RSE 19%)
    fe <- 0.438; label("Fraction of digoxin clearance excreted unchanged in urine (fraction)") # Table 3 Fe = 0.438 (RSE 2%); control stream DADT(6) = FE*CL2*CP2
    cov_venetoclax_f <- 1.08; label("Digoxin relative bioavailability when given with venetoclax, as a multiple of F alone (fraction)") # Table 3 digoxin F1 = 1.08 (RSE 2%)

    # Venetoclax (Table 3, 'Venetoclax pharmacokinetics')
    lcl_venetoclax <- log(4.47); label("Venetoclax clearance CL (L/h)") # Table 3 venetoclax CL = 4.47 L/h (RSE 8%)
    lvc_venetoclax <- log(19.1); label("Venetoclax central volume V2 (L)") # Table 3 venetoclax V2 = 19.1 L (RSE 30%)
    lq_venetoclax <- log(1.28); label("Venetoclax intercompartmental clearance Q (L/h)") # Table 3 venetoclax Q = 1.28 L/h (RSE 24%)
    lvp_venetoclax <- log(25.4); label("Venetoclax peripheral volume V3 (L)") # Table 3 venetoclax V3 = 25.4 L (RSE 16%)
    lka_venetoclax <- log(0.209); label("Venetoclax absorption rate constant (1/h)") # Table 3 venetoclax Ka = 0.209 1/h (RSE 21%)
    ltlag_venetoclax <- log(1.72); label("Venetoclax absorption lag time (h)") # Table 3 V_ALAG = 1.72 h (RSE 4%)
    lfdepot_venetoclax <- fixed(log(0.3363)); label("Venetoclax absolute oral bioavailability (fraction)") # Table 3 venetoclax F1 = 0.3363 held constant (footnote: monkey bioavailability and moderate-fat food effect); control stream F1 = 0.34

    # Venetoclax effect on digoxin absorption (Table 3; Figure 1b)
    imax <- 2.96; label("Maximum fractional increase in digoxin ka from intestinal P-gp inhibition by venetoclax (unitless)") # Table 3 Imax = 2.96 (RSE 51%); Results 'estimated venetoclax Imax ... 2.96'
    ic50 <- 0.327; label("Venetoclax gut-lumen concentration giving half of Imax (mg/L)") # Table 3 IC50 = 0.327 mg/L (RSE 44%); Results '0.327 ug/mL'

    # Between-subject variability, Table 3 %CV converted as omega^2 = log(1 + CV^2)
    etalcl ~ 0.015016 # Table 3 digoxin CL BSV 12.3 %CV
    etalvc ~ 0.080210 # Table 3 digoxin V2 BSV 28.9 %CV
    etalcl_venetoclax ~ 0.047265 # Table 3 venetoclax CL BSV 22 %CV

    # Residual error (Results, Figure 1b; control stream $ERROR)
    propSd <- fixed(0); label("Digoxin plasma proportional residual error; ZERO, magnitude not reported (fraction)") # Results: digoxin 'proportional residual error model'; SIGMA estimate not reported
    propSd_Aurine <- fixed(0); label("Digoxin cumulative urine amount proportional residual error; ZERO, magnitude not reported (fraction)") # control stream ERR(3) proportional on CMT 6; SIGMA estimate not reported
    propSd_venetoclax <- fixed(0); label("Venetoclax plasma proportional residual error; ZERO, magnitude not reported (fraction)") # Results: venetoclax 'combined residual error model'; proportional SIGMA estimate not reported
    addSd_venetoclax <- fixed(0.0031623); label("Venetoclax plasma additive residual error (mg/L)") # control stream $SIGMA 0.00001 FIX (ERR(4)); SD = sqrt(1e-5)
  })

  model({
    # Individual parameters: digoxin
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    tlag <- exp(ltlag)

    # Individual parameters: venetoclax
    cl_venetoclax <- exp(lcl_venetoclax + etalcl_venetoclax)
    vc_venetoclax <- exp(lvc_venetoclax)
    q_venetoclax <- exp(lq_venetoclax)
    vp_venetoclax <- exp(lvp_venetoclax)
    ka_venetoclax <- exp(lka_venetoclax)
    tlag_venetoclax <- exp(ltlag_venetoclax)

    # Venetoclax gut-lumen concentration: depot amount (after bioavailability)
    # over a 250 mL gastrointestinal volume (control stream CG = A(1)/0.25).
    cgut_venetoclax <- depot_venetoclax / 0.25

    # Intestinal P-gp inhibition lasts 13 h after each venetoclax dose, the
    # stomach plus small-intestine transit time (Methods). tad() of a lagged
    # depot counts from the end of the lag, so the lag is added back to give
    # time since the dose was taken; it is NA before the first dose.
    pgp_on <- 0
    if (tad(depot_venetoclax) >= 0) {
      if (tad(depot_venetoclax) + tlag_venetoclax <= 13) pgp_on <- 1
    }
    ka_eff <- ka * (1 + pgp_on * imax * cgut_venetoclax / (ic50 + cgut_venetoclax))

    d/dt(depot) <- -ka_eff * depot
    d/dt(central) <- ka_eff * depot - cl / vc * central - q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(urine) <- fe * cl / vc * central

    d/dt(depot_venetoclax) <- -ka_venetoclax * depot_venetoclax
    d/dt(central_venetoclax) <- ka_venetoclax * depot_venetoclax -
      cl_venetoclax / vc_venetoclax * central_venetoclax -
      q_venetoclax / vc_venetoclax * central_venetoclax +
      q_venetoclax / vp_venetoclax * peripheral1_venetoclax
    d/dt(peripheral1_venetoclax) <- q_venetoclax / vc_venetoclax * central_venetoclax -
      q_venetoclax / vp_venetoclax * peripheral1_venetoclax

    alag(depot) <- tlag
    f(depot) <- 1 + (cov_venetoclax_f - 1) * CONMED_VENETOCLAX
    alag(depot_venetoclax) <- tlag_venetoclax
    f(depot_venetoclax) <- exp(lfdepot_venetoclax)

    Cc <- central / vc
    Aurine <- urine
    Cc_venetoclax <- central_venetoclax / vc_venetoclax

    Cc ~ prop(propSd)
    Aurine ~ prop(propSd_Aurine)
    Cc_venetoclax ~ add(addSd_venetoclax) + prop(propSd_venetoclax)
  })
}
