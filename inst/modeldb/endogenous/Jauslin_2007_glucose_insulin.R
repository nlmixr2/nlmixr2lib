Jauslin_2007_glucose_insulin <- function() {
  description <- "Integrated glucose-insulin (IGI) model describing BOTH the intravenous glucose tolerance test (IVGTT) and the oral glucose tolerance test (OGTT) in type 2 diabetic patients (Jauslin 2007), the oral-absorption extension of the Silber 2007 intravenous IGI framework. A single model switches between the two provocations by the per-record route indicator ROUTE_ORAL. Two-compartment total-glucose disposition with insulin-independent (CLG) and effect-delayed insulin-dependent (CLGI) clearance, a parallel two-compartment labelled ('hot') tracer-glucose submodel with identical disposition but no production (IVGTT only), endogenous glucose production held constant at the fasting steady state, one-compartment insulin with effect-delayed glucose power control (IPRG) of secretion, and an incretin effect active only in the OGTT - an Emax effect of the oral glucose absorption rate (a Savic transit chain, mean transit time MTT, transit number n, bioavailability BIOG) on insulin secretion. ROUTE_ORAL selects the IVGTT (CLGI-IV, residual RESG-IV) or the OGTT (CLGI-PO, residual RESG-PO) clearance and residual, and the <2 min early-sample residual multiplier RESE and hot-glucose residual RESH apply to the IVGTT only. GSS and ISS are the per-subject fasting baselines scaled by GScale / IScale. Type 2 diabetics only: the first-phase insulin secretion and the glucose-on-production feedback of the healthy-volunteer Silber model are removed."
  reference <- paste(
    "Jauslin PM, Silber HE, Frey N, Gieschke R, Simonsson USH, Jorga K,",
    "Karlsson MO. An integrated glucose-insulin model to describe oral",
    "glucose tolerance test data in type 2 diabetics. J Clin Pharmacol.",
    "2007;47(10):1244-1255. doi:10.1177/0091270007302168.",
    "The structural equations delegated to the intravenous predecessor",
    "(labelled/hot glucose disposition, the GCM glucose-power control of",
    "insulin secretion, the GScale / IScale baseline scaling, and the",
    "early-sample residual factor RESE) are from Silber HE, Jauslin PM,",
    "Frey N, Gieschke R, Simonsson USH, Karlsson MO. An integrated model for",
    "glucose and insulin regulation in healthy volunteers and type 2",
    "diabetic patients following intravenous glucose provocations.",
    "J Clin Pharmacol. 2007;47(9):1159-1171. doi:10.1177/0091270007304457.",
    sep = " "
  )
  vignette <- "Jauslin_2007_glucose_insulin"
  dosing <- c("glucose_depot", "glucose", "glucose_hot", "insulin")

  # Glucose amounts are carried in (mg/dL) x L units (= 10 mg of glucose), the
  # native unit of the Silber / Jauslin clearance-volume parameterisation. The
  # oral dose and the IV glucose bolus are supplied in mg, so they are divided
  # by 10 on entry (the OGTT absorption rate ABSG, in mg/min, is divided by 10;
  # an IV bolus is given with f = 1/10). ABSG50 is then the literal Table I
  # value 14.8 in (mg/dL) x L/min (= 148 mg/min); see the vignette Errata for
  # the 10x Table I unit-label discrepancy, resolved against Figures 2-6.
  units <- list(
    time = "min",
    dosing = "mg glucose (glucose_depot, glucose, glucose_hot); mU insulin (insulin)",
    concentration = "glucose Gc / hot glucose Hc in mg/dL; insulin Ic in mU/L (glucose amounts in (mg/dL)*L = 10 mg; insulin amounts in mU)"
  )

  paper_specific_compartments <- c(
    "glucose_depot",
    "glucose_peripheral",
    "glucose_hot",
    "glucose_hot_peripheral",
    "glucose_effect",
    "insulin_effect"
  )
  paper_specific_parameters <- c(
    "labsg50",
    "lgscale",
    "lpow_glucose_insulin_secretion",
    "liscale",
    "sf_ruv_early_ivgtt"
  )

  compartmentData <- list(
    glucose_depot = list(
      analyte = "glucose",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    glucose = list(
      analyte = "glucose (total)",
      units = "(mg/dL) x L (= 10 mg)",
      specimen = "plasma",
      verified = TRUE
    ),
    glucose_peripheral = list(
      analyte = "glucose (total)",
      units = "(mg/dL) x L (= 10 mg)",
      specimen = "tissue",
      verified = TRUE
    ),
    glucose_hot = list(
      analyte = "labelled (stable-isotope) glucose tracer",
      units = "(mg/dL) x L (= 10 mg)",
      specimen = "plasma",
      verified = TRUE
    ),
    glucose_hot_peripheral = list(
      analyte = "labelled (stable-isotope) glucose tracer",
      units = "(mg/dL) x L (= 10 mg)",
      specimen = "tissue",
      verified = TRUE
    ),
    glucose_effect = list(
      analyte = "glucose effect on insulin secretion",
      units = "mg/dL",
      specimen = "not applicable",
      verified = TRUE
    ),
    insulin = list(
      analyte = "insulin",
      units = "mU",
      specimen = "plasma",
      verified = TRUE
    ),
    insulin_effect = list(
      analyte = "insulin effect on glucose elimination",
      units = "mU/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ROUTE_ORAL = list(
      description = "Per-record provocation indicator: 1 = oral glucose tolerance test (OGTT) record, 0 = intravenous glucose tolerance test (IVGTT) record. Selects the OGTT insulin-dependent clearance CLGI-PO and residual RESG-PO (1) versus the IVGTT CLGI-IV and RESG-IV (0), gates the incretin effect on insulin secretion (OGTT only), and gates the hot-glucose and early-sample (RESE) residual layers (IVGTT only).",
      units = "(binary)",
      type = "binary",
      source_name = "ROUTE_ORAL",
      notes = "Reference category 0 is the IVGTT (non-oral). The same 42 patients underwent an IVGTT and an OGTT on consecutive days; a joint model fits both. Carry ROUTE_ORAL = 1 on every OGTT record and 0 on every IVGTT record."
    ),
    FPG = list(
      description = "Per-subject fasting (baseline) plasma glucose, the first observed glucose sample GSS. Default the diabetic cohort mean (184.7 mg/dL, Jauslin 2007 Subjects).",
      units = "mg/dL",
      type = "continuous",
      source_name = "GSS",
      notes = "The model baseline is GScale * FPG (Silber 2007 baseline-scaling convention); it sets the total-glucose initial condition, the peripheral and effect-compartment baselines, and the constant endogenous glucose production. Supplied in mg/dL; the register default unit for FPG is mmol/L, overridden here."
    ),
    INS_BL = list(
      description = "Per-subject fasting (baseline) plasma insulin, the first observed insulin sample ISS. Default the OGTT cohort mean (8.75 mU/L, Jauslin 2007 Figure 4 caption).",
      units = "mU/L",
      type = "continuous",
      source_name = "ISS",
      notes = "The model baseline is IScale * INS_BL (Silber 2007 baseline-scaling convention); it sets the insulin initial condition, the insulin effect-compartment baseline, and the baseline insulin secretion rate ISEC0 = IScale * INS_BL * CLI."
    ),
    OCC = list(
      description = "Integer occasion index for the inter-occasion variability on the peripheral glucose volume VP. The IVGTT and the OGTT are two occasions within a subject.",
      units = "(count)",
      type = "categorical",
      source_name = "OCC",
      notes = "Jauslin 2007 fit VP IOV (15%) across the IVGTT and OGTT occasions of each subject. rxode2 expands the | OCC eta only when some subject carries >= 2 OCC levels; give the IVGTT records OCC = 1 and the OGTT records OCC = 2 (or add a trailing OCC = 2 record for a single-occasion simulation)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "60 +/- 7 years (mean +/- SD)",
    weight_range = "91 +/- 12 kg (mean +/- SD); BMI 29.6 +/- 2.9 kg/m^2",
    sex_female_pct = 19,
    race_ethnicity = "all Caucasian",
    disease_state = "Type 2 diabetes mellitus (WHO definition >= 3 months before study; mean disease duration 8 +/- 6 years; baseline glucose 184.7 +/- 40.8 mg/dL, HbA1c 7.5 +/- 1.1%).",
    dose_range = "IVGTT: IV glucose bolus 300 mg/kg enriched with 13% stable-labelled [6,6-2H2]glucose at t=0, plus an insulin infusion 0.05 U/kg over 5 min starting at 20 min. OGTT: single 75 g oral glucose load within 5 min after an overnight fast. Both performed on consecutive days; glucose and insulin sampled to 240 min.",
    regions = "single centre, Neuss, Germany",
    notes = "42 type 2 diabetic patients (8 female, 36 male); treatment-naive or after a 3-week washout of prior oral hypoglycaemics. The IVGTT data were used to fit the Silber 2007 intravenous model that this joint model extends; the OGTT-specific parameters (CLGI-PO, BIOG, MTT, n, Emax, ABSG50, RESG-PO) were estimated here, all other parameters fixed to the Silber 2007 IV-provocation values."
  )

  ini({
    # =====================================================================
    # Structural parameters (Table I). Table I footnote: estimated
    # parameters (CLGI-PO, BIOG, MTT, n, Emax, ABSG50, RESG-PO) are in bold;
    # all other typical values are fixed to the Silber 2007 IV-provocation
    # values. CLGI-IV typical value is fixed from Silber, but its IIV and the
    # CLGI-IV / CLGI-PO correlation are estimated (sidecar q3).
    # =====================================================================
    lvc_glucose <- fixed(log(9.33)); label("Central glucose volume of distribution VG (L)") # Table I 'VG, L' 9.33 (fixed, Silber)
    lvp_glucose <- fixed(log(8.56)); label("Peripheral glucose volume of distribution VP (L)") # Table I 'VP, L' 8.56 (fixed, Silber)
    lcl_glucose_insulin_independent <- fixed(log(0.0287)); label("Insulin-independent glucose clearance CLG (L/min)") # Table I 'CLG, L/min' 0.0287 (fixed, Silber patient value)
    lcl_glucose_insulin_dependent_iv <- fixed(log(0.00297)); label("Insulin-dependent glucose clearance, IVGTT CLGI-IV (L/min/(mU/L))") # Table I 'CLGI-IV' 0.00297 (typical fixed, Silber; IIV estimated)
    lcl_glucose_insulin_dependent_po <- log(0.0059); label("Insulin-dependent glucose clearance, OGTT CLGI-PO (L/min/(mU/L))") # Table I 'CLGI-PO' 0.0059 (estimated)
    lq_glucose <- fixed(log(0.442)); label("Glucose intercompartmental clearance Q (L/min)") # Table I 'Q, L/min' 0.442 (fixed, Silber)
    lke0_glucose <- fixed(log(0.0289)); label("Effect-delay rate constant, glucose on insulin secretion kGE (1/min)") # Table I 'kGE, /min' 0.0289 (= Silber kGE2, fixed)
    lgscale <- fixed(log(0.891)); label("Scaling factor for the patient baseline glucose GScale (unitless)") # Table I 'GScale' 0.891 (fixed, Silber)
    lfdepot_glucose <- log(0.811); label("Oral glucose bioavailability BIOG (fraction)") # Table I 'BIOG' 0.811 (estimated)
    lmtt <- log(34.9); label("Mean transit time of glucose absorption MTT (min)") # Table I 'MTT, min' 34.9 (estimated)
    lntr <- log(1.27); label("Number of glucose transit compartments n (unitless)") # Table I 'n' 1.27 (estimated)
    lemax <- log(1.47); label("Maximal incretin effect of the glucose absorption rate on insulin secretion Emax (unitless)") # Table I 'Emax' 1.47 (estimated)
    labsg50 <- log(14.8); label("Glucose absorption rate producing 50 percent of Emax, ABSG50 ((mg/dL)*L/min)") # Table I 'ABSG50' 14.8 in (mg/dL)*L/min (= 148 mg/min); sidecar q2

    lvc_insulin <- fixed(log(6.09)); label("Insulin volume of distribution VI (L)") # Table I 'VI, L' 6.09 (fixed, Silber)
    lcl_insulin <- fixed(log(1.22)); label("Insulin clearance CLI (L/min)") # Table I 'CLI, L/min' 1.22 (fixed, Silber)
    lke0_insulin <- fixed(log(0.0213)); label("Effect-delay rate constant, insulin on glucose elimination kIE (1/min)") # Table I 'kIE, /min' 0.0213 (fixed, Silber)
    lpow_glucose_insulin_secretion <- fixed(log(1.42)); label("Power of the glucose effect on insulin secretion IPRG (unitless)") # Table I 'IPRG' 1.42 (fixed, Silber)
    liscale <- fixed(log(0.93)); label("Scaling factor for the patient baseline insulin IScale (unitless)") # Table I 'IScale' 0.93 (fixed, Silber)

    # =====================================================================
    # Between-subject variability (Table I 'IIV (%)'; variance = (CV/100)^2,
    # sidecar q4). Fixed-from-Silber parameters carry fixed() IIV; the
    # estimated OGTT parameters carry estimated IIV. VG / Q / VI are a fixed
    # 3x3 correlation block (CorrVG-Q = -0.75, CorrVG-VI = 0.71,
    # CorrQ-VI = -0.35); CLGI-IV / CLGI-PO are an estimated 2x2 block
    # (CorrCLGI-IV-CLGI-PO = 0.77, sidecar q3). covariance = r * SD1 * SD2.
    # =====================================================================
    etalvc_glucose + etalq_glucose + etalvc_insulin ~ fixed(c(
      0.09,
      -0.19125, 0.7225,
      0.08733, -0.121975, 0.1681
    )) # Table I VG (30%), Q (85%), VI (41%) IIV with the VG/Q/VI correlations (Silber value)
    etalcl_glucose_insulin_dependent_iv + etalcl_glucose_insulin_dependent_po ~ c(
      0.2304,
      0.170016, 0.2116
    ) # Table I CLGI-IV (48%), CLGI-PO (46%) IIV with CorrCLGI-IV-CLGI-PO = 0.77 (estimated)
    etalvp_glucose ~ fixed(0.09) # Table I VP IIV 30% -> 0.30^2 (Silber value)
    etalcl_glucose_insulin_independent ~ fixed(0.3481) # Table I CLG IIV 59% -> 0.59^2 (Silber value)
    etalke0_glucose ~ fixed(0.7225) # Table I kGE IIV 85% -> 0.85^2 (Silber value)
    etalcl_insulin ~ fixed(0.0841) # Table I CLI IIV 29% -> 0.29^2 (Silber value)
    etalke0_insulin ~ fixed(0.3364) # Table I kIE IIV 58% -> 0.58^2 (Silber value)
    etalpow_glucose_insulin_secretion ~ fixed(0.1225) # Table I IPRG IIV 35% -> 0.35^2 (Silber value)
    etalmtt ~ 0.0121 # Table I MTT IIV 11% -> 0.11^2 (estimated)
    etalemax ~ 0.3025 # Table I Emax IIV 55% -> 0.55^2 (estimated)
    etalabsg50 ~ 1.2996 # Table I ABSG50 IIV 114% -> 1.14^2 (estimated)

    # Inter-occasion variability on VP across the IVGTT / OGTT occasions.
    etaiov_vpg ~ 0.0225 | OCC # Jauslin 2007 Results: IOV on VP 15% -> 0.15^2

    # =====================================================================
    # Residual error (Table I). Additive on log-transformed observations,
    # i.e. log-normal with SD = RES; the paper notes this approximately
    # corresponds to a proportional (CV) error in linear space. RESG is
    # route-switched (RESG-IV for the IVGTT, RESG-PO for the OGTT); RESH is
    # the hot-glucose residual (IVGTT only); RESE multiplies the residual of
    # the <2 min early IVGTT samples; RESI is the insulin residual.
    # =====================================================================
    expSd_Gc_iv <- 0.0436; label("Log-scale residual SD on total glucose, IVGTT (unitless)") # Table I 'RESG-IV, %' 4.36
    expSd_Gc_oral <- 0.0732; label("Log-scale residual SD on total glucose, OGTT (unitless)") # Table I 'RESG-PO, %' 7.32
    expSd_Hc <- 0.0512; label("Log-scale residual SD on labelled (hot) glucose, IVGTT (unitless)") # Table I 'RESH, %' 5.12
    expSd_Ic <- 0.252; label("Log-scale residual SD on insulin (unitless)") # Table I 'RESI, %' 25.2
    sf_ruv_early_ivgtt <- 3.31; label("Residual multiplier for <2 min early IVGTT samples RESE (unitless)") # Table I 'RESE' 3.31
  })

  model({
    # Occasion indicator for the VP inter-occasion variability.
    oc1 <- (OCC == 1)
    iov_vpg <- oc1 * etaiov_vpg

    # Individual parameters (log-normal; mu-reference form).
    vc_glucose <- exp(lvc_glucose + etalvc_glucose)
    vp_glucose <- exp(lvp_glucose + etalvp_glucose + iov_vpg)
    cl_glucose_insulin_independent <- exp(lcl_glucose_insulin_independent + etalcl_glucose_insulin_independent)
    cl_glucose_insulin_dependent_iv <- exp(lcl_glucose_insulin_dependent_iv + etalcl_glucose_insulin_dependent_iv)
    cl_glucose_insulin_dependent_po <- exp(lcl_glucose_insulin_dependent_po + etalcl_glucose_insulin_dependent_po)
    q_glucose <- exp(lq_glucose + etalq_glucose)
    ke0_glucose <- exp(lke0_glucose + etalke0_glucose)
    gscale <- exp(lgscale)
    fdepot_glucose <- exp(lfdepot_glucose)
    mtt <- exp(lmtt + etalmtt)
    ntr <- exp(lntr)
    emax <- exp(lemax + etalemax)
    absg50 <- exp(labsg50 + etalabsg50)
    vc_insulin <- exp(lvc_insulin + etalvc_insulin)
    cl_insulin <- exp(lcl_insulin + etalcl_insulin)
    ke0_insulin <- exp(lke0_insulin + etalke0_insulin)
    pow_glucose_insulin_secretion <- exp(lpow_glucose_insulin_secretion + etalpow_glucose_insulin_secretion)
    iscale <- exp(liscale)

    # Route-dependent insulin-dependent glucose clearance (ROUTE_ORAL = 1
    # selects CLGI-PO, 0 selects CLGI-IV).
    clgi <- cl_glucose_insulin_dependent_po * ROUTE_ORAL + cl_glucose_insulin_dependent_iv * (1 - ROUTE_ORAL)

    # Per-subject fasting baselines. The Silber 2007 GScale / IScale correct
    # the patient IVGTT concentrations, which fall below the first-sample
    # baseline late in the experiment; the OGTT shows no such drop (the
    # paper's own simulated Figure 6 sits at the observed fasting value), so
    # the factors are applied to the IVGTT baseline (ROUTE_ORAL = 0) only and
    # the OGTT baseline is the observed FPG / INS_BL (sidecar q1, resolved
    # against Figure 6 since neither paper prints the GScale / IScale
    # equation).
    gss <- FPG * (ROUTE_ORAL + (1 - ROUTE_ORAL) * gscale)
    iss <- INS_BL * (ROUTE_ORAL + (1 - ROUTE_ORAL) * iscale)

    # OGTT glucose absorption: closed-form Savic transit chain (Jauslin 2007
    # Eqs 1-2). glucose_depot is dosed with the oral load (and with 0 on
    # IVGTT records so podo()/tad() are defined). ABSG is the mass-absorption
    # rate in mg/min; it enters the central glucose state as ABSG/10 (the
    # (mg/dL)*L unit) and the incretin effect in the same (mg/dL)*L/min units
    # as ABSG50. ROUTE_ORAL gates it to the OGTT.
    kca <- ntr / mtt
    tad_g <- tad(glucose_depot)
    dose_g <- podo(glucose_depot)
    absg <- kca * exp(log(dose_g * fdepot_glucose + 1e-30) + ntr * log(kca * tad_g + 1e-10) - kca * tad_g - lgamma(ntr + 1))
    absg_c <- ROUTE_ORAL * absg / 10

    # Constant endogenous glucose production at the fasting steady state
    # (Jauslin 2007 Eq 5), route-matched so each provocation starts at
    # steady state; and baseline insulin secretion (Silber 2007 Eq 14).
    gprod0 <- gss * (cl_glucose_insulin_independent + clgi * iss)
    isec0 <- iss * cl_insulin

    # Insulin secretion (Jauslin 2007 Eqs 6-7): baseline rate x the
    # effect-delayed glucose power control GCM = (GE/GSS)^IPRG (Silber 2007
    # Eq 15) x the Emax incretin effect of the glucose absorption rate.
    gcm <- (glucose_effect / gss)^pow_glucose_insulin_secretion
    iabsg <- 1 + emax * absg_c / (absg_c + absg50)
    isec <- isec0 * gcm * iabsg

    # ODE system. Total glucose (Jauslin 2007 Eq 4): oral absorption, constant
    # production, peripheral return, and insulin-independent / effect-delayed
    # insulin-dependent / intercompartmental elimination.
    d/dt(glucose_depot) <- 0
    d/dt(glucose) <- absg_c + gprod0 + (q_glucose / vp_glucose) * glucose_peripheral -
      (cl_glucose_insulin_independent / vc_glucose + clgi / vc_glucose * insulin_effect + q_glucose / vc_glucose) * glucose
    d/dt(glucose_peripheral) <- (q_glucose / vc_glucose) * glucose - (q_glucose / vp_glucose) * glucose_peripheral

    # Labelled (hot) tracer glucose (Silber 2007 Eqs 9-10): identical
    # disposition to total glucose but no endogenous production; dosed only
    # in the IVGTT.
    d/dt(glucose_hot) <- (q_glucose / vp_glucose) * glucose_hot_peripheral -
      (cl_glucose_insulin_independent / vc_glucose + clgi / vc_glucose * insulin_effect + q_glucose / vc_glucose) * glucose_hot
    d/dt(glucose_hot_peripheral) <- (q_glucose / vc_glucose) * glucose_hot - (q_glucose / vp_glucose) * glucose_hot_peripheral

    # Effect compartments and insulin.
    d/dt(glucose_effect) <- ke0_glucose * (glucose / vc_glucose - glucose_effect)
    d/dt(insulin) <- isec - (cl_insulin / vc_insulin) * insulin
    d/dt(insulin_effect) <- ke0_insulin * (insulin / vc_insulin - insulin_effect)

    # Fasting steady-state initial conditions (scaled baseline).
    glucose(0) <- gss * vc_glucose
    glucose_peripheral(0) <- gss * vp_glucose
    glucose_hot(0) <- 0
    glucose_hot_peripheral(0) <- 0
    glucose_effect(0) <- gss
    insulin(0) <- iss * vc_insulin
    insulin_effect(0) <- iss

    # IVGTT glucose boluses are supplied in mg; the central glucose amount is
    # in (mg/dL)*L units (= 10 mg), so a direct glucose / hot-glucose bolus
    # enters with the 1/10 conversion (the OGTT routes its dose through
    # glucose_depot and converts the absorption rate instead).
    f(glucose) <- 0.1
    f(glucose_hot) <- 0.1

    # Observations.
    Gc <- glucose / vc_glucose
    Hc <- glucose_hot / vc_glucose + 1e-6
    Ic <- insulin / vc_insulin

    # Residuals: route-switched RESG with the <2 min early-IVGTT RESE
    # multiplier; RESH (hot, with the same early multiplier); RESI.
    rese_mult <- 1 + (sf_ruv_early_ivgtt - 1) * (t < 2) * (1 - ROUTE_ORAL)
    resg <- (expSd_Gc_oral * ROUTE_ORAL + expSd_Gc_iv * (1 - ROUTE_ORAL)) * rese_mult
    resh <- expSd_Hc * rese_mult
    Gc ~ lnorm(resg)
    Hc ~ lnorm(resh)
    Ic ~ lnorm(expSd_Ic)
  })
}
