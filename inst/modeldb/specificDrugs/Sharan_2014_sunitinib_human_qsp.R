Sharan_2014_sunitinib_human_qsp <- function() {
  description <- "QSP (human; deterministic typical-value model). Clinical translation of the Sharan 2014 systems-pharmacology model of circulating VEGF after sunitinib. Covariate two-compartment oral PK of sunitinib and of its active metabolite SU12662 (both fixed from the Houk 2009 population PK model) produce an unbound active concentration that drives a competitive-binding / Hill inhibition of VEGF-induced VEGFR2 activation; a five-step Ras-Raf-MEK-ERK-nucleus cascade with two fixed delays feeds a transcriptional angiogenic signal whose relative drop (feedback) stimulates host and tumour VEGF production through indirect-response turnover. Tumour-derived VEGF scales with a simple first-order tumour-growth state. Only VEGF is modelled clinically (PlGF and sVEGFR2 were preclinical-only). Baseline total VEGF (vegfTotalBl) and the tumour growth rate (kg) are scenario inputs: stable disease (kg = 0), partial response (kg = -0.012 /day) and progressive disease (kg = 0.006 /day), with low (88 pg/mL) or high (320 pg/mL) tumour VEGF. Equations and parameters follow the authors' published Berkeley Madonna clinical code (Supplementary Information II)."
  reference <- "Sharan S, Woo S. Quantitative insight in utilizing circulating angiogenic factors as biomarkers for antiangiogenic therapy: systems pharmacology approach. CPT Pharmacometrics Syst Pharmacol. 2014;3(11):e139. doi:10.1038/psp.2014.36. PMCID PMC4474166. Biomarker PD parameters: Table 1 and Methods (clinical scaling). Human sunitinib + SU12662 covariate PK fixed from Houk EJ et al., Cancer Chemother Pharmacol 2009 (ref 46), reproduced inline from the authors' Berkeley Madonna clinical code (Supplementary Information II)."
  vignette <- "Sharan_2014_sunitinib_angiogenic_factors"

  # Paper-mechanistic states that are not canonical compartments: the
  # normalized Ras/Raf-1/MEK/ERK/nucleus signal-transduction cascade, the
  # transcriptional angiogenic signal, and the host-only split of VEGF (the
  # tumour contribution is derived as total - host). vegf, tumor, and the
  # _su12662-suffixed PK states are canonical.
  paper_specific_compartments <- c(
    "ras",
    "raf1",
    "mek",
    "erk",
    "nuc",
    "ang",
    "vegf_host"
  )

  paper_specific_parameters <- c(
    "lclSun",
    "lemaxVegf",
    "lkaMet",
    "lkaSun",
    "lkdVegf",
    "lkoutVegf",
    "lvcMet",
    "lvcSun",
    "lvegfHostBl",
    "lvegfBl_total",
    "lvpMet",
    "lvpSun"
  )
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # Sunitinib oral dose enters depot; the SU12662 metabolite is modelled with
  # its own first-order absorption of the same dose (Houk combined-exposure
  # construction), so each dosing record is applied to both depots.
  dosing <- c("depot", "depot_su12662")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Allometric on apparent volumes of both analytes, centred at 77.2 kg (Houk 2009).",
      source_name = "weight"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Reduces sunitinib CL/F, SU12662 CL/F and SU12662 Vc/F (Houk 2009).",
      source_name = "sex"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = Asian, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "other race",
      notes = "Reduces sunitinib CL/F and SU12662 CL/F (Houk 2009).",
      source_name = "race"
    ),
    ECOG_GE1 = list(
      description = "ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "ECOG performance status 0",
      notes = "Reduces SU12662 CL/F only (Houk 2009).",
      source_name = "ECOG"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumour indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "no tumour-type indicator set (healthy volunteers)",
      notes = "One of three mutually exclusive tumour-type indicators (GIST, other solid tumour, mRCC) on sunitinib and SU12662 CL/F; the reference is the no-indicator group (Houk 2009).",
      source_name = "typeGIST"
    ),
    TUMTP_OTHER = list(
      description = "Other (non-GIST, non-mRCC) solid-tumour indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "no tumour-type indicator set (healthy volunteers)",
      notes = "Houk 2009 advanced-solid-tumour cohort other than GIST and mRCC; reduces sunitinib and SU12662 CL/F.",
      source_name = "typeST"
    ),
    TUMTP_RCC = list(
      description = "Metastatic renal cell carcinoma indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "no tumour-type indicator set (healthy volunteers)",
      notes = "Reduces sunitinib and SU12662 CL/F; the figure simulations are for mRCC patients (TUMTP_RCC = 1).",
      source_name = "typeMRCC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sunitinib", units = "mg", specimen = "tissue", verified = TRUE),
    depot_su12662 = list(analyte = "SU12662", units = "mg", specimen = "administration site", verified = TRUE),
    central_su12662 = list(analyte = "SU12662", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_su12662 = list(analyte = "SU12662", units = "mg", specimen = "tissue", verified = TRUE),
    ras = list(
      analyte = "normalized active Ras signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    raf1 = list(
      analyte = "normalized active Raf-1 signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    mek = list(
      analyte = "normalized active MEK signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    erk = list(
      analyte = "normalized active ERK signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc = list(
      analyte = "normalized nuclear signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    ang = list(
      analyte = "transcriptional angiogenic signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    tumor = list(analyte = "tumour volume (normalized)", units = "unitless", specimen = "tumor", verified = TRUE),
    vegf = list(analyte = "total plasma VEGF", units = "pg/mL", specimen = "plasma", verified = TRUE),
    vegf_host = list(analyte = "host-derived plasma VEGF", units = "pg/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "Healthy volunteers and metastatic renal cell carcinoma (mRCC) patients; literature VEGF data (Deprimo 2007; Ebos 2007)",
    dose_range = "Sunitinib 50 mg PO daily, 4 weeks on / 2 weeks off",
    notes = "Deterministic typical-value systems model; no between-subject variability was estimated. Human sunitinib + SU12662 covariate PK fixed from Houk 2009. The interspecies scaling changed the VEGF feedback-stimulation constant alpha50 from the preclinical 0.53 to 1.46 (allowing a twofold VEGF increase in healthy subjects). Baseline VEGF and tumour growth rate are scenario inputs (see description)."
  )

  ini({
    # ---- Sunitinib PK (Houk 2009, fixed; reproduced from the clinical code) -
    lclSun <- fixed(log(51.8)); label("Sunitinib apparent clearance CL/F at reference covariates (L/h)") # Clinical code: CL = 51.8 L/h (x24 to L/day)
    lvcSun <- fixed(log(2030)); label("Sunitinib apparent central volume Vc/F at WT 77.2 kg (L)") # Clinical code: Vd = 2030 L (2030*1000 mL)
    lq_sunitinib <- fixed(log(7.22)); label("Sunitinib apparent intercompartmental clearance Q/F (L/h)") # Clinical code: CLd = 7.22 L/h
    lvpSun <- fixed(log(583)); label("Sunitinib apparent peripheral volume Vp/F (L)") # Clinical code: Vp = 583 L
    lkaSun <- fixed(log(0.195)); label("Sunitinib absorption rate constant ka (1/h)") # Clinical code: Ka = 0.195 1/h
    cov_wt_vcSun <- fixed(0.459); label("Power exponent of WT/77.2 on sunitinib Vc/F (unitless)") # Clinical code: Vd ~ (weight/77.2)^0.459

    # ---- SU12662 metabolite PK (Houk 2009, fixed) --------------------------
    lcl_su12662 <- fixed(log(29.6)); label("SU12662 apparent clearance CLm/F at reference covariates (L/h)") # Clinical code: CLm = 29.6 L/h
    lvcMet <- fixed(log(3080)); label("SU12662 apparent central volume Vcm/F at WT 77.2 kg (L)") # Clinical code: Vdm = 3080 L
    lq_su12662 <- fixed(log(23.3)); label("SU12662 apparent intercompartmental clearance Qm/F (L/h)") # Clinical code: CLdm = 23.3 L/h
    lvpMet <- fixed(log(289)); label("SU12662 apparent peripheral volume Vpm/F (L)") # Clinical code: Vpm = 289 L
    lkaMet <- fixed(log(0.290)); label("SU12662 absorption rate constant kam (1/h)") # Clinical code: Kam = 0.290 1/h
    cov_wt_cl_su12662 <- fixed(0.296); label("Power exponent of WT/77.2 on SU12662 CLm/F (unitless)") # Clinical code: CLm ~ (weight/77.2)^0.296
    cov_wt_vcMet <- fixed(0.510); label("Power exponent of WT/77.2 on SU12662 Vcm/F (unitless)") # Clinical code: Vdm ~ (weight/77.2)^0.510

    # ---- Unbound active fractions (Methods) --------------------------------
    fu_sunitinib <- fixed(0.05); label("Unbound fraction of sunitinib (fraction)") # Methods: plasma protein binding of sunitinib assumed 95% -> fu 0.05
    fu_su12662 <- fixed(0.10); label("Unbound fraction of SU12662 (fraction)") # Methods: plasma protein binding of metabolite assumed 90% -> fu 0.10

    # ---- Ligand-receptor interaction and anti-VEGF signal (Table 1) --------
    lemaxVegf <- fixed(log(445.6)); label("Maximum VEGFR activation capacity Emax_VEGF (unitless)") # Table 1: Emax_VEGF = 445.6
    lkdVegf <- fixed(log(131)); label("VEGF-VEGFR affinity constant Kd_VEGF (pg/mL)") # Table 1: Kd_VEGF = 131 pg/mL
    lic50 <- fixed(log(2.065)); label("Unbound sunitinib concentration for 50% VEGFR-signal inhibition IC50 (ng/mL)") # Table 1: IC50 = 2.065; clinical code applies it on the unbound active ng/mL scale
    lhill_inhibition <- fixed(log(3.143)); label("Hill coefficient for signal inhibition by sunitinib n1 (unitless)") # Table 1: n1 = 3.143

    # ---- Signal-transduction time delays (Table 1) -------------------------
    lmtt_signal <- fixed(log(0.001)); label("Signal-transduction time delay tau1 (day)") # Table 1: tau1 = 0.001 day (fixed)
    lmtt_ang <- fixed(log(1.327)); label("Transcriptional-feedback time delay tau2 (day)") # Table 1: tau2 = 1.327 day

    # ---- Feedback regulation of VEGF turnover (Table 1 + clinical scaling) --
    lemax_feedback_vegf <- fixed(log(10.2)); label("Maximum feedback stimulation of VEGF alpha (unitless)") # Table 1: alpha = 10.2 (kept across species)
    lec50_feedback_vegf <- fixed(log(1.46)); label("Feedback-stimulation constant for VEGF alpha50, clinical (unitless)") # Methods: alpha50 = 1.46 (clinical) vs 0.53 preclinical; clinical code alpha_50 = 1.46
    lhill_feedback <- fixed(log(6)); label("Hill coefficient for feedback regulation n2 (unitless)") # Table 1: n2 = 6 (fixed)
    lkoutVegf <- fixed(log(4.807)); label("VEGF degradation rate constant Kout_VEGF (1/day)") # Table 1: Kout_VEGF = 4.807 1/day

    # ---- VEGF baselines and tumour (scenario inputs) -----------------------
    lvegfHostBl <- fixed(log(80)); label("Host (healthy-volunteer) baseline VEGF VEGF_HOST_BL (pg/mL)") # Methods: baseline VEGF in healthy subjects = 80 pg/ml (fixed)
    lvegfBl_total <- log(270); label("Baseline total plasma VEGF VEGF_TOTAL_BL (pg/mL)") # Clinical code default 270 pg/ml (mRCC); scenario input (SD 290, PD 270, etc.)
    lrbase_tumor_volume <- fixed(log(1)); label("Baseline (normalized) tumour volume WT_BL (unitless)") # Clinical code: WT_BL = 1 (normalized)
    kge <- 0; label("First-order tumour growth rate Kg (1/day)") # Methods: SD Kg=0, PR Kg=-0.012, PD Kg=0.006 1/day; scenario input
  })

  model({
    clSun <- exp(lclSun) * 24 *
      (1 - 0.0876 * SEXF) * (1 - 0.13 * RACE_ASIAN) *
      (1 - 0.285 * TUMTP_GIST) * (1 - 0.269 * TUMTP_OTHER) * (1 - 0.258 * TUMTP_RCC)
    vcSun <- exp(lvcSun) * (WT / 77.2)^cov_wt_vcSun
    q_sunitinib <- exp(lq_sunitinib) * 24
    vpSun <- exp(lvpSun)
    kaSun <- exp(lkaSun) * 24

    cl_su12662 <- exp(lcl_su12662) * 24 * (WT / 77.2)^cov_wt_cl_su12662 *
      (1 - 0.274 * SEXF) * (1 - 0.123 * RACE_ASIAN) * (1 - 0.0652 * ECOG_GE1) *
      (1 - 0.224 * TUMTP_GIST) * (1 - 0.287 * TUMTP_OTHER) * (1 - 0.257 * TUMTP_RCC)
    vcMet <- exp(lvcMet) * (WT / 77.2)^cov_wt_vcMet * (1 - 0.241 * SEXF)
    q_su12662 <- exp(lq_su12662) * 24
    vpMet <- exp(lvpMet)
    kaMet <- exp(lkaMet) * 24

    emaxVegf <- exp(lemaxVegf)
    kdVegf <- exp(lkdVegf)
    ic50 <- exp(lic50)
    hill_inhibition <- exp(lhill_inhibition)
    mtt_signal <- exp(lmtt_signal)
    mtt_ang <- exp(lmtt_ang)
    emax_feedback_vegf <- exp(lemax_feedback_vegf)
    ec50_feedback_vegf <- exp(lec50_feedback_vegf)
    hill_feedback <- exp(lhill_feedback)
    koutVegf <- exp(lkoutVegf)
    vegfHostBl <- exp(lvegfHostBl)
    vegfBl_total <- exp(lvegfBl_total)
    rbase_tumor_volume <- exp(lrbase_tumor_volume)

    # Sunitinib two-compartment PK (dose mg; conc mg/L * 1000 = ng/mL).
    kelSun <- clSun / vcSun
    k12Sun <- q_sunitinib / vcSun
    k21Sun <- q_sunitinib / vpSun
    d/dt(depot) <- -kaSun * depot
    d/dt(central) <- kaSun * depot - (kelSun + k12Sun) * central + k21Sun * peripheral1
    d/dt(peripheral1) <- k12Sun * central - k21Sun * peripheral1
    csun <- central / vcSun * 1000

    # SU12662 two-compartment PK (same dose into its own depot).
    kelMet <- cl_su12662 / vcMet
    k12Met <- q_su12662 / vcMet
    k21Met <- q_su12662 / vpMet
    d/dt(depot_su12662) <- -kaMet * depot_su12662
    d/dt(central_su12662) <- kaMet * depot_su12662 - (kelMet + k12Met) * central_su12662 + k21Met * peripheral1_su12662
    d/dt(peripheral1_su12662) <- k12Met * central_su12662 - k21Met * peripheral1_su12662
    cmet <- central_su12662 / vcMet * 1000

    # Unbound active concentration (ng/mL) driving VEGFR-signal inhibition.
    cactive <- fu_sunitinib * csun + fu_su12662 * cmet
    inhib <- cactive^hill_inhibition / (ic50^hill_inhibition + cactive^hill_inhibition)
    sv <- emaxVegf * vegf / (kdVegf + vegf) * (1 - inhib)
    sv0 <- emaxVegf * vegfBl_total / (kdVegf + vegfBl_total)

    # Signal transduction (Eq. 2-7).
    d/dt(ras) <- (1 / mtt_signal) * (sv / sv0 - ras)
    d/dt(raf1) <- (1 / mtt_signal) * (ras - raf1)
    d/dt(mek) <- (1 / mtt_signal) * (raf1 - mek)
    d/dt(erk) <- (1 / mtt_signal) * (mek - erk)
    d/dt(nuc) <- (1 / mtt_signal) * (erk - nuc)
    d/dt(ang) <- (1 / mtt_signal) * nuc - (1 / mtt_ang) * ang
    ras(0) <- 1
    raf1(0) <- 1
    mek(0) <- 1
    erk(0) <- 1
    nuc(0) <- 1
    ang(0) <- mtt_ang / mtt_signal

    ang0 <- mtt_ang / mtt_signal
    fb <- (ang0 - ang) / ang0

    # Simple first-order clinical tumour growth (Eq. 26).
    d/dt(tumor) <- kge * tumor
    tumor(0) <- rbase_tumor_volume

    # Host and tumour VEGF production (Eq. 8, 13, 23-25).
    ksynVegfH <- koutVegf * vegfHostBl
    vegfTmBl <- vegfBl_total - vegfHostBl
    ksynVegf0Tm <- koutVegf * vegfTmBl / rbase_tumor_volume
    ksynVegfTm <- ksynVegf0Tm * tumor

    # abs() guards the even Hill power against transient solver negatives.
    stimVegf <- 1 + emax_feedback_vegf * abs(fb)^hill_feedback / (ec50_feedback_vegf^hill_feedback + abs(fb)^hill_feedback)
    d/dt(vegf) <- (ksynVegfH + ksynVegfTm) * stimVegf - koutVegf * vegf
    d/dt(vegf_host) <- ksynVegfH * stimVegf - koutVegf * vegf_host
    vegf(0) <- vegfBl_total
    vegf_host(0) <- vegfHostBl

    # Outputs: sunitinib and SU12662 plasma concentrations (ng/mL), total
    # plasma VEGF and the tumour contribution (pg/mL).
    Cc <- csun
    Cc_su12662 <- cmet
    vegfTumor <- vegf - vegf_host
  })
}
