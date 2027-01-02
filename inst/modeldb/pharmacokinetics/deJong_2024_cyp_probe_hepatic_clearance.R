deJong_2024_cyp_probe_hepatic_clearance <- function() {
  description <- paste(
    "PBPK (hepatic dispersion clearance, static). Hepatic plasma clearance",
    "(CLp) of 13 CYP450 phenotyping probe drugs (caffeine, bupropion,",
    "efavirenz, S-warfarin, losartan, flurbiprofen, tolbutamide, diclofenac,",
    "omeprazole, dextromethorphan, metoprolol, midazolam and quinine) under",
    "healthy and inflammatory conditions (de Jong 2024). Uses the axial",
    "dispersion liver model (CLp = Qh * EH * B/P, axial dispersion number",
    "DN = 0.17) with microsomal-to-whole-liver intrinsic clearance scaling",
    "(CLint = MPPGL * liver_mass * CLint,mic / 1000) and physiological",
    "scaling of fraction unbound from serum albumin (ALB), blood-to-plasma",
    "ratio from hematocrit (HCT), and hepatic blood flow from cardiac",
    "output (Qh = 0.25 * qc * 1000). Drug-specific healthy properties",
    "(clint, fu, bpr) default to caffeine (matching Online Resource 3) and",
    "can be supplied per record as data columns to evaluate any of the 13",
    "probe drugs or custom compounds. The model has no compartments, ODEs,",
    "dosing, between-subject variability or residual error; each record",
    "returns the clearances implied by its covariates and drug properties,",
    "and the time column is not used.",
    sep = " "
  )
  reference <- paste(
    "de Jong LM, van de Kreeke M, Ahmadi M, Swen JJ, Knibbe CAJ,",
    "van Hasselt JGC, Manson ML, Krekels EHJ. Changes in Plasma Clearance",
    "of CYP450 Probe Drugs May Not be Specific for Altered In Vivo Enzyme",
    "Activity Under (Patho)Physiological Conditions: How to Interpret",
    "Findings of Probe Cocktail Studies. Clin Pharmacokinet.",
    "2024;63(11):1585-1595. doi:10.1007/s40262-024-01426-8.",
    "PMID 39463211. PMCID PMC11573838. Main text Eqs. 1-9; probe drug",
    "parameters, clinical clearance comparisons and inflammation",
    "system parameters from Online Resource 1 (Tables 1-7), Online",
    "Resource 2 and Online Resource 3 (supplementary R script).",
    sep = " "
  )
  vignette <- "deJong_2024_cyp_probe_hepatic_clearance"
  units <- list(
    time = paste(
      "n/a -- the model has no dynamics. Each record gives the hepatic",
      "plasma clearance implied by its covariates and drug properties,",
      "so the time column is ignored."
    ),
    dosing = "n/a (hepatic clearance model; no dosing)",
    concentration = paste(
      "n/a (no drug concentration). Outputs are cl_plasma, clint_liver",
      "and q_liver in mL/min, plus dimensionless eh, rn, fu_eff, bpr_eff",
      "and kp_rbc."
    )
  )

  covariateData <- list(
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives Eq. 7 scaling of plasma fraction unbound relative to the",
        "healthy albumin reference alb_ref = 42 g/L (Online Resource 1",
        "Table 6 prints 42 mg/mL = 42 g/L). Pathophysiological values in",
        "Table 6: 21.5 g/L (acute COVID-19), 24 g/L (rheumatoid arthritis),",
        "26 g/L (acute inflammation after surgery)."
      ),
      source_name = "HSA"
    ),
    HCT = list(
      description = "Hematocrit (packed red blood cell volume percentage)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical unit is % (converted to fraction HCT / 100 inside",
        "model()). Drives Eq. 8 scaling of blood-to-plasma ratio",
        "independently of the albumin-driven fu change. Online Resource 1",
        "Table 6 values: 45% (0.45, healthy), 37.45% (0.3745, acute",
        "COVID-19), 36.15% (0.3615, rheumatoid arthritis), 27.2% (0.272,",
        "surgery)."
      ),
      source_name = "Hematocrit"
    )
  )

  paper_specific_parameters <- c(
    "dispersion_number_liver",
    "liver_mass"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "Adult reference (healthy human liver 1614 g, MPPGL 39.79 mg/g, Qh 1500 mL/min)",
    weight_range = "72.65 kg adult reference for clinical-clearance unit conversions (Online Resource 1 Table 2)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not applicable (literature-compiled PBPK parameter workflow)",
    disease_state = paste(
      "Healthy adults and three inflammatory conditions: chronic",
      "inflammation (rheumatoid arthritis), acute inflammation (surgery)",
      "and acute infection (COVID-19)"
    ),
    dose_range = "Not applicable (no dosing)",
    regions = "Not applicable",
    notes = paste(
      "No patients were studied directly. Thirteen CYP450 phenotyping",
      "probe drugs across six isoenzymes (CYP1A2: caffeine; CYP2B6:",
      "bupropion, efavirenz; CYP2C9: S-warfarin, losartan, flurbiprofen,",
      "tolbutamide, diclofenac; CYP2C19: omeprazole; CYP2D6:",
      "dextromethorphan, metoprolol; CYP3A4: midazolam, quinine) were",
      "parameterised from published HLM studies, EMA SmPCs / FDA labels,",
      "and literature B/P values (Online Resource 1 Tables 4-5 and",
      "Online Resource 3). Univariate sensitivity sweeps varied CLint and",
      "fu from -90% to +150% (capped at fu = 1) and B/P and Qh from -50%",
      "to +50%."
    )
  )

  ini({
    # ---- System-specific physiology constants (Methods; Online Resources 1-3) ----
    mppgl <- fixed(39.79)
    label("Microsomal protein per gram of liver (mg/g)") # Online Resource 1 Table 5 header: MPPGL 39.79 mg/g (Calvier 2019); Online Resource 3 line 117
    liver_mass <- fixed(1614)
    label("Human liver weight (g)") # Online Resource 1 Table 5 header: Weight human liver 1614 g (Calvier 2019); Online Resource 3 line 116
    dispersion_number_liver <- fixed(0.17)
    label("Axial dispersion number of the hepatic dispersion model (unitless)") # Methods after Eq. 4: DN set to 0.17; Online Resource 3 line 108
    fq_liver <- fixed(0.25)
    label("Fraction of cardiac output directed to the liver (fraction)") # Methods Eq. 9: Qh_inflammation = 0.25 * CO_inflammation
    qc <- fixed(6)
    label("Cardiac output (L/min)") # Online Resource 1 Table 6: Healthy cardiac output 6 L/min (gives Qh = 1500 mL/min, Online Resource 2 and Online Resource 3 line 83)
    alb_ref <- fixed(42)
    label("Healthy reference human serum albumin concentration (g/L)") # Online Resource 1 Table 6: Healthy albumin 42 mg/mL (= 42 g/L)
    hct_ref <- fixed(0.45)
    label("Healthy reference hematocrit for blood-to-plasma scaling (fraction)") # Online Resource 1 Table 6: Healthy haematocrit 0.45

    # ---- Probe-drug healthy properties (placeholders; caffeine default per Online Resource 3) ----
    # Replace per record as data columns to evaluate any of the 13 probe
    # drugs (Online Resource 1 Tables 4-5; Online Resource 3 lines 70-84)
    # or custom compounds.
    clint <- fixed(2.24)
    label("In vitro microsomal intrinsic clearance of the probe drug, CLint,mic; per mg protein, caffeine placeholder (uL/min/mg)") # Online Resource 1 Table 5 and Online Resource 3 line 77: Caffeine CLint_mic 2.24 uL/min/mg
    fu <- fixed(0.64)
    label("Healthy fraction unbound in plasma of the probe drug; caffeine placeholder (fraction)") # Online Resource 1 Table 4 and Online Resource 3 line 79: Caffeine fu 0.64
    bpr <- fixed(1)
    label("Healthy blood-to-plasma concentration ratio of the probe drug; caffeine placeholder (unitless)") # Online Resource 1 Table 4 and Online Resource 3 line 81: Caffeine B/P 1.000
  })

  model({
    # ---- Whole-liver intrinsic clearance (Eq. 6; Online Resource 3 line 135) ----
    # Table 5 and Online Resource 3 express CLint,mic in uL/min/mg protein
    # (main-text prose after Eq. 5 states mL/min/mg; see vignette
    # Assumptions and deviations). Dividing by 1000 yields mL/min.
    clint_liver <- mppgl * liver_mass * clint / 1000

    # ---- Inflammation-adjusted fraction unbound (Eq. 7) ----
    # At ALB == alb_ref (42 g/L), fu_eff == fu.
    fu_eff <- 1 / (1 + (1 - fu) * (ALB / alb_ref) / fu)

    # ---- Inflammation-adjusted blood-to-plasma ratio (Eq. 8) ----
    # HCT is supplied in % (canonical unit) and converted to a fraction.
    # kp_rbc is back-solved from healthy bpr, fu and reference hct_ref so that
    # at HCT == 100 * hct_ref, bpr_eff == bpr. Per Methods (Eq. 8), B/P scaling
    # uses healthy fu independently of the albumin-driven fu change.
    hct_frac <- HCT / 100
    kp_rbc <- (bpr - 1 + hct_ref) / (hct_ref * fu)
    bpr_eff <- 1 + hct_frac * (fu * kp_rbc - 1)

    # ---- Hepatic blood flow (Eq. 9; Online Resource 2: 1500 mL/min at qc = 6 L/min) ----
    q_liver <- fq_liver * qc * 1000

    # ---- Axial dispersion model for hepatic plasma clearance (Eqs. 1-4; Online Resource 3) ----
    rn <- (fu_eff / bpr_eff) * (clint_liver / q_liver)
    a_disp <- sqrt(1 + 4 * rn * dispersion_number_liver)
    eh <- 1 - 4 * a_disp / (
      (1 + a_disp)^2 * exp((a_disp - 1) / (2 * dispersion_number_liver)) -
        (1 - a_disp)^2 * exp(-(a_disp + 1) / (2 * dispersion_number_liver))
    )
    cl_plasma <- q_liver * eh * bpr_eff
  })
}
