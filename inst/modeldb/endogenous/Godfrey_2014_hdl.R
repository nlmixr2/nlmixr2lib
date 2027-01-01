Godfrey_2014_hdl <- function() {
  description <- paste(
    "Mechanistic endogenous kinetic model of human plasma high-density",
    "lipoprotein (HDL) catabolism and dicarbonyl glycation (Godfrey 2014):",
    "one-compartment plasma model with two ODE states on a day time scale",
    "tracking unmodified (functional) HDL (hdl, uM) and dicarbonyl-modified",
    "HDL (dc_hdl, uM). Unmodified HDL enters plasma at a constant synthesis",
    "rate (ksyn = 2.33 uM/day, corresponding to whole-body synthesis of",
    "7.1 umol/day in ~3.05 L plasma), undergoes physiological first-order",
    "degradation (kdeg = 0.204 1/day), and reacts with plasma dicarbonyls",
    "(methylglyoxal, glyoxal, 3-deoxyglucosone; baseline 0.277 uM) via",
    "second-order glycation (kglyc = 0.038 1/(uM*day)) to form DC-HDL,",
    "which is cleared twice as fast as unmodified HDL (kdeg_dc_hdl =",
    "0.408 1/day, informed by Sprague-Dawley rat in vivo clearance studies).",
    "Deterministic (COPASI implementation): no IIV or residual error.",
    "Default ini() values hold the healthy human baseline steady state",
    "(functional HDL 10.86 uM, DC-HDL 0.28 uM, total HDL 11.14 uM; 2.5%",
    "DC-HDL); setting scale_dicarbonyl to 2, 3, or 4 reproduces the",
    "20-day relaxation to elevated-dicarbonyl steady states (Figure 4i-k).",
    sep = " "
  )
  reference <- paste(
    "Godfrey L, Yamada-Fowler N, Smith J, Thornalley PJ, Rabbani N (2014).",
    "Arginine-directed glycation and decreased HDL plasma concentration and",
    "functionality. Nutr Diabetes 4(9):e134. doi:10.1038/nutd.2014.31.",
    "PMID: 25177914. PMCID: PMC4183972.",
    "Kinetic model structure and parameter values are from Figure 4h-k,",
    "Results, and Methods; ApoA1 synthesis and HDL half-life priors cite",
    "Frenais et al. (1997) Diabetologia 40:578-583 and Thompson et al.",
    "(1988) Circulation 78:25-34.",
    sep = " "
  )
  vignette <- "Godfrey_2014_hdl"

  paper_specific_compartments <- c("dc_hdl")

  paper_specific_parameters <- c(
    "lkglyc",
    "lc_dicarbonyl_base",
    "scale_dicarbonyl"
  )

  units <- list(
    time = "day",
    dosing = "umol",
    concentration = "uM"
  )

  covariateData <- list()

  compartmentData <- list(
    hdl = list(
      analyte = "unmodified high-density lipoprotein (functional HDL)",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    ),
    dc_hdl = list(
      analyte = "dicarbonyl-modified high-density lipoprotein (DC-HDL)",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 29L,
    n_studies = 1L,
    age_range = "18-70 years (healthy recruitment); healthy mean 38.0 +/- 12.1 years, T2DM mean 60.1 +/- 7.3 years",
    sex_female_pct = 51.7,
    disease_state = paste(
      "Healthy normolipidemic adults (n = 22) and patients with type 2",
      "diabetes mellitus (T2DM, n = 7); kinetic model extrapolates to 2x-4x",
      "elevated plasma dicarbonyl concentrations typical of aging, diabetes,",
      "and renal failure.",
      sep = " "
    ),
    dose_range = paste(
      "No drug dosing (endogenous turnover model). Scenario perturbations",
      "apply 1x, 2x, 3x, and 4x baseline plasma dicarbonyl concentration",
      "(0.277 uM; Figure 4i-k).",
      sep = " "
    ),
    regions = "Coventry, United Kingdom (University Hospital of Coventry and Warwickshire)",
    notes = paste(
      "Clinical cohort (Methods and Table 1): 22 healthy normolipidemic",
      "volunteers (9M/13F, age 38.0 +/- 12.1 years, BMI 23.9 +/- 3.0 kg/m^2,",
      "HDL-C 1.11 +/- 0.60 mM, fasting glucose 5.17 +/- 0.43 mM; DC-HDL",
      "2.6% of total HDL) and 7 T2DM patients (5M/2F, age 60.1 +/- 7.3 years,",
      "BMI 26.0 +/- 6.1 kg/m^2, HDL-C 1.26 +/- 0.34 mM, fasting glucose",
      "6.32 +/- 2.13 mM, HbA1c 7.44 +/- 1.40%; DC-HDL 4.5% of total HDL).",
      "Human plasma HDL kinetic parameters were compiled in COPASI from",
      "published stable-isotope turnover studies (Frenais 1997; Thompson",
      "1988), in vitro methylglyoxal glycation rates of HDL2/HDL3, and the",
      "2-fold acceleration of DC-HDL clearance established in 32 adult male",
      "Sprague-Dawley rats (HDL2 t1/2 78.3 -> 42.8 min, -45%; HDL3 t1/2",
      "41.0 -> 27.5 min, -33%).",
      sep = " "
    )
  )

  ini({
    # All parameters are calibrated/derived literature and experimental
    # constants used in the deterministic COPASI model (Figure 4h and caption).
    # Caption reports concentration rates per L of plasma in a 1 L COPASI
    # compartment ('umol per day' and 'umol^-1 per day'), corresponding to
    # uM/day and 1/(uM*day); Figure 4h prints the whole-body synthesis rate
    # Q_HDL Synthesis = 7.1 umol HDL/day (~3.05 L human plasma volume).

    lksyn <- fixed(log(2.33)); label("Zero-order plasma HDL synthesis rate in concentration units (uM/day)") # Figure 4 caption: Rate of HDL synthesis = 2.33 umol per day (per L; Fig 4h whole-body 7.1 umol HDL/day)
    lkdeg <- fixed(log(0.204)); label("First-order degradation rate constant of unmodified plasma HDL (1/day)") # Figure 4 caption: kHDL degradation = 0.204 per day
    lkglyc <- fixed(log(0.038)); label("Second-order rate constant for dicarbonyl glycation of plasma HDL (1/(uM*day))") # Figure 4 caption: kHDLglycation = 0.038 umol^-1 per day (per L, from in vitro MGmin-HDL2/HDL3 glycation rates)
    lkdeg_dc_hdl <- fixed(log(0.408)); label("First-order degradation rate constant of dicarbonyl-modified HDL, assumed 2 x kdeg (1/day)") # Figure 4 caption & Fig 4h: kDC-HDLdegradation = 0.408 per day (assumed 2 x kHDL degradation from rat clearance studies)
    lc_dicarbonyl_base <- fixed(log(0.277)); label("Baseline healthy plasma dicarbonyl concentration (uM)") # Figure 4 caption: (Dicarbonyl) = 0.277 uM
    scale_dicarbonyl <- fixed(1); label("Fold-change multiplier on plasma dicarbonyl concentration from time 0; 1 = healthy baseline, 2-4 = elevated dicarbonyl states (unitless)") # Figure 4 caption & Fig 4i-k: (Dicarbonyl) x 1, 2, 3, and 4
  })

  model({
    # 1. Back-transform log-scale mechanistic parameters
    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kglyc <- exp(lkglyc)
    kdeg_dc_hdl <- exp(lkdeg_dc_hdl)
    c_dicarbonyl_base <- exp(lc_dicarbonyl_base)

    # 2. Active plasma dicarbonyl concentration (uM) for t >= 0
    c_dicarbonyl <- c_dicarbonyl_base * scale_dicarbonyl

    # 3. Reaction fluxes (uM/day; Figure 4h)
    v_deg_hdl <- kdeg * hdl
    v_glyc <- kglyc * c_dicarbonyl * hdl
    v_deg_dc_hdl <- kdeg_dc_hdl * dc_hdl

    # 4. One-compartment plasma HDL catabolism and dicarbonyl glycation ODEs (Figure 4h)
    d/dt(hdl) <- ksyn - v_deg_hdl - v_glyc
    d/dt(dc_hdl) <- v_glyc - v_deg_dc_hdl

    # 5. Healthy baseline steady-state initial conditions (c_dicarbonyl_base = 0.277 uM)
    # Exact healthy steady state: hdl(0) = 10.861 uM, dc_hdl(0) = 0.280 uM,
    # hdl_total(0) = 11.141 uM (Figure 4h/caption report [HDL]_Total = 11.1 uM
    # and [DC-HDL] = 0.28 uM).
    hdl_ss_base <- ksyn / (kdeg + kglyc * c_dicarbonyl_base)
    dc_hdl_ss_base <- (kglyc * c_dicarbonyl_base * hdl_ss_base) / kdeg_dc_hdl
    hdl(0) <- hdl_ss_base
    dc_hdl(0) <- dc_hdl_ss_base

    # 6. Derived observables (Figure 4i-k)
    hdl_functional <- hdl
    hdl_total <- hdl + dc_hdl
    dc_hdl_pct <- 100 * dc_hdl / hdl_total
  })
}
