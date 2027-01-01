De_2025_radiotherapy_icca_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic radiotherapy tumor-growth-inhibition (TGI) model for",
    "unresectable intrahepatic cholangiocarcinoma (iCCA) describing contrast-",
    "enhanced CT viable tumor enhancement volume V_enh(t) (qEASL) in 154",
    "patients (De 2025). Tumor volume grows exponentially at patient-specific",
    "rate gamma (kgrow) and is killed at a saturable Michaelis-Menten rate",
    "delta_max * D(t) / (D50_eff + D(t)), where D(t) (rad_depot) is the",
    "exponentially decaying residual biological radiation effect summed over",
    "delivered fractions (bolus Gy into rad_depot, decay rate k = 0.1/day) and",
    "D50_eff = D50 / BVF^alpha adjusts the in vitro radiation potency D50 by",
    "CT-derived pre-treatment tumor blood volume fraction (BVF, fvasc_tumor)",
    "and patient-specific radiation resistance exponent alpha (pow_fvasc_tumor).",
    "Deterministic (individually fitted per patient via MATLAB lsqcurvefit;",
    "no IIV or residual error); default ini() holds cohort arithmetic means",
    "across all 154 patients from Supplementary Table 5.",
    sep = " "
  )
  reference <- paste(
    "De B, Dogra P, Zaid M, Elganainy D, Sun K, Amer AM, Wang C, Rooney MK,",
    "Chang E, Kang HC, Wang Z, Bhosale P, Odisio BC, Newhook TE, Tzeng CD,",
    "Tran Cao HS, Chun YS, Vauthey JN, Lee SS, Kaseb A, Raghav K, Javle M,",
    "Minsky BD, Noticewala SS, Holliday EB, Smith GL, Koong AC, Das P,",
    "Cristini V, Ludmir EB, Koay EJ (2025). Measurable imaging-based changes",
    "in enhancement of intrahepatic cholangiocarcinoma after radiotherapy",
    "reflect physical mechanisms of response. NPJ Syst Biol Appl 11:140.",
    "doi:10.1038/s41540-025-00616-9. PMID: 41387975; PMCID: PMC12717172.",
    sep = " "
  )
  vignette <- "De_2025_radiotherapy_icca_qsp"
  dosing <- "rad_depot"
  units <- list(
    time = "day",
    dosing = "Gy",
    concentration = "cm^3"
  )

  # Paper-specific dimensionless radiation resistance exponent alpha in
  # D50_eff = D50 / BVF^alpha (Methods, unnumbered equation after Eq. 1).
  paper_specific_parameters <- c("pow_fvasc_tumor")

  covariateData <- list(
    TUM_VOL = list(
      description = paste(
        "Pre-treatment viable tumor enhancement volume V_enh(0) derived from",
        "portal-venous-phase CT imaging by qEASL, supplied in canonical mm^3",
        "and converted to cm^3 inside model() (1 cm^3 = 1000 mm^3)."
      ),
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets the initial condition tumor_vol(0) <- TUM_VOL / 1000 (cm^3).",
        "Because Eq. 1 is linear in V_enh(t), relative % volume changes are",
        "invariant to TUM_VOL. Figure 3C and 3D simulate average responder and",
        "non-responder trajectories from approximately 25 cm^3 (25000 mm^3)",
        "and 17 cm^3 (17000 mm^3), respectively."
      ),
      source_name = "V_enh^0"
    )
  )

  compartmentData <- list(
    rad_depot = list(
      analyte = "residual biological radiation effect D(t)",
      units = "Gy",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_vol = list(
      analyte = "viable tumor enhancement volume V_enh(t) by qEASL CT",
      units = "cm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 154L,
    n_studies = 1L,
    age_range = "29-88 years",
    age_median = "64 years",
    sex_female_pct = 48.1,
    disease_state = paste(
      "Biopsy-proven unresectable intrahepatic cholangiocarcinoma (iCCA)",
      "treated with definitive radiotherapy (AJCC 8th edition stage I: 12,",
      "II: 29, III: 20, IVA: 44, IVB: 49; intrahepatic satellites in 76;",
      "median tumor largest dimension 72 mm, range 17-179 mm)"
    ),
    dose_range = paste(
      "Definitive radiotherapy 35-100 Gy total (median 62.5 Gy) in 3-31",
      "fractions (median 15 fractions); photon (n = 117) or proton (n = 37);",
      "BED >= 80.5 Gy in 113 patients; concurrent chemotherapy in 102 patients"
    ),
    regions = "USA (The University of Texas MD Anderson Cancer Center, Houston, TX; 2001-2021)",
    notes = paste(
      "Baseline demographics from Table 1 (N = 154). Median interval between",
      "end of RT and post-RT CT scan was 1.8 months (range 0.1-10.9 months).",
      "Ground-truth responder status was defined by local control (LC) > 24",
      "months: responders n = 34 (Fig. 3C means: gamma = 0.0046 1/day,",
      "alpha = 0.52, BVF = 0.13, dose = 66 Gy, 17 fractions) vs non-responders",
      "n = 120 (Fig. 3D means: gamma = 0.0142 1/day, alpha = 0.76, BVF = 0.12,",
      "dose = 64 Gy, 19 fractions). All 154 patient-specific fits (gamma,",
      "alpha, BVF, D50_eff, dose, fractions) are listed in Supplementary Table 5."
    )
  )

  ini({
    # Fixed mechanistic constants from literature (Supplementary Table 1)
    kkill <- fixed(0.05); label("Maximum radiation-induced in vitro tumor death rate constant, delta_max (1/day)") # Supplementary Table 1: delta_max = 0.05 d^-1 (ref 1, Li et al. 2012); Methods text 'delta_max = 0.05 day^-1'
    ed50 <- fixed(1); label("In vitro half-maximal inhibitory radiation dose, D50 (Gy)") # Supplementary Table 1: D50 = 1 Gy (ref 2, Schwarz et al. 2020)
    kdecay <- fixed(0.1); label("Decay rate constant of residual biological radiation effect, k (1/day)") # Supplementary Table 1: k = 0.1 d^-1 (ref 3, Xia et al. 2025)

    # Cohort-average patient-specific parameters across all N = 154 patients
    # (arithmetic means computed from Supplementary Table 5). Override with
    # Fig. 3C responder means (kgrow = 0.0046, pow_fvasc_tumor = 0.52,
    # fvasc_tumor = 0.13), Fig. 3D non-responder means (kgrow = 0.0142,
    # pow_fvasc_tumor = 0.76, fvasc_tumor = 0.12), or any row of Supplementary Table 5.
    kgrow <- 0.012063; label("First-order tumor growth rate constant, gamma (1/day)") # Supplementary Table 5: mean of N = 154 individual fits = 0.012063 d^-1 (SD 0.009803; Fig. 3C R = 0.0046, Fig. 3D NR = 0.0142)
    pow_fvasc_tumor <- 0.70941; label("Radiation resistance coefficient, alpha (unitless)") # Supplementary Table 5: mean of N = 154 individual fits = 0.70941 (SD 0.30890; Fig. 3C R = 0.52, Fig. 3D NR = 0.76)
    fvasc_tumor <- fixed(0.12542); label("Pre-treatment tumor blood volume fraction, BVF (fraction)") # Supplementary Table 5: mean of N = 154 CT-derived BVF values = 0.12542 (SD 0.17230; Fig. 3C R = 0.13, Fig. 3D NR = 0.12)
  })

  model({
    # 1. Effective half-maximal inhibitory radiation dose (Methods, equation
    #    after Eq. 1): D50_eff = D50 / BVF^alpha.
    ed50_eff <- ed50 / (fvasc_tumor^pow_fvasc_tumor)

    # 2. Realized radiation-induced tumor death rate (Methods):
    #    delta(t) = delta_max * D(t) / (D50_eff + D(t)).
    #    Each fraction of size D0 (Gy) is dosed as a bolus into rad_depot at
    #    its delivery time; first-order decay at kdecay reproduces the exact
    #    superposition sum D(t) = sum_{i in S^T} 1_{t >= i} * D0 * exp(-k*(t-i)).
    kdeath_rad <- kkill * rad_depot / (ed50_eff + rad_depot)

    # 3. ODE system (Methods, Eq. 1 and D(t) decay kernel).
    #    Initial viable tumor enhancement volume converts canonical TUM_VOL
    #    (mm^3) to cm^3 (1 cm^3 = 1000 mm^3).
    tumor_vol(0) <- TUM_VOL / 1000
    d/dt(rad_depot) <- -kdecay * rad_depot
    d/dt(tumor_vol) <- (kgrow - kdeath_rad) * tumor_vol
  })
}
attr(De_2025_radiotherapy_icca_qsp, "message") <- paste(
  "Radiotherapy fractions are dosed as bolus events (amt = dose per fraction",
  "in Gy) into rad_depot at each fraction delivery time. Supply pre-treatment",
  "viable tumor enhancement volume in TUM_VOL (mm^3; 1 cm^3 = 1000 mm^3).",
  "Default ini() values are the N = 154 cohort arithmetic means from",
  "Supplementary Table 5; override kgrow, pow_fvasc_tumor, and fvasc_tumor to",
  "simulate average responders (0.0046, 0.52, 0.13), average non-responders",
  "(0.0142, 0.76, 0.12), or individual patients from Supplementary Table 5.",
  sep = " "
)
De_2025_radiotherapy_icca_qsp
