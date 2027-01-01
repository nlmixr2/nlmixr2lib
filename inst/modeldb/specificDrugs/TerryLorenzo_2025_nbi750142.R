TerryLorenzo_2025_nbi750142 <- function() {
  description <- "Exposure-occupancy model for striatal vesicular monoamine transporter 2 (VMAT2) target occupancy by the experimental VMAT2 inhibitor NBI-750142 measured by [18F]AV-133 PET in healthy men, fitted to the scans taken near Tmax (T1, about 1.5 h after a single oral dose) (Terry-Lorenzo 2025). Simplified Emax function (maximum fixed at 100 percent, no Hill exponent) of the unbound average plasma NBI-750142 concentration over the 120-min PET scan, the unbound concentration being the total concentration CAV multiplied by the in vitro human plasma fraction unbound (0.50). Typical-value model; the source reports no variability terms. The output ro is the target occupancy in percent averaged over caudate and putamen (occipital cortex reference region). The fit to T1 and T2 scans together is the separate upregulation model TerryLorenzo_2025_nbi750142_upregulation."
  reference <- paste(
    "Terry-Lorenzo R, Albrecht D, Crouch S, Wong R, Loewen G, Giri N, Skor H,",
    "Lin K, Sandiego C, Pajonas M, Rabiner EA, Gunn RN, Russell DS,",
    "Haubenberger D. Quantifying VMAT2 target occupancy at effective",
    "valbenazine doses and comparing to a novel VMAT2 inhibitor: a",
    "translational PET study. Neuropsychopharmacology. 2025;50(7):1093-1101.",
    "doi:10.1038/s41386-024-02046-3.",
    sep = " "
  )
  vignette <- "TerryLorenzo_2025_vmat2_occupancy"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CAV = list(
      description = "Average total (bound plus unbound) plasma NBI-750142 concentration over the PET scan",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean of two plasma concentrations, one taken immediately before [18F]AV-133 injection and one just before the end of the 120-min PET scan (Terry-Lorenzo 2025 Methods 'Human PET'). The averaging window is the PET scan, not a dosing interval. The model multiplies CAV by fu to obtain the unbound concentration.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = "12 T1 occupancy measures (one per subject, Figure 2)",
    age_range = "29-54 years (mean 43.2)",
    sex_female_pct = 0,
    disease_state = "Healthy men.",
    dose_range = "Single oral NBI-750142 doses of 10 to 200 mg in five adaptive cohorts (two subjects per cohort, four in cohort 5).",
    notes = "T1 PET scan about 1.5 h after the dose (near Tmax); BPND by non-invasive Logan analysis (t* = 20 min) in caudate and putamen with occipital cortex as reference region (Terry-Lorenzo 2025 Methods 'Human PET'). In vitro human plasma fraction unbound 0.50; NBI-750142 Ki to human VMAT2 9.2 ng/mL (Table 1)."
  )

  ini({
    # Terry-Lorenzo 2025 Results 'Human NBI-750142 PET study' and Figure 2;
    # Eq. 2 (simplified Emax).
    fu <- fixed(0.50); label("Fraction unbound of NBI-750142 in human plasma (fraction)") # Fig. 2 'Fu_p = 0.50'; in vitro measurement held fixed
    lec50 <- log(12.6); label("Unbound plasma NBI-750142 concentration giving 50 percent VMAT2 occupancy (ng/mL)") # Results 'free NBI-750142 EC50 of 12.6 ng/mL'; Fig. 2b 'EC50 = 12.6 ng/mL' (total EC50 = 25.2 ng/mL, Fig. 2a); Table 1 prints 12.8
  })

  model({
    ec50 <- exp(lec50)

    # Unbound concentration: total Cave multiplied by fu_p (Figure 2 legend).
    Cc_unbound <- fu * CAV

    # Eq. 2: %TO = [Drug] / ([Drug] + EC50), expressed in percent.
    ro <- 100 * Cc_unbound / (Cc_unbound + ec50)
  })
}
