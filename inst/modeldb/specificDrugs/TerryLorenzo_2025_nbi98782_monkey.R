TerryLorenzo_2025_nbi98782_monkey <- function() {
  description <- "Preclinical (cynomolgus monkey). Exposure-occupancy model for striatal vesicular monoamine transporter 2 (VMAT2) target occupancy by NBI-98782 ((+)-alpha-dihydrotetrabenazine), the main active metabolite of valbenazine, measured by [18F]AV-133 PET (Terry-Lorenzo 2025). Simplified Emax function (maximum fixed at 100 percent, no Hill exponent) of the unbound average plasma NBI-98782 concentration over the 120-min PET scan, the unbound concentration being the total concentration CAV multiplied by the plasma fraction unbound (0.4). Typical-value model; the source reports no variability terms. The output ro is the target occupancy in percent averaged over caudate and putamen. Terry-Lorenzo 2025 applied this free EC50 (1.5 ng/mL) to the unbound steady-state NBI-98782 concentrations of patients on valbenazine 40 or 80 mg once daily to benchmark VMAT2 occupancy at efficacious doses (Table 2)."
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
      description = "Average total (bound plus unbound) plasma NBI-98782 concentration over the PET scan",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean of the plasma concentrations measured during the 120-min dynamic PET scan, which started 1 h after a bolus loading dose followed by a 3-h constant intravenous infusion of NBI-98782 (Terry-Lorenzo 2025 Methods 'Nonhuman primate PET'). The averaging window is the PET scan, not a dosing interval. For the benchmark projection of Table 2 the steady-state Cmax, Cavg or Ctrough of patients on valbenazine can be supplied instead. The model multiplies CAV by fu to obtain the unbound concentration.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 2L,
    n_studies = 1L,
    n_observations = "Five occupancy measures as plotted in Figure 3d-e (one further scan with highly variable plasma concentrations was excluded by the authors)",
    age_range = "3.8-9 years (all three monkey studies)",
    disease_state = "Healthy animals, fasted overnight, anaesthetised with isoflurane after ketamine sedation.",
    dose_range = "Intravenous bolus loading dose followed by a 3-h constant infusion aimed at steady-state exposure; doses about 0.015 to 0.5 mg/kg as plotted in Figure 3b.",
    notes = "The two animals of this study were re-enrolled in the NBI-751508 study, allowing a baseline test-retest analysis (Terry-Lorenzo 2025 Methods, Supplementary Table 2). Plasma fraction unbound 0.4; NBI-98782 Ki to monkey VMAT2 3.9 ng/mL (Table 1)."
  )

  ini({
    # Terry-Lorenzo 2025 Results 'Non-human primate NBI-98782 PET study',
    # Figure 3d-e and Table 1; Eq. 2 (simplified Emax).
    fu <- fixed(0.4); label("Fraction unbound of NBI-98782 in plasma (fraction)") # Results 'fraction unbound in plasma (fu_p) value of 0.4'; Fig. 3 'Fu_p = 0.4'; in vitro measurement held fixed
    lec50 <- log(1.5); label("Unbound plasma NBI-98782 concentration giving 50 percent VMAT2 occupancy (ng/mL)") # Results 'free EC50 of 1.5 ng/mL'; Fig. 3e; Table 1 NBI-98782 NHP EC50 = 1.5 (total EC50 = 3.8 ng/mL, Fig. 3d)
  })

  model({
    ec50 <- exp(lec50)

    # Unbound concentration: total Cave multiplied by fu_p (Figure 3 legend).
    Cc_unbound <- fu * CAV

    # Eq. 2: %TO = [Drug] / ([Drug] + EC50), expressed in percent.
    ro <- 100 * Cc_unbound / (Cc_unbound + ec50)
  })
}
