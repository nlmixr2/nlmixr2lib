TerryLorenzo_2025_nbi751508_monkey <- function() {
  description <- "Preclinical (cynomolgus monkey). Exposure-occupancy model for striatal vesicular monoamine transporter 2 (VMAT2) target occupancy by the novel VMAT2 inhibitor NBI-751508 measured by [18F]AV-133 PET (Terry-Lorenzo 2025). Simplified Emax function (maximum fixed at 100 percent, no Hill exponent) of the unbound average plasma NBI-751508 concentration over the 120-min PET scan, the unbound concentration being the total concentration CAV multiplied by the in vitro monkey plasma fraction unbound (0.099). Typical-value model; the source reports no variability terms. The output ro is the target occupancy in percent averaged over caudate and putamen."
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
      description = "Average total (bound plus unbound) plasma NBI-751508 concentration over the PET scan",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean of the plasma concentrations measured during the 120-min dynamic PET scan, which started 1 h after a bolus loading dose followed by a 3-h constant intravenous infusion of NBI-751508 (Terry-Lorenzo 2025 Methods 'Nonhuman primate PET'). The averaging window is the PET scan, not a dosing interval. The model multiplies CAV by fu to obtain the unbound concentration.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 2L,
    n_studies = 1L,
    n_observations = "Six occupancy measures as plotted in Supplementary Figure 3d-e",
    age_range = "3.8-9 years (all three monkey studies)",
    disease_state = "Healthy animals, fasted overnight, anaesthetised with isoflurane after ketamine sedation.",
    dose_range = "Intravenous bolus loading dose followed by a 3-h constant infusion aimed at steady-state exposure; doses about 0.07 to 1 mg/kg as plotted in Supplementary Figure 3b.",
    notes = "The two animals rolled over from the NBI-98782 study (Terry-Lorenzo 2025 Methods); baseline BPND test-retest variability below 10 percent in caudate and putamen (Supplementary Table 2). In vitro monkey plasma fraction unbound 0.099; NBI-751508 Ki to monkey VMAT2 1.8 ng/mL (Table 1)."
  )

  ini({
    # Terry-Lorenzo 2025 Results (NBI-751508 paragraph), Supplementary
    # Figure 3d-e and Table 1; Eq. 2 (simplified Emax).
    fu <- fixed(0.099); label("Fraction unbound of NBI-751508 in monkey plasma (fraction)") # Supp. Fig. 3 'Fu_p = 0.099'; in vitro measurement held fixed
    lec50 <- log(1.1); label("Unbound plasma NBI-751508 concentration giving 50 percent VMAT2 occupancy (ng/mL)") # Results 'NBI-751508 NHP PET free EC50 was 1.1 ng/mL'; Supp. Fig. 3e; Table 1 NBI-751508 NHP EC50 = 1.1 (total EC50 = 11 ng/mL, Supp. Fig. 3d)
  })

  model({
    ec50 <- exp(lec50)

    # Unbound concentration: total Cave multiplied by fu_p (Supplementary
    # Figure 3 legend).
    Cc_unbound <- fu * CAV

    # Eq. 2: %TO = [Drug] / ([Drug] + EC50), expressed in percent.
    ro <- 100 * Cc_unbound / (Cc_unbound + ec50)
  })
}
