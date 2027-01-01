TerryLorenzo_2025_nbi750142_monkey <- function() {
  description <- "Preclinical (cynomolgus monkey). Exposure-occupancy model for striatal vesicular monoamine transporter 2 (VMAT2) target occupancy by the experimental VMAT2 inhibitor NBI-750142 measured by [18F]AV-133 PET (Terry-Lorenzo 2025). Simplified Emax function (maximum fixed at 100 percent, no Hill exponent) of the unbound average plasma NBI-750142 concentration over the 120-min PET scan, the unbound concentration being the total concentration CAV multiplied by the in vitro monkey plasma fraction unbound (0.59). Typical-value model; the source reports no variability terms. The output ro is the target occupancy in percent averaged over caudate and putamen. Terry-Lorenzo 2025 used this free EC50 (6.7 ng/mL) to project occupancy for human NBI-750142 60 mg twice daily (Table 2)."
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
      notes = "Mean of the plasma concentrations measured during the 120-min dynamic PET scan, which started 1 h after a bolus loading dose followed by a 3-h constant intravenous infusion of NBI-750142 (Terry-Lorenzo 2025 Methods 'Nonhuman primate PET'). The averaging window is the PET scan, not a dosing interval. The model multiplies CAV by fu to obtain the unbound concentration.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = "2 to 3 animals (the source gives the range for all three monkey studies, not the count for this study)",
    n_studies = 1L,
    n_observations = "Six occupancy measures as plotted in Figure 1d-e",
    age_range = "3.8-9 years (all three monkey studies)",
    disease_state = "Healthy animals, fasted overnight, anaesthetised with isoflurane after sedation (alfaxalone, dexmedetomidine and midazolam).",
    dose_range = "Intravenous bolus loading dose followed by a 3-h constant infusion aimed at steady-state exposure; doses about 0.025 to 0.75 mg/kg as plotted in Figure 1b.",
    notes = "Occupancy from baseline and post-block [18F]AV-133 BPND (non-invasive Logan analysis, cerebellum reference) averaged over caudate and putamen (Terry-Lorenzo 2025 Eq. 1). In vitro monkey plasma fraction unbound 0.59 (equilibrium dialysis); NBI-750142 Ki to monkey VMAT2 6.1 ng/mL (Table 1)."
  )

  ini({
    # Terry-Lorenzo 2025 Results 'Non-human primate NBI-750142 PET study',
    # Figure 1d-e and Table 1; Eq. 2 (simplified Emax).
    fu <- fixed(0.59); label("Fraction unbound of NBI-750142 in monkey plasma (fraction)") # Results 'fraction unbound in plasma (fu_p) value of 0.59'; Fig. 1 'Fu_p = 0.59'; in vitro measurement held fixed
    lec50 <- log(6.7); label("Unbound plasma NBI-750142 concentration giving 50 percent VMAT2 occupancy (ng/mL)") # Results 'free EC50 of 6.7 ng/mL'; Fig. 1e; Table 1 NBI-750142 NHP EC50 = 6.7 (total EC50 = 11 ng/mL, Fig. 1d)
  })

  model({
    ec50 <- exp(lec50)

    # Unbound concentration: total Cave multiplied by fu_p (Figure 1 legend).
    Cc_unbound <- fu * CAV

    # Eq. 2: %TO = [Drug] / ([Drug] + EC50), expressed in percent.
    ro <- 100 * Cc_unbound / (Cc_unbound + ec50)
  })
}
