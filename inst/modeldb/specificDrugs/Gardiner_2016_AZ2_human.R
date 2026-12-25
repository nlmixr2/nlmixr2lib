Gardiner_2016_AZ2_human <- function() {
  description <- paste(
    "One-compartment oral PK driving an indirect-response (turnover) model for",
    "human neutrophil serine protease (NSP) activity under inhibition of",
    "dipeptidyl peptidase 1 (DPP1) by the AstraZeneca tool compound AZ2",
    "(Gardiner 2016, human projection). All parameters are fixed inputs: PK",
    "(CL, Vss, F) predicted from in vitro / preclinical scaling, the",
    "protein-binding-corrected DPP1 IC50 from in vitro potency, and the",
    "first-order loss rate constant kout calculated from a human neutrophil",
    "turnover of 6.6 days. Used to predict the delayed onset (maximum ~75% NSP",
    "reduction by ~20 days), the small effect of a missed dose, and the gradual",
    "recovery after stopping treatment."
  )
  reference <- paste(
    "Gardiner P, Wikell C, Clifton S, Shearer J, Benjamin A, Peters SA.",
    "Neutrophil maturation rate determines the effects of dipeptidyl peptidase 1",
    "inhibition on neutrophil serine protease activity.",
    "Br J Pharmacol. 2016;173(15):2390-2401. doi:10.1111/bph.13515"
  )
  vignette <- "Gardiner_2016_DPP1_NSP"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # The NSP-activity turnover state `nsp` is a paper-mechanistic PD readout
  # (percent of baseline activity), not one of the canonical PK compartments.
  paper_specific_compartments <- c("nsp")

  compartmentData <- list(
    depot = list(
      analyte = "AZ2",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "AZ2",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    # Normalized percent of baseline NSP activity (human projection); a PD
    # construct rather than a drug amount, so units are NA.
    nsp = list(
      analyte = "neutrophil serine protease activity (human projection)",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (simulated projection)",
    disease_state = "healthy (predicted)",
    weight_median = "70 kg (reference)",
    dose_range = "once-daily oral, dose predicted to give steady-state average concentration = 3 x IC50 (DPP1 inhibition ~75%)",
    notes = paste(
      "Human PK predicted from in vitro and preclinical data (Gardiner 2016",
      "Methods, Table 2). kout calculated from a human neutrophil turnover of",
      "6.6 days (Dancey et al. 1976). This is a simulation/projection model,",
      "not a fit to human data."
    )
  )

  ini({
    # Absorption rate constant is not reported; set to a value giving Tmax ~3 h
    # for the once-daily human profile in Figure 5 given the fixed CL/Vss below.
    # The slow (weeks) neutrophil-turnover PD is essentially insensitive to ka.
    lka <- fixed(log(1.19))
    label("Absorption rate constant, ka; assumed (1/h)")

    # Predicted human PK (Table 2); all inputs are fixed (no human data fit).
    lcl <- fixed(log(3.4))
    label("Clearance, CL (L/h)") # Gardiner 2016 Table 2 (AZ2 human CL 3.4 L/h)
    # Vss 1.3 L/kg x 70 kg reference body weight = 91 L (absolute).
    lvc <- fixed(log(91))
    label("Central volume, Vc (L)") # Gardiner 2016 Table 2 (AZ2 human Vss 1.3 L/kg)
    lfdepot <- fixed(log(0.96))
    label("Oral bioavailability, F (fraction)") # Gardiner 2016 Table 2 (AZ2 human F 96%)

    # In vitro DPP1 potency, corrected for plasma protein binding (Table 2).
    lic50 <- fixed(log(0.044))
    label("DPP1 IC50, PPB-corrected (umol/L)") # Gardiner 2016 Table 2 (AZ2 human IC50 0.044 uM)

    # Calculated from human neutrophil turnover (6.6 days), not estimated.
    lkout <- fixed(log(0.0069))
    label("First-order loss rate constant of NSP activity, kout (1/h)") # Gardiner 2016 Table 2 (AZ2 human kout 0.0069 1/h, from 6.6 day turnover)

    # Baseline NSP activity assumed 100% (Gardiner 2016 Methods, R0 = kin/kout).
    lrbase <- fixed(log(100))
    label("Baseline NSP activity, R0 (%)") # Gardiner 2016 Methods ('base response R0 assumed to be 100%')
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ic50 <- exp(lic50)
    kout <- exp(lkout)
    rbase <- exp(lrbase)
    # Zero-order production anchored to the baseline: R0 = kin/kout (Eq 1).
    kin <- kout * rbase
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # AZ2 plasma concentration (umol/L) driving DPP1 inhibition.
    Cc <- central / vc
    # Fraction of DPP1 inhibited, Cc/(IC50+Cc) (Fig 5 right axes).
    dpp1_inhib <- Cc / (ic50 + Cc)
    # Indirect response (Gardiner 2016 Eq 1-2): DPP1 inhibition reduces the
    # first-order production of NSP activity. The uninhibited fraction driving
    # production is I(C) = 1 - Cc/(IC50+Cc) = IC50/(IC50+Cc).
    d/dt(nsp) <- kin * (ic50 / (ic50 + Cc)) - kout * nsp
    nsp(0) <- rbase
  })
}
