Gardiner_2016_AZ1_rat <- function() {
  description <- paste(
    "Preclinical (rat). One-compartment oral PK driving an indirect-response",
    "(turnover) model for neutrophil serine protease (NSP) activity in rat",
    "blood under inhibition of dipeptidyl peptidase 1 (DPP1) by the AstraZeneca",
    "tool compound AZ1 (Gardiner 2016). DPP1 inhibition lowers the first-order",
    "production of NSP activity; the first-order loss rate constant kout was the",
    "only parameter estimated, from the onset study, and corresponds to a",
    "neutrophil turnover of about 5.8 days. PK (CL, Vss, F) and the",
    "protein-binding-corrected DPP1 IC50 were fixed from non-compartmental",
    "and in vitro data. PK is parameterised per kg of body weight."
  )
  reference <- paste(
    "Gardiner P, Wikell C, Clifton S, Shearer J, Benjamin A, Peters SA.",
    "Neutrophil maturation rate determines the effects of dipeptidyl peptidase 1",
    "inhibition on neutrophil serine protease activity.",
    "Br J Pharmacol. 2016;173(15):2390-2401. doi:10.1111/bph.13515"
  )
  vignette <- "Gardiner_2016_DPP1_NSP"
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")

  # The NSP-activity turnover state `nsp` is a paper-mechanistic PD readout
  # (percent of baseline activity), not one of the canonical PK compartments.
  paper_specific_compartments <- c("nsp")

  compartmentData <- list(
    depot = list(
      analyte = "AZ1",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "AZ1",
      units = "umol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    # Normalized percent of baseline NSP (neutrophil elastase / proteinase 3)
    # activity, measured in rat blood in the onset study; a PD construct rather
    # than a drug amount, so units are NA (cf. Ahn 2014 pth/ca turnover states).
    nsp = list(
      analyte = "neutrophil serine protease activity (NE/PR3), rat blood",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 8L,
    disease_state = "naive (healthy)",
    weight_range = "200-400 g",
    dose_range = "3.6 mg/kg PO AM + 10.7 mg/kg PO 8 h later, for 1-14 days (onset studies)",
    notes = paste(
      "Onset studies 1 and 2 (AZ1, oral twice daily). NSP activity measured in",
      "blood cell lysates and bone marrow; blood (onset 2) was used for the",
      "indirect-response fit. kout 95% CI 0.0060-0.0083 1/h (Gardiner 2016 Table 2)."
    )
  )

  ini({
    # Absorption rate constant is not reported; set to reproduce the single-dose
    # AZ1 PK profile in Figure 3a (Tmax ~3 h) given the fixed CL/Vss below. The
    # slow (days) neutrophil-turnover PD is essentially insensitive to ka.
    lka <- fixed(log(0.9))
    label("Absorption rate constant, ka; figure-derived from Fig 3a (1/h)")

    # Structural PK fixed from rat non-compartmental analysis (Table 2); kept
    # fixed during the indirect-response fit (Gardiner 2016 Methods). CL is read
    # per kg (L/h/kg): Table 2 prints 'L/h' but Vss is in 'L/kg', and the per-kg
    # reading (kel = CL/Vss = 0.071 1/h) is the one that reproduces the sustained
    # exposure and the NSP time course; absolute CL of 0.4 L/h for a 250 g rat is
    # an implausible 1.6 L/h/kg.
    lcl <- fixed(log(0.4))
    label("Clearance, CL (L/h/kg)") # Gardiner 2016 Table 2 (AZ1 rat CL 0.4; read per kg)
    lvc <- fixed(log(5.6))
    label("Central volume, Vc (L/kg)") # Gardiner 2016 Table 2 (AZ1 rat Vss 5.6 L/kg)
    lfdepot <- fixed(log(0.80))
    label("Oral bioavailability, F (fraction)") # Gardiner 2016 Table 2 (AZ1 rat F 80%)

    # In vitro DPP1 potency, corrected for plasma protein binding (Table 2).
    lic50 <- fixed(log(0.14))
    label("DPP1 IC50, PPB-corrected (umol/L)") # Gardiner 2016 Table 2 (AZ1 IC50 0.14 uM)

    # The single estimated parameter: first-order loss of NSP activity.
    lkout <- log(0.0072)
    label("First-order loss rate constant of NSP activity, kout (1/h)") # Gardiner 2016 Table 2 (AZ1 kout 0.0072 1/h, 95% CI 0.0060-0.0083)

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

    # AZ1 plasma concentration (umol/L) driving DPP1 inhibition.
    Cc <- central / vc
    # Fraction of DPP1 inhibited, Cc/(IC50+Cc) (Fig 3b right axis).
    dpp1_inhib <- Cc / (ic50 + Cc)
    # Indirect response (Gardiner 2016 Eq 1-2): DPP1 inhibition reduces the
    # first-order production of NSP activity. The uninhibited fraction driving
    # production is I(C) = 1 - Cc/(IC50+Cc) = IC50/(IC50+Cc).
    d/dt(nsp) <- kin * (ic50 / (ic50 + Cc)) - kout * nsp
    nsp(0) <- rbase
  })
}
