Franken_2026_guanabenz <- function() {
  description <- paste(
    "Pediatric population pharmacokinetic model for oral guanabenz in children",
    "with vanishing white matter (VWM), re-estimated from a phase 1/2 trial.",
    "One-compartment disposition with first-order absorption and no lag time;",
    "apparent oral clearance and central volume are allometrically scaled on",
    "body weight (estimated exponents, reference 15 kg). A brain-tissue",
    "concentration state is appended as a partitioned effect compartment that",
    "equilibrates at first-order rate ke0 (KPT) towards ratio_brain_central",
    "(RPT) times the plasma concentration; its two parameters were not fitted",
    "to human brain data (unmeasurable) but extrapolated from the rat model",
    "with a brain-mass correction, so brain predictions are illustrative. The",
    "clinical data are venous plasma plus dried-blood-spot samples; only the",
    "venous proportional residual error is carried here."
  )
  reference <- paste(
    "Franken L, van Lieshout B, Eugenio J, Verbeek R, Voermans M,",
    "van den Berg E, Bet P, Mathot R, van der Laan D, Abbink TEM,",
    "van der Knaap MS, Bartelink I.",
    "Pediatric pharmacokinetics and pharmacodynamics of guanabenz for the",
    "treatment of vanishing white matter.",
    "Sci Rep. 2026;16:... doi:10.1038/s41598-026-47959-9.",
    "Structural equations from supplementary Eqs. 6-8; final-model parameter",
    "estimates from Table 1 (column 'Final model').",
    sep = " "
  )
  vignette <- "Franken_2026_guanabenz"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Doses are in mg and volumes in L, so `central` holds mg and the derived Cc
  # is mg/L. The paper reports observed plasma concentrations in ug/L, which is
  # 1000 * Cc. `brain` is a CONCENTRATION state (mg/L), the same exception the
  # Ojara_2024_lamivudine breast-milk effect compartment makes: supplementary
  # Eq. 8 defines dT/dt = KPT*(RPT*CP - Cb) directly in concentration, so no
  # brain volume enters the model. verified = TRUE: analyte and specimen read
  # off the supplementary model equations (Eqs. 6-8) and Table 1.
  compartmentData <- list(
    depot = list(analyte = "guanabenz", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "guanabenz", units = "mg", specimen = "plasma", verified = TRUE),
    brain = list(analyte = "guanabenz", units = "mg/L", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on apparent clearance and central volume with an",
        "estimated exponent each, centred on the 15 kg reference child the",
        "paper tabulates (Table 1, note: 'The children estimates are for a",
        "child of 3 years (15 kg)'). Cohort median (range) 20 kg (10.8-49.1)",
        "at inclusion (Table 2)."
      ),
      source_name = "Body weight (kg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32,
    n_studies = 1,
    age_range = "2.4-12.9 years",
    age_median = "5.5 years",
    weight_range = "10.8-49.1 kg",
    weight_median = "20 kg",
    sex_female_pct = 37.5,
    disease_state = paste(
      "Children with DNA-confirmed vanishing white matter (VWM) leukodystrophy,",
      "onset <= 6 years and disease duration <= 8 years, in an open-label",
      "single-centre phase 1/2 study (EudraCT 2017-001438-25)."
    ),
    dose_range = paste(
      "Oral guanabenz once daily (or twice daily if better tolerated), titrated",
      "upward from ~0.15-0.5 mg/kg; year-one highest tolerated doses 1.04-1.68",
      "mg/kg (median 1.32 mg/kg)."
    ),
    regions = "Netherlands (Amsterdam University Medical Center).",
    notes = paste(
      "32 participants at the time of analysis, 20 male / 12 female; 10 had",
      "one-year follow-up PK sampling. Venous PK days sampled pre-dose and 1,",
      "2, 3, 5, 6, 8 and 12 h post-dose; dried blood spots sampled pre-dose and",
      "2-3 h post-dose annually plus 3-monthly troughs. Analysed with NONMEM",
      "7.4.2 (FOCE-I). 466 analysable concentrations (venous + DBS)."
    )
  )

  ini({
    # Structural parameters, Table 1 column 'Final model'. CL and Vd are
    # APPARENT oral values (CL/F, V/F): the study has no intravenous arm and the
    # supplementary child model (Eqs. 6-7) delivers the whole dose to the
    # absorption compartment with no bioavailability term, so F is implicitly 1.
    # Table 1 tabulates CL and Vd per kg for the 15 kg reference child, so the
    # total values are 7 * 15 = 105 L/h and 54.9 * 15 = 823.5 L (confirmed
    # against the supplementary Table S1 translational AUC predictions, where
    # the adult-extrapolated per-kg CL of 16.2 reproduces plasma AUC = 62.26
    # ug*h/L at 1 mg/kg in a 15 kg child only when multiplied by 15).
    lcl <- log(105); label("Apparent oral clearance CL/F at 15 kg (L/h)")                      # Table 1 final: Cl 7 L/h/kg (20.9% RSE) * 15 kg = 105 L/h
    lvc <- log(823.5); label("Apparent central volume Vc/F at 15 kg (L)")                      # Table 1 final: Vd 54.9 L/kg (19.9% RSE) * 15 kg = 823.5 L
    lka <- log(1.16); label("First-order absorption rate constant ka (1/h)")                   # Table 1 final: KA 1.16 /h (39.7% RSE)

    # Allometric weight exponents, ESTIMATED (reported with RSE, so not fixed at
    # the canonical 0.75/1), centred on the 15 kg reference child.
    e_wt_cl <- 0.764; label("Allometric exponent on CL (unitless)")                            # Table 1 final: WT on CL 0.764 (16% RSE)
    e_wt_vc <- 1.02; label("Allometric exponent on Vc (unitless)")                             # Table 1 final: WT on Vd 1.02 (12% RSE)

    # Brain-tissue partition (supplementary Eq. 8). Both are marked 'd' in
    # Table 1 (extrapolated from the rat model and brain-mass corrected, NOT
    # fitted to human data, which cannot be sampled), so they are fixed() here
    # and the brain output is an illustrative prediction only.
    lke0 <- fixed(log(14.1)); label("Plasma-to-brain equilibration rate KPT, extrapolated from rat (1/h)")     # Table 1 final: KPT 14.1 (extrapolated 'd')
    lratio_brain_central <- fixed(log(140.03)); label("Brain:plasma concentration ratio RPT, extrapolated from rat (unitless)") # Table 1 final: RPT 140.03 (extrapolated 'd')

    # Interindividual variability. Table 1 reports CV%; the supplementary Eq. 10
    # defines CV% = sqrt(exp(omega^2) - 1), so omega^2 = log(CV%^2 + 1).
    #   CL 38.2% -> log(0.382^2 + 1) = 0.1362
    #   Vd 43.8% -> log(0.438^2 + 1) = 0.1755
    #   Ka 78.7% -> log(0.787^2 + 1) = 0.4820
    # Reported diagonal (no correlations in the final-model column).
    etalcl ~ 0.1362; label("IIV on CL (var)")                                                  # Table 1 final: CV% CL 38.2 (23% RSE)[9]
    etalvc ~ 0.1755; label("IIV on Vc (var)")                                                  # Table 1 final: CV% Vd 43.8 (24% RSE)[11]
    etalka ~ 0.4820; label("IIV on ka (var)")                                                  # Table 1 final: CV% Ka 78.7 (39% RSE)[30]

    # Residual error. Proportional error model for venous plasma; the DBS
    # samples carried a separate, larger proportional error (48%) and a
    # sampling-type correction that Table 1 does not fully parameterise, so only
    # the venous error is modelled here (see the vignette Errata).
    propSd <- 0.32; label("Proportional residual error, venous plasma (fraction)")             # Table 1 final: CV% prop. error venous 32 (14% RSE)[6]
  })

  model({
    # 1. Individual parameters with allometric weight scaling (reference 15 kg).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 15)^e_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 15)^e_wt_vc
    ke0 <- exp(lke0)
    ratio_brain_central <- exp(lratio_brain_central)

    # 2. Micro-constant.
    kel <- cl / vc

    # 3. ODE system (supplementary Eqs. 6-7): depot empties by first-order
    # absorption with no lag; one-compartment plasma disposition.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    # 4. Brain-tissue partitioned effect compartment (supplementary Eq. 8):
    #   dCb/dt = KPT * (RPT * CP - Cb)
    # `brain` is a CONCENTRATION state, so no brain volume appears. At
    # equilibrium the brain:plasma concentration ratio equals RPT (~140), which
    # reproduces the supplementary Table S1 brain/plasma AUC ratio.
    d/dt(brain) <- ke0 * (ratio_brain_central * Cc - brain)

    # 5. Observations and residual error. Only plasma is fitted; Cbrain is a
    # prediction with no residual.
    Cbrain <- brain
    Cc ~ prop(propSd)
  })
}
