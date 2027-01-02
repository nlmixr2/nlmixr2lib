Prunella_2026_amikacin_neonatal_qsp <- function() {
  description <- paste(
    "QSP + PBPK. Human (neonate). Prunella 2026 multiscale digital-twin model",
    "coupling a four-compartment perfusion-limited PBPK model of intravenous",
    "amikacin (heart, kidneys, remainder tissues, serum blood) to an",
    "eco-evolutionary pharmacodynamic module describing competition between",
    "drug-susceptible (ns) and drug-resistant (nr) bacterial subpopulations",
    "under antibiotic pressure. A continuous adaptive resistance trait (utrait)",
    "evolves along the fitness gradient (Darwinian dynamics), raising the",
    "effective EC50 of the resistant strain as resistance accrues against a",
    "metabolic growth cost. The serum amikacin concentration drives bacterial",
    "killing and the selective pressure, linking PK to adaptive resistance.",
    "Eight ODE states; deterministic (no IIV, no residual error reported).",
    "Parameterized for the representative extremely-preterm neonate of Fig. 2b",
    "(female, GA 25 wk, PNA 4 d, body weight 0.79 kg); physiology (cardiac",
    "output, renal clearance, volumes) reconstructed from the authors'",
    "deposited code for that neonate. The PBPK structure follows the",
    "paper's Fig. 11 perfusion equations; see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Prunella M, Romano C, Borri A, Altini N, Di Benedetto MD, Annaert P,",
    "Allegaert K, Smits A, Bevilacqua V (2026). Evolutionary digital twin",
    "framework for optimal aminoglycoside dosing in neonates with suspected",
    "sepsis. NPJ Digit Med. doi:10.1038/s41746-026-02558-w. PMCID: PMC13168521.",
    "PD and eco-evolutionary equations from Results Eqs. 1-3 and Table 1;",
    "PBPK equations and compartment volume/flow fractions from Methods and",
    "Fig. 11; representative calibrated PD parameters from the Fig. 2b caption;",
    "fixed structural constants, partition coefficients, carrying capacity,",
    "inter-strain competition and the initial inoculum from the authors'",
    "deposited MATLAB/SimBiology code (github.com/Michi354/EDT).",
    sep = " "
  )
  vignette <- "Prunella_2026_amikacin_neonatal_qsp"

  # central (serum blood amikacin, amount) is the one canonical compartment.
  # The three PBPK tissue compartments and the three eco-evolutionary PD states
  # have no canonical compartment role; they are the paper's mechanistic
  # species and keep the paper's names in lower-case form.
  paper_specific_compartments <- c(
    "heart",
    "kidney",
    "remainder",
    "ns",
    "nr",
    "utrait"
  )
  paper_specific_parameters <- c(
    "coef_competition_resistant_on_susceptible",
    "coef_competition_susceptible_on_resistant",
    "coef_resistance_cost",
    "ec50r0",
    "ec50s0",
    "k_evolution_utrait",
    "coef_ec50_utrait"
  )

  units <- list(
    time = "h",
    dosing = "mg (amikacin, intravenous; the weight-based dose [mg/kg] * current body weight enters the serum blood compartment as a 1-h zero-order infusion)",
    concentration = "mg/L (serum amikacin, Cc); bacterial states ns and nr in CFU/mL; utrait dimensionless"
  )

  covariateData <- list()

  # What each ODE state holds. The three tissue PBPK states are amikacin
  # amounts whose concentrations (Ch, Ck, Cr) are state/volume; central is the
  # serum amount and Cc = central/Vb is the observed serum concentration. The
  # two bacterial states are absolute colony counts (CFU/mL) and utrait is the
  # dimensionless adaptive resistance trait of the resistant strain.
  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "serum", verified = TRUE),
    heart = list(analyte = "amikacin", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "amikacin", units = "mg", specimen = "tissue", verified = TRUE),
    remainder = list(analyte = "amikacin", units = "mg", specimen = "tissue", verified = TRUE),
    ns = list(analyte = "drug-susceptible bacteria", units = "CFU/mL", specimen = "whole blood", verified = TRUE),
    nr = list(analyte = "drug-resistant bacteria", units = "CFU/mL", specimen = "whole blood", verified = TRUE),
    utrait = list(
      analyte = "resistant-strain adaptive resistance trait",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (neonate)",
    n_subjects = 1634L,
    disease_state = paste(
      "Neonates with suspected sepsis or severe infection admitted to a NICU.",
      "The framework was calibrated on 1634 neonates across three cohorts",
      "(AMICREA-CI, AMICREA-TH, CREA-AKITH) spanning extremely preterm to term,",
      "with and without acute kidney injury, perinatal asphyxia / therapeutic",
      "hypothermia, and inotrope / ibuprofen co-administration. The packaged",
      "model is parameterized for the single representative extremely-preterm",
      "neonate of Fig. 2b.",
      sep = " "
    ),
    age_range = "gestational age 24-42 weeks; postnatal age 0-28 days (representative neonate: GA 25 weeks, PNA 4 days)",
    weight_range = "current weight 0.385-4.65 kg across the AMICREA-CI cohort (representative neonate: 0.79 kg)",
    sex_female_pct = NA_real_,
    dose_range = "amikacin 10-25 mg/kg intravenous, 1-h infusion (representative Fig. 2b regimen: 16 mg/kg every 48 h)",
    notes = paste(
      "The full framework adds a long short-term memory neural network for",
      "serum-creatinine-derived eGFR and a nonlinear optimal-control / model",
      "predictive-control dosing optimizer; neither is a dynamical model and",
      "neither is packaged here. The packaged artifact is the coupled",
      "PBPK-PD ODE system only. For the representative neonate the per-neonate",
      "physiology (cardiac output, renal clearance, organ volumes, partition",
      "coefficients) is reconstructed from the deposited code's deterministic",
      "height / BSA (Haycock) / hemodynamic / Schwartz-eGFR formulas evaluated",
      "at the Fig. 2b covariates; see the vignette Assumptions and deviations.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # TIME IS IN HOURS. The PBPK layer (flows L/h, clearance L/h, 1-h
    # infusion) is on an hourly clock. The eco-evolutionary PD rates
    # (emax, rs, rr, kdeath, sigma) are LABELLED 1/day in Table 1 but the
    # authors' deposited code integrates the coupled system in hours and
    # applies these numeric values directly on that hourly clock (a 1/day
    # reading gives biologically implausible bacterial doubling times and
    # does not reproduce the published kill-regrowth curves). They are
    # therefore carried here as 1/h, matching the code that was run. See
    # the vignette Errata.
    #
    # Everything is fixed(): this is a deterministic single-neonate
    # reproduction, not an estimation. No parameter is fitted here.
    # =====================================================================

    # --- Eco-evolutionary PD parameters: representative Fig. 2b neonate ---
    ec50s0 <- fixed(7.85)  ; label("Baseline EC50 of the susceptible strain (mg/L)")   # Fig. 2b caption EC50S0 = 7.85; Table 1 range [6, 40] mg/L
    ec50r0 <- fixed(8.23)  ; label("Baseline EC50 of the resistant strain (mg/L)")      # Fig. 2b caption EC50R0 = 8.23; Table 1 range [6, 40] mg/L
    emax   <- fixed(2.73)  ; label("Maximum drug-induced bacterial kill rate (1/h)")    # Fig. 2b caption Emax = 2.73; Table 1 range [1.0, 10.0], labelled 1/day
    coef_resistance_cost   <- fixed(0.16)  ; label("Metabolic cost of the resistance trait (unitless)") # Fig. 2b caption c = 0.16; Table 1 range [0.02, 0.6]
    kgrow_susceptible     <- fixed(1.45)  ; label("Intrinsic growth rate of susceptible strain (1/h)") # Fig. 2b caption rS = 1.45; Table 1 range [0.4, 1.5], labelled 1/day
    kgrow_resistant     <- fixed(0.67)  ; label("Intrinsic growth rate of resistant strain (1/h)")   # Fig. 2b caption rR = 0.67; Table 1 range [0.1, 0.7], labelled 1/day
    coef_ec50_utrait     <- fixed(0.87)  ; label("Pharmacodynamic sensitivity of EC50 to trait (unitless)") # Fig. 2b caption ku = 0.87; Table 1 range [0.2, 1.0]
    k_evolution_utrait  <- fixed(0.29)  ; label("Evolutionary rate of the resistance trait (1/h)")   # Fig. 2b caption sigma = 0.29; Table 1 range [0.05, 0.3], labelled 1/day
    kdeath <- fixed(0.14)  ; label("Natural death rate of both strains (1/h)")          # Fig. 2b caption d = 0.14; Table 1 range [0.05, 0.18], labelled 1/day; named kdeath (not 'd') to avoid the d/dt() parser

    # --- Fixed structural eco-evolutionary constants (deposited code) ----
    coef_competition_resistant_on_susceptible  <- fixed(0.5)    ; label("Inter-strain competition, resistant on susceptible (unitless)") # code default aRS = 0.5 (intra-strain aSS = aRR = 1, Results)
    coef_competition_susceptible_on_resistant  <- fixed(0.5)    ; label("Inter-strain competition, susceptible on resistant (unitless)") # code default aSR = 0.5
    popmax_bacteria <- fixed(2.32e9) ; label("Bacterial carrying capacity (CFU/mL)")                          # code default K = 2.32e9
    fu   <- fixed(1)      ; label("Free fraction of amikacin driving the PD (unitless)")           # Results Eqs. 1-2 and Fig. 11 use total Cb (fu = 1); the deposited code exposes an optional fu = 0.9 free-fraction scaling (amikacin is minimally protein-bound). See Errata.

    # --- PBPK physiology: representative Fig. 2b neonate (deposited code) -
    #     BW, CO, CL and Vdss are the per-neonate quantities; the volume,
    #     flow and partition fractions below are structural constants.
    bw   <- fixed(0.79)    ; label("Current body weight (kg)")                      # Fig. 2b caption BW = 0.79 kg
    qc   <- fixed(17.871)  ; label("Cardiac output (L/h)")                          # reconstructed from code: HR 155 bpm * SV_index 22.3 mL/m2 * BSA 0.0862 m2 / 1000 * 60 (computeHemodynamicParamsRow.m, mean, GA 25 / PNA 4 / female)
    cl   <- fixed(0.037)   ; label("Renal clearance of amikacin (L/h)")             # reconstructed from code Schwartz eGFR = 0.33 * Ht 33.7 cm / sCr 0.9 mg/dL, CL = eGFR * BSA/1.73 (representative early-preterm sCr; see Errata)
    vss_target <- fixed(0.32706) ; label("Target apparent volume of distribution (L)")    # code pickVdPerKg: 0.414 L/kg for GA <= 28 & PNA < 7; Vd = 0.414 * 0.79 kg (Hughes 2017)
    pc_heart   <- fixed(0.25)    ; label("Heart-to-blood partition coefficient (unitless)")  # deposited code PartitionCoefficientHearth default 0.25 (runProject.m); negligible effect on serum Cc because Pr is recalibrated to Vdss (Errata)
    pc_kidney   <- fixed(0.30)    ; label("Kidney-to-blood partition coefficient (unitless)") # deposited code PartitionCoefficientKidney default 0.30 (runProject.m)
  })

  model({
    # ===================================================================
    # 1. PBPK physiology derived from the representative neonate.
    #    Volume fractions (Methods): serum blood Vb = 0.106 * CW for
    #    preterm (GA < 37; 0.080 for term), heart 0.7% CW, kidney 1.0% CW,
    #    remainder = CW - Vheart - Vkidney (deposited code build_phys).
    #    Flow fractions of cardiac output (Methods): heart 5%, kidney 20%,
    #    remainder 75%.
    # ===================================================================
    Vb <- bw * 0.106
    Vh <- 0.007 * bw
    Vk <- 0.010 * bw
    Vr <- bw - Vh - Vk
    Qh <- 0.05 * qc
    Qk <- 0.20 * qc
    Qr <- 0.75 * qc

    # Remainder partition coefficient fit to reproduce the apparent volume
    # of distribution (Methods): Pr = max((Vdss - Vb - Ph*Vh - Pk*Vk)/Vr,
    # 0.05). The 0.05 floor is inactive for this neonate (Pr ~ 0.31).
    Pr <- (vss_target - Vb - pc_heart * Vh - pc_kidney * Vk) / Vr

    # Concentrations from amounts.
    Cb <- central / Vb
    Ch <- heart / Vh
    Ck <- kidney / Vk
    Cr <- remainder / Vr

    # Free amikacin driving the PD and the resistant effective EC50.
    Cf  <- fu * Cb
    ECr <- ec50r0 * exp(coef_ec50_utrait * utrait)

    # ===================================================================
    # 2. Four-compartment perfusion-limited PBPK (paper Fig. 11). States
    #    are amounts; the dose is a 1-h zero-order infusion into central.
    #    Renal elimination is a first-order loss CL*Cb from serum.
    # ===================================================================
    d/dt(central)   <- -Qh * Cb + Qh * Ch / pc_heart - Qk * Cb + Qk * Ck / pc_kidney -
      Qr * Cb + Qr * Cr / Pr - cl * Cb
    d/dt(heart)     <- Qh * Cb - Qh * Ch / pc_heart
    d/dt(kidney)    <- Qk * Cb - Qk * Ck / pc_kidney
    d/dt(remainder) <- Qr * Cb - Qr * Cr / Pr

    # ===================================================================
    # 3. Eco-evolutionary PD (paper Results Eqs. 1-3). The resistant trait
    #    evolves along the fitness gradient; susceptible and resistant
    #    strains grow logistically with inter-strain competition and are
    #    killed by a saturable (Emax) amikacin effect, the resistant strain
    #    against its trait-raised effective EC50 (ECr) and a growth cost.
    # ===================================================================
    d/dt(utrait) <- k_evolution_utrait * (
      -kgrow_resistant * coef_resistance_cost * exp(-coef_resistance_cost * utrait) * (1 - (nr + coef_competition_resistant_on_susceptible * ns) / popmax_bacteria) +
        emax * Cf * ec50r0 * coef_ec50_utrait * exp(coef_ec50_utrait * utrait) / ((ECr + Cf)^2)
    )
    d/dt(ns) <- (kgrow_susceptible * (1 - (ns + coef_competition_susceptible_on_resistant * nr) / popmax_bacteria) -
      emax * Cf / (ec50s0 + Cf) - kdeath) * ns
    d/dt(nr) <- (kgrow_resistant * exp(-coef_resistance_cost * utrait) * (1 - (nr + coef_competition_resistant_on_susceptible * ns) / popmax_bacteria) -
      emax * Cf / (ECr + Cf) - kdeath) * nr

    # ===================================================================
    # 4. Initial conditions (deposited code). The bacterial inoculum totals
    #    ~5e5 CFU/mL (neonatal time-kill data, Mohamed 2012); the trait and
    #    all amikacin amounts start at zero (rxode2 default).
    # ===================================================================
    ns(0) <- 4.1967e5
    nr(0) <- 125901

    # Observed serum amikacin concentration and the total bacterial burden.
    Cc <- central / Vb
    Ntot <- ns + nr

    # No residual-error and no IIV model. Prunella 2026 reports neither: the
    # PD parameters were identified by constrained (behavior-driven)
    # calibration, not likelihood estimation, and the PBPK layer is a
    # physiologically scaled deterministic model validated by fold-error
    # metrics (AFE / MAE), not a fitted residual-error model.
  })
}
