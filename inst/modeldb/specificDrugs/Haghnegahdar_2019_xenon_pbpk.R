Haghnegahdar_2019_xenon_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-limited, closed-loop) with a TRANSIT",
    "absorption-delay chain. Human (70 kg adult). Inhaled anesthetic",
    "pharmacokinetics of XENON. This is the systemic-translocation (PBPK)",
    "layer of a hybrid CFD-PBPK model: the 3-D computational-fluid-dynamics",
    "airway layer (mouth to generation 6) that supplies breath-resolved lung",
    "uptake is not expressible as ODEs and is not packaged; the standalone",
    "PBPK layer packaged here is the one the authors validated on its own",
    "against continuous-inhalation human and pig blood data (Figs. 3-4). The",
    "whole-body structure follows Katz 2015 (the stated parameter source):",
    "the gas is driven by an inhaled molar concentration from the ideal gas",
    "law (Eq. 2 of Katz 2015); arterial blood leaving the lung is an",
    "algebraic function of the inhaled gas and mixed-venous return with a 10%",
    "pulmonary shunt and 90/10 exhaled-gas mixing (Eq. 14); each of the seven",
    "tissues (richly- and poorly-perfused fat, liver, richly- and",
    "poorly-perfused tissue, muscle, brain) is a perfusion-limited",
    "compartment in instantaneous blood:tissue equilibrium set by its",
    "partition coefficient (Eqs. 8-9). Haghnegahdar 2019 adds two serial",
    "TRANSIT compartments (epithelial and subepithelial layers, Eq. 13) that",
    "delay the inhaled-gas uptake and damp the tidal discharge into the",
    "systemic regions, and revises the liver/tissue/muscle/brain partition",
    "coefficients. Deterministic: no between-subject variability and no",
    "residual error are reported.",
    sep = " "
  )
  reference <- paste(
    "Haghnegahdar A, Zhao J, Feng Y. Development of a hybrid CFD-PBPK model",
    "to predict the transport of xenon gas around a human respiratory system",
    "to systemic regions. Heliyon. 2019;5(4):e01461.",
    "doi:10.1016/j.heliyon.2019.e01461. PMCID: PMC6460377. Structural",
    "equations: Eqs. 8-9 (perfusion-limited tissue ODE and mixed-venous",
    "return), Eq. 13 (TRANSIT absorption chain), Eq. 14 (arterial-blood lung",
    "mass balance). Physiological parameters (organ volumes and flows,",
    "cardiac output, alveolar ventilation, blood:gas partition coefficient):",
    "Table 1, obtained from Katz et al. 2015 (Med Gas Res 5:8,",
    "doi:10.1186/s13618-015-0029-z). Revised tissue partition coefficients",
    "and the optimized TRANSIT parameters (n = 2, ktr = 2.7): Table 1 and",
    "Section 2.4.6 / Fig. 3. The TRANSIT model follows Savic et al. 2007",
    "(J Pharmacokinet Pharmacodyn 34:711, doi:10.1007/s10928-007-9066-0).",
    "Validation data: Meyer et al. 1981 (Stroke 12:426,",
    "doi:10.1161/01.str.12.4.426; Fig. 3, human) and Nalos et al. 2001",
    "(Br J Anaesth 87:497, doi:10.1093/bja/87.3.497; Fig. 4, micro-pig).",
    sep = " "
  )
  vignette <- "Haghnegahdar_2019_xenon_pbpk"
  paper_specific_parameters <- c(
    "ventilation_alveolar",
    "pct_dose",
    "ptotal",
    "t_exp",
    "tperiod_exposure",
    "vf_brain",
    "vf_fat_poor",
    "vf_fat_rich",
    "vf_liver",
    "vf_muscle",
    "vf_poor_perf",
    "vf_rich_perf"
  )
  units <- list(
    time = "min",
    dosing = paste(
      "No compartment dose: exposure is an inhaled gas volume percent",
      "(pct_dose, default 67% xenon = the clinical MAC used in the paper)",
      "applied as a square wave that is on for t_exp minutes out of every",
      "tau_exp minutes. A single 60-min exposure is the default (tau_exp set",
      "far beyond the simulation horizon). The inhaled gas passes through the",
      "two TRANSIT compartments before reaching the arterial mass balance."
    ),
    concentration = paste(
      "mol/L. All tissue states and the arterial/venous outputs are molar",
      "gas concentrations in blood or tissue; the inhaled concentration is",
      "Ptotal/(R*T) * pct/100 (ideal gas law)."
    )
  )

  # Seven perfusion-limited tissue states hold concentration (mol/L), plus two
  # serial TRANSIT compartments that delay the inhaled-gas uptake (Eq. 13:
  # transit1 = epithelium, transit2 = subepithelium). Arterial and mixed-venous
  # blood are algebraic (Eqs. 14, 9), not states.
  compartmentData <- list(
    transit1 = list(
      analyte = "Inhaled xenon in the epithelial absorption-delay compartment",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "Inhaled xenon in the subepithelial absorption-delay compartment",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_rich = list(
      analyte = "Xenon in richly-perfused fat",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_poor = list(
      analyte = "Xenon in poorly-perfused fat",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(
      analyte = "Xenon in liver",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rich_perf = list(
      analyte = "Xenon in richly-perfused tissue (excluding brain)",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    poor_perf = list(
      analyte = "Xenon in poorly-perfused tissue",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    muscle = list(
      analyte = "Xenon in muscle",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    brain = list(
      analyte = "Xenon in brain",
      units = "mol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # The seven tissue states are not canonical PK compartments; declare them so
  # checkModelConventions() treats them as paper-specific mechanistic
  # compartments (same mechanism as Katz_2015_xenon_pbpk). transit1/transit2
  # are canonical TRANSIT-chain names and need no declaration.
  paper_specific_compartments <- c(
    "fat_rich",
    "fat_poor",
    "liver",
    "rich_perf",
    "poor_perf",
    "muscle",
    "brain"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy; generic 70 kg adult reference physiology",
    age_range = "adult",
    weight_range = "70 kg reference",
    dose_range = "67% inhaled xenon (volume percent, the clinical MAC) for the exposure duration; the human validation in Fig. 3 used 35% xenon for 8 min (Meyer et al. 1981)",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK. The CFD airway",
      "layer (mouth to generation 6) that supplies breath-resolved lung uptake",
      "in the full hybrid model is omitted (not ODE-expressible); the packaged",
      "PBPK layer is driven by a continuous inhaled gas concentration, which",
      "is the configuration the authors validated standalone (Figs. 3-4).",
      "Physiological volumes and flows, cardiac output, alveolar ventilation",
      "and the blood:gas partition coefficient are from Katz et al. 2015",
      "Table 1 (the stated source); Table 1 of Haghnegahdar 2019 re-presents",
      "them in absolute units but its organ-volume column is misaligned, so",
      "the volumes here are taken from Katz (see the vignette). Tissue",
      "partition coefficients (liver/tissue/muscle/brain) and the TRANSIT",
      "parameters are Haghnegahdar 2019's own revised values. The blood-pool",
      "volumes (arterial, venous, lung) are not used by the published",
      "equations, which treat blood as being in instantaneous equilibrium."
    )
  )

  ini({
    # =====================================================================
    # Inhaled exposure schedule. The inhaled gas volume percent is a square
    # wave: on for t_exp minutes out of every tau_exp minutes. A single
    # exposure is the default (tau_exp far beyond any horizon).
    # =====================================================================
    pct_dose <- fixed(67)
    label("Inhaled gas volume percent during exposure (%)") # Results '67 % xenon'; 'a MAC that was 67 % of the tidal volume'
    t_exp <- fixed(60)
    label("Exposure on-duration per cycle (min)") # Results 'over a 60-min period' xenon administration
    tperiod_exposure <- fixed(1e9)
    label("Exposure cycle length, default far beyond the single-exposure horizon (min)") # single continuous exposure default

    # =====================================================================
    # Physical constants (ideal gas law). Cinhaled = Ptotal/(R*T) * pct/100.
    # =====================================================================
    ptotal <- fixed(1.01325e5)
    label("Total pressure, 1 atm (Pa)") # Table 2 'Pressure [atm] 1.0'
    gas_constant <- fixed(8314.4621)
    label("Universal gas constant (Pa*L/mol/K)") # ideal gas law constant (Pa.L.mol-1.K-1)
    temp_k <- fixed(310.15)
    label("Airway/body temperature (K)") # Table 2 'Temperature [K] 310.150'

    # =====================================================================
    # Human physiology (Katz 2015 Table 1, the stated source; fractions give
    # the Haghnegahdar Table 1 absolute flows exactly when multiplied by CO).
    # All fixed -- no uncertainty is reported for any physiological value.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Table 1 Body Weight = 70
    qc <- fixed(6.0)
    label("Cardiac output (L/min)") # Table 1 Cardiac Output = 6.00
    ventilation_alveolar <- fixed(4.875)
    label("Alveolar ventilation (L/min)") # Eq. 14 text 'AV is the alveolar ventilation (4.875 L/min)'

    # Perfusion as a fraction of cardiac output. frac * qc reproduces the
    # Haghnegahdar Table 1 absolute blood-flow column (L/min) exactly.
    frac_fat_rich <- fixed(0.04)
    label("Richly-perfused fat perfusion as fraction of cardiac output (unitless)") # Table 1 Fat (Richly Perfused) flow 0.24 = 0.04*6
    frac_fat_poor <- fixed(0.01)
    label("Poorly-perfused fat perfusion as fraction of cardiac output (unitless)") # Table 1 Fat (Poorly Perfused) flow 0.06 = 0.01*6
    frac_liver <- fixed(0.26)
    label("Liver perfusion as fraction of cardiac output (unitless)") # Table 1 Liver flow 1.56 = 0.26*6
    frac_rich_perf <- fixed(0.3303)
    label("Richly-perfused tissue perfusion as fraction of cardiac output (unitless)") # Table 1 Tissue (Richly Perfused) flow 1.98 = 0.3303*6
    frac_poor_perf <- fixed(0.01)
    label("Poorly-perfused tissue perfusion as fraction of cardiac output (unitless)") # Table 1 Tissue (Poorly Perfused) flow 0.06 = 0.01*6
    frac_muscle <- fixed(0.24)
    label("Muscle perfusion as fraction of cardiac output (unitless)") # Table 1 Muscle flow 1.44 = 0.24*6
    frac_brain <- fixed(0.093)
    label("Brain perfusion as fraction of cardiac output (unitless)") # Table 1 Brain flow 0.56 = 0.093*6

    # Tissue volume as a fraction of body weight (Katz 2015 Table 1; density
    # 1 kg/L). Haghnegahdar Table 1's absolute volume column is misaligned
    # (muscle 1.23 L is physiologically impossible), so volumes are taken from
    # the stated Katz source; see the vignette Errata.
    vf_fat_rich <- fixed(0.09)
    label("Richly-perfused fat volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Fat (Richly perfused) = 0.09
    vf_fat_poor <- fixed(0.09)
    label("Poorly-perfused fat volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Fat (Poorly perfused) = 0.09
    vf_liver <- fixed(0.06)
    label("Liver volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Liver = 0.06
    vf_rich_perf <- fixed(0.0624)
    label("Richly-perfused tissue volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Richly perfused tissue = 0.0624
    vf_poor_perf <- fixed(0.24)
    label("Poorly-perfused tissue volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Poorly perfused tissue = 0.24
    vf_muscle <- fixed(0.44)
    label("Muscle volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Muscle = 0.44
    vf_brain <- fixed(0.0176)
    label("Brain volume as fraction of body weight (unitless)") # Katz 2015 Table 1 Brain = 0.0176

    # =====================================================================
    # TRANSIT absorption-delay chain (Eq. 13). The authors optimized two
    # compartments with ktr against the Meyer 1981 human data (Fig. 3,
    # RMSE 5.74 vs 11.09 with no delay). Eq. 13 is a concentration ODE, so
    # ktr is a first-order rate (1/min); the paper's 'L/min' label is a unit
    # typo (see the vignette Errata). The two compartments (n = 2) are the
    # epithelial and subepithelial layers and are structural, not estimated.
    # =====================================================================
    ktr <- fixed(2.70)
    label("TRANSIT inter-compartment transfer rate (1/min)") # Section 2.4.6 / Fig. 3 'TRANSIT model ... 2 compartments (n) with ktr = 2.70'

    # =====================================================================
    # Xenon partition coefficients (Table 1, Tissue/Blood PC column). Blood
    # pools are 1.00, lung blood (= blood:gas) 0.14, fat 9.29; the
    # liver/tissue/muscle/brain values were revised by the authors from the
    # Katz 2015 values (1.071 / 1.123).
    # =====================================================================
    pc_blood_gas <- fixed(0.14)
    label("Xenon blood:gas partition coefficient (unitless)") # Table 1 Lung Blood 0.14; Eq. 14 text 'PC = 0.14 ... gas-blood partition coefficient'
    pc_fat <- fixed(9.29)
    label("Xenon fat:blood partition coefficient (unitless)") # Table 1 Fat (Richly/Poorly Perfused) 9.29
    pc_liver <- fixed(0.54)
    label("Xenon liver:blood partition coefficient, revised (unitless)") # Table 1 Liver 0.54 (revised)
    pc_rich_perf <- fixed(0.54)
    label("Xenon richly-perfused tissue:blood partition coefficient, revised (unitless)") # Table 1 Tissue (Richly Perfused) 0.54 (revised)
    pc_poor_perf <- fixed(0.54)
    label("Xenon poorly-perfused tissue:blood partition coefficient, revised (unitless)") # Table 1 Tissue (Poorly Perfused) 0.54 (revised)
    pc_muscle <- fixed(0.54)
    label("Xenon muscle:blood partition coefficient, revised (unitless)") # Table 1 Muscle 0.54 (revised)
    pc_brain <- fixed(0.56)
    label("Xenon brain:blood partition coefficient, revised (unitless)") # Table 1 Brain 0.56 (revised)
  })

  model({
    # ==================================================================
    # Inhaled gas concentration (mol/L), ideal gas law. The inhaled volume
    # percent is a square wave driven by the exposure schedule: on for t_exp
    # out of every tau_exp minutes. (time %% tau_exp) < t_exp is 1 during
    # exposure.
    # ==================================================================
    pct_gas <- pct_dose * ((time %% tperiod_exposure) < t_exp)
    cinhaled <- (ptotal / (gas_constant * temp_k)) * (pct_gas / 100)

    # ==================================================================
    # TRANSIT absorption-delay chain (Eq. 13), two serial compartments. The
    # inlet to the first compartment is the inhaled concentration; the outlet
    # of the second compartment is the delayed uptake that drives the lung
    # mass balance. At steady state transit2 -> cinhaled, so the delay shifts
    # the uptake in time without changing the equilibrium.
    # ==================================================================
    d/dt(transit1) <- ktr * (cinhaled - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    cuptake <- transit2

    # Tissue volumes (L) and perfusions (L/min).
    v_fat_rich <- vf_fat_rich * bw
    v_fat_poor <- vf_fat_poor * bw
    v_liver <- vf_liver * bw
    v_rich_perf <- vf_rich_perf * bw
    v_poor_perf <- vf_poor_perf * bw
    v_muscle <- vf_muscle * bw
    v_brain <- vf_brain * bw
    q_fat_rich <- frac_fat_rich * qc
    q_fat_poor <- frac_fat_poor * qc
    q_liver <- frac_liver * qc
    q_rich_perf <- frac_rich_perf * qc
    q_poor_perf <- frac_poor_perf * qc
    q_muscle <- frac_muscle * qc
    q_brain <- frac_brain * qc

    # ==================================================================
    # Mixed-venous concentration returning to the lung: the flow-weighted
    # average of each tissue's venous effluent (Eq. 9, Cvenous =
    # Ctissue/PCtissue:blood), normalised by cardiac output.
    # ==================================================================
    cvenous <- (q_fat_rich * fat_rich / pc_fat +
      q_fat_poor * fat_poor / pc_fat +
      q_liver * liver / pc_liver +
      q_rich_perf * rich_perf / pc_rich_perf +
      q_poor_perf * poor_perf / pc_poor_perf +
      q_muscle * muscle / pc_muscle +
      q_brain * brain / pc_brain) / qc

    # ==================================================================
    # Arterial blood leaving the lung (Eq. 14, standalone continuous-inhalation
    # reduction). The TRANSIT-delayed inhaled uptake replaces the breath-
    # resolved CFD input; the CFD-geometry term (Cs,R,n - CL) * sum(AR*zm),
    # which needs the 3-D airway surface areas, is omitted (it vanishes for
    # continuous inhalation and does not affect the equilibrium). The 0.9/0.1
    # constants are the 10% pulmonary shunt and 90/10 exhaled-gas mixing. This
    # is identical in form to Katz 2015 Eq. 1.
    # ==================================================================
    carterial <- 0.9 * ((0.9 * ventilation_alveolar * cuptake) + (qc * cvenous)) /
      (qc + 0.9 * ventilation_alveolar / pc_blood_gas) + 0.1 * cvenous

    # ==================================================================
    # Perfusion-limited tissue ODEs (Eq. 8). States hold concentration.
    # ==================================================================
    d/dt(fat_rich) <- q_fat_rich * (carterial - fat_rich / pc_fat) / v_fat_rich
    d/dt(fat_poor) <- q_fat_poor * (carterial - fat_poor / pc_fat) / v_fat_poor
    d/dt(liver) <- q_liver * (carterial - liver / pc_liver) / v_liver
    d/dt(rich_perf) <- q_rich_perf * (carterial - rich_perf / pc_rich_perf) / v_rich_perf
    d/dt(poor_perf) <- q_poor_perf * (carterial - poor_perf / pc_poor_perf) / v_poor_perf
    d/dt(muscle) <- q_muscle * (carterial - muscle / pc_muscle) / v_muscle
    d/dt(brain) <- q_brain * (carterial - brain / pc_brain) / v_brain

    # ==================================================================
    # Blood outputs (mol/L): arterial (the xenon-arterial concentration the
    # paper tracks, CXe-Ar / CXe-Pl) and mixed-venous. Tissue states are
    # observable directly. No residual-error or IIV model: the paper is a
    # deterministic PBPK and reports neither.
    # ==================================================================
    Cart <- carterial
    Cven <- cvenous
  })
}
