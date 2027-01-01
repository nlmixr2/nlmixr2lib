Katz_2015_xenon_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-limited, closed-loop; MATLAB SimBiology).",
    "Human (70 kg adult male). Inhaled inert-gas pharmacokinetics of XENON,",
    "parameterised here for the headline human/xenon case that drives the",
    "paper's chronic residual-dose finding. The gas is driven by an inhaled",
    "molar concentration computed from the inhaled volume percent via the",
    "ideal gas law (Eq. 2); arterial blood leaving the lung is an algebraic",
    "function of the inhaled gas and the mixed-venous return with a 10%",
    "pulmonary shunt and a 90/10 exhaled-gas mixing (Eq. 1); each tissue is",
    "a perfusion-limited compartment in instantaneous blood:tissue",
    "equilibrium set by its partition coefficient (Eq. 3-4). The seven",
    "tissue states (richly- and poorly-perfused fat, liver, richly- and",
    "poorly-perfused tissue, muscle, brain) hold concentrations; arterial",
    "and mixed-venous blood are algebraic. The identical structure",
    "reparameterises for pig, rat and mouse, and for argon, by swapping the",
    "Table 1 physiology and partition coefficients (see the vignette).",
    "Deterministic: the paper reports no between-subject variability and no",
    "residual error; intersubject variability is explored by scaling the",
    "physiological parameters (Fig. 7), not as random effects.",
    sep = " "
  )
  reference <- paste(
    "Katz I, Murdock J, Palgen M, Pype J, Caillibotte G. Pharmacokinetic",
    "analysis of the chronic administration of the inert gases Xe and Ar",
    "using a physiological based model. Med Gas Res. 2015;5:8.",
    "doi:10.1186/s13618-015-0029-z. PMCID: PMC4480577. Structural equations:",
    "main text Equations 1-4. Physiological data and partition coefficients:",
    "Table 1 (Human, Adult Male column; Xenon block). Reported PK results:",
    "Table 2 (Xenon Human block). The model follows Lockwood (ref. 5); fat",
    "and tissue partition coefficients were derived from the correlations of",
    "Fiserova-Bergerova and Diaz (ref. 33).",
    sep = " "
  )
  vignette <- "Katz_2015_inert_gas_pbpk"
  paper_specific_parameters <- c(
    "ventilation_alveolar",
    "pct_dose",
    "t_exp",
    "vf_brain",
    "vf_fat_poor",
    "vf_fat_rich",
    "vf_liver",
    "vf_muscle",
    "vf_poor_perf",
    "vf_rich_perf",
    "tperiod_exposure",
    "pressure_total"
  )
  units <- list(
    time = "min",
    dosing = paste(
      "No compartment dose: exposure is an inhaled gas volume percent",
      "(pct_dose, default 50% xenon) applied as a square wave that is on for",
      "t_exp minutes out of every tau_exp minutes. A single 60-min exposure",
      "is the default (tau_exp set far beyond the simulation horizon);",
      "chronic once-daily dosing is tau_exp = 1440, t_exp = 60 (see the",
      "vignette)."
    ),
    concentration = paste(
      "mol/L. All tissue states and the arterial/venous outputs are molar",
      "gas concentrations in blood or tissue; the inhaled concentration is",
      "Ptotal/(R*T) * pct/100 (Eq. 2)."
    )
  )

  # Every ODE state holds a concentration (mol/L), starting gas-free at 0.
  # Arterial and mixed-venous blood are algebraic (Eq. 1, Eq. 3), not states.
  compartmentData <- list(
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

  # None of the states are canonical PK compartments; declare them all so
  # checkModelConventions() treats them as paper-specific mechanistic
  # compartments (same mechanism as Scholze_2020_linuron_pbpk).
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
    disease_state = "healthy; generic 70 kg adult male reference physiology",
    age_range = "adult",
    weight_range = "70 kg reference (intersubject variability explored by scaling volumes, ventilation and cardiac output with size, sex and age; Fig. 7)",
    sex_female_pct = 0,
    dose_range = "50% inhaled xenon (volume percent) for 60 min; chronic example repeats the 60-min exposure once per day for 10 days (Fig. 4)",
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK following",
      "Lockwood (ref. 5), implemented in MATLAB SimBiology and solved with",
      "ode15s. Physiological parameters (body weight, cardiac output,",
      "alveolar ventilation, perfusion fractions, tissue volume fractions)",
      "and gas partition coefficients are reference values from Table 1",
      "(Human, Adult Male; Xenon). Arterial blood, venous blood and lung",
      "blood volume fractions are tabulated in the paper (0.0209, 0.0545,",
      "0.00245 of body weight) but are NOT used by the published Eq. 1-4,",
      "which treat blood as being in instantaneous equilibrium; they are",
      "therefore omitted from ini(). Minute ventilation (7.5 L/min) is",
      "likewise not used by Eq. 1, which is written in terms of alveolar",
      "ventilation (4.875 L/min). The same structure parameterises mouse,",
      "rat and pig, and argon, via Table 1 (see the vignette)."
    )
  )

  ini({
    # =====================================================================
    # Inhaled exposure schedule. The inhaled gas volume percent is a square
    # wave: on for t_exp minutes out of every tau_exp minutes. A single
    # 60-min exposure is the default (tau_exp far beyond any horizon).
    # =====================================================================
    pct_dose <- fixed(50)
    label("Inhaled gas volume percent during exposure (%)") # Table 2 '50 % xenon'; Results '50 % xenon for one hour'
    t_exp <- fixed(60)
    label("Exposure on-duration per cycle (min)") # Results 'exposure of 50 % xenon for one hour'
    tperiod_exposure <- fixed(1e9)
    label("Exposure cycle length, default far beyond the single-exposure horizon (min)") # single 60-min exposure default; chronic once-daily is tau_exp = 1440 (Fig. 4b)

    # =====================================================================
    # Physical constants (Eq. 2). Cinhaled = Ptotal/(R*T) * pct/100.
    # =====================================================================
    pressure_total <- fixed(1.01325e5)
    label("Total pressure, 1 atm (Pa)") # Eq. 2 text 'Ptotal = 1 atm = 1.01325 x 10^5 Pa'
    gas_constant <- fixed(8314.4621)
    label("Universal gas constant (Pa*L/mol/K)") # Eq. 2 text 'R = 8 314.4621 Pa.L.mol-1.K-1'
    temp_k <- fixed(298)
    label("Ambient temperature (K)") # Eq. 2 text 'T = 298 K'

    # =====================================================================
    # Human physiology (Table 1, Human Adult Male column). All fixed -- no
    # uncertainty is reported for any physiological value.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Table 1 Body Weight Human = 70
    qc <- fixed(6.0)
    label("Cardiac output (L/min)") # Table 1 Cardiac Output Human = 6.0
    ventilation_alveolar <- fixed(4.875)
    label("Alveolar ventilation (L/min)") # Table 1 Alveolar Ventilation Human = 4.875

    # Perfusion as a fraction of cardiac output (Table 1).
    frac_fat_rich <- fixed(0.04)
    label("Richly-perfused fat perfusion as fraction of cardiac output (unitless)") # Table 1 Fat (Richly perfused) Human = 0.04
    frac_fat_poor <- fixed(0.01)
    label("Poorly-perfused fat perfusion as fraction of cardiac output (unitless)") # Table 1 Fat (Poorly perfused) Human = 0.01
    frac_liver <- fixed(0.26)
    label("Liver perfusion as fraction of cardiac output (unitless)") # Table 1 Liver Human = 0.26
    frac_rich_perf <- fixed(0.3303)
    label("Richly-perfused tissue perfusion as fraction of cardiac output (unitless)") # Table 1 Richly perfused tissue Human = 0.3303
    frac_poor_perf <- fixed(0.01)
    label("Poorly-perfused tissue perfusion as fraction of cardiac output (unitless)") # Table 1 Poorly perfused tissue Human = 0.01
    frac_muscle <- fixed(0.24)
    label("Muscle perfusion as fraction of cardiac output (unitless)") # Table 1 Muscle Human = 0.24
    frac_brain <- fixed(0.093)
    label("Brain perfusion as fraction of cardiac output (unitless)") # Table 1 Brain Human = 0.093

    # Tissue volume as a fraction of body weight (Table 1; density 1 kg/L).
    vf_fat_rich <- fixed(0.09)
    label("Richly-perfused fat volume as fraction of body weight (unitless)") # Table 1 Fat (Richly perfused) volume Human = 0.09
    vf_fat_poor <- fixed(0.09)
    label("Poorly-perfused fat volume as fraction of body weight (unitless)") # Table 1 Fat (Poorly perfused) volume Human = 0.09
    vf_liver <- fixed(0.06)
    label("Liver volume as fraction of body weight (unitless)") # Table 1 Liver volume Human = 0.06
    vf_rich_perf <- fixed(0.0624)
    label("Richly-perfused tissue volume as fraction of body weight (unitless)") # Table 1 Richly perfused tissue volume Human = 0.0624
    vf_poor_perf <- fixed(0.24)
    label("Poorly-perfused tissue volume as fraction of body weight (unitless)") # Table 1 Poorly perfused tissue volume Human = 0.24
    vf_muscle <- fixed(0.44)
    label("Muscle volume as fraction of body weight (unitless)") # Table 1 Muscle volume Human = 0.44
    vf_brain <- fixed(0.0176)
    label("Brain volume as fraction of body weight (unitless)") # Table 1 Brain volume Human = 0.0176

    # =====================================================================
    # Xenon partition coefficients (Table 1, Partition coefficients for
    # Xenon, Human column). Both fat compartments use the fat:blood value.
    # =====================================================================
    pc_blood_gas <- fixed(0.14)
    label("Xenon blood:gas partition coefficient (unitless)") # Table 1 Xenon Blood:gas Human = 0.14
    pc_fat <- fixed(9.287)
    label("Xenon fat:blood partition coefficient (unitless)") # Table 1 Xenon Fat:blood Human = 9.287
    pc_liver <- fixed(1.071)
    label("Xenon liver:blood partition coefficient (unitless)") # Table 1 Xenon Liver:blood Human = 1.071
    pc_rich_perf <- fixed(1.071)
    label("Xenon richly-perfused tissue:blood partition coefficient (unitless)") # Table 1 Xenon Richly perfused tissue:blood Human = 1.071
    pc_poor_perf <- fixed(1.071)
    label("Xenon poorly-perfused tissue:blood partition coefficient (unitless)") # Table 1 Xenon Poorly perfused tissue:blood Human = 1.071
    pc_muscle <- fixed(1.071)
    label("Xenon muscle:blood partition coefficient (unitless)") # Table 1 Xenon Muscle:blood Human = 1.071
    pc_brain <- fixed(1.123)
    label("Xenon brain:blood partition coefficient (unitless)") # Table 1 Xenon Brain:blood Human = 1.123
  })

  model({
    # ==================================================================
    # Inhaled gas concentration (mol/L), Eq. 2. The inhaled volume percent
    # is a square wave driven by the exposure schedule: on for t_exp out of
    # every tau_exp minutes. (time %% tau_exp) < t_exp is 1 during exposure.
    # ==================================================================
    pct_gas <- pct_dose * ((time %% tperiod_exposure) < t_exp)
    cinhaled <- (pressure_total / (gas_constant * temp_k)) * (pct_gas / 100) # Eq. 2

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
    # average of each tissue's venous effluent (Eq. 3, Cvenous =
    # Ctissue/PCtissue:blood), normalised by cardiac output as the lung
    # equation uses CO for the venous return (Eq. 1).
    # ==================================================================
    cvenous <- (q_fat_rich * fat_rich / pc_fat +
      q_fat_poor * fat_poor / pc_fat +
      q_liver * liver / pc_liver +
      q_rich_perf * rich_perf / pc_rich_perf +
      q_poor_perf * poor_perf / pc_poor_perf +
      q_muscle * muscle / pc_muscle +
      q_brain * brain / pc_brain) / qc

    # ==================================================================
    # Arterial blood leaving the lung (Eq. 1). The 0.9 / 0.1 constants are
    # the 10% pulmonary shunt (0.1 * Cvenous bypasses gas exchange) and the
    # 90/10 exhaled-gas mixing (0.9 on the alveolar inflow); both are stated
    # in Methods, not fitted.
    # ==================================================================
    carterial <- 0.9 * ((0.9 * ventilation_alveolar * cinhaled) + (qc * cvenous)) /
      (qc + 0.9 * ventilation_alveolar / pc_blood_gas) + 0.1 * cvenous # Eq. 1

    # ==================================================================
    # Perfusion-limited tissue ODEs (Eq. 4). States hold concentration.
    # ==================================================================
    d/dt(fat_rich) <- q_fat_rich * (carterial - fat_rich / pc_fat) / v_fat_rich
    d/dt(fat_poor) <- q_fat_poor * (carterial - fat_poor / pc_fat) / v_fat_poor
    d/dt(liver) <- q_liver * (carterial - liver / pc_liver) / v_liver
    d/dt(rich_perf) <- q_rich_perf * (carterial - rich_perf / pc_rich_perf) / v_rich_perf
    d/dt(poor_perf) <- q_poor_perf * (carterial - poor_perf / pc_poor_perf) / v_poor_perf
    d/dt(muscle) <- q_muscle * (carterial - muscle / pc_muscle) / v_muscle
    d/dt(brain) <- q_brain * (carterial - brain / pc_brain) / v_brain

    # ==================================================================
    # Blood outputs (mol/L): arterial and mixed-venous (Table 2 'Blood
    # (arterial)' and 'Blood (venous)'). Tissue states are observable
    # directly. No residual-error or IIV model: Katz 2015 is a
    # deterministic PBPK and reports neither.
    # ==================================================================
    Cart <- carterial
    Cven <- cvenous
  })
}
