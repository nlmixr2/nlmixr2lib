Katz_2024_argon_pig_pbpk <- function() {
  description <- "Preclinical (juvenile pig). PBPK (whole-body, perfusion-limited; MATLAB SimBiology). Inhaled argon in a 13.65 kg mechanically ventilated juvenile pig (Katz 2024, Table 1 'Pig' column), compared by the authors with blood argon measured in four pigs given 75% argon for 30 min. Arterial and venous blood plus six perfusion-limited tissue compartments (fat, liver, richly and poorly perfused tissue, muscle including skin, brain). Argon enters through the lung only: blood leaving the lung equilibrates with the inhaled gas through the blood:gas partition coefficient, with 10% of cardiac output shunted past gas exchange, and leaves again by the same route; there is no metabolism. Inhaled argon is set by the inspired volume fraction during an exposure window starting at time 0, not by dose records. Deterministic typical-value model (no IIV, no residual error)."
  reference <- paste(
    "Katz I, Tissier R, Kohlhauer M, Lemaire J, Hamlin A, Chalopin M, Farjot G, Milet A. (2024).",
    "Argon pharmacokinetics: measurements in pigs and analysis in humans using a",
    "physiologically based pharmacokinetics model. Med Gas Res 14(4):206-212.",
    "doi:10.4103/mgr.mgr_20_23. PMCID PMC11257179.",
    "Model equations and blood-volume fractions from Katz I, Murdock J, Palgen M, Pype J,",
    "Caillibotte G. (2015). Pharmacokinetic analysis of the chronic administration of the",
    "inert gases Xe and Ar using a physiological based model. Med Gas Res 5:8.",
    "doi:10.1186/s13618-015-0029-z. PMCID PMC4480577.",
    sep = " "
  )
  vignette <- "Katz_2024_argon"
  units <- list(
    time = "min",
    dosing = "umol",
    concentration = "umol/L",
    amount = "umol",
    weight = "kg"
  )

  # The pig has only the richly perfused fat compartment of the source model
  # (Table 1 lists 'Fat (poorly perfused)' as NA for the pig); the state keeps
  # the name it has in the human siblings.
  paper_specific_compartments <- c("a_fat_richly_perfused")
  paper_specific_parameters <- c("conc_air_pct", "f_shunt", "pressure_total")

  covariateData <- list()

  compartmentData <- list(
    a_arterial = list(analyte = "argon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "argon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_fat_richly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_brain = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "pig (juvenile)",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    weight_range = "12-15 kg (mean 13.65 +/- 1.65 kg)",
    sex_female_pct = 50,
    race_ethnicity = NA_character_,
    disease_state = "healthy, anaesthetised (zolazepam/tiletamine, propofol), intubated and mechanically ventilated",
    dose_range = "75% argon / 25% oxygen by ventilator for 3 min and, after a >= 60 min washout, for 30 min",
    regions = "France",
    notes = paste(
      "The model is not fitted to the pig data. The physiology is the Lockwood 2010 human",
      "extrapolated to pigs (Katz 2024 Table 1), with body mass and cardiac output set to the",
      "juvenile pigs of the experiment; it was compared with the mean of four pigs, each",
      "normalised to its 29 min sample because the blood assay could not be calibrated to",
      "absolute concentration (Katz 2024 Figure 5).",
      sep = " "
    )
  )

  ini({
    # Physiology -- Katz 2024 Table 1, 'Pig' column. Every value is a literature
    # constant used by the authors' forward simulation; nothing was estimated.
    bw <- fixed(13.65)
    label("Body mass (kg)") # Table 1, 'Body mass (kg)', Pig = 13.65
    qc <- fixed(1.19)
    label("Cardiac output (L/min)") # Table 1, 'Cardiac output (L/min)', Pig = 1.19

    fq_fat_richly_perfused <- fixed(0.1747)
    label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Fat (richly perfused)', Pig = 0.1747
    fq_liver <- fixed(0.3052)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Liver', Pig = 0.3052
    fq_rapidly_perfused <- fixed(0.1829)
    label("Richly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Richly perfused tissue', Pig = 0.1829
    fq_slowly_perfused <- fixed(0.0553)
    label("Poorly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Poorly perfused tissue', Pig = 0.0553
    fq_muscle <- fixed(0.2523)
    label("Muscle (+skin) blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Muscle (+skin)', Pig = 0.2523
    fq_brain <- fixed(0.0296)
    label("Brain blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Brain', Pig = 0.0296

    fvol_fat_richly_perfused <- fixed(0.3)
    label("Fat volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Fat (richly perfused)', Pig = 0.3
    fvol_liver <- fixed(0.0294)
    label("Liver volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Liver', Pig = 0.0294
    fvol_rapidly_perfused <- fixed(0.1397)
    label("Richly perfused tissue volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Richly perfused tissue', Pig = 0.1397
    fvol_slowly_perfused <- fixed(0.1269)
    label("Poorly perfused tissue volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Poorly perfused tissue', Pig = 0.1269
    fvol_muscle <- fixed(0.4)
    label("Muscle (+skin) volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Muscle (+skin)', Pig = 0.4
    fvol_brain <- fixed(0.004)
    label("Brain volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Brain', Pig = 0.004
    # Blood volumes are not in the 2024 Table 1; inherited from the pig column
    # of Katz 2015 Table 1 (a 25 kg pig whose other volume fractions are the
    # same as the 2024 pig except the richly perfused tissue).
    fvol_arterial <- fixed(0.018)
    label("Arterial blood volume, fraction of body mass (L/kg)") # inherited from Katz 2015 Table 1, 'Arterial blood', Pig = 0.018
    fvol_venous <- fixed(0.042)
    label("Venous blood volume, fraction of body mass (L/kg)") # inherited from Katz 2015 Table 1, 'Venous blood', Pig = 0.042

    # Argon partition coefficients -- Katz 2024 Table 1, 'Pig' column (same values in all four columns).
    pc_blood_air <- fixed(0.03)
    label("Blood:gas partition coefficient of argon (unitless)") # Table 1, 'Blood:gas' = 0.03 (text: 'we use 0.030 compared to 0.037 in the previous paper')
    lpc_fat <- fixed(log(4.162))
    label("Fat:blood partition coefficient of argon (unitless)") # Table 1, 'Fat:blood' = 4.162
    lpc_liver <- fixed(log(0.754))
    label("Liver:blood partition coefficient of argon (unitless)") # Table 1, 'Liver:blood' = 0.754
    lpc_rapidly_perfused <- fixed(log(1.028))
    label("Richly perfused tissue:blood partition coefficient of argon (unitless)") # Table 1, 'Richly perfused tissue:blood' = 1.028
    lpc_slowly_perfused <- fixed(log(0.999))
    label("Poorly perfused tissue:blood partition coefficient of argon (unitless)") # Table 1, 'Poorly perfused tissue:blood' = 0.999
    lpc_muscle <- fixed(log(0.72))
    label("Muscle:blood partition coefficient of argon (unitless)") # Table 1, 'Muscle:blood' = 0.72
    lpc_brain <- fixed(log(0.675))
    label("Brain:blood partition coefficient of argon (unitless)") # Table 1, 'Brain:blood' = 0.675

    # Lung -- Katz 2015 Eq. 1 with the 2024 assumption that the alveolar
    # concentration equals the source concentration.
    f_shunt <- fixed(0.1)
    label("Fraction of cardiac output shunted past gas exchange (fraction)") # Katz 2015 Eq. 1 and text: '10 % of the cardiac output was shunted past the lung'

    # Ideal-gas conversion of the inspired volume fraction -- Katz 2015 Eq. 2.
    pressure_total <- fixed(101325)
    label("Total (ambient) pressure (Pa)") # Katz 2015 Eq. 2 text: 'Ptotal = 1 atm = 1.01325 x 10^5 Pa'
    gas_constant <- fixed(8314.4621)
    label("Universal gas constant (Pa*L/(mol*K))") # Katz 2015 Eq. 2 text: 'R = 8 314.4621 Pa. L. mol-1. K-1'
    temp_k <- fixed(298)
    label("Gas temperature (K)") # Katz 2015 Eq. 2 text: 'T = 298K'

    # Exposure scenario. Simulation levers rather than subject attributes,
    # following the inhalation-PBPK precedent of Boone_2025_vinylchloride_pbpk;
    # override through rxSolve(params = ...).
    conc_air_pct <- fixed(75)
    label("Inspired argon volume fraction during the exposure window (%)") # Methods, Measurements in pigs: 'supplied with 75% argon and 25% oxygen'
    inhale_time <- fixed(30)
    label("Duration of the inhalation window starting at time 0 (min)") # Methods, Measurements in pigs: 'The second exposure lasted 30 minutes'; Figure 5
  })

  model({
    # Volumes (L) and blood flows (L/min). Volume fractions are already
    # volumes per kg body mass (Katz 2015: density was applied when deriving
    # them from Lockwood's mass fractions).
    v_arterial <- fvol_arterial * bw
    v_venous <- fvol_venous * bw
    v_fat_richly_perfused <- fvol_fat_richly_perfused * bw
    v_liver <- fvol_liver * bw
    v_rapidly_perfused <- fvol_rapidly_perfused * bw
    v_slowly_perfused <- fvol_slowly_perfused * bw
    v_muscle <- fvol_muscle * bw
    v_brain <- fvol_brain * bw

    q_fat_richly_perfused <- fq_fat_richly_perfused * qc
    q_liver <- fq_liver * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc
    q_muscle <- fq_muscle * qc
    q_brain <- fq_brain * qc

    pc_fat <- exp(lpc_fat)
    pc_liver <- exp(lpc_liver)
    pc_rapidly_perfused <- exp(lpc_rapidly_perfused)
    pc_slowly_perfused <- exp(lpc_slowly_perfused)
    pc_muscle <- exp(lpc_muscle)
    pc_brain <- exp(lpc_brain)

    # Inspired concentration (umol/L), Katz 2015 Eq. 2, during the window.
    inh_on <- 0
    if (t < inhale_time) inh_on <- 1
    c_inhaled <- conc_air_pct / 100 * pressure_total / (gas_constant * temp_k) * 1e6 * inh_on

    c_arterial <- a_arterial / v_arterial
    c_venous <- a_venous / v_venous

    # Blood leaving the lung, Katz 2015 Eq. 1:
    #   0.9 * (0.9*AV*Cinh + CO*Cv) / (CO + 0.9*AV/PC) + 0.1 * Cv
    # in the 2024 limit 'source concentration = alveolar concentration'
    # (alveolar ventilation AV -> infinity), with the 0.1 shunt as f_shunt.
    c_lung <- (1 - f_shunt) * pc_blood_air * c_inhaled + f_shunt * c_venous

    # Venous-equivalent tissue concentrations, Katz 2015 Eq. 3.
    cv_fat_richly_perfused <- a_fat_richly_perfused / v_fat_richly_perfused / pc_fat
    cv_liver <- a_liver / v_liver / pc_liver
    cv_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused / pc_rapidly_perfused
    cv_slowly_perfused <- a_slowly_perfused / v_slowly_perfused / pc_slowly_perfused
    cv_muscle <- a_muscle / v_muscle / pc_muscle
    cv_brain <- a_brain / v_brain / pc_brain

    # Perfusion-limited tissues, Katz 2015 Eq. 4 (written for amounts).
    d/dt(a_fat_richly_perfused) <- q_fat_richly_perfused * (c_arterial - cv_fat_richly_perfused)
    d/dt(a_liver) <- q_liver * (c_arterial - cv_liver)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_arterial - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_arterial - cv_slowly_perfused)
    d/dt(a_muscle) <- q_muscle * (c_arterial - cv_muscle)
    d/dt(a_brain) <- q_brain * (c_arterial - cv_brain)

    # Blood pools (Katz 2015 Figure 1): tissue outflows collect in venous
    # blood, which passes through the lung to arterial blood.
    d/dt(a_venous) <- q_fat_richly_perfused * cv_fat_richly_perfused +
      q_liver * cv_liver +
      q_rapidly_perfused * cv_rapidly_perfused +
      q_slowly_perfused * cv_slowly_perfused +
      q_muscle * cv_muscle +
      q_brain * cv_brain -
      qc * c_venous
    d/dt(a_arterial) <- qc * (c_lung - c_arterial)

    # Outputs (umol/L). Cc is the arterial blood concentration plotted in
    # Katz 2024 Figure 5 (normalised there to
    # its value at 29 min).
    Cc <- c_arterial
    Cvenous <- c_venous
    Cbrain <- a_brain / v_brain
    Cmuscle <- a_muscle / v_muscle
    Cliver <- a_liver / v_liver
    Cfat_richly_perfused <- a_fat_richly_perfused / v_fat_richly_perfused
  })
}
