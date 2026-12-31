Katz_2024_argon_adultfemale_pbpk <- function() {
  description <- "PBPK (whole-body, perfusion-limited; MATLAB SimBiology). Inhaled argon in a 60 kg adult human female (Katz 2024, Table 1 'Female' column: the 70 kg male with body mass redistributed from muscle to fat and a lower cardiac output). Arterial and venous blood plus seven perfusion-limited tissue compartments (richly and poorly perfused fat, liver, richly and poorly perfused tissue, muscle including skin, brain). Argon enters through the lung only: blood leaving the lung equilibrates with the inhaled gas through the blood:gas partition coefficient, with 10% of cardiac output shunted past gas exchange, and leaves again by the same route; there is no metabolism. Inhaled argon is set by the inspired volume fraction during an exposure window starting at time 0, not by dose records. Deterministic typical-value model (no IIV, no residual error)."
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

  # Two fat compartments with different perfusion, as in the source model
  # (Katz 2015 Figure 1, after Lockwood 2010). The richly perfused fat is
  # kept distinct from `a_fat` so that the pair reads symmetrically.
  paper_specific_compartments <- c("a_fat_richly_perfused", "a_fat_poorly_perfused")
  paper_specific_parameters <- c("conc_air_pct", "f_shunt", "pressure_total")

  covariateData <- list()

  compartmentData <- list(
    a_arterial = list(analyte = "argon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_venous = list(analyte = "argon", units = "umol", specimen = "whole blood", verified = TRUE),
    a_fat_richly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_fat_poorly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE),
    a_brain = list(analyte = "argon", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (single reference individual; no age term)",
    weight_range = "60 kg (Table 1, 'Female' column)",
    sex_female_pct = 100,
    race_ethnicity = NA_character_,
    disease_state = "healthy reference adult female",
    dose_range = "60% argon (balance oxygen) inhaled for 60 min (Figure 6)",
    regions = NA_character_,
    notes = paste(
      "Forward simulation from a physiological parameter set, not a fit to human data:",
      "no human argon PK data exist. The female physiology is the Lockwood 2010 70 kg adult",
      "male with total fat raised from 18.0% to 26.5% of body mass (taken from muscle), fat",
      "perfusion scaled in proportion and cardiac output lowered from 6.0 to 4.9 L/min",
      "(Katz 2024 Methods and Table 1). The same model structure was checked against human",
      "xenon elimination data (Schaefer 2017; Katz 2024 Figure 4) and against argon",
      "measurements in juvenile pigs (see Katz_2024_argon_pig_pbpk).",
      sep = " "
    )
  )

  ini({
    # Physiology -- Katz 2024 Table 1, 'Female' column. Every value is a literature
    # constant used by the authors' forward simulation; nothing was estimated.
    bw <- fixed(60)
    label("Body mass (kg)") # Table 1, 'Body mass (kg)', Female = 60
    qc <- fixed(4.9)
    label("Cardiac output (L/min)") # Table 1, 'Cardiac output (L/min)', Female = 4.9

    fq_fat_richly_perfused <- fixed(0.0589)
    label("Richly perfused fat blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Fat (richly perfused)', Female = 0.0589
    fq_fat_poorly_perfused <- fixed(0.0147)
    label("Poorly perfused fat blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Fat (poorly perfused)', Female = 0.0147
    fq_liver <- fixed(0.26)
    label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Liver', Female = 0.26
    fq_rapidly_perfused <- fixed(0.3469)
    label("Richly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Richly perfused tissue', Female = 0.3469
    fq_slowly_perfused <- fixed(0.01)
    label("Poorly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Poorly perfused tissue', Female = 0.01
    fq_muscle <- fixed(0.2164)
    label("Muscle (+skin) blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Muscle (+skin)', Female = 0.2164
    fq_brain <- fixed(0.0931)
    label("Brain blood flow, fraction of cardiac output (fraction)") # Table 1, perfusion, 'Brain', Female = 0.0931

    fvol_fat_richly_perfused <- fixed(0.1325)
    label("Richly perfused fat volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Fat (richly perfused)', Female = 0.1325
    fvol_fat_poorly_perfused <- fixed(0.1325)
    label("Poorly perfused fat volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Fat (poorly perfused)', Female = 0.1325
    fvol_liver <- fixed(0.06)
    label("Liver volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Liver', Female = 0.06
    fvol_rapidly_perfused <- fixed(0.0624)
    label("Richly perfused tissue volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Richly perfused tissue', Female = 0.0624
    fvol_slowly_perfused <- fixed(0.24)
    label("Poorly perfused tissue volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Poorly perfused tissue', Female = 0.24
    fvol_muscle <- fixed(0.355)
    label("Muscle (+skin) volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Muscle (+skin)', Female = 0.355
    fvol_brain <- fixed(0.0176)
    label("Brain volume, fraction of body mass (L/kg)") # Table 1, volumes, 'Brain', Female = 0.0176
    # Blood volumes are not in the 2024 Table 1, and the female's arterial
    # blood volume 'adaptation' (2024 Methods, citing Sackner 1974) is not
    # printed. Assumed equal to the male fractions of Katz 2015 Table 1.
    fvol_arterial <- fixed(0.0209)
    label("Arterial blood volume, fraction of body mass (L/kg)") # NOT the paper's value: assumed equal to the adult male, Katz 2015 Table 1 'Arterial blood' = 0.0209 (see vignette Assumptions)
    fvol_venous <- fixed(0.0545)
    label("Venous blood volume, fraction of body mass (L/kg)") # NOT the paper's value: assumed equal to the adult male, Katz 2015 Table 1 'Venous blood' = 0.0545 (see vignette Assumptions)

    # Argon partition coefficients -- Katz 2024 Table 1 (same for all four columns).
    pc_blood_air <- fixed(0.03)
    label("Blood:gas partition coefficient of argon (unitless)") # Table 1, 'Blood:gas' = 0.03 (text: 'we use 0.030 compared to 0.037 in the previous paper')
    lpc_fat <- fixed(log(4.162))
    label("Fat:blood partition coefficient of argon, both fat compartments (unitless)") # Table 1, 'Fat:blood' = 4.162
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
    conc_air_pct <- fixed(60)
    label("Inspired argon volume fraction during the exposure window (%)") # PBPK analysis in humans: 60% argon, the female run of Figure 6
    inhale_time <- fixed(60)
    label("Duration of the inhalation window starting at time 0 (min)") # PBPK analysis in humans: 60 min, the female run of Figure 6
  })

  model({
    # Volumes (L) and blood flows (L/min). Volume fractions are already
    # volumes per kg body mass (Katz 2015: density was applied when deriving
    # them from Lockwood's mass fractions).
    v_arterial <- fvol_arterial * bw
    v_venous <- fvol_venous * bw
    v_fat_richly_perfused <- fvol_fat_richly_perfused * bw
    v_fat_poorly_perfused <- fvol_fat_poorly_perfused * bw
    v_liver <- fvol_liver * bw
    v_rapidly_perfused <- fvol_rapidly_perfused * bw
    v_slowly_perfused <- fvol_slowly_perfused * bw
    v_muscle <- fvol_muscle * bw
    v_brain <- fvol_brain * bw

    q_fat_richly_perfused <- fq_fat_richly_perfused * qc
    q_fat_poorly_perfused <- fq_fat_poorly_perfused * qc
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
    cv_fat_poorly_perfused <- a_fat_poorly_perfused / v_fat_poorly_perfused / pc_fat
    cv_liver <- a_liver / v_liver / pc_liver
    cv_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused / pc_rapidly_perfused
    cv_slowly_perfused <- a_slowly_perfused / v_slowly_perfused / pc_slowly_perfused
    cv_muscle <- a_muscle / v_muscle / pc_muscle
    cv_brain <- a_brain / v_brain / pc_brain

    # Perfusion-limited tissues, Katz 2015 Eq. 4 (written for amounts).
    d/dt(a_fat_richly_perfused) <- q_fat_richly_perfused * (c_arterial - cv_fat_richly_perfused)
    d/dt(a_fat_poorly_perfused) <- q_fat_poorly_perfused * (c_arterial - cv_fat_poorly_perfused)
    d/dt(a_liver) <- q_liver * (c_arterial - cv_liver)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_arterial - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_arterial - cv_slowly_perfused)
    d/dt(a_muscle) <- q_muscle * (c_arterial - cv_muscle)
    d/dt(a_brain) <- q_brain * (c_arterial - cv_brain)

    # Blood pools (Katz 2015 Figure 1): tissue outflows collect in venous
    # blood, which passes through the lung to arterial blood.
    d/dt(a_venous) <- q_fat_richly_perfused * cv_fat_richly_perfused +
      q_fat_poorly_perfused * cv_fat_poorly_perfused +
      q_liver * cv_liver +
      q_rapidly_perfused * cv_rapidly_perfused +
      q_slowly_perfused * cv_slowly_perfused +
      q_muscle * cv_muscle +
      q_brain * cv_brain -
      qc * c_venous
    d/dt(a_arterial) <- qc * (c_lung - c_arterial)

    # Outputs (umol/L). Cc is the arterial blood concentration plotted in
    # Katz 2024 Figures 5 and 6.
    Cc <- c_arterial
    Cvenous <- c_venous
    Cbrain <- a_brain / v_brain
    Cmuscle <- a_muscle / v_muscle
    Cliver <- a_liver / v_liver
    Cfat_richly_perfused <- a_fat_richly_perfused / v_fat_richly_perfused
    Cfat_poorly_perfused <- a_fat_poorly_perfused / v_fat_poorly_perfused
  })
}
