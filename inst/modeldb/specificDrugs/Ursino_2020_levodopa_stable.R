Ursino_2020_levodopa_stable <- function() {
  description <- "Group-median levodopa pharmacokinetic-pharmacodynamic model for Parkinson disease patients with a stable motor response (Group 1, n = 13: no clinically appreciable diurnal motor fluctuations, no return to baseline tapping within 4 h after a single oral fasting 100/25 mg levodopa/benserazide dose) from Ursino 2020. Plasma levodopa follows a two-compartment model with central and peripheral volumes fixed at 12 and 32 L, asymmetric inter-compartmental clearances (central-to-peripheral k21 and peripheral-to-central k12), total body clearance ketot, a patient-specific oral lag time (Delay_levodopa), and a 30-min constant zero-order oral input into central (dose with rate = -2). An effect compartment receives levodopa at fixed rate k31/V3 = 0.01 1/min and loses it at ke3/V3; its concentration acts on the striatum after a pure delay T via an additive Hill law D = D0 + Dmax * Ce_delay^ND / (Dc50^ND + Ce_delay^ND). D drives the updated 4-channel basal ganglia network (modellib('Ursino_2020_basalGanglia')) to produce alternate finger tapping frequency. Parameters are group medians across the 13 individually fitted Group 1 patients in the authors' ModelDB 261624 deposit (matching Figure 6 boxplots); each patient was fitted independently by Nelder-Mead least squares, so no between-subject variability or residual error model is reported."
  reference <- "Ursino M, Magosso E, Lopane G, Calandra-Buonaura G, Cortelli P, Contin M. Mathematical modeling and parameter estimation of levodopa motor response in patients with parkinson disease. PLoS One. 2020;15(3):e0229729. doi:10.1371/journal.pone.0229729. Published MATLAB code and individual patient parameter files: ModelDB accession 261624 (http://modeldb.yale.edu/261624)."
  vignette <- "Ursino_2020_levodopa"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  dosing <- "central"
  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "levodopa", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "levodopa", units = "mg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "levodopa", units = "ug/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_mean_sd = "63 +/- 9 years",
    weight_mean_sd = "78 +/- 18 kg",
    sex_female_pct = 38.5,
    disease_state = "Parkinson disease, stable responder group (Group 1, BoProPark study): symptom duration 1.8 +/- 0.7 years, Hoehn and Yahr median 1.5 (IQR 1-2), UPDRS 15 +/- 5, LD therapy duration 0.6 +/- 0.4 years, daily LD dose 208 +/- 27 mg/d, LEDD 240 +/- 67 mg/d; concomitant pramipexole (n = 3) or rasagiline (n = 1)",
    dose_range = "Single oral fasting dose of levodopa/benserazide 100/25 mg after a 12-h washout",
    regions = "Italy (Institute of Neurological Sciences of Bologna)",
    notes = "Table 2 demographics for Group 1 (stable, n = 13, 8 male / 5 female). Plasma levodopa sampled pre-dose, every 15 min to 90 min, then every 30 min to 180 min; alternate finger tapping (taps/min, most affected hand) measured up to 240 min. Individual parameters were fitted per subject in MATLAB (ModelDB 261624); this model stores the Group 1 medians across all 13 subjects."
  )

  ini({
    # Plasma pharmacokinetics (Calculate_levodopa.m fixed volumes/duration; ModelDB 261624 Group 1 medians, n = 13)
    lcl <- log(0.712341); label("Total body clearance ketot = ke1 + k31 (L/min)") # ModelDB 261624 Group 1 median ketot (IQR 0.5869-0.8533; Fig 6)
    lvc <- fixed(log(12)); label("Central volume V1 (L)") # Calculate_levodopa.m V1 = 12 L
    lvp <- fixed(log(32)); label("Peripheral volume V2 (L)") # Calculate_levodopa.m V2 = 32 L
    lq_c_p1 <- log(2.04459); label("Central-to-peripheral inter-compartmental clearance k21 (L/min)") # ModelDB 261624 Group 1 median k21 (IQR 1.5750-2.5817; Fig 6)
    lq_p1_c <- log(2.20541); label("Peripheral-to-central inter-compartmental clearance k12 (L/min)") # ModelDB 261624 Group 1 median k12 (IQR 1.5565-3.2912; Fig 6)
    ltlag <- log(16.8); label("Oral absorption lag time Delay_levodopa (min)") # ModelDB 261624 Group 1 median Delay_levodopa * 0.1 min (IQR 10.2-27.1; Cost_levodopa.m)
    ld1 <- fixed(log(30)); label("Duration of constant zero-order oral input (min)") # Cost_levodopa.m / Calculate_levodopa.m 300 steps at dt = 0.1 min (30 min)

    # Effect compartment and delay (Calculate_levodopa.m fixed k31/V3; ModelDB 261624 Group 1 medians, n = 13)
    lkin_effect <- fixed(log(0.01)); label("Effect-compartment input rate k31/V3 (1/min)") # Calculate_levodopa.m k31 = 0.02 L/min, V3 = 2 L -> k31/V3 = 0.01 1/min
    lke0 <- log(0.00621225); label("Effect-compartment removal rate ke3/V3 (1/min)") # ModelDB 261624 Group 1 median ke3 = 0.0124245 L/min divided by V3 = 2 L (Fig 6)
    tdelay <- 8.69119; label("Pure delay T between effect-compartment concentration and striatal action (min)") # ModelDB 261624 Group 1 median Delay (IQR 3.766-14.54; Fig 6, Eq 1)

    # Hill law for dopaminergic input D (Eq 2; Generic_patient.m; ModelDB 261624 Group 1 medians, n = 13)
    le0 <- log(0.427631); label("Basal dopaminergic input D0 before levodopa (unitless)") # ModelDB 261624 Group 1 median D0 (IQR 0.4222-0.4374; Fig 6, Eq 2)
    lemax <- log(0.0825434); label("Maximal dopaminergic input increment Dmax (unitless)") # ModelDB 261624 Group 1 median Dmax (IQR 0.03953-0.1067; Fig 6, Eq 2)
    lec50 <- log(1.13256); label("Effect-site levodopa concentration at half-maximal effect Dc50 (ug/mL)") # ModelDB 261624 Group 1 median Dc50 (IQR 0.6722-1.6204; Fig 6, Eq 2)
    hill <- 0.64121; label("Hill coefficient ND (unitless)") # ModelDB 261624 Group 1 median ND (IQR 0.4172-1.3152; Fig 6, Eq 2)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q_c_p1 <- exp(lq_c_p1)
    q_p1_c <- exp(lq_p1_c)
    tlag <- exp(ltlag)
    d1 <- exp(ld1)
    kin_effect <- exp(lkin_effect)
    ke0 <- exp(lke0)
    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # S1 Equations 25-26 in amounts form:
    # V1 dc1/dt = -(k21 + ketot) c1 + k12 c2 + i(t), V2 dc2/dt = k21 c1 - k12 c2
    d/dt(central) <- -(q_c_p1 + cl) / vc * central + q_p1_c / vp * peripheral1
    d/dt(peripheral1) <- q_c_p1 / vc * central - q_p1_c / vp * peripheral1
    alag(central) <- tlag
    dur(central) <- d1

    Cc <- central / vc

    # S1 Equation 27 divided by V3 (ug/mL concentration state; k31 is lumped into ketot)
    d/dt(effect) <- kin_effect * Cc - ke0 * effect
    Ce <- effect

    # Equation 1 (S1 Equation 28): pure delay T
    Ce_delay <- delay(effect, tdelay)

    # Equation 2 (S1 Equation 29; Generic_patient.m): additive Hill law for dopaminergic input D
    dopaminergic_input <- e0 + emax * Ce_delay^hill / (ec50^hill + Ce_delay^hill)
  })
}
