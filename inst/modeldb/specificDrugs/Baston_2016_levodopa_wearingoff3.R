Baston_2016_levodopa_wearingoff3 <- function() {
  description <- "Individual levodopa pharmacokinetic-pharmacodynamic model of patient 3 of group 2 ('wearing-off' responder: motor fluctuations, tapping returns to baseline within the 4-h test) from Baston 2016 (Parkinson's disease, alternate finger tapping test after a single oral 100 mg levodopa / 25 mg benserazide dose). Plasma levodopa follows a two-compartment model with central and peripheral volumes fixed at 12 and 32 L, asymmetric inter-compartmental clearances (central-to-peripheral k21 and peripheral-to-central k12) and a total body clearance ketot. Oral absorption is represented, as in the paper, by a constant (zero-order) input into the central compartment lasting the period over which plasma levodopa rises; the dose is therefore given as an infusion into central. A Sheiner effect compartment receives levodopa at the fixed rate k31/V3 = 0.01 1/min and loses it at ke3/V3, and its concentration acts on the striatum after a pure delay T. The delayed effect-site concentration sets the dopaminergic input D of the basal ganglia network through a Hill law. D starts at D0 and saturates at Dmax: the paper's printed equation 6 adds Dmax to D0, but every fitted curve in Figures 7 and 8 is reproduced only when Dmax is the level D reaches (see the vignette). D is mapped to the alternate finger tapping frequency by the paper's basal ganglia network (modellib('Baston_2016_basalGanglia'), and the D-to-tapping curve of Figure 6). Parameters are this patient's individual estimates (Tables 2 and 3); the paper fitted each of six patients separately, so there is no between-subject variability, and no residual error model is reported."
  reference <- "Baston C, Contin M, Calandra Buonaura G, Cortelli P, Ursino M. A Mathematical Model of Levodopa Medication Effect on Basal Ganglia in Parkinson's Disease: An Application to the Alternate Finger Tapping Task. Front Hum Neurosci. 2016;10:280. doi:10.3389/fnhum.2016.00280"
  vignette <- "Baston_2016_levodopa"
  paper_specific_parameters <- c("tdelay")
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
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "56 years",
    sex_female_pct = 100,
    disease_state = "Idiopathic Parkinson's disease, group 2 (with motor fluctuations, 'wearing-off' responder); PD symptom duration 4 years, levodopa therapy 3.5 years, levodopa 450 mg/day, anti-parkinsonian co-therapy ropinirole 6.0 mg/day and rasagiline 1.0 mg/day, UPDRS III 29, Hoehn and Yahr 2",
    dose_range = "Single oral fasting dose of levodopa/benserazide 100/25 mg after a 12 h levodopa washout",
    regions = "Italy (Institute of Neurological Sciences, Bologna)",
    notes = "Group 2, Subject 3 of Table 1 (female, 56 years). One of six patients referred for levodopa therapeutic drug monitoring whose test results were modelled retrospectively; each patient was fitted separately. Plasma levodopa sampled pre-dose, every 15 min to 90 min and then every 30 min to 3 h; alternate finger tapping (taps in 60 s, most affected hand) recorded at the same times up to 4 h."
  )

  ini({
    # Plasma pharmacokinetics (Table 2, Nelder-Mead least-squares fit to plasma levodopa)
    lcl <- log(0.43); label("Total body clearance ketot = ke1 + k31 (L/min)") # Table 2, Group 2 Subject 3, ketot = 0.43 L/min
    lvc <- fixed(log(12)); label("Central volume V1 (L)") # Table 2 footnote 'V1 and V2 values were set a priori at 12 L and 32 L'
    lvp <- fixed(log(32)); label("Peripheral volume V2 (L)") # Table 2 footnote 'V1 and V2 values were set a priori at 12 L and 32 L'
    lq_c_p1 <- log(1.12); label("Central-to-peripheral inter-compartmental clearance k21 (L/min)") # Table 2, Group 2 Subject 3, K21 = 1.12 L/min (Equations 1 and 2)
    lq_p1_c <- log(1.57); label("Peripheral-to-central inter-compartmental clearance k12 (L/min)") # Table 2, Group 2 Subject 3, k12 = 1.57 L/min (Equations 1 and 2)

    # Effect compartment and delay (Table 3, set by hand to fit the tapping frequency)
    lk1e <- fixed(log(0.01)); label("Effect-compartment input rate k31/V3 (1/min)") # Table 3 footnote 'The absorption rate (k31/V3) was maintained at the same value (0.01) for all patients'
    lke0 <- log(0.035); label("Effect-compartment removal rate ke3/V3 (1/min)") # Table 3, Group 2 Subject 3, ke3/V3 = 0.035 1/min
    tdelay <- 0; label("Pure delay T between effect-compartment concentration and its action on the striatum (min)") # Table 3, Group 2 Subject 3, T = 0 min (Equation 5)

    # Hill law for the dopaminergic input D (Table 3; Equation 6, as-run form)
    le0 <- log(0.275); label("Basal dopaminergic input D0 before levodopa (unitless)") # Table 3, Group 2 Subject 3, D0 = 0.275
    lrmax_dopaminergic_input <- log(0.333); label("Maximal dopaminergic input Dmax reached at saturating levodopa (unitless)") # Table 3, Group 2 Subject 3, Dmax = 0.333 (level, not increment: Figures 7 and 8)
    lec50 <- log(0.20); label("Effect-site levodopa concentration at half-maximal effect Dc50 (ug/mL)") # Table 3, Group 2 Subject 3, Dc50 = 0.20 ug/mL
    hill <- 8; label("Hill coefficient N (unitless)") # Table 3, Group 2 Subject 3, N = 8
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q_c_p1 <- exp(lq_c_p1)
    q_p1_c <- exp(lq_p1_c)
    k1e <- exp(lk1e)
    ke0 <- exp(lke0)
    e0 <- exp(le0)
    rmax_dopaminergic_input <- exp(lrmax_dopaminergic_input)
    ec50 <- exp(lec50)

    # Equations 1 and 2 written for amounts: V1 dc1/dt = -(k21 + ketot) c1 + k12 c2 + i,
    # V2 dc2/dt = k21 c1 - k12 c2. The oral input i is a zero-order infusion into central.
    d/dt(central) <- -(q_c_p1 + cl) / vc * central + q_p1_c / vp * peripheral1
    d/dt(peripheral1) <- q_c_p1 / vc * central - q_p1_c / vp * peripheral1

    Cc <- central / vc

    # Equation 3 divided by V3; the effect state is a concentration (ug/mL) and
    # does not feed back on plasma (ke1 + k31 is lumped in ketot).
    d/dt(effect) <- k1e * Cc - ke0 * effect
    Ce <- effect

    # Equation 5: pure delay T
    Ce_delay <- delay(effect, tdelay)

    # Equation 6, as-run form: D rises from D0 to Dmax
    dopaminergic_input <- e0 + (rmax_dopaminergic_input - e0) * Ce_delay^hill / (ec50^hill + Ce_delay^hill)
  })
}
