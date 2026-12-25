FDA_1996_remifentanil <- function() {
  description <- "Three-compartment effect-site PK/PD model for intravenous remifentanil in healthy adults, linking arterial concentration to the EEG spectral-edge frequency through a first-order effect compartment and a sigmoid inhibitory Emax (Hill) model; disposition and concentration-effect parameters from study USA-104 and the baseline/maximal EEG effect from study USA-216, fitted by the sponsor and reviewed by the FDA (NDA 20-630, 1996)."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology and Biopharmaceutics Review, NDA 20-630",
    "(remifentanil hydrochloride, Ultiva), submission ORIG-1, approval date",
    "1996-07-12. PK/PD models fitted by the sponsor (investigator D.R. Stanski,",
    "Stanford University; studies USA-104 and USA-216), reviewed by the FDA.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020630Orig1s000rev.pdf",
    sep = " "
  )
  vignette <- "FDA_1996_remifentanil"
  units <- list(
    time = "min",
    dosing = "ug",
    concentration = "ng/mL"
  )
  # Disposition reported per kilogram of body weight (mL/kg, mL/min/kg); the
  # review notes remifentanil PK correlates with (ideal) body weight. Scaled
  # here to a 70 kg reference adult so volumes are in L and clearances in
  # L/min. With central / vc, a dose in ug gives ug/L = ng/mL.

  compartmentData <- list(
    central = list(analyte = "remifentanil", units = "ug", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "remifentanil", units = "ug", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "remifentanil", units = "ug", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "remifentanil", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 2L,
    age_range = "young healthy adults (USA-104); 40-85 years (USA-216)",
    sex_female_pct = 0,
    disease_state = "Healthy adult volunteers (no surgery; EEG spectral-edge pharmacodynamics)",
    dose_range = "Constant-rate intravenous infusion 1-8 ug/kg/min for up to 20 min",
    notes = "Structural PK and the concentration-effect parameters (IC50, keo, gamma) are from study USA-104, an open-label EEG spectral-edge PK/PD study; Part I dose-ranging in 10 healthy young men (1, 1.5, 2, 4, 8 ug/kg/min), Part II a remifentanil-vs-alfentanil comparison in healthy men (2-3 ug/kg/min), Part III in women. The disposition values used here are the geometric means of the individual three-compartment fits in Part II (FDA review Table 88, reviewer pages 77-78), and the IC50 / T-half-keo / gamma are the Part II means (reviewer page 20). The baseline (E0) and maximal (Emax) spectral-edge values, which USA-104 did not tabulate, are the middle-aged-male geometric means from the integrated age/sex study USA-216 (investigator D.R. Stanski; reviewer Tables 63 and 64). The review reports no gender or age effect on remifentanil pharmacodynamics and only a modest central-volume difference by sex; it recommends halving the initial dose above 65 years. The same underlying data were later published as Minto et al. (Anesthesiology 1997;86:10-23) and are distributed as nlme::Remifentanil; the Monolix re-analysis of that data set is modellib('Traynard_2020_remifentanil')."
  )

  ini({
    # -----------------------------------------------------------------------
    # Pharmacokinetics: standard three-compartment disposition, geometric
    # means of the individual fits in study USA-104 Part II (healthy adult
    # men, remifentanil 2-3 ug/kg/min). FDA review Table 88 ('USA-104 (Part
    # II) Remifentanil Pharmacokinetic Parameter Estimates', reviewer pages
    # 77-78), 'G Mean' row: central volume 97.3 mL/kg, clearance
    # 35.5 mL/min/kg, and micro rate constants k10 0.365, k12 0.203,
    # k21 0.182, k13 0.0170, k31 0.0191 /min. Scaled to 70 kg; the peripheral
    # clearances and volumes are derived from the micro-constants and central
    # volume (Q2 = k12*Vc, V2 = Q2/k21, Q3 = k13*Vc, V3 = Q3/k31).
    # -----------------------------------------------------------------------
    lvc <- log(6.811)
    label("Central (arterial) volume V1 for 70 kg (L)") # Table 88 G Mean central 97.3 mL/kg * 70 kg
    lcl <- log(2.485)
    label("Elimination clearance CL for 70 kg (L/min)") # Table 88 G Mean 35.5 mL/min/kg * 70 kg (= k10 0.365 * Vc)
    lq <- log(1.383)
    label("Intercompartmental clearance Q2, central-peripheral1 for 70 kg (L/min)") # k12 0.203 /min * Vc 6.811 L
    lvp <- log(7.597)
    label("Peripheral1 volume V2 for 70 kg (L)") # Q2 1.383 / k21 0.182 /min
    lq2 <- log(0.1158)
    label("Intercompartmental clearance Q3, central-peripheral2 for 70 kg (L/min)") # k13 0.0170 /min * Vc 6.811 L
    lvp2 <- log(6.062)
    label("Peripheral2 volume V3 for 70 kg (L)") # Q3 0.1158 / k31 0.0191 /min

    # -----------------------------------------------------------------------
    # Pharmacodynamics: EEG spectral edge (Hz) via a first-order effect
    # compartment and a sigmoid inhibitory Emax (Hill) model, FDA review
    # reviewer page 19: E(t) = E0 - Emax * Ce^gamma / (IC50^gamma + Ce^gamma).
    # IC50, T-half-keo and gamma are the USA-104 Part II ('II-Remifentanil')
    # means (reviewer page 20, 'USA-104 Remifentanil PD Mean Data'). E0 and
    # Emax were fitted in USA-104 but not tabulated there; the values used are
    # the USA-216 middle-aged-male geometric means (reviewer Tables 64 and 63).
    # -----------------------------------------------------------------------
    lic50 <- log(20)
    label("Effect-site concentration giving half-maximal EEG effect IC50 (ng/mL)") # page 20 Phase II-Remifentanil IC50 = 20 +/- 5 ng/mL
    lke0 <- log(0.8664)
    label("Effect-compartment equilibration rate constant keo (1/min)") # page 20 II-Remifentanil T-half-keo 0.8 min; keo = log(2)/0.8
    hill <- 4.8
    label("Hill / sigmoidicity coefficient gamma (unitless)") # page 20 II-Remifentanil gamma = 4.8 +/- 2.3 (fitted on natural scale, PC-Nonlin)
    lrbase <- log(22.68)
    label("Baseline EEG spectral edge E0 (Hz)") # USA-216 middle-aged males, reviewer Table 64 geometric mean E0 = 22.68 Hz
    lemax <- log(17.26)
    label("Maximal reduction in EEG spectral edge Emax (Hz)") # USA-216 middle-aged males, reviewer Table 63 geometric mean Emax = 17.26 Hz

    # Residual error: the review reports individual two-stage compartmental /
    # PC-Nonlin fits, not a population error model, so no SIGMA is available
    # for either output. Fixed at zero (typical-value model).
    propSd <- fixed(0)
    label("Proportional residual error on remifentanil concentration; ZERO - not reported by the source (fraction)") # not reported
    addSd_spectral_edge <- fixed(0)
    label("Additive residual error on EEG spectral edge; ZERO - not reported by the source (Hz)") # not reported
  })
  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    ic50 <- exp(lic50)
    ke0 <- exp(lke0)
    rbase <- exp(lrbase)
    emax <- exp(lemax)

    # Intravenous infusion into the central (arterial) compartment, linear
    # elimination, two peripheral compartments.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc

    # Effect-site concentration lags arterial concentration by keo.
    d/dt(effect) <- ke0 * (Cc - effect)
    ce <- effect

    spectral_edge <- rbase - emax * ce^hill / (ic50^hill + ce^hill)

    Cc ~ prop(propSd)
    spectral_edge ~ add(addSd_spectral_edge)
  })
}
