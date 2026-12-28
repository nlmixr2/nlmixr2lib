Buszko_2021_ticagrelor_morphine <- function() {
  description <- paste(
    "Mechanistic pharmacokinetic-pharmacodynamic (PK/PD) ODE model for oral ticagrelor,",
    "its active metabolite AR-C124910XX (TAM), and irreversible platelet P2Y12 receptor",
    "binding in healthy adults receiving a 180-mg ticagrelor loading dose coadministered",
    "with 5 mg intravenous morphine (Group M of Buszko 2021; crossover clinical trial",
    "NCT01369186, Hobl 2016). Four coupled ODEs describe intestinal drug amount (depot;",
    "zero-order gastric input of duration d1 = tin and rate D * ab, requiring rate = -2 on",
    "depot dose records, with parallel absorption ka into plasma), plasma ticagrelor",
    "(central), plasma AR-C124910XX (central_tam), and free platelet P2Y12 receptors",
    "(target). Morphine slows gastric-to-intestine transfer (ab) and prolongs the intestinal",
    "input window (tin), delaying and blunting peak plasma concentrations and early receptor",
    "blockade. Deterministic fit to group mean plasma concentrations by minimizing sum of",
    "squared deviations (no IIV; residual error SDs set to zero). The companion placebo arm",
    "is modellib('Buszko_2021_ticagrelor_placebo').",
    sep = " "
  )
  reference <- paste(
    "Buszko K, Kubica K, Hobl EL, Adamski P, Wnuk K, Jilma B, Kubica J.",
    "Pharmacokinetic Modeling of Morphine's Effect on Plasma Concentrations of Ticagrelor",
    "and Its Metabolite in Healthy Volunteers.",
    "Front Physiol. 2021;12:663170. doi:10.3389/fphys.2021.663170 (PMID 34248659).",
    sep = " "
  )
  vignette <- "Buszko_2021_ticagrelor"
  units <- list(time = "min", dosing = "umol", concentration = "umol/mL")

  compartmentData <- list(
    depot = list(
      analyte = "ticagrelor",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ticagrelor",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_tam = list(
      analyte = "AR-C124910XX (TAM)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "platelet P2Y12 receptor",
      units = "umol/mL",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "27 +/- 7 years (mean +/- SD)",
    sex_female_pct = 41.7,
    bmi = "23 +/- 3 kg/m^2 (mean +/- SD)",
    disease_state = paste(
      "Healthy adult volunteers (10 females, 14 males); free of NSAIDs, platelet inhibitors,",
      "steroids, coagulation disorders, relevant renal or hepatic impairment, or chronic",
      "infectious diseases; fasting and abstaining from smoking for at least 4 h pre-sampling.",
      sep = " "
    ),
    dose_range = paste(
      "180 mg (344.4526 umol) oral ticagrelor loading dose coadministered with 5 mg",
      "intravenous morphine or intravenous placebo (0.9% saline) in a double-blind,",
      "randomized, placebo-controlled crossover trial with a 14-day washout (NCT01369186;",
      "Hobl 2016). Table 3 additionally simulates 45, 90, 135, 180, and 360 mg doses.",
      sep = " "
    ),
    regions = "Austria (Department of Clinical Pharmacology, Medical University of Vienna)",
    notes = paste(
      "Patient-level data from Hobl et al. (2016), NCT01369186; LC-MS/MS plasma sampling",
      "at 0, 60, 120, 180, 240, and 360 min (Figure 3 also plots a 30-min point). ODEs",
      "solved in MATLAB R2017a (ode45); parameters fitted to group-mean profiles by grid",
      "search minimizing sum of squared deviations (SSD ~ 10^-8 [umol/cm^3]^2). This file",
      "encodes the concomitant 5 mg IV morphine arm (Group M, Table 2B); the placebo arm",
      "(Group P, Table 2A) is Buszko_2021_ticagrelor_placebo.",
      sep = " "
    )
  )

  ini({
    # Fixed physiological and literature constants (Materials and Methods, Mathematical Modeling; Results)
    lvc <- fixed(log(2700)); label("Plasma volume Vp; assumed 60% of blood volume (mL)") # Materials and Methods, Mathematical Modeling: 'Vp equals 2,700 cm^3'
    lkel <- fixed(log(log(2) / 420)); label("Ticagrelor elimination rate constant ba = ln(2)/420; literature value (1/min)") # Materials and Methods, Mathematical Modeling: 'ba = ln(2)/tau_a', 'tau_a = 7 h (i.e., 420 min)' (Teng and Butler 2010)
    lkel_tam <- fixed(log(1.35e-3)); label("AR-C124910XX elimination rate constant bb; literature value (1/min)") # Materials and Methods, Mathematical Modeling: 'tau_b = 8.5 h (i.e., 510 min) with elimination rate constant bb equal to 1.35 x 10^-3 min^-1'
    lkirrev <- fixed(log(40)); label("Ticagrelor irreversible platelet P2Y12 receptor binding rate constant kar (mL/(umol*min))") # Results: 'parameters kar and kbr were set to 40 cm^3 umol^-1 min^-1'
    lkirrev_tam <- fixed(log(40)); label("AR-C124910XX irreversible platelet P2Y12 receptor binding rate constant kbr (mL/(umol*min))") # Results: 'parameters kar and kbr were set to 40 cm^3 umol^-1 min^-1'
    lrbase_target <- fixed(log(1.91e-7)); label("Baseline free platelet P2Y12 receptor concentration r0; midpoint of 0.99-2.83e-7 (umol/mL)") # Materials and Methods, Mathematical Modeling: healthy platelet P2Y12 receptor concentration '(0.99-2.83) x 10^-7 [umol/ml]'

    # Estimated parameters for morphine group M (Table 2B, Experimental mean values, Optimal value)
    ld1 <- log(227); label("Duration of zero-order gastric-to-intestine input tin, morphine arm (min)") # Table 2B, row 'tin [min]', Experimental mean values Optimal value = 227
    lka <- log(48e-4); label("Intestinal-to-systemic absorption rate constant ka, morphine arm (1/min)") # Table 2B, row 'ka [min-1]', Experimental mean values Optimal value = 48 x 10^-4
    lkmet <- log(11e-3); label("Ticagrelor-to-AR-C124910XX conversion rate constant kab, morphine arm (1/min)") # Table 2B, row 'kab [min-1]', Experimental mean values Optimal value = 11 x 10^-3
    lkel_other <- log(65e-3); label("Ticagrelor loss rate to extra-platelet receptors and proteins ax, morphine arm (1/min)") # Table 2B, row 'ax [min-1]', Experimental mean values Optimal value = 65 x 10^-3
    lkel_other_tam <- log(29e-3); label("AR-C124910XX loss rate to extra-platelet receptors and proteins bx, morphine arm (1/min)") # Table 2B, row 'bx [min-1]', Experimental mean values Optimal value = 29 x 10^-3
    lkst <- log(17.1e-4); label("Gastric-to-intestine transfer rate constant ab, morphine arm (1/min)") # Table 2B, row 'ab [min-1]', Experimental mean values Optimal value = 17.1 x 10^-4

    # Residual error: deterministic unweighted SSD fit to group means; no statistical residual SD reported
    addSd <- fixed(0); label("Additive residual SD for ticagrelor; not published (umol/mL)") # Results: unweighted SSD fit on group means (SSD ~ 10^-8 [umol/cm^3]^2), residual SD not estimated
    addSd_tam <- fixed(0); label("Additive residual SD for AR-C124910XX; not published (umol/mL)") # Results: unweighted SSD fit on group means (SSD ~ 10^-8 [umol/cm^3]^2), residual SD not estimated
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    kel_tam <- exp(lkel_tam)
    kirrev <- exp(lkirrev)
    kirrev_tam <- exp(lkirrev_tam)
    rbase_target <- exp(lrbase_target)

    d1 <- exp(ld1)
    ka <- exp(lka)
    kmet <- exp(lkmet)
    kel_other <- exp(lkel_other)
    kel_other_tam <- exp(lkel_other_tam)
    kst <- exp(lkst)

    # Equations 1-4 (Buszko 2021, Mathematical Modeling).
    # Equation 1: d(tic_in)/dt = (D - tic_in) * ab - ka * tic_in for t <= tin,
    # and -ka * tic_in for t > tin. With f(depot) = ab * tin and dur(depot) = tin
    # (dose records carry rate = -2), the zero-order infusion rate into depot during
    # 0 <= tad(depot) <= tin is f * D / dur = D * ab and 0 thereafter, so adding
    # -in_window * kst * depot reproduces Equation 1 identically.
    if (tad(depot) <= d1) {
      in_window <- 1
    } else {
      in_window <- 0
    }
    d/dt(depot) <- -(ka + in_window * kst) * depot

    # Equations 2-3 written in amounts (umol; central = Vp * tic, central_tam = Vp * met),
    # algebraically identical to the paper's concentration ODEs because Vp is constant.
    d/dt(central) <- ka * depot - (kel + kmet + kel_other) * central -
      kirrev * central * target
    d/dt(central_tam) <- kmet * central - (kel_tam + kel_other_tam) * central_tam -
      kirrev_tam * central_tam * target

    # Equation 4: free platelet P2Y12 receptor concentration (umol/mL).
    d/dt(target) <- -kirrev * (central / vc) * target -
      kirrev_tam * (central_tam / vc) * target

    target(0) <- rbase_target
    f(depot) <- kst * d1
    dur(depot) <- d1

    Cc <- central / vc
    Cc_tam <- central_tam / vc
    pct_blocked <- (1 - target / rbase_target) * 100

    Cc ~ add(addSd)
    Cc_tam ~ add(addSd_tam)
  })
}
