Shanechi_2013_propofol <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment effect-site PK/PD model relating a",
    "propofol infusion to the EEG burst-suppression probability (BSP) in a",
    "rodent model of medically-induced coma (Shanechi 2013). This is the",
    "plant (process) model that the paper's brain-machine interface uses for",
    "closed-loop control; the Bayesian state estimator and the LQR / model-",
    "predictive controllers built on top of it are control algorithms, not",
    "part of the pharmacological model, and are not reproduced here. A central",
    "plasma compartment receives the infusion, is eliminated at kel, and",
    "exchanges reversibly (k12 forward, k21 back) with a brain / effect-site",
    "compartment; the brain state drives BSP through a fixed hyperbolic",
    "(logistic) link, BSP = (1 - exp(-xe)) / (1 + exp(-xe)) = tanh(xe/2)",
    "(Eq 1), the brain's instantaneous probability of EEG suppression. The two",
    "compartment states are DIMENSIONLESS latent measures of concentration",
    "(the paper fits the model in arbitrary internal units and reports no",
    "plasma-concentration or mg dosing scale), so the infusion rate and both",
    "states are unitless and BSP, in [0, 1], is the only physically",
    "interpretable output. Rate constants are per second (the paper",
    "discretises the continuous model at a 1 s step). Parameters are the",
    "individual system-identification fit of the animal used for the paper's",
    "simulations (Figure 2b); the alternative Figure 2a animal and the second-",
    "order origin of the ODEs are discussed in the vignette.",
    sep = " "
  )
  reference <- paste(
    "Shanechi MM, Chemali JJ, Liberman M, Solt K, Brown EN. (2013).",
    "A brain-machine interface for control of medically-induced coma.",
    "PLoS Comput Biol 9(10):e1003284.",
    "doi:10.1371/journal.pcbi.1003284. PMCID: PMC3814408.",
    sep = " "
  )
  vignette <- "Shanechi_2013_propofol"
  units <- list(time = "s", dosing = "unitless", concentration = "unitless")
  # Time is in SECONDS: the continuous two-compartment model (Eq 2-5) is
  # discretised at a step of Delta = 1 s (Simulations section, "discretization
  # step ... 1 sec"), and the fitted rate constants (Figure 2 legend) are
  # therefore per-second. dosing / concentration are "unitless" because the
  # states x_c and x_e are dimensionless latent measures of concentration: the
  # paper carries no plasma-concentration assay and no mg dosing scale, and BSP
  # (a probability in [0, 1]) is the only physically interpretable output.

  dosing <- "central"

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "propofol",
      units = "unitless",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "propofol",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat",
    n_subjects = 3L,
    n_studies = 1L,
    weight_range = "366-422 g",
    disease_state = paste(
      "Healthy adult rats under propofol-induced burst suppression, a rodent",
      "model of medically-induced coma. EEG recorded with extradural",
      "electrodes; propofol delivered by tail-vein infusion."
    ),
    dose_range = paste(
      "Preliminary propofol boluses for per-animal system identification, then",
      "a manual induction bolus followed by closed-loop infusion (mean session",
      "62 min) targeting low / medium / high burst-suppression levels. Figure 5",
      "capped the infusion at 2.4 mg/min; the model's internal infusion units",
      "are not calibrated to mg."
    ),
    regions = "USA (Massachusetts General Hospital, Boston)",
    notes = paste(
      "Three rats (366, 391, 422 g), each used in two real-time experiments",
      "(six sessions). The structural model was fitted per animal by nonlinear",
      "least squares to a BSP trace estimated from the thresholded EEG",
      "(Eq 29). The packaged parameters are the Figure 2b animal, used for the",
      "paper's simulation-based verification; the Figure 2a animal gave",
      "(k_ce, k_ec, k_c0) = (5.6e-5, 0.078, 0.006) 1/s. No between-animal",
      "variability or residual-error model is reported: the paper's binomial",
      "suppression-count observation (Eq 7) is the Bayesian estimator's",
      "measurement model, not a population residual, so this deterministic",
      "structural model carries neither."
    )
  )

  ini({
    # Figure 2b individual system-identification fit (Results, System
    # Identification; "estimated parameters for Figures 2a and 2b are ...").
    # The paper parameterises the two-compartment model directly in micro-rate
    # constants (k_ce, k_ec, k_c0); there is no clearance / volume. Reported
    # as per-second rate constants (Delta = 1 s discretisation). Mapping to the
    # canonical micro-constant names: k_ce = central -> brain = k12;
    # k_ec = brain -> central = k21; k_c0 = elimination from central = kel.
    lk12 <- log(2.7e-5)
    label("Central -> brain (effect-site) transfer rate constant, k_ce (1/s)") # Figure 2b: k_ce = 2.7e-5 1/s
    lk21 <- log(0.048)
    label("Brain (effect-site) -> central transfer rate constant, k_ec (1/s)") # Figure 2b: k_ec = 0.048 1/s
    lkel <- log(0.004)
    label("Elimination rate constant from the central compartment, k_c0 (1/s)") # Figure 2b: k_c0 = 0.004 1/s
  })

  model({
    # Micro-constants (estimated directly; no CL / V in this model).
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)

    # Two-compartment linear disposition, Eq 2-5 (the forward-Euler
    # discretisation A, B matrices written as the underlying continuous ODEs).
    # Propofol infusion enters the central (plasma) compartment; B = [Delta; 0].
    # central (x_c): dosing in, elimination (kel), reversible exchange with the
    # brain/effect-site compartment (k12 out, k21 back).
    d/dt(central) <- -(k12 + kel) * central + k21 * peripheral1
    # peripheral1 (x_e): the brain / effect-site latent state that drives BSP.
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Burst-suppression probability, Eq 1: a fixed hyperbolic (logistic) link
    # from the brain/effect-site state to the instantaneous probability of EEG
    # suppression, BSP = (1 - exp(-xe)) / (1 + exp(-xe)) = tanh(xe / 2), in
    # [0, 1] for a non-negative xe. This is the paper's control signal and the
    # only physically interpretable output; the states are dimensionless.
    BSP <- (1 - exp(-peripheral1)) / (1 + exp(-peripheral1))
  })
}
