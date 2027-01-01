Sadeghipour_2020_EGF_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, U251/A431 subcutaneous xenograft). Paired-agent fluorescence-guided-surgery",
    "tracer-kinetic model for a peptide-class imaging agent (targeted: IRDye 800CW-EGF; co-injected",
    "control: IRDye 700DX). A tumour-targeted agent distributes reversibly between a free interstitial",
    "space and a specifically-bound space while a chemically-similar untargeted control agent occupies",
    "only the free space; both are driven by the same biexponential plasma input function. The two",
    "region-of-interest signals (targeted and control fluorescence) are the fractional-plasma-volume",
    "weighted plasma signal plus the interstitial tissue signal. Deterministic typical-value model",
    "(no between-subject random effects or residual-error model reported). Compartment rate constants",
    "default to the tumour-tissue values of Table 1; reproduce normal/healthy tissue by overriding",
    "kextrav/kefflux with the Table 1 'Normal' row and setting Bavail = 0 (no available receptor).",
    sep = " "
  )
  reference <- paste(
    "Sadeghipour N, Rangnekar A, Folaron MR, Strawbridge RR, Samkoe KS, Davis SC, Tichauer KM. (2020).",
    "Prediction of optimal contrast times post-imaging agent administration to inform personalized",
    "fluorescence-guided surgery. J Biomed Opt 25(11):116005. doi:10.1117/1.JBO.25.11.116005.",
    sep = " "
  )
  vignette <- "Sadeghipour_2020_fluorescence_guided_surgery"

  # tracerFree / tracerBound / controlFree are genuinely paper-mechanistic tissue states (free and
  # specifically-bound targeted agent, and free control agent, in a tissue region of interest); none
  # maps to a canonical PK compartment role.
  paper_specific_compartments <- c("tracer_unbound", "tracer_bound", "control_unbound")

  paper_specific_parameters <- c(
    "kextrav",
    "kefflux",
    "Bavail",
    "f_vascular",
    "scaleTarget",
    "scaleControl"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "n/a (no exogenous dosing event; tissue uptake is driven by the analytic biexponential plasma",
      "input function Cp(t) = A*exp(-alpha*t) + B*exp(-beta*t))"
    ),
    concentration = "a.u. (arbitrary fluorescence units; channels normalized to a common early-time-point scale)"
  )

  compartmentData <- list(
    tracer_unbound = list(
      analyte = "IRDye 800CW-EGF (targeted)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    tracer_bound = list(
      analyte = "IRDye 800CW-EGF (targeted, receptor-bound)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    control_unbound = list(
      analyte = "IRDye 700DX (untargeted control)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (U251 and A431 subcutaneous xenograft)",
    n_subjects = 12,
    n_studies = 1,
    disease_state = "human cancer xenograft (U251 moderate-EGFR glioblastoma; A431 high-EGFR epidermoid)",
    dose_range = "1 nmol each of targeted and control agent, intravenous tail-vein co-injection",
    regions = "not reported",
    notes = paste(
      "Peptide group: 12 immune-deficient SCID mice, six implanted with U251 and six with A431; one",
      "A431 mouse excluded. Simultaneous targeted (IRDye 800CW-EGF) and control (IRDye 700DX) imaging",
      "preinjection then at ~2 min intervals for 1 h on an Odyssey scanner. Original EGF data from the",
      "cited prior publication (reference 29). Tissue rate constants in Table 1 for peptide U251 were",
      "estimated from the experimental data of this study.",
      sep = " "
    )
  )

  ini({
    # ===================== Biexponential plasma input function =====================
    # Cp(t) = A*exp(-alpha*t) + B*exp(-beta*t), the population plasma kinetics of the agent. For the
    # EGF peptide the A, B, alpha, beta were fitted with MATLAB lsqcurvefit (Sadeghipour 2020,
    # Sec 2.5). Dimensionless amplitudes; rate constants in 1/min. Fixed here (this packaged model
    # reproduces the published typical-value simulation, Table 1, rather than re-estimating it).
    frac_distribution_plasma <- fixed(0.02)
    label("Plasma distribution fraction A (unitless)") # Table 1 'A' peptide = 0.02
    alpha <- fixed(0.3)
    label("Plasma distribution phase constant alpha (1/min)") # Table 1 'alpha' peptide = 0.3
    frac_elimination_plasma <- fixed(2e-3)
    label("Plasma elimination fraction B (unitless)") # Table 1 'B' peptide = 2E-03
    beta <- fixed(6e-4)
    label("Plasma elimination phase constant beta (1/min)") # Table 1 'beta' peptide = 6E-04

    # ===================== Tissue extravasation / efflux (shared by targeted & control) =====================
    # K1 (extravasation, plasma->tissue) and k2 (efflux, tissue->plasma) were assumed equal between
    # the chemically-similar targeted and control agents (Sadeghipour 2020, Sec 2.1). Default = the
    # TUMOUR-tissue means of Table 1 (peptide, U251/A431). Override with the 'Normal' row
    # (K1 0.1, k2 0.02) for healthy tissue. The +/- SD in Table 1 is within-group biological
    # variability of the K1/k2 maps, not a fitted random effect, and is not encoded as an eta.
    kextrav <- fixed(0.4)
    label("Extravasation rate constant K1, plasma -> tumour tissue (1/min)") # Table 1 'Tumor K1' peptide = 0.4 +/- 0.2
    kefflux <- fixed(0.2)
    label("Efflux rate constant k2, tumour tissue -> plasma (1/min)") # Table 1 'Tumor k2' peptide = 0.2 +/- 0.2

    # ===================== Specific binding of the targeted agent =====================
    # In-tissue binding: k3 = kon * Bavail (association), k4 = koff (dissociation). kon/koff from
    # Table 1. The in-vivo binding potential BP = k3/k4 = Bavail/KD. Bavail (available target
    # concentration) is the per-tumour quantity a user sets; it only scales contrast magnitude, not
    # the time of maximum contrast (Sadeghipour 2020, Discussion). Default Bavail = KD so BP = 1,
    # consistent with the ~2:1 targeted:control equilibrium plateau observed for U251 peptide in
    # Fig 2(a). Set Bavail = 0 to reproduce receptor-free normal tissue; the paper used Bavail = 150 nM
    # for human high-overexpression predictions (Sec 3.2).
    kon <- fixed(0.1)
    label("In-vitro association (on) rate constant kon (1/(nM*min))") # Table 1 'kon' peptide = 0.1
    koff <- fixed(0.1)
    label("Dissociation (off) rate constant k4 = koff (1/min)") # Table 1 'koff' peptide = 0.1
    Bavail <- fixed(1)
    label("Available target concentration Bavail, BP = Bavail/KD with KD = 1 nM (nM)") # Bavail = KD (BP=1); Table 1 'KD' peptide = 1

    # ===================== Signal-weighting constants =====================
    # Fractional plasma (blood) volume vp weights the intravascular signal in the ROI. Not tabulated
    # for the preclinical model; set to a small nominal value. Under the paper's long-time-imaging
    # assumption (vp*Cp << free tissue signal, Sec 2.1 assumption 3) this term is negligible.
    f_vascular <- fixed(0.05)
    label("Fractional plasma (blood) volume in the ROI (unitless)") # not tabulated; nominal (see vignette Errata)
    # eta_T / eta_C relate measured signal to tissue concentration. Only their relative scale matters;
    # the two fluorescence channels were normalized to a common early-time-point scale (Sec 2.4), so
    # the ratio is set to 1. Arbitrary a.u. scale.
    scaleTarget <- fixed(1)
    label("Targeted-channel signal scale eta_T, arbitrary a.u. per unit concentration (unitless)") # arbitrary a.u.; channels normalized (Sec 2.4)
    scaleControl <- fixed(1)
    label("Control-channel signal scale eta_C, arbitrary a.u. per unit concentration (unitless)") # arbitrary a.u.; channels normalized (Sec 2.4)

    # Deterministic model: no residual-error model was reported for the compartmental simulation. A
    # small fixed proportional SD is supplied only so each endpoint carries a valid residual for
    # simulation; it is not a fitted value.
    propSd_fluorTargeted <- fixed(0.1)
    label("Proportional residual SD on targeted ROI signal (fraction)") # not reported; nominal (see vignette Errata)
    propSd_fluorControl <- fixed(0.1)
    label("Proportional residual SD on control ROI signal (fraction)") # not reported; nominal (see vignette Errata)
  })

  model({
    # Biexponential plasma input function, Sadeghipour 2020 Sec 2.5. Shared by targeted and control
    # agents (assumption 2: equivalent plasma input functions).
    Cp <- frac_distribution_plasma * exp(-alpha * t) + frac_elimination_plasma * exp(-beta * t)

    # Specific-binding association micro-constant k3 = kon * Bavail (Sadeghipour 2020 Sec 2.5,
    # "in-vivo specific binding rate constant ... product of Bavail and the in-vitro on-rate kon").
    k3 <- kon * Bavail

    # Targeted agent, Eqs. (3)-(4): free interstitial space exchanges with plasma (K1 in, k2 out) and
    # with the specifically-bound space (k3 bind, koff unbind).
    d/dt(tracer_unbound) <- kextrav * Cp - (kefflux + k3) * tracer_unbound + koff * tracer_bound
    d/dt(tracer_bound) <- k3 * tracer_unbound - koff * tracer_bound
    # Control agent, Eq. (5): free interstitial space only (no specific binding), same K1/k2.
    d/dt(control_unbound) <- kextrav * Cp - kefflux * control_unbound
    tracer_unbound(0) <- 0
    tracer_bound(0) <- 0
    control_unbound(0) <- 0

    # Region-of-interest signals, Eqs. (1)-(2): fractional-plasma-volume-weighted plasma signal plus
    # (1-vp)-weighted tissue signal (targeted tissue = free + bound; control tissue = free).
    fluorTargeted <- scaleTarget * (f_vascular * Cp + (1 - f_vascular) * (tracer_unbound + tracer_bound))
    fluorControl <- scaleControl * (f_vascular * Cp + (1 - f_vascular) * control_unbound)
    fluorTargeted ~ prop(propSd_fluorTargeted)
    fluorControl ~ prop(propSd_fluorControl)
  })
}
