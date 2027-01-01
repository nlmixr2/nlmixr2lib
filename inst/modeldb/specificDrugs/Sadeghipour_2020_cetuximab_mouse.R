Sadeghipour_2020_cetuximab_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, U251 subcutaneous xenograft). Paired-agent fluorescence-guided-surgery",
    "tracer-kinetic model for an antibody-class imaging agent (targeted: IRDye 800CW cetuximab;",
    "co-injected control: IRDye 700DX mouse IgG). A tumour-targeted agent distributes reversibly",
    "between a free interstitial space and a specifically-bound space while a chemically-similar",
    "untargeted control agent occupies only the free space; both are driven by the same biexponential",
    "plasma input function. The two region-of-interest signals (targeted and control fluorescence) are",
    "the fractional-plasma-volume weighted plasma signal plus the interstitial tissue signal.",
    "Deterministic typical-value model (no between-subject random effects or residual-error model",
    "reported). Rate constants default to the tumour-tissue values of Table 1; for the antibody the",
    "tumour and normal K1/k2 are equal, so tissue contrast arises entirely from specific binding (set",
    "Bavail = 0 to reproduce receptor-free normal tissue). Antibody kinetics are slow: the experiment",
    "ran to 10 h without reaching equilibrium.",
    sep = " "
  )
  reference <- paste(
    "Sadeghipour N, Rangnekar A, Folaron MR, Strawbridge RR, Samkoe KS, Davis SC, Tichauer KM. (2020).",
    "Prediction of optimal contrast times post-imaging agent administration to inform personalized",
    "fluorescence-guided surgery. J Biomed Opt 25(11):116005. doi:10.1117/1.JBO.25.11.116005.",
    sep = " "
  )
  vignette <- "Sadeghipour_2020_fluorescence_guided_surgery"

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
      analyte = "IRDye 800CW cetuximab (targeted)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    tracer_bound = list(
      analyte = "IRDye 800CW cetuximab (targeted, receptor-bound)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    control_unbound = list(
      analyte = "IRDye 700DX mouse IgG (untargeted control)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (U251 subcutaneous xenograft)",
    n_subjects = 3,
    n_studies = 1,
    disease_state = "human U251 glioblastoma xenograft (moderate EGFR)",
    dose_range = "1 nmol each of targeted and control agent, intravenous tail-vein co-injection",
    regions = "not reported",
    notes = paste(
      "Antibody group: three immune-deficient SCID mice with U251 thigh xenografts. Simultaneous",
      "targeted (IRDye 800CW cetuximab) and control (IRDye 700DX IgG) imaging preinjection, then every",
      "minute for the first 15 min and then every 1 h to a total of 10 h (IACUC limit) on an Odyssey",
      "system; equilibrium was not reached within 10 h. One of the three mice had ~5x higher tumour",
      "uptake than the other two.",
      sep = " "
    )
  )

  ini({
    # ===================== Biexponential plasma input function =====================
    # Cp(t) = A*exp(-alpha*t) + B*exp(-beta*t). For antibody the plasma kinetics were obtained from
    # the cited previous study (Sadeghipour 2020, Sec 2.5). Fixed (reproduces the published
    # typical-value simulation, Table 1).
    frac_distribution_plasma <- fixed(0.4)
    label("Plasma distribution fraction A (unitless)") # Table 1 'A' antibody = 0.4
    alpha <- fixed(0.03)
    label("Plasma distribution phase constant alpha (1/min)") # Table 1 'alpha' antibody = 0.03
    frac_elimination_plasma <- fixed(0.5)
    label("Plasma elimination fraction B (unitless)") # Table 1 'B' antibody = 0.5
    beta <- fixed(3e-4)
    label("Plasma elimination phase constant beta (1/min)") # Table 1 'beta' antibody = 3E-04

    # ===================== Tissue extravasation / efflux (shared by targeted & control) =====================
    # Default = the TUMOUR-tissue values of Table 1 (antibody). The 'Normal' row (K1 2E-04, k2 8E-03)
    # equals the tumour row, so contrast comes entirely from binding. Antibody K1/k2 were taken from
    # the references (no within-group SD reported for the antibody class).
    kextrav <- fixed(2e-4)
    label("Extravasation rate constant K1, plasma -> tumour tissue (1/min)") # Table 1 'Tumor K1' antibody = 2E-04
    kefflux <- fixed(8e-3)
    label("Efflux rate constant k2, tumour tissue -> plasma (1/min)") # Table 1 'Tumor k2' antibody = 8E-03

    # ===================== Specific binding of the targeted agent =====================
    # k3 = kon * Bavail (association), k4 = koff (dissociation); BP = k3/k4 = Bavail/KD. Default
    # Bavail = KD so BP = 1. For the antibody the 10 h experiment did not reach equilibrium, so the
    # observed targeted:control ratio in Fig 2(d) is not a clean equilibrium read; BP = 1 is the
    # neutral reference. Set Bavail = 0 for receptor-free normal tissue; Bavail = 150 nM was used for
    # the paper's human high-overexpression predictions.
    kon <- fixed(0.16)
    label("In-vitro association (on) rate constant kon (1/(nM*min))") # Table 1 'kon' antibody = 0.16
    koff <- fixed(0.07)
    label("Dissociation (off) rate constant k4 = koff (1/min)") # Table 1 'koff' antibody = 0.07
    Bavail <- fixed(0.4)
    label("Available target concentration Bavail, BP = Bavail/KD with KD = 0.4 nM (nM)") # Bavail = KD (BP=1); Table 1 'KD' antibody = 0.4

    # ===================== Signal-weighting constants =====================
    f_vascular <- fixed(0.05)
    label("Fractional plasma (blood) volume in the ROI (unitless)") # not tabulated; nominal (see vignette Errata)
    scaleTarget <- fixed(1)
    label("Targeted-channel signal scale eta_T, arbitrary a.u. per unit concentration (unitless)") # arbitrary a.u.; channels normalized (Sec 2.4)
    scaleControl <- fixed(1)
    label("Control-channel signal scale eta_C, arbitrary a.u. per unit concentration (unitless)") # arbitrary a.u.; channels normalized (Sec 2.4)

    propSd_fluorTargeted <- fixed(0.1)
    label("Proportional residual SD on targeted ROI signal (fraction)") # not reported; nominal (see vignette Errata)
    propSd_fluorControl <- fixed(0.1)
    label("Proportional residual SD on control ROI signal (fraction)") # not reported; nominal (see vignette Errata)
  })

  model({
    # Biexponential plasma input, shared by targeted and control agents (assumption 2).
    Cp <- frac_distribution_plasma * exp(-alpha * t) + frac_elimination_plasma * exp(-beta * t)
    # Specific-binding association micro-constant k3 = kon * Bavail (Sec 2.5).
    k3 <- kon * Bavail
    # Targeted agent, Eqs. (3)-(4); control agent, Eq. (5) (no specific binding, same K1/k2).
    d/dt(tracer_unbound) <- kextrav * Cp - (kefflux + k3) * tracer_unbound + koff * tracer_bound
    d/dt(tracer_bound) <- k3 * tracer_unbound - koff * tracer_bound
    d/dt(control_unbound) <- kextrav * Cp - kefflux * control_unbound
    tracer_unbound(0) <- 0
    tracer_bound(0) <- 0
    control_unbound(0) <- 0
    # ROI signals, Eqs. (1)-(2).
    fluorTargeted <- scaleTarget * (f_vascular * Cp + (1 - f_vascular) * (tracer_unbound + tracer_bound))
    fluorControl <- scaleControl * (f_vascular * Cp + (1 - f_vascular) * control_unbound)
    fluorTargeted ~ prop(propSd_fluorTargeted)
    fluorControl ~ prop(propSd_fluorControl)
  })
}
