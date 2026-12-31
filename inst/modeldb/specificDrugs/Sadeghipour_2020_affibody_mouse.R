Sadeghipour_2020_affibody_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, U251 subcutaneous xenograft). Paired-agent fluorescence-guided-surgery",
    "tracer-kinetic model for an antibody-mimetic (affibody) imaging agent (targeted: IRDye 800CW",
    "anti-EGFR affibody; co-injected control: IRDye 680RD negative-control affibody). A tumour-targeted",
    "agent distributes reversibly between a free interstitial space and a specifically-bound space",
    "while a chemically-similar untargeted control agent occupies only the free space; both are driven",
    "by the same biexponential plasma input function. The two region-of-interest signals (targeted and",
    "control fluorescence) are the fractional-plasma-volume weighted plasma signal plus the",
    "interstitial tissue signal. Deterministic typical-value model (no between-subject random effects",
    "or residual-error model reported). Rate constants default to the tumour-tissue values of Table 1;",
    "for the affibody the tumour and normal K1/k2 are equal, so tissue contrast arises entirely from",
    "specific binding (set Bavail = 0 to reproduce receptor-free normal tissue).",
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
      analyte = "IRDye 800CW anti-EGFR affibody (targeted)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    tracer_bound = list(
      analyte = "IRDye 800CW anti-EGFR affibody (targeted, receptor-bound)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    control_unbound = list(
      analyte = "IRDye 680RD negative-control affibody (untargeted control)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (U251 subcutaneous xenograft)",
    n_subjects = 6,
    n_studies = 1,
    disease_state = "human U251 glioblastoma xenograft (moderate EGFR)",
    dose_range = "0.2 nmol each of targeted and control affibody, intravenous tail-vein co-injection",
    regions = "not reported",
    notes = paste(
      "Affibody group: six athymic nude mice implanted with U251 glioblastoma (right flank); one",
      "mouse excluded (extravascular injection). Tumours imaged at 100-150 mm3. Scanning every minute",
      "for the first 15 min then every 2-5 min to 40 min on an Odyssey system. Original affibody data",
      "from the cited prior publication (reference 30).",
      sep = " "
    )
  )

  ini({
    # ===================== Biexponential plasma input function =====================
    # Cp(t) = A*exp(-alpha*t) + B*exp(-beta*t). For affibody the plasma kinetics were obtained from
    # the cited previous study (Sadeghipour 2020, Sec 2.5). Fixed (reproduces the published
    # typical-value simulation, Table 1).
    frac_distribution_plasma <- fixed(0.6)
    label("Plasma distribution fraction A (unitless)") # Table 1 'A' affibody = 0.6
    alpha <- fixed(0.2)
    label("Plasma distribution phase constant alpha (1/min)") # Table 1 'alpha' affibody = 0.2
    frac_elimination_plasma <- fixed(0.4)
    label("Plasma elimination fraction B (unitless)") # Table 1 'B' affibody = 0.4
    beta <- fixed(5e-3)
    label("Plasma elimination phase constant beta (1/min)") # Table 1 'beta' affibody = 5E-03

    # ===================== Tissue extravasation / efflux (shared by targeted & control) =====================
    # Default = the TUMOUR-tissue means of Table 1 (affibody, U251). For the affibody the 'Normal'
    # row (K1 0.01, k2 0.3) is identical to the tumour row, so overriding K1/k2 for normal tissue is
    # unnecessary; contrast comes entirely from binding (Bavail). The +/- SD is within-group
    # biological variability of the K1/k2 maps, not a fitted random effect.
    kextrav <- fixed(0.01)
    label("Extravasation rate constant K1, plasma -> tumour tissue (1/min)") # Table 1 'Tumor K1' affibody = 0.01 +/- 0.04
    kefflux <- fixed(0.3)
    label("Efflux rate constant k2, tumour tissue -> plasma (1/min)") # Table 1 'Tumor k2' affibody = 0.3 +/- 0.6

    # ===================== Specific binding of the targeted agent =====================
    # k3 = kon * Bavail (association), k4 = koff (dissociation); BP = k3/k4 = Bavail/KD. Default
    # Bavail = KD so BP = 1, consistent with the ~2:1 targeted:control equilibrium plateau observed
    # for U251 affibody in Fig 2(c). Set Bavail = 0 for receptor-free normal tissue.
    kon <- fixed(0.04)
    label("In-vitro association (on) rate constant kon (1/(nM*min))") # Table 1 'kon' affibody = 0.04
    koff <- fixed(0.1)
    label("Dissociation (off) rate constant k4 = koff (1/min)") # Table 1 'koff' affibody = 0.1
    Bavail <- fixed(3)
    label("Available target concentration Bavail, BP = Bavail/KD with KD = 3 nM (nM)") # Bavail = KD (BP=1); Table 1 'KD' affibody = 3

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
