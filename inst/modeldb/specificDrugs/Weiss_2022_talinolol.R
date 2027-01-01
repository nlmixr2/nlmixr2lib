Weiss_2022_talinolol <- function() {
  description <- paste(
    "Three-compartment population PK model for oral talinolol (100 mg/24 h)",
    "in healthy adults (control, no rifampicin; Weiss 2022). The complex",
    "double-peak absorption is described by the sum of two inverse-Gaussian",
    "input functions (two intestinal absorption windows): a dose fraction p",
    "enters through a fast window (mean time MT1, relative dispersion RD1^2)",
    "and the remaining fraction 1 - p through a slower window (MT2, RD2^2),",
    "each scaled by the oral bioavailability F. Disposition is linear",
    "three-compartment (central + two peripheral); log-normal",
    "inter-individual variability and a combined additive + proportional",
    "residual error on plasma talinolol. See Weiss_2022_talinolol_rifampicin",
    "for the with-rifampicin parameter set."
  )
  reference <- paste(
    "Weiss M, D'Argenio DZ, Siegmund W. Analysis of Complex Absorption After",
    "Multiple Dosing: Application to the Interaction Between the P-glycoprotein",
    "Substrate Talinolol and Rifampicin. Pharm Res. 2022;39(12):3293-3304.",
    "doi:10.1007/s11095-022-03397-6"
  )
  vignette <- "Weiss_2022_talinolol"
  # Talinolol oral dose split across the two inverse-Gaussian absorption
  # windows: the same administration is entered into depot1 (fast window,
  # bioavailable fraction F*p) and depot2 (slow window, F*(1-p)).
  dosing <- c("depot1", "depot2")

  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Inverse-Gaussian mixture absorption parameters of Weiss 2022 (Eqs. 1-3):
  # MT_i scale (mean time) and RD_i^2 relative-dispersion (= CV^2) of the i-th
  # window, and the mixing fraction p. Specific to this two-window intestinal
  # absorption model; not reusable canonical PK parameters.
  paper_specific_parameters <- c("lrd1sq", "lrd2sq", "lpmix")

  compartmentData <- list(
    depot1 = list(analyte = "talinolol", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "talinolol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "talinolol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "talinolol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "talinolol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 7,
    disease_state = "healthy adult volunteers (control arm, talinolol alone)",
    sex_female_pct = 0,
    age_range = "22-26 years",
    weight_range = "67-84 kg",
    dose_range = paste(
      "100 mg oral talinolol once daily (07:00) for 14 days; a 30 mg intravenous",
      "infusion over 30 min characterised disposition. Concentration-time curves",
      "were measured on treatment days 7 and 14.",
      sep = " "
    ),
    notes = paste(
      "8 healthy male subjects were studied; 1 was excluded from the oral",
      "absorption modelling for an unexplained trough/peak discrepancy, so the",
      "reported means are over 7 subjects. Disposition parameters were fixed",
      "from the intravenous fit before the oral absorption model was estimated.",
      sep = " "
    )
  )

  ini({
    # Disposition fixed from the 30 mg iv fit (Table 1, Control column). Clearances
    # reported in mL/min are converted to L/h (x 0.06); volumes in L.
    lcl <- 2.95491 # log(320 mL/min = 19.2 L/h); Table 1 Control 'CL' = 320 mL/min
    label("Elimination clearance CL (L/h)")
    lvc <- 2.74727 # log(15.6 L); Table 1 Control 'Vc' = 15.6 L
    label("Central volume Vc (L)")
    lq <- 3.98006 # log(892 mL/min = 53.52 L/h); Table 1 Control 'CLp1' = 892 mL/min
    label("Intercompartmental clearance 1 Q1 (L/h)")
    lvp <- 4.47506 # log(87.8 L); Table 1 Control 'Vp1' = 87.8 L
    label("Peripheral volume 1 Vp1 (L)")
    lq2 <- 3.31127 # log(457 mL/min = 27.42 L/h); Table 1 Control 'CLp2' = 457 mL/min
    label("Intercompartmental clearance 2 Q2 (L/h)")
    lvp2 <- 5.23644 # log(188 L); Table 1 Control 'Vp2' = 188 L
    label("Peripheral volume 2 Vp2 (L)")

    # Oral absorption (Table 1, Control). F is reported directly; the two-window
    # inverse-Gaussian structural parameters (MT1, RD1^2, MT2, RD2^2, p) are not
    # tabulated - they are back-solved by inverting Eqs. 1-3 on the reported
    # derived quantities MIT = 3.13 h, tmax,1 = 1.00 h, Imax,1 = 12.1 mg/h,
    # tmax,2 = 3.47 h, Imax,2 = 22.2 mg/h (exact 5-equation inversion; the
    # reconstructed input rate reproduces both printed peaks and MIT).
    lfdepot <- -0.57625 # log(0.562); Table 1 Control 'F' = 56.2%
    label("Oral bioavailability F (fraction)")
    lmat_invgauss_fast <- 0.274448 # log(1.31580 h); back-solved MT1 from tmax,1/Imax,1/MIT
    label("Fast-window inverse-Gaussian mean time MT1 (h)")
    lrd1sq <- -1.685938 # log(0.18527); back-solved RD1^2 (relative dispersion, fast window)
    label("Fast-window inverse-Gaussian relative dispersion RD1^2 (unitless)")
    lmat_invgauss_slow <- 1.316361 # log(3.72982 h); back-solved MT2 from tmax,2/Imax,2/MIT
    label("Slow-window inverse-Gaussian mean time MT2 (h)")
    lrd2sq <- -3.066204 # log(0.04660); back-solved RD2^2 (relative dispersion, slow window)
    label("Slow-window inverse-Gaussian relative dispersion RD2^2 (unitless)")
    lpmix <- -1.106761 # logit(0.24848); back-solved mixing fraction p (fast window)
    label("Logit of the fast-window bioavailable dose fraction p (fraction)")

    # Inter-individual variability, log-normal: omega^2 = log(1 + CV^2), CV% from
    # the 'Inter CV' columns of Table 1 (Control). No off-diagonal correlations
    # were reported, so a diagonal matrix is used.
    etalcl ~ 0.009950 # Table 1 Control 'CL' Inter CV = 10%
    etalvc ~ 0.031886 # Table 1 Control 'Vc' Inter CV = 18%
    etalq ~ 0.047265 # Table 1 Control 'CLp1' Inter CV = 22%
    etalvp ~ 0.080750 # Table 1 Control 'Vp1' Inter CV = 29%
    etalq2 ~ 0.028490 # Table 1 Control 'CLp2' Inter CV = 17%
    etalvp2 ~ 0.016759 # Table 1 Control 'Vp2' Inter CV = 13%
    etalfdepot ~ 0.031886 # Table 1 Control 'F' Inter CV = 18%

    # Combined (SD-additive) residual error of the oral fit: VAR = (s0 + s1*C)^2
    # (Table 1 footnote a); s0 additive (ng/mL), s1 proportional.
    addSd <- 2.1 # Table 1 Control oral 's0' = 2.1 ng/mL
    label("Additive residual error s0 (ng/mL)")
    propSd <- 0.13 # Table 1 Control oral 's1' = 0.13
    label("Proportional residual error s1 (fraction)")
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2 + etalq2)
    vp2 <- exp(lvp2 + etalvp2)
    fdepot <- exp(lfdepot + etalfdepot)
    mat_invgauss_fast <- exp(lmat_invgauss_fast)
    rd1sq <- exp(lrd1sq)
    mat_invgauss_slow <- exp(lmat_invgauss_slow)
    rd2sq <- exp(lrd2sq)
    pmix <- expit(lpmix)

    # Inverse-Gaussian hazard release of each depot: with shape lambda = MT/RD^2
    # the amount in a depot that received a bolus equals dose*S(t) (S = IG
    # survivor), and the release rate hazard*amount reproduces the IG input
    # density dose*f(t) exactly for a single dose (daily dosing leaves no overlap
    # because absorption is essentially complete within ~10 h). phi() is the
    # standard normal CDF; the hazard tends to lambda/(2*MT^2) in the tail.
    lam1 <- mat_invgauss_fast / rd1sq
    t1 <- max(tad0(depot1), 1e-6)
    pdf1 <- sqrt(lam1 / (2 * pi * t1^3)) * exp(-lam1 * (t1 - mat_invgauss_fast)^2 / (2 * mat_invgauss_fast^2 * t1))
    surv1 <- phi(-sqrt(lam1 / t1) * (t1 / mat_invgauss_fast - 1)) -
      exp(2 * lam1 / mat_invgauss_fast) * phi(-sqrt(lam1 / t1) * (t1 / mat_invgauss_fast + 1))
    hz1 <- lam1 / (2 * mat_invgauss_fast^2)
    if (surv1 > 1e-10) {
      hz1 <- pdf1 / surv1
    }
    lam2 <- mat_invgauss_slow / rd2sq
    t2 <- max(tad0(depot2), 1e-6)
    pdf2 <- sqrt(lam2 / (2 * pi * t2^3)) * exp(-lam2 * (t2 - mat_invgauss_slow)^2 / (2 * mat_invgauss_slow^2 * t2))
    surv2 <- phi(-sqrt(lam2 / t2) * (t2 / mat_invgauss_slow - 1)) -
      exp(2 * lam2 / mat_invgauss_slow) * phi(-sqrt(lam2 / t2) * (t2 / mat_invgauss_slow + 1))
    hz2 <- lam2 / (2 * mat_invgauss_slow^2)
    if (surv2 > 1e-10) {
      hz2 <- pdf2 / surv2
    }

    d/dt(depot1) <- -hz1 * depot1
    d/dt(depot2) <- -hz2 * depot2
    d/dt(central) <- hz1 * depot1 + hz2 * depot2 -
      (cl + q + q2) / vc * central + q / vp * peripheral1 + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2

    # Bioavailable fraction into each window (f on the dose records); depot1 is
    # the fast window (F*p) and depot2 the slow window (F*(1-p)).
    f(depot1) <- fdepot * pmix
    f(depot2) <- fdepot * (1 - pmix)

    # Input (absorption) rate into the central compartment, I(t) in mg/h.
    Irate <- hz1 * depot1 + hz2 * depot2
    # central amount in mg, vc in L: mg/L x 1000 = ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
