Weiss_2022_talinolol_rifampicin <- function() {
  description <- paste(
    "Three-compartment population PK model for oral talinolol (100 mg/24 h)",
    "during co-administration of rifampicin (600 mg/day, a P-glycoprotein",
    "inducer) in healthy adults (Weiss 2022). Same structure as",
    "Weiss_2022_talinolol: double-peak absorption described by the sum of two",
    "inverse-Gaussian input functions (two intestinal absorption windows,",
    "fractions p and 1 - p, each scaled by bioavailability F) feeding a linear",
    "three-compartment disposition. Relative to control, rifampicin leaves the",
    "absorbed fraction and mean input time essentially unchanged but shifts the",
    "second absorption window later (tmax,2 1.3 h later) and increases",
    "elimination and intercompartmental clearance 1. Log-normal",
    "inter-individual variability; combined additive + proportional residual",
    "error on plasma talinolol."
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
    disease_state = "healthy adult volunteers during rifampicin co-administration (P-glycoprotein induction)",
    sex_female_pct = 0,
    age_range = "22-26 years",
    weight_range = "67-84 kg",
    dose_range = paste(
      "100 mg oral talinolol once daily (07:00) for 14 days with rifampicin",
      "600 mg/day (18:00) co-administered from treatment day 9 for 9 days; a",
      "30 mg intravenous infusion over 30 min (during rifampicin) characterised",
      "disposition. Talinolol concentration-time curves were measured on",
      "treatment days 7 and 14.",
      sep = " "
    ),
    notes = paste(
      "8 healthy male subjects; 1 excluded from the oral absorption modelling, so",
      "the reported means are over 7 subjects. Disposition parameters were fixed",
      "from the intravenous fit before the oral absorption model was estimated.",
      sep = " "
    )
  )

  ini({
    # Disposition fixed from the 30 mg iv fit (Table 1, With Rifampicin column).
    # Clearances reported in mL/min are converted to L/h (x 0.06); volumes in L.
    lcl <- 3.22684 # log(420 mL/min = 25.2 L/h); Table 1 Rifampicin 'CL' = 420 mL/min (p < 0.01 vs control)
    label("Elimination clearance CL (L/h)")
    lvc <- 2.82138 # log(16.8 L); Table 1 Rifampicin 'Vc' = 16.8 L
    label("Central volume Vc (L)")
    lq <- 4.38477 # log(1337 mL/min = 80.22 L/h); Table 1 Rifampicin 'CLp1' = 1337 mL/min (p < 0.01 vs control)
    label("Intercompartmental clearance 1 Q1 (L/h)")
    lvp <- 4.64439 # log(104 L); Table 1 Rifampicin 'Vp1' = 104 L
    label("Peripheral volume 1 Vp1 (L)")
    lq2 <- 3.19786 # log(408 mL/min = 24.48 L/h); Table 1 Rifampicin 'CLp2' = 408 mL/min
    label("Intercompartmental clearance 2 Q2 (L/h)")
    lvp2 <- 5.14866 # log(172.2 L); Vp2 reconciled from Table 1 Rifampicin 'Vss' = 293 L minus Vc + Vp1 (printed Vp2 = 40.1 L is a probable typo; see model-file notes / vignette Errata)
    label("Peripheral volume 2 Vp2 (L)")

    # Oral absorption (Table 1, With Rifampicin). F reported directly; the
    # two-window inverse-Gaussian structural parameters (MT1, RD1^2, MT2, RD2^2,
    # p) are not tabulated - back-solved by inverting Eqs. 1-3 on the reported
    # derived quantities MIT = 3.93 h, tmax,1 = 0.82 h, Imax,1 = 10.2 mg/h,
    # tmax,2 = 4.74 h, Imax,2 = 20.2 mg/h (exact 5-equation inversion).
    lfdepot <- -0.72567 # log(0.484); Table 1 Rifampicin 'F' = 48.4%
    label("Oral bioavailability F (fraction)")
    lmat_invgauss_fast <- 0.249193 # log(1.28299 h); back-solved MT1 from tmax,1/Imax,1/MIT
    label("Fast-window inverse-Gaussian mean time MT1 (h)")
    lrd1sq <- -1.176046 # log(0.30850); back-solved RD1^2 (relative dispersion, fast window)
    label("Fast-window inverse-Gaussian relative dispersion RD1^2 (unitless)")
    lmat_invgauss_slow <- 1.588661 # log(4.89719 h); back-solved MT2 from tmax,2/Imax,2/MIT
    label("Slow-window inverse-Gaussian mean time MT2 (h)")
    lrd2sq <- -3.837797 # log(0.02154); back-solved RD2^2 (relative dispersion, slow window)
    label("Slow-window inverse-Gaussian relative dispersion RD2^2 (unitless)")
    lpmix <- -1.006794 # logit(0.26761); back-solved mixing fraction p (fast window)
    label("Logit of the fast-window bioavailable dose fraction p (fraction)")

    # Inter-individual variability, log-normal: omega^2 = log(1 + CV^2), CV% from
    # the 'Inter CV' columns of Table 1 (With Rifampicin). Diagonal (no reported
    # correlations).
    etalcl ~ 0.039221 # Table 1 Rifampicin 'CL' Inter CV = 20%
    etalvc ~ 0.035464 # Table 1 Rifampicin 'Vc' Inter CV = 19%
    etalq ~ 0.080750 # Table 1 Rifampicin 'CLp1' Inter CV = 29%
    etalvp ~ 0.155378 # Table 1 Rifampicin 'Vp1' Inter CV = 41%
    etalq2 ~ 0.184403 # Table 1 Rifampicin 'CLp2' Inter CV = 45%
    etalvp2 ~ 0.121864 # Table 1 Rifampicin 'Vp2' Inter CV = 36%
    etalfdepot ~ 0.075478 # Table 1 Rifampicin 'F' Inter CV = 28%

    # Combined (SD-additive) residual error of the oral fit: VAR = (s0 + s1*C)^2
    # (Table 1 footnote a).
    addSd <- 4.6 # Table 1 Rifampicin oral 's0' = 4.6 ng/mL
    label("Additive residual error s0 (ng/mL)")
    propSd <- 0.07 # Table 1 Rifampicin oral 's1' = 0.07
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

    # Inverse-Gaussian hazard release of each depot (shape lambda = MT/RD^2); the
    # release rate reproduces the IG input density dose*f(t) exactly for a single
    # dose (daily dosing leaves no overlap). phi() is the standard normal CDF;
    # the hazard tends to lambda/(2*MT^2) in the tail.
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

    f(depot1) <- fdepot * pmix
    f(depot2) <- fdepot * (1 - pmix)

    # Input (absorption) rate into the central compartment, I(t) in mg/h.
    Irate <- hz1 * depot1 + hz2 * depot2
    # central amount in mg, vc in L: mg/L x 1000 = ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
