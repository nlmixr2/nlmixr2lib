Kushwah_2021_rivaroxaban <- function() {
  description <- paste(
    "Convolution-based level A in vitro/in vivo correlation (IVIVC) for",
    "rivaroxaban from the Xarelto 20 mg immediate-release tablet in the",
    "fasted state (Kushwah 2021, Phoenix WinNonlin IVIVC Toolkit). The in",
    "vitro dissolution in USP apparatus 4 (FaSSGF then FaSSIF) is a single",
    "Weibull function of time, Finf * (1 - exp(-(t/MDT)^b)). The fraction",
    "absorbed in vivo is AbsScale times that function evaluated on the",
    "linearly rescaled clock Tscale * t - Tshift. The absorbed drug drives",
    "the unit impulse response (UIR) fitted to the 10 mg oral-solution",
    "profile, a lagged tri-exponential that is exactly a first-order",
    "absorption from solution into a two-compartment disposition, so the",
    "UIR is written here as gut_lumen -> central <-> peripheral1 (an",
    "oral-solution dose goes into gut_lumen, a tablet dose into depot). All",
    "values are typical values fitted to published mean profiles: no",
    "between-subject variability and no residual error are reported. The",
    "fed-state prediction of the paper used a fed-state dissolution fit",
    "whose parameters are not printed; supply them through the dissolution",
    "parameters to reproduce it. The release clock is the time since the",
    "most recent dose, so the model is exact for a single dose and for",
    "once-daily dosing (release is complete within 24 h). The GastroPlus",
    "ACAT absorption model of the same paper is not included."
  )
  reference <- paste(
    "Kushwah V, Arora S, Tamas Katona M, Modhave D, Frohlich E, Paudel A.",
    "On Absorption Modeling and Food Effect Prediction of Rivaroxaban, a BCS",
    "II Drug Orally Administered as an Immediate-Release Tablet.",
    "Pharmaceutics. 2021;13(2):283. doi:10.3390/pharmaceutics13020283.",
    "Weibull dissolution parameters from the Figure 7 inset table, unit",
    "impulse response parameters from the Figure 8 inset table, and the",
    "IVIVC correlation (Eq. 5) estimates from Section 3.3.3."
  )
  vignette <- "Kushwah_2021_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # A tablet dose is recorded in depot, which holds the part of the dose that
  # will be absorbed in vivo but has not yet been released. An oral-solution
  # dose (the UIR reference) is recorded in gut_lumen, where it is absorbed
  # after the UIR lag at the solution's first-order rate.
  dosing <- c("depot", "gut_lumen")

  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    gut_lumen = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_studies = 2L,
    studies = paste(
      "Published mean plasma profiles of healthy subjects: Kubitza D et al.",
      "Clin Pharmacol Ther 2005;78:412-421 (single oral doses, including the",
      "10 mg oral solution that defines the UIR and the 20 mg Xarelto tablet",
      "in the fasted state used to build the correlation) and Kubitza D et",
      "al. J Clin Pharmacol 2006;46:549-558 (20 mg tablet with food, used",
      "only for comparison with the fed-state prediction). In vitro: Xarelto",
      "20 mg tablets in USP apparatus 4 with biorelevant media, 12 replicates."
    ),
    disease_state = "Healthy volunteers",
    dose_range = "20 mg single oral dose (Xarelto immediate-release tablet); the UIR was fitted to a 10 mg oral solution",
    regions = "Not reported",
    notes = paste(
      "Kushwah 2021 used mean concentration-time profiles taken from the",
      "literature; the number, age, weight and sex of the subjects are not",
      "reported in Kushwah 2021. No individual data were analysed."
    )
  )

  ini({
    # In vitro dissolution, Eq. 3: y(t) = Finf * (1 - exp(-(t/MDT)^b)),
    # fitted to the fasted-state USP 4 release profile (Figure 1) and held
    # fixed in the correlation. ra = 1/MDT, gam1 = b. The Figure 7 inset also
    # prints TLAG = 0 and INT = 0 for the Weibull fit.
    lrate_weibull <- fixed(log(1 / 2.711759)); label("Weibull dissolution rate-scaling parameter 1/MDT, in in vitro time (1/h)") # Figure 7 inset 'Parameters of Weibull function': MDT = 2.711759 h; ra = 1/MDT
    lshape_weibull <- fixed(log(1.178319)); label("Weibull dissolution shape parameter b (unitless)") # Figure 7 inset: B = 1.178319
    lfdepot <- fixed(log(0.862838)); label("Fraction dissolved in vitro at infinite time Finf (fraction)") # Figure 7 inset: FINF = 0.862838

    # IVIVC correlation, Eq. 5: Fabs = AbsScale * Diss(Tscale * Tvivo - Tshift).
    # In the ivivc_ family form tt = ivivc_tshift + ivivc_tscale * t^ivivc_tshape,
    # the subtracted Tshift is ivivc_tshift = -Tshift, and the paper's linear
    # clock is ivivc_tshape = 1. Eq. 5 has no intercept.
    ivivc_slope <- 0.595; label("IVIVC absorption scale factor AbsScale (unitless)") # Section 3.3.3: 'AbsScale ... 0.595'
    livivc_tscale <- log(1.494); label("IVIVC time-scaling factor Tscale; in vitro h per in vivo h (unitless)") # Section 3.3.3: 'Tscale ... 1.494'
    ivivc_tshift <- -0.188; label("IVIVC time shift, minus Tshift, in in vitro time (h)") # Section 3.3.3: 'Tshift ... 0.188', subtracted in Eq. 5
    livivc_tshape <- fixed(log(1)); label("IVIVC time-shaping exponent; 1 = linear time scaling as in Eq. 5 (unitless)") # Eq. 5 is linear in Tvivo

    # Unit impulse response, Eq. 4, fitted to the 10 mg oral-solution mean
    # profile (Figure 8 inset). Eq. 4 is printed as A_i * exp(alpha_i * (t - tlag))
    # with positive alpha_i; the decaying form exp(-alpha_i * (t - tlag)) is
    # the one that reproduces Figure 8. The coefficients are per mg of dose:
    # 10 x the printed UIR gives the ~240 ng/mL peak of the 10 mg curve.
    # A1 = -25.6931 = -(A2 + A3) to 5 significant figures, which is exactly
    # the shape of a first-order absorption (rate alpha1) into a
    # two-compartment disposition (alpha2, alpha3). The oral coefficients are
    # converted to the intravenous-equivalent ones A_iv = A2 (ka - alpha) / ka
    # = 19.64097 and B_iv = A3 (ka - beta) / ka = 5.902677 ng/mL per mg, then
    #   vc  = 1000 / (A_iv + B_iv)                       (L; 1 mg = 1000 ug)
    #   k21 = (A_iv * beta + B_iv * alpha) / (A_iv + B_iv)
    lka <- fixed(log(45.4558)); label("First-order absorption rate constant of the oral solution, UIR alpha1 (1/h)") # Figure 8 inset: alpha1 = 45.4558 (A1 = -25.6931 ng/mL)
    lalpha <- fixed(log(0.330285)); label("Distribution-phase hybrid rate constant, UIR alpha2 (1/h)") # Figure 8 inset: alpha2 = 0.330285 (A2 = 19.78473 ng/mL)
    lbeta <- fixed(log(0.043478)); label("Terminal-phase hybrid rate constant, UIR alpha3 (1/h)") # Figure 8 inset: alpha3 = 0.043478 (A3 = 5.908329 ng/mL)
    lvc <- fixed(log(39.14867)); label("Apparent central volume relative to the oral solution, 1000 / (A_iv + B_iv) (L)") # derived from Figure 8 inset A2, A3, alpha1-3: 1000 / 25.54365 = 39.14867 L
    lk21 <- fixed(log(0.1097539)); label("Peripheral to central rate constant k21, (A_iv beta + B_iv alpha) / (A_iv + B_iv) (1/h)") # derived from Figure 8 inset A2, A3, alpha1-3
    ltlag <- fixed(log(0.232089)); label("Absorption lag time of the oral solution, UIR tlag (h)") # Figure 8 inset: Tlag = 0.232089

    # The IVIVC was built on mean profiles; no residual error is reported.
    propSd <- fixed(0); label("Proportional residual error; zero, not reported in the source (fraction)") # not reported: fitted to mean profiles
  })

  model({
    rate_weibull <- exp(lrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    fdepot <- exp(lfdepot)
    ivivc_tscale <- exp(livivc_tscale)
    ivivc_tshape <- exp(livivc_tshape)

    ka <- exp(lka)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    vc <- exp(lvc)
    k21 <- exp(lk21)
    tlag <- exp(ltlag)

    # Micro-constants from alpha * beta = kel * k21 and
    # alpha + beta = kel + k12 + k21
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # In vivo release on the IVIVC clock. The UIR lag delays the response to
    # every absorbed increment by tlag; because the system is linear, that is
    # the same as delaying the release clock by tlag. With s the lagged time
    # since the dose, the in vitro time is tt = ivivc_tshift +
    # ivivc_tscale * s^ivivc_tshape, and the depot (loaded with
    # AbsScale * Finf * Dose) empties by the Weibull hazard on that clock,
    # gam1 * ra * (ra * tt)^(gam1 - 1) * dtt/ds, which reproduces
    # Fabs(t) = AbsScale * Finf * (1 - exp(-(ra * tt)^gam1)) exactly. Before
    # tt reaches 0 nothing is released.
    s <- tad() - tlag
    if (s < 0) {
      s <- 0
    }
    tt <- ivivc_tshift + ivivc_tscale * s^ivivc_tshape
    krel <- 0
    if (tt > 0 & s > 0) {
      krel <- shape_weibull * rate_weibull * (rate_weibull * tt)^(shape_weibull - 1) * ivivc_tscale * ivivc_tshape * s^(ivivc_tshape - 1)
    }

    d/dt(depot) <- -krel * depot
    d/dt(gut_lumen) <- krel * depot - ka * gut_lumen
    d/dt(central) <- ka * gut_lumen - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- ivivc_slope * fdepot
    # A solution dose into gut_lumen takes the UIR lag directly; tablet
    # releases into gut_lumen are already lagged through the release clock.
    alag(gut_lumen) <- tlag

    # Dose in mg and vc in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
