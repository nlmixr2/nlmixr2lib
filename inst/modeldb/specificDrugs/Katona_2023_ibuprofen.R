Katona_2023_ibuprofen <- function() {
  description <- paste(
    "Convolution-based level A in vitro/in vivo correlation (IVIVC) for",
    "four immediate-release oral ibuprofen 200 mg-equivalent formulations",
    "(conventional free-acid tablets, sodium salt tablets, lysinate salt",
    "tablets and liquid-filled soft-gelatin capsules) in healthy fasted",
    "adults (Katona 2023, Phoenix WinNonlin IVIVC Toolkit). In vitro",
    "cumulative dissolution in the duodenum plus jejunum chambers of the",
    "Gastrointestinal Simulator (GIS) in blank biorelevant media is",
    "described by a per-formulation Weibull function, 1 - exp(-(t/MDT)^B),",
    "held fixed in the IVIVC. A Levy-plot linear time scaling established on",
    "conventional ibuprofen free-acid tablets maps in vivo time to the in",
    "vitro clock (t_vivo = 0.6661 * t_vitro, so t_vitro = ivivc_tscale *",
    "t_vivo with ivivc_tscale = 1 / 0.6661). Absorbed drug drives a",
    "two-compartment unit impulse response (UIR) fitted to the digitized",
    "mean plasma profile of a 400 mg fasted oral dose of conventional",
    "ibuprofen tablets from Legg et al. (2014). The formulation is selected",
    "by the FORM_IBUPROFEN_SODIUM, FORM_IBUPROFEN_LYSINATE and",
    "FORM_IBUPROFEN_SOFTGEL binary indicators (conventional free-acid",
    "ibuprofen tablet is the reference when all three are 0). Fitted to",
    "published mean profiles, so the model has no between-subject",
    "variability and no reported residual error. The release clock is the",
    "time since the most recent depot dose, so the model is exact for a",
    "single dose and for repeat dosing once the prior dose has fully",
    "released."
  )
  reference <- paste(
    "Katona MT, Nagy-Katona L, Szabo R, Borbas E, Tonka-Nagy P,",
    "Takacs-Novak K. Multi-Compartmental Dissolution Method, an Efficient",
    "Tool for the Development of Enhanced Bioavailability Formulations",
    "Containing Poorly Soluble Acidic Drugs. Pharmaceutics.",
    "2023;15(3):753. doi:10.3390/pharmaceutics15030753.",
    "UIR parameters from Section 3.4.1; Weibull dissolution parameters from",
    "Table 5; Levy-plot time scaling from Figure 11; clinical reference",
    "profiles digitized from Legg TJ et al. Drugs R D 2014;14(4):283-290",
    "(doi:10.1007/s40268-014-0070-8)."
  )
  vignette <- "Katona_2023_ibuprofen"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  # Oral ibuprofen formulations are dosed into depot (undissolved / unreleased
  # drug emptied by the time-scaled Weibull hazard). An impulse dose into
  # central directly reproduces the bi-exponential UIR.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FORM_IBUPROFEN_SODIUM = list(
      description = "1 = ibuprofen sodium film-coated tablet (Advil 256 mg, 200 mg ibuprofen equivalent); 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the IBU-Na in vitro GIS Weibull dissolution parameters",
        "(Table 5: B = 1.786, MDT = 48.23 min). Conventional ibuprofen free",
        "acid tablet (IBU, Advil 200 mg) is the reference when all three",
        "FORM_IBUPROFEN_* indicators are 0. Mutually exclusive with",
        "FORM_IBUPROFEN_LYSINATE and FORM_IBUPROFEN_SOFTGEL."
      ),
      source_name = "IBU-Na (Table 1, Table 5)"
    ),
    FORM_IBUPROFEN_LYSINATE = list(
      description = "1 = ibuprofen lysinate film-coated tablet (Dolowill RAPID / Nurofen Express 342 mg, 200 mg ibuprofen equivalent); 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the IBU-Lys in vitro GIS Weibull dissolution parameters",
        "(Table 5: B = 2.087, MDT = 44.55 min). Conventional ibuprofen free",
        "acid tablet (IBU, Advil 200 mg) is the reference when all three",
        "FORM_IBUPROFEN_* indicators are 0. Mutually exclusive with",
        "FORM_IBUPROFEN_SODIUM and FORM_IBUPROFEN_SOFTGEL."
      ),
      source_name = "IBU-Lys (Table 1, Table 5)"
    ),
    FORM_IBUPROFEN_SOFTGEL = list(
      description = "1 = ibuprofen solution in soft-gelatin capsule (Advil ULTRA 200 mg); 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the IBU-lq in vitro GIS Weibull dissolution parameters",
        "(Table 5: B = 2.274, MDT = 52.18 min). Conventional ibuprofen free",
        "acid tablet (IBU, Advil 200 mg) is the reference when all three",
        "FORM_IBUPROFEN_* indicators are 0. Mutually exclusive with",
        "FORM_IBUPROFEN_SODIUM and FORM_IBUPROFEN_LYSINATE."
      ),
      source_name = "IBU-lq (Table 1, Table 5)"
    )
  )

  population <- list(
    species = "human",
    n_studies = 1L,
    studies = paste(
      "Digitized mean plasma concentration-time profiles from Legg TJ et al.",
      "Drugs R D 2014;14(4):283-290 (fasted-state, five-period crossover",
      "pharmacokinetic study of 400 mg ibuprofen-equivalent immediate-release",
      "formulations: 2 x 200 mg Advil coated tablets, 2 x 256 mg Advil",
      "ibuprofen sodium film-coated tablets, 2 x 342 mg Nurofen Express",
      "ibuprofen lysinate caplets, and 2 x 200 mg Advil soft-gelatin",
      "capsules). In vitro dissolution: six replicates per formulation in the",
      "three-compartment Gastrointestinal Simulator (GIS) using blank",
      "fasted biorelevant media."
    ),
    disease_state = "Healthy volunteers",
    dose_range = "400 mg ibuprofen equivalent single fasted oral dose (2 x 200 mg equivalents)",
    regions = "Not reported",
    notes = paste(
      "Katona 2023 built the IVIVC from digitized mean plasma profiles of",
      "Legg et al. (2014) and mean GIS dissolution profiles (n = 6",
      "replicates per formulation). The number, age, weight and sex of",
      "clinical subjects are not reported in Katona 2023; no individual",
      "clinical data were analysed."
    )
  )

  ini({
    # In vitro Weibull dissolution (Section 3.4.2, Table 5):
    # F_diss(t) = 1 - exp(-(t / MDT)^B), fitted to the cumulative sum of
    # drug dissolved in the GIS duodenal and jejunal chambers in blank
    # biorelevant media and held fixed in the IVIVC. Canonical ra = 1 / MDT,
    # gam1 = B.
    lrate_weibull_freeacid <- fixed(log(1 / 71.55)); label("Conventional ibuprofen free-acid tablet: in vitro Weibull rate scaler 1/MDT (1/min)") # Table 5, row 'IBU': MDT = 71.55 min; ra = 1/MDT
    lshape_weibull_freeacid <- fixed(log(1.759)); label("Conventional ibuprofen free-acid tablet: in vitro Weibull shape B (unitless)") # Table 5, row 'IBU': B = 1.759
    lrate_weibull_sodium <- fixed(log(1 / 48.23)); label("Ibuprofen sodium tablet: in vitro Weibull rate scaler 1/MDT (1/min)") # Table 5, row 'IBU-Na': MDT = 48.23 min; ra = 1/MDT
    lshape_weibull_sodium <- fixed(log(1.786)); label("Ibuprofen sodium tablet: in vitro Weibull shape B (unitless)") # Table 5, row 'IBU-Na': B = 1.786
    lrate_weibull_lysinate <- fixed(log(1 / 44.55)); label("Ibuprofen lysinate tablet: in vitro Weibull rate scaler 1/MDT (1/min)") # Table 5, row 'IBU-Lys': MDT = 44.55 min; ra = 1/MDT
    lshape_weibull_lysinate <- fixed(log(2.087)); label("Ibuprofen lysinate tablet: in vitro Weibull shape B (unitless)") # Table 5, row 'IBU-Lys': B = 2.087
    lrate_weibull_softgel <- fixed(log(1 / 52.18)); label("Ibuprofen soft-gelatin capsule: in vitro Weibull rate scaler 1/MDT (1/min)") # Table 5, row 'IBU-lq': MDT = 52.18 min; ra = 1/MDT
    lshape_weibull_softgel <- fixed(log(2.274)); label("Ibuprofen soft-gelatin capsule: in vitro Weibull shape B (unitless)") # Table 5, row 'IBU-lq': B = 2.274

    # IVIVC Levy-plot linear time scaling (Section 3.4.3, Figure 11 inset):
    # t_vivo = 0.6661 * t_vitro (R^2 = 0.9977), established on IBU (internal
    # batch). Converting in vivo time to the in vitro clock gives
    # t_vitro = (1 / 0.6661) * t_vivo = ivivc_tscale * t_vivo.
    livivc_tscale <- log(1 / 0.6661); label("IVIVC Levy-plot time-scaling factor; in vitro min per in vivo min (unitless)") # Figure 11 plot inset: y = 0.6661x (t_vivo = 0.6661 * t_vitro), R^2 = 0.9977; ivivc_tscale = 1 / 0.6661

    # Unit impulse response (Section 3.4.1): two-compartment disposition
    # (WinNonlin Model 14) fitted to the digitized 400 mg mean plasma profile
    # of IBU from Legg et al. (2014) and held fixed for deconvolution and
    # convolution:
    #   UIR(t) = A1 * exp(-alpha1 * t) + A2 * exp(-alpha2 * t)
    # with A1 = 50.32 ug/mL, A2 = 0.007514 ug/mL (at the 400 mg reference
    # dose), alpha1 = 0.004773 1/min, alpha2 = 0.004006 1/min.
    # Converted to the canonical two-compartment identities (lbeta register
    # convention):
    #   vc  = Dref / (A1 + A2) = 400 / 50.327514 = 7.947939 L
    #   k21 = (A1 * alpha2 + A2 * alpha1) / (A1 + A2) = 0.0040061145 1/min
    lalpha <- fixed(log(0.004773)); label("Distribution-phase hybrid rate constant, UIR alpha1 (1/min)") # Section 3.4.1: alpha1 = 0.004773 1/min (A1 = 50.32 ug/mL at 400 mg)
    lbeta <- fixed(log(0.004006)); label("Terminal-phase hybrid rate constant, UIR alpha2 (1/min)") # Section 3.4.1: alpha2 = 0.004006 1/min (A2 = 0.007514 ug/mL at 400 mg)
    lvc <- fixed(log(7.947939)); label("Central volume of distribution, Dref / (A1 + A2) (L)") # derived from Section 3.4.1: 400 mg / (50.32 + 0.007514) mg/L = 7.947939 L
    lk21 <- fixed(log(0.0040061145)); label("Peripheral to central rate constant k21, (A1*alpha2 + A2*alpha1) / (A1 + A2) (1/min)") # derived from Section 3.4.1 A1 = 50.32, A2 = 0.007514, alpha1 = 0.004773, alpha2 = 0.004006

    # Mean-profile IVIVC fit: no between-subject variability and no residual
    # error are reported in Katona 2023.
    propSd <- fixed(0); label("Proportional residual error; zero, not reported in the source (fraction)") # not reported: fitted to mean profiles
  })

  model({
    # 1. Formulation selection: conventional free-acid tablet (IBU) is the reference.
    form_freeacid <- 1 - FORM_IBUPROFEN_SODIUM - FORM_IBUPROFEN_LYSINATE - FORM_IBUPROFEN_SOFTGEL
    ra <- exp(lrate_weibull_freeacid) * form_freeacid +
      exp(lrate_weibull_sodium) * FORM_IBUPROFEN_SODIUM +
      exp(lrate_weibull_lysinate) * FORM_IBUPROFEN_LYSINATE +
      exp(lrate_weibull_softgel) * FORM_IBUPROFEN_SOFTGEL
    shape_weibull <- exp(lshape_weibull_freeacid) * form_freeacid +
      exp(lshape_weibull_sodium) * FORM_IBUPROFEN_SODIUM +
      exp(lshape_weibull_lysinate) * FORM_IBUPROFEN_LYSINATE +
      exp(lshape_weibull_softgel) * FORM_IBUPROFEN_SOFTGEL

    ivivc_tscale <- exp(livivc_tscale)

    # 2. Disposition parameters (typical values; mean-profile UIR)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    vc <- exp(lvc)
    k21 <- exp(lk21)

    # 3. Micro-constants from alpha * beta = kel * k21 and
    #    alpha + beta = kel + k12 + k21
    kel <- alpha * beta / k21
    k12 <- alpha + beta - k21 - kel
    cl <- kel * vc
    q <- k12 * vc
    vp <- q / k21

    # 4. In vivo release on the Levy-rescaled clock.
    # With s = time since the most recent depot dose and tt = ivivc_tscale * s,
    # emptying depot at the Weibull hazard gam1 * ra * (ra * tt)^(gam1 - 1) *
    # ivivc_tscale reproduces Fabs(t) = 1 - exp(-(ra * ivivc_tscale * t)^gam1)
    # exactly, and convolving against the linear two-compartment central state
    # reproduces the UIR convolution.
    s <- tad0(depot)
    tt <- ivivc_tscale * s
    krel <- 0
    if (s > 0) {
      krel <- shape_weibull * ra * (ra * tt)^(shape_weibull - 1) * ivivc_tscale
    }

    d/dt(depot) <- -krel * depot
    d/dt(central) <- krel * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and error: central in mg, vc in L -> mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
