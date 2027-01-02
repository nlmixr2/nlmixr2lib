Kim_2021_lidocaine_rat <- function() {
  description <- paste(
    "Preclinical (rat, Sprague-Dawley). Parent-metabolite population PK model",
    "of lidocaine and its sequential metabolites monoethylglycylxylidide (MEGX)",
    "and glycylxylidide (GX) after a single subcutaneous injection of",
    "lidocaine-incorporated hyaluronic acid filler (3, 10 or 30 mg lidocaine)",
    "in male Sprague-Dawley rats (Kim 2021, final model M202). Lidocaine:",
    "two-compartment disposition; the dose splits so that a fraction ffo is",
    "absorbed first-order (ka) and the rest passes a Savic transit chain",
    "(mtt, ntr) into depot2, which drains into central (ka_depot2).",
    "Michaelis-Menten elimination (vmax, km); a fraction fm_megx of the",
    "saturable flux forms MEGX. MEGX and GX are one-compartment states with",
    "clearances cl_megx and cl_gx; a fraction fm_gx of the MEGX clearance flux",
    "forms GX. Molar units (dose nmol, concentrations nmol/L). The metabolite",
    "volumes are drawn but not reported in the paper: vc_megx is fixed to the",
    "lidocaine V/F and vc_gx is back-solved from the mean NCA GX half-life;",
    "both are maintainers' assumptions. With the elimination encoded as",
    "printed, the typical lidocaine half-life (~0.6 h) is about half the NCA",
    "values in the paper (0.94-1.52 h) and the 3 mg and 30 mg lidocaine AUCs",
    "are about 35-50% of the NCA values; the metabolite AUCs do not depend on",
    "this. See the vignette Errata before using the model for prediction."
  )
  reference <- paste(
    "Kim JH, Kang DW, Choi GW, Lee SB, Lee S, Cho HY.",
    "Evaluation of Lidocaine and Metabolite Pharmacokinetics in Hyaluronic",
    "Acid Injection. Pharmaceutics. 2021;13(2):203.",
    "doi:10.3390/pharmaceutics13020203"
  )
  vignette <- "Kim_2021_lidocaine_rat"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "lidocaine", units = "nmol", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "lidocaine", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lidocaine", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lidocaine", units = "nmol", specimen = "plasma", verified = TRUE),
    central_megx = list(
      analyte = "monoethylglycylxylidide (MEGX)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    central_gx = list(analyte = "glycylxylidide (GX)", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "8-12 weeks",
    weight_range = "342-370 g",
    sex_female_pct = 0,
    disease_state = "healthy male Sprague-Dawley rats",
    dose_range = paste(
      "Single subcutaneous injection of 1 mL HyaFilia Classic PLUS hyaluronic",
      "acid filler containing 0.3, 1 or 3% lidocaine (3, 10 or 30 mg lidocaine;",
      "n = 5 per group)."
    ),
    regions = "Republic of Korea (CHA University)",
    notes = paste(
      "Twenty-five rats were randomised to five groups of five (Kim 2021",
      "Section 2.3). The model was fitted to the three lidocaine-in-hyaluronic-",
      "acid groups only (Groups 3-5, n = 15). Groups 1 and 2 (0.3% lidocaine",
      "solution, 4 mg/kg IV or SC) were analysed by NCA only. Sampling at",
      "0.17, 0.33, 0.5, 0.75, 1, 2, 4, 8 and 12 h; LLOQ 1 ng/mL for all three",
      "analytes. Phoenix NLME, FOCE-ELS. Lidocaine MW 234.34 g/mol (MEGX",
      "206.28, GX 178.23)."
    )
  )

  ini({
    lka <- log(5.92)
    label("First-order absorption rate constant of the direct path (1/h)") # Table 4 'Ka1' = 5.92 1/h (CV 12.97%)
    lf_first_order <- log(0.373)
    label("Fraction of the dose absorbed by the direct first-order path (unitless)") # Table 4 'Fr' = 0.373 (CV 1.19%)
    lmtt <- log(0.64)
    label("Mean transit time of the transit-chain path (h)") # Table 4 'MTT' = 0.64 h (CV 11.35%)
    lntr <- log(4.97)
    label("Number of transit compartments (unitless)") # Table 4 'Ntr' = 4.97 (CV 0.17%)
    lka_depot2 <- log(1.67)
    label("Rate constant from the final transit compartment into central (1/h)") # Table 4 'Ka2' = 1.67 1/h (CV 4.73%)
    lvc <- log(2.57)
    label("Apparent central volume of lidocaine V/F (L)") # Table 4 'V1/F' = 2.57 L (CV 13.66%)
    lvp <- log(0.07)
    label("Apparent peripheral volume of lidocaine V2/F (L)") # Table 4 'V2/F' = 0.07 L (CV 3.22%)
    lq <- log(0.13)
    label("Apparent inter-compartmental clearance of lidocaine CLd/F (L/h)") # Table 4 'CLd/F' = 0.13 L/h (CV 0.37%)
    lvmax <- log(423962.94)
    label("Michaelis-Menten maximum elimination rate of lidocaine (nmol/h)") # Table 4 'Vmax' = 423,962.94 nmol/h (CV 10.05%)
    lkm <- log(136808.67)
    label("Michaelis-Menten constant of lidocaine elimination (nmol/L)") # Table 4 'Km' = 136,808.67 nmol/L (CV 18.62%)
    fm_megx <- 0.65
    label("Fraction of the Michaelis-Menten flux forming MEGX (unitless)") # Table 4 'Fm1' = 0.65 (CV 1.06%)
    lcl_megx <- log(14.94)
    label("Apparent MEGX clearance CLm1/F (L/h)") # Table 4 'CLm1/F' = 14.94 L/h (CV 15.31%)
    fm_gx <- 0.47
    label("Fraction of the MEGX clearance flux forming GX (unitless)") # Table 4 'Fm2' = 0.47 (CV 13.67%)
    lcl_gx <- log(1.09)
    label("Apparent GX clearance CLm2/F (L/h)") # Table 4 'CLm2/F' = 1.09 L/h (CV 4.58%)
    lvc_megx <- fixed(log(2.57))
    label("Apparent MEGX volume, not reported, set to the lidocaine V/F (L)") # Figure 3 draws V_MEGX; no value printed. Maintainers' assumption = Table 4 'V1/F' 2.57 L (MEGX is formation-rate limited, so the profile is insensitive to it)
    lvc_gx <- fixed(log(4.46))
    label("Apparent GX volume, not reported, back-solved from the GX half-life (L)") # Figure 3 draws V_GX; no value printed. Maintainers' back-solve: mean Table 3 GX half-life of Groups 3-5 (2.81, 1.64, 4.05 h; mean 2.83 h) x CLm2/F 1.09 L/h / ln(2) = 4.46 L

    # Table 4 'Random effects' rows are Phoenix Omega diagonal elements
    # (variances of the exponential random effects, Methods Eq. 2).
    etalvc ~ 0.13 # Table 4 'omega V' = 0.13 (CV 9.23%)
    etalq ~ 0.19 # Table 4 'omega CLd' = 0.19 (CV 6.84%)
    etalvmax ~ 0.08 # Table 4 'omega Vmax' = 0.08 (CV 7.50%)
    etalkm ~ 0.17 # Table 4 'omega Km' = 0.17 (CV 7.06%)
    etalcl_megx ~ 0.38 # Table 4 'omega CLm1' = 0.38 (CV 6.84%)
    etalcl_gx ~ 0.23 # Table 4 'omega CLm2' = 0.23 (CV 6.96%)

    propSd <- 0.49
    label("Proportional residual error SD of lidocaine (fraction)") # Table 4 'epsilon1' = 0.49 (CV 2.02%)
    propSd_megx <- 0.58
    label("Proportional residual error SD of MEGX (fraction)") # Table 4 'epsilon2' = 0.58 (CV 3.20%)
    propSd_gx <- 0.41
    label("Proportional residual error SD of GX (fraction)") # Table 4 'epsilon3' = 0.41 (CV 3.99%)
  })
  model({
    ka <- exp(lka)
    f_first_order <- exp(lf_first_order)
    mtt <- exp(lmtt)
    ntr <- exp(lntr)
    ka_depot2 <- exp(lka_depot2)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)
    cl_megx <- exp(lcl_megx + etalcl_megx)
    cl_gx <- exp(lcl_gx + etalcl_gx)
    vc_megx <- exp(lvc_megx)
    vc_gx <- exp(lvc_gx)

    # Methods Eq. 1: MTT = (NTR + 1) / Ktr
    ktr <- (ntr + 1) / mtt

    # Savic (2007) analytical transit-chain input into the final transit
    # compartment (depot2) for the (1 - ffo) share of the last dose given into
    # depot; podo() is the dose amount before f(), tad() the time since it.
    # tad(depot) is NA until the first depot dose (e.g. an IV-only subject),
    # and the input is then zero.
    tad_depot <- tad(depot)
    transit_in <- 0
    if (!is.na(tad_depot)) {
      if (tad_depot > 0) {
        transit_in <- (1 - f_first_order) * podo(depot) *
          exp(log(ktr) + ntr * log(ktr * tad_depot) - ktr * tad_depot - lgamma(ntr + 1))
      }
    }

    Cc <- central / vc
    # Figure 3: saturable flux Vmax * C / (Km + C), amount per hour
    mm_flux <- vmax * Cc / (km + Cc)

    d / dt(depot) <- -ka * depot
    f(depot) <- f_first_order
    d / dt(depot2) <- transit_in - ka_depot2 * depot2
    d / dt(central) <- ka * depot + ka_depot2 * depot2 - mm_flux -
      q / vc * central + q / vp * peripheral1
    d / dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d / dt(central_megx) <- fm_megx * mm_flux - cl_megx / vc_megx * central_megx
    d / dt(central_gx) <- fm_gx * cl_megx / vc_megx * central_megx - cl_gx / vc_gx * central_gx

    Cc_megx <- central_megx / vc_megx
    Cc_gx <- central_gx / vc_gx

    Cc ~ prop(propSd)
    Cc_megx ~ prop(propSd_megx)
    Cc_gx ~ prop(propSd_gx)
  })
}
