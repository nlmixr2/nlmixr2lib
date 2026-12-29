Jansen_2022_posaconazole <- function() {
  description <- "Semi-physiological population PK model for intravenous and solid oral tablet posaconazole, total and unbound, in adult haematology patients receiving remission-induction chemotherapy or an allogeneic haematopoietic cell transplantation (Jansen 2022). Two-compartment disposition with a well-stirred liver compartment between the gut and the central compartment: oral doses enter a depot by a zero-order input and are absorbed first-order into the liver, where hepatic extraction (from unbound intrinsic clearance, a fixed hepatic blood flow and haematocrit) removes drug on first pass and on every systemic pass. Severe intestinal mucositis (plasma citrulline below 10 umol/L) lowers oral bioavailability by the factor 0.761. Unbound concentration is a linear fraction of total. Allometric weight scaling with fixed exponents."
  reference <- paste(
    "Jansen AME, Muilwijk EW, van der Velden WJFM, Maertens JA, Aerts R,",
    "Colbers A, Burger D, Verweij PE, ter Heine R, Blijlevens NMA,",
    "Bruggemann RJM. Posaconazole bioavailability of the solid oral tablet",
    "is reduced during severe intestinal mucositis. Clin Microbiol Infect.",
    "2022;28(7):1003-1009. doi:10.1016/j.cmi.2022.01.029.",
    sep = " "
  )
  vignette <- "Jansen_2022_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE),
    liver = list(analyte = "posaconazole", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "A priori allometric scaling to 70 kg: exponent 0.75 on the unbound intrinsic clearance, the intercompartmental clearance and the 90 L/h hepatic blood flow, 1 on the central and peripheral volumes, and -0.25 on the absorption rate constant (Methods, Pharmacokinetic model; supplementary control stream $PK). Also enters the Du Bois body surface area that drives the liver volume.",
      source_name = "WT"
    ),
    HT = list(
      description = "Body height.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only in the Du Bois body surface area, BSA = 0.007184 * WT^0.425 * HT^0.725 (m^2), which feeds the liver-volume formula of Small et al. (control stream $PK).",
      source_name = "HT"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only in the liver-volume formula of Small et al. for non-Japanese patients (paper Eq. 4; control stream $PK).",
      source_name = "AGE"
    ),
    HCT = list(
      description = "Haematocrit.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "The source column HEMA is a volume fraction (Table 1 median 0.27, range 0.17-0.32); the canonical column is percent, so HEMA = HCT / 100. Converts the hepatic blood flow to hepatic plasma flow, QHP = QH * (1 - HEMA) (paper Eq. 1). Time-varying in the source data set.",
      source_name = "HEMA"
    ),
    CITRULLINE = list(
      description = "Plasma citrulline concentration, the biomarker of small-intestinal enterocyte mass used to define severe intestinal mucositis.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured daily, so time-varying. Enters only through the dichotomy CITRULLINE < 10 umol/L = severe intestinal mucositis (control stream $PK: IF(CITR.LT.10) FLAG = 1), which multiplies the oral bioavailability by 0.761. The typeset article prints the unit as 'mmol/L' (a lost micro sign); plasma citrulline is reported in umol/L, and the Table 1 values (median 8.7, range 2.6-26.4) are on that scale.",
      source_name = "CITR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23,
    n_studies = 1,
    n_observations = "581 total and 91 paired unbound posaconazole plasma concentrations; 246 (42.3%) of the total concentrations were troughs.",
    age_range = "18-71 years",
    age_median = "57 years",
    weight_range = "49.1-103.7 kg",
    weight_median = "77.3 kg",
    height_range = "154-193 cm",
    sex_female_pct = 56.5,
    albumin = "31.0 g/L median (range 21.0-43.5)",
    citrulline = "8.7 umol/L median (range 2.6-26.4)",
    haematocrit = "0.27 median (range 0.17-0.32)",
    disease_state = "Adults with a haematological malignancy (acute myeloid leukaemia 43.5%, myelodysplastic syndrome 26.1%, others) receiving an allogeneic haematopoietic cell transplantation (65.2%) or remission-induction chemotherapy (34.8%), at risk of invasive fungal disease. Sixteen patients had episodes with and without severe intestinal mucositis, six had severe mucositis throughout, one never had it.",
    dose_range = "Randomised crossover: 7 days of intravenous posaconazole (1.5 h infusion) then 9 days of solid oral tablet, or the reverse. 300 mg twice daily on day 1, 300 mg once daily to day 12, 200 mg once daily from day 13.",
    regions = "The Netherlands (Radboudumc, Nijmegen) and Belgium (University Hospitals Leuven).",
    notes = "Baseline characteristics from Jansen 2022 Table 1. Prospective, multicentre, randomised, open-label crossover study (EudraCT 2016-001182-87; NCT02805946). Full PK curves on days 7, 12 and 16; daily troughs on all other days."
  )

  ini({
    # Structural parameters at 70 kg. Final-model estimates from Jansen 2022
    # Table 2 ('Final model' column), identical to the $THETA block of the
    # supplementary final-model control stream.
    lclint <- log(235); label("Unbound hepatic intrinsic clearance CLint at 70 kg (L/h)") # Table 2 final: CLint 235 L/h (%RSE 25.4); $THETA TVCLINT 235
    lvc <- log(68.1); label("Central volume of distribution V1 at 70 kg (L)") # Table 2 final: V1 68.1 L (%RSE 32.3); $THETA TVV1 68.1
    lq <- log(23.8); label("Intercompartmental clearance Q at 70 kg (L/h)") # Table 2 final: Q 23.8 L/h (%RSE 6.7); $THETA TVQ 23.8
    lvp <- log(238); label("Peripheral volume of distribution V2 at 70 kg (L)") # Table 2 final: V2 238 L (%RSE 9.7); $THETA TVV2 238
    lka <- log(0.285); label("First-order absorption rate constant from the oral depot into the liver at 70 kg (1/h)") # Table 2 final: ka 0.285 1/h (%RSE 114.4); $THETA TVKA 0.285
    ld1 <- log(4.5); label("Duration of the zero-order input into the oral depot (h)") # Table 2 final: D 4.50 h (%RSE 44.9); $THETA TVD3 4.5
    lfdepot <- log(0.676); label("Oral bioavailability F without severe intestinal mucositis (fraction)") # Table 2 final: F 67.6% (%RSE 75.0); $THETA TVF3 0.676
    fu <- 0.027; label("Posaconazole unbound fraction in plasma (fraction)") # Table 2 final: fu 0.027 (%RSE 3.9); $THETA TVFU 0.027

    # Severe intestinal mucositis (CITRULLINE < 10 umol/L) multiplies F:
    # $PK F3 = THETA(6) * (THETA(9)**FLAG). 0.676 * 0.761 = 0.514, the 51.4%
    # quoted in the Abstract and Results.
    cov_citrulline_lt10_fdepot <- 0.761; label("Multiplicative factor on oral bioavailability during severe intestinal mucositis, citrulline below 10 umol/L (unitless)") # Table 2 final: 'Mucositis impact on F' 0.761 (%RSE 56.5); $THETA 0.761

    # A priori allometric exponents (Methods, Pharmacokinetic model: 0.75 for
    # flow parameters, 1 for volumes, -0.25 for rate parameters; $PK).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CLint, Q and hepatic blood flow (unitless)") # Methods; $PK (WT/70)**0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)") # Methods; $PK (WT/70)**1
    cov_wt_ka <- fixed(-0.25); label("Allometric exponent on ka (unitless)") # Methods; $PK (WT/70)**(-0.25)

    # IIV: log-normal variances from the supplementary $OMEGA block. Table 2
    # reports them as %CV = sqrt(exp(omega^2) - 1):
    #   0.257 -> 54.1%, 0.474 -> 77.9%, 0.467 -> 77.1%, 0.25 -> 53.3%.
    # $OMEGA also lists Q, V2 and D3, each '0 FIX'; they are omitted because a
    # zero-variance diagonal makes the OMEGA matrix singular for simulation.
    etalclint ~ 0.257 # $OMEGA 0.257 IIV CLINT; Table 2 final 54.1%
    etalvc ~ 0.474 # $OMEGA 0.474 IIV V1; Table 2 final 77.9%
    etalka ~ 0.467 # $OMEGA 0.467 IIV KA; Table 2 final 77.1%
    etalfdepot ~ 0.25 # $OMEGA 0.25 IIV F3; Table 2 final 53.3%

    # Residual error: proportional on total and on unbound concentrations
    # ($ERROR Y = IPRED*(1+EPS(n))). Variances from $SIGMA BLOCK(2); Table 2
    # reports sqrt(exp(sigma^2) - 1): 0.0367 -> 19.3%, 0.06 -> 24.9%.
    propSd <- sqrt(0.0367); label("Proportional residual error, total posaconazole (fraction)") # $SIGMA BLOCK(2) 0.0367; Table 2 final 19.3%
    propSd_Cc_unbound <- sqrt(0.06); label("Proportional residual error, unbound posaconazole (fraction)") # $SIGMA BLOCK(2) 0.06; Table 2 final 24.9%
    # $SIGMA BLOCK(2) also carries the covariance 0.0178 (correlation
    # 0.0178 / sqrt(0.0367 * 0.06) = 0.378; Table 2 final 'Correlation' 0.378).
    # nlmixr2 has no syntax for residual errors correlated across endpoints,
    # so it is not reproduced; see the vignette Assumptions and deviations.
  })

  model({
    ref_wt <- 70

    # Liver volume (Small et al., non-Japanese), from the Du Bois body surface
    # area. Written as in the control stream: VL = 0.822 * BSA**POWER with
    # POWER = 1.108 * AGE**(-0.022). The article's Eq. 4 typesets this as
    # 0.822 * BSA^1.108 * age^-0.022; the control stream is the form fitted.
    bsa <- 0.007184 * WT^0.425 * HT^0.725
    v_liver <- 0.822 * bsa^(1.108 * AGE^(-0.022))

    # Hepatic blood flow fixed at 90 L/h for 70 kg (Methods) and hepatic
    # plasma flow from haematocrit (Eq. 1). HCT is in percent; the source
    # HEMA column is a fraction.
    qh <- 90 * (WT / ref_wt)^cov_wt_cl
    fq <- qh * (1 - HCT / 100)

    # Individual parameters ($PK).
    clint <- exp(lclint + etalclint) * (WT / ref_wt)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc
    q <- exp(lq) * (WT / ref_wt)^cov_wt_cl
    vp <- exp(lvp) * (WT / ref_wt)^cov_wt_vc
    ka <- exp(lka + etalka) * (WT / ref_wt)^cov_wt_ka
    d1 <- exp(ld1)

    # Severe intestinal mucositis: plasma citrulline below 10 umol/L.
    mucositis <- 0
    if (CITRULLINE < 10) mucositis <- 1
    fdepot <- exp(lfdepot + etalfdepot) * cov_citrulline_lt10_fdepot^mucositis

    # Well-stirred liver (Eqs. 2 and 3): extraction from unbound intrinsic
    # clearance against hepatic plasma flow.
    eh <- clint * fu / (fq + clint * fu)
    clh <- eh * fq

    # Micro-constants as named in the control stream (ADVAN5; compartments
    # 1 CENTRAL, 2 PERIPHERAL, 3 ORAL, 4 LIVER; Figure S1).
    k12 <- q / vc
    k21 <- q / vp
    k14 <- fq / vc
    k41 <- fq * (1 - eh) / v_liver
    k40 <- clh / v_liver

    d/dt(depot) <- -ka * depot
    d/dt(central) <- -k12 * central + k21 * peripheral1 - k14 * central + k41 * liver
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(liver) <- ka * depot + k14 * central - k41 * liver - k40 * liver

    # Oral tablet: zero-order input of duration D into the depot (dose
    # records need rate = -2), scaled by F.
    f(depot) <- fdepot
    dur(depot) <- d1

    # Observations: total concentration in the central compartment (S1 = V1)
    # and unbound concentration Cu = fu * Ctot (Eq. 5).
    Cc <- central / vc
    Cc_unbound <- fu * Cc

    Cc ~ prop(propSd)
    Cc_unbound ~ prop(propSd_Cc_unbound)
  })
}
