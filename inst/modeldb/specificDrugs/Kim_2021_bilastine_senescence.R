Kim_2021_bilastine_senescence <- function() {
  description <- "Semi-mechanistic two-compartment PK model with first-order absorption for oral bilastine in older adults (Senescence model of Kim 2021): absolute CL, Q, Vc and Vp are scaled from young-adult values by age-predicted albumin and unbound fraction, glomerular filtration rate, cardiac output, total body water and total body fat"
  reference <- paste(
    "Kim C, Lo Re V, Rodriguez M, Lukas JC, Leal N, Campo C, Garcia-Bea A,",
    "Suarez E, Schmidt S, Vozmediano V. Application of a dual mechanistic",
    "approach to support bilastine dose selection for older adults.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(9):1006-1017.",
    "doi:10.1002/psp4.12671.",
    sep = " "
  )
  vignette <- "Kim_2021_bilastine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "bilastine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bilastine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bilastine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives age-predicted serum albumin (and hence unbound fraction), cardiac output, and the age-group constant of the total-body-water equation (60-69.9 vs 70-79.9 years). The model was applied to subjects aged 65-83 years.",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters body surface area (Du Bois), total body water and total body fat.",
      source_name = "Weight"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters body surface area (Du Bois) and total body fat.",
      source_name = "Height"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific total-body-water equation, the adult reference GFR and the cardiac-output-to-Q ratio, and enters the total-body-fat equation directly (Sex: male = 0, female = 1).",
      source_name = "Gender / Sex"
    ),
    CRCL = list(
      description = "Absolute glomerular filtration rate (physiologically predicted, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Raw whole-kidney GFR in mL/min, not the canonical mL/min/1.73 m^2. Kim 2021 predicts it from age and sex as GFR per 100 g kidney (Table 2 Eq. 3, Schlender 2016) times an age- and sex-dependent kidney weight that the paper does not print, so the model takes the resulting GFR as an input; Table S1 tabulates it per subject in L/h (multiply by 1000/60 for mL/min). Divided by the adult reference GFR of 113.03 mL/min (men) or 99.6625 mL/min (women).",
      source_name = "GFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "65-83 years",
    age_mean = "68.69 years",
    weight_range = "48.4-85.1 kg",
    weight_mean = "73.06 kg",
    sex_female_pct = 50,
    disease_state = "Healthy elderly volunteers (study BILA/459-05, elderly arm)",
    dose_range = "20 mg single oral dose (tablet)",
    regions = "Spain (bilastine clinical development, FAES FARMA)",
    notes = "Not fitted to data: a deterministic physiological scaling of the young-adult bilastine PK (Jauregizar 2009 popPK, CL/F 18.10 L/h) to older adults, qualified against the 16 elderly subjects of BILA/459-05 (Kim 2021 Table S1 demographics, Table 3 left-hand column). Ka and its variability are borrowed from the geriatric PopPK model (Kim_2021_bilastine_geriatric)."
  )

  ini({
    lka <- fixed(log(1.28)); label("Absorption rate constant Ka (1/h)") # Table 3 Senescence 'Ka (1/h)' = 1.28; taken from the geriatric PopPK model (Table 2 last row)
    lcl <- fixed(log(18.10)); label("Young-adult reference apparent clearance CL/F (L/h)") # Discussion: young adult PopPK model of Jauregizar 2009 CL/F = 18.10 L/h
    lfdepot <- fixed(log(0.61)); label("Oral bioavailability F (fraction)") # Methods 'Senescence model development': F of the 20 mg p.o. dose = 61%, invariant with age
    fu <- fixed(0.13); label("Adult reference unbound fraction in plasma (fraction)") # Table S2 'Fraction Unbound' = 0.13; reproduces Table S1 fu (Table 2 footnote prints 0.1310)

    etalka ~ fixed(0.05908) # Table 3 Senescence 'CV (%) Ka' = 24.67 -> log(1 + 0.2467^2); the individual geriatric-PopPK Ka values

    propSd <- fixed(0); label("Proportional residual error (fraction; not applicable - deterministic prediction)") # the Senescence model is a prediction, not a fit; no residual error
  })
  model({
    # Table 2 Eq. 1: serum albumin (g/L) declines linearly with age
    chsa <- -0.0709 * AGE + 47.7
    # Table 2 Eq. 2 (McNamara and Alcorn 2002): unbound fraction from albumin,
    # adult reference albumin 44.86 g/L (Table 2 footnote)
    fu_ger <- 1 / (1 + chsa * (1 - fu) / (44.86 * fu))

    # Table 2 Eq. 4: renal clearance scales with GFR x fu; the total-to-renal
    # clearance ratio (Eq. 5) is age-invariant, so total CL scales the same way.
    # Adult reference GFR (Table 2 footnote, mL/min): 113.03 men, 99.6625 women.
    gfr_ad <- 113.03 * (1 - SEXF) + 99.6625 * SEXF
    cl_ad <- exp(lcl) * exp(lfdepot)
    cl <- cl_ad * (CRCL * fu_ger) / (gfr_ad * fu)

    # Table 2 Eq. 7 (Du Bois): body surface area (m^2)
    bsa <- 0.007184 * WT^0.425 * HT^0.725
    # Table 2 Eq. 6: cardiac output (L/h)
    co <- 159 * bsa - 1.56 * AGE + 114
    # Table 2 Eqs. 8-9: cardiac output / Q ratio, 348.62 men, 315.04 women
    q <- co / (348.62 * (1 - SEXF) + 315.04 * SEXF)

    # Table 2 Eqs. 10-11: total body water (L); S^2/Res constant by age group
    # (60-69.9 and 70-79.9 years); ages of 80 and over use the 70-79.9 value,
    # as Table S1 does for its 83-year-old subject
    old70 <- 0
    if (AGE >= 70) old70 <- 1
    s2res_m <- 67.0 * (1 - old70) + 64.3 * old70
    s2res_f <- 46.2 * (1 - old70) + 45.2 * old70
    tbw_m <- 1.203 + 0.176 * WT + 0.449 * s2res_m
    tbw_f <- 3.747 + 0.113 * WT + 0.45 * s2res_f
    tbw <- tbw_m * (1 - SEXF) + tbw_f * SEXF
    # Table 2 Eq. 12: total body fat (kg)
    tbf <- 0.68 * WT - 0.56 * HT + 6.1 * SEXF + 65

    # Table 2 Eqs. 13-15: Vss = TBW + TBF; Vc = 0.65 Vss; Vp = Vss - Vc
    vss <- tbw + tbf
    vc <- 0.65 * vss
    vp <- vss - vc

    ka <- exp(lka + etalka)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # dose in mg, volume in L -> mg/L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
