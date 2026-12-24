SerranoRodriguez_2025_cannabigerol_horse <- function() {
  description <- paste(
    "Preclinical (horse). Joint parent-metabolite population pharmacokinetic",
    "model for cannabigerol (CBG) and its major phase-II metabolite",
    "cannabigerol glucuronide (CBG-G) in healthy adult horses following",
    "intravenous administration (1.0 mg/kg) and oral administration (10 mg/kg)",
    "with micellar and sesame oil formulations. Two-compartment disposition for",
    "CBG with time-dependent Weibull oral absorption, one-compartment",
    "disposition for CBG-G with a fixed metabolic conversion fraction (Fm =",
    "0.75), formulation covariate effects on Weibull absorption rate-scaling",
    "and shape parameters, logit-normal oral bioavailability, and",
    "inter-occasion variability on oral absorption parameters (Serrano-Rodriguez",
    "2025)."
  )
  reference <- paste(
    "Serrano-Rodriguez JM, Miraz R, Saitua A, Diez de Castro E,",
    "Ledesma-Escobar C, Ferreiro-Vera C, Priego-Capote F, Sanchez de Medina V,",
    "Sanchez de Medina A. Metabolism, pharmacokinetics, and bioavailability of",
    "cannabigerol in horses following intravenous and oral administration with",
    "micellar and oil formulations. Front Vet Sci. 2025;12:1688214.",
    "doi:10.3389/fvets.2025.1688214"
  )
  vignette <- "SerranoRodriguez_2025_cannabigerol_horse"
  dosing <- c("central", "depot")
  units <- list(
    time          = "h",
    dosing        = "nmol/kg",
    concentration = "nmol/L"
  )

  covariateData <- list(
    FORM_CBG_OIL = list(
      description        = "Oral cannabigerol sesame oil formulation indicator (1 = oil, 0 = micellar reference or IV)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (oral micellar CBG formulation; coded A in Methods)",
      notes              = paste(
        "Oil formulation (200 mg/mL CBG in sesame oil; coded B in Methods) vs",
        "micellar formulation (200 mg/mL micellar suspension, particle size",
        "39.8 nm; coded A, reference). Modifies the Weibull absorption",
        "rate-scaling parameter (ra) and shape parameter (gam1) exponentially",
        "(Eq. 7; Table 1; Supplementary Table 1). Set to 0 for IV dosing."
      ),
      source_name        = "formulation"
    ),
    OCC = list(
      description        = "Occasion (treatment period / dosing occasion) index for IOV on oral absorption parameters",
      units              = "(count)",
      type               = "categorical",
      reference_category = NULL,
      notes              = paste(
        "Consumed by the ini() nesting syntax 'etaiov_* ~ ... | OCC' for IOV",
        "on oral bioavailability (logitfdepot), Weibull rate-scaling (lra), and",
        "Weibull shape (lgam1) across crossover periods / dosing occasions.",
        "rxode2 draws per-subject-per-occasion random effects only when at",
        "least one subject in the event table has two or more OCC levels; if",
        "all rows carry a single OCC level, rxSolve() fails with a missing",
        "parameter error (even under zeroRe()). For single-occasion",
        "simulations, include a dummy evid = 2 row with OCC = 2 on one subject."
      ),
      source_name        = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened as a continuous covariate in Monolix (Methods below Eq. 6;",
        "mean +/- SD 451 +/- 49.4 kg) but not retained because doses and PK",
        "parameters (CL, Vc, Q, Vp, CLm, Vm) are already normalized per kg body",
        "weight and weight did not achieve the >= 10 BIC reduction criterion."
      ),
      source_name        = "weight"
    )
  )

  compartmentData <- list(
    depot        = list(analyte = "cannabigerol",             units = "nmol/kg", specimen = "administration site", verified = TRUE),
    central      = list(analyte = "cannabigerol",             units = "nmol/kg", specimen = "plasma",              verified = TRUE),
    peripheral1  = list(analyte = "cannabigerol",             units = "nmol/kg", specimen = "plasma",              verified = TRUE),
    central_gluc = list(analyte = "cannabigerol glucuronide", units = "nmol/kg", specimen = "plasma",              verified = TRUE)
  )

  population <- list(
    species        = "horse (Andalusian and crossbreed)",
    n_subjects     = 8L,
    n_studies      = 1L,
    age_mean_sd    = "16 +/- 3.7 years",
    weight_mean_sd = "451 +/- 49.4 kg",
    sex_female_pct = 50,
    breeds         = "6 Andalusian, 2 crossbreed",
    sex_details    = "4 non-pregnant mares, 4 geldings",
    disease_state  = "healthy adult horses",
    dose_range     = "1.0 mg/kg IV (5-min infusion; 3159.8 nmol/kg) and 10 mg/kg oral (micellar or sesame oil; 31597.6 nmol/kg), 3-period crossover with 2-week washout",
    regions        = "Spain (University of Cordoba Veterinary Clinical Hospital)",
    notes          = paste(
      "Prospective crossover study in 8 healthy adult horses (Materials and",
      "methods: Experimental design and animals; Drug formulation preparation,",
      "administration, and blood sampling). Rich plasma sampling over 72 h",
      "post-dose (0, 5, 10, 15, 30, 45 min; 1, 2, 4, 6, 8, 12, 24, 36, 48,",
      "72 h). Modeled simultaneously for CBG and CBG-G in Monolix 2024R1."
    )
  )

  ini({
    # Structural PK parameters -- parent CBG (Table 1; Supplementary Table 1)
    logitfdepot <- log(0.28 / (1 - 0.28)); label("Oral bioavailability of CBG, logit scale (fraction)")                    # Table 1 & Supp Table 1: F = 0.28 (95% CI 0.22-0.34); logit-normal (Methods below Eq. 6)
    lra         <- log(0.99);              label("Weibull oral absorption rate-scaling parameter, micellar (1/h)")         # Table 1 & Supp Table 1: ka = 0.99 1/h (95% CI 0.65-1.53), micellar reference
    lgam1       <- log(1.59);              label("Weibull oral absorption shape parameter, micellar (unitless)")           # Table 1 & Supp Table 1: beta = 1.59 (95% CI 1.24-2.03), micellar reference
    lcl         <- log(1.67);              label("Systemic clearance of CBG per body weight (L/h/kg)")                     # Table 1 & Supp Table 1: Cl = 1.67 L/h/kg (95% CI 1.36-2.05)
    lvc         <- log(32.15);             label("Central volume of distribution of CBG per body weight (L/kg)")           # Table 1 & Supp Table 1: Vc = 32.15 L/kg (95% CI 17.54-58.93)
    lq          <- log(154.5);             label("Inter-compartmental clearance of CBG per body weight (L/h/kg)")          # Table 1 & Supp Table 1: Q = 154.5 L/h/kg (95% CI 73-326.99)
    lvp         <- log(36.12);             label("Peripheral volume of distribution of CBG per body weight (L/kg)")        # Table 1 & Supp Table 1: Vp = 36.12 L/kg (95% CI 23.96-54.43)

    # Structural PK parameters -- metabolite CBG-G (Table 1; Supplementary Table 1)
    fm          <- fixed(0.75);            label("Fraction of CBG clearance converted to CBG-G (fraction)")                # Methods below Eq. 6, Table 1 & Supp Table 1: Fm = 0.75
    lcl_gluc    <- log(0.016);             label("Systemic clearance of CBG-G per body weight (L/h/kg)")                   # Table 1 & Supp Table 1: Clm = 0.016 L/h/kg (95% CI 0.013-0.021)
    lvc_gluc    <- log(0.0047);            label("Volume of distribution of CBG-G per body weight (L/kg)")                 # Table 1 & Supp Table 1: Vm = 0.0047 L/kg (95% CI 0.003-0.0075)

    # Covariate effects -- sesame oil vs micellar formulation (Eq. 7; Supplementary Table 1)
    e_form_cbg_oil_ra   <- -1.18;          label("Log shift in Weibull absorption rate-scaling for oil vs micellar (unitless)") # Supp Table 1: Covka_formulation = -1.18 (95% CI -1.65 to -0.71); oil ka = 0.99*exp(-1.18) = 0.304 1/h (Table 1: 0.31)
    e_form_cbg_oil_gam1 <- -0.82;          label("Log shift in Weibull absorption shape for oil vs micellar (unitless)")        # Supp Table 1: Covgamma_formulation = -0.82 (95% CI -1.06 to -0.58; beta in Table 1); oil beta = 1.59*exp(-0.82) = 0.700

    # Inter-individual variability (Table 1 & Supp Table 1; diagonal omega^2)
    # For log-normal parameters: omega^2 = log(CV^2 + 1).
    # For logit-normal F (F_pop = 0.28): logit-scale variance back-solved so natural-scale CV of F matches Table 1 (25.52%, logit SD = 0.3640).
    etalogitfdepot ~ 0.13247               # Table 1 & Supp Table 1: IIV_F = 25.52% CV; logit-normal variance at F_pop = 0.28 (SD = 0.3640)
    etalra         ~ 0.19682               # Table 1 & Supp Table 1: IIV_ka = 46.64% CV; log(0.4664^2 + 1)
    etalgam1       ~ 0.06546               # Table 1 & Supp Table 1: IIV_beta = 26.01% CV; log(0.2601^2 + 1)
    etalcl         ~ 0.07522               # Table 1 & Supp Table 1: IIV_Cl = 27.95% CV; log(0.2795^2 + 1)
    etalvc         ~ 0.36840               # Table 1 & Supp Table 1: IIV_Vc = 66.74% CV; log(0.6674^2 + 1)
    etalvp         ~ 0.04404               # Table 1 & Supp Table 1: IIV_Vp = 21.22% CV; log(0.2122^2 + 1)
    etalvc_gluc    ~ 0.25238               # Table 1 & Supp Table 1: IIV_Vm = 53.58% CV; log(0.5358^2 + 1)
    etalcl_gluc    ~ 0.09883               # Table 1 & Supp Table 1: IIV_Clm = 32.23% CV; log(0.3223^2 + 1)

    # Inter-occasion variability (Table 1 & Supp Table 1; nested by OCC)
    etaiov_logitfdepot ~ 0.03787 | OCC     # Table 1 & Supp Table 1: IOV_F = 13.93% CV; logit-normal variance at F_pop = 0.28 (SD = 0.1946)
    etaiov_lra         ~ 0.13481 | OCC     # Table 1 & Supp Table 1: IOV_ka = 37.99% CV; log(0.3799^2 + 1)
    etaiov_lgam1       ~ 0.01625 | OCC     # Table 1 & Supp Table 1: IOV_beta = 12.8% CV; log(0.128^2 + 1)

    # Proportional residual error (Methods below Eq. 7; Table 1 & Supp Table 1)
    propSd      <- 0.29; label("Proportional residual error for CBG plasma concentration (fraction)")   # Table 1 & Supp Table 1: b1 = 0.29
    propSd_gluc <- 0.41; label("Proportional residual error for CBG-G plasma concentration (fraction)") # Table 1 & Supp Table 1: b2 = 0.41
  })

  model({
    # 1. Individual parameters (Eqs. 6-7; logit-normal F, log-normal remaining parameters)
    fdepot  <- expit(logitfdepot + etalogitfdepot + etaiov_logitfdepot)
    ra      <- exp(lra + etalra + etaiov_lra + e_form_cbg_oil_ra * FORM_CBG_OIL)
    gam1    <- exp(lgam1 + etalgam1 + etaiov_lgam1 + e_form_cbg_oil_gam1 * FORM_CBG_OIL)
    cl      <- exp(lcl + etalcl)
    vc      <- exp(lvc + etalvc)
    q       <- exp(lq)
    vp      <- exp(lvp + etalvp)
    cl_gluc <- exp(lcl_gluc + etalcl_gluc)
    vc_gluc <- exp(lvc_gluc + etalvc_gluc)

    # 2. Micro-constants and Weibull absorption rate (Eq. 5; Supplement 1 MLXTRAN)
    kel      <- cl / vc
    k12      <- q / vc
    k21      <- q / vp
    kel_gluc <- cl_gluc / vc_gluc
    # Supplement 1 MLXTRAN uses global time max(t, 0); floor at 1e-6 h avoids
    # 0^(gam1 - 1) = Inf at t = 0 when gam1 < 1 (sesame oil formulation).
    t_weib   <- max(time, 1e-6)
    ka_weib  <- ra * gam1 * (ra * t_weib)^(gam1 - 1)

    # 3. ODE system (Supplement 1 MLXTRAN: A4 = depot, A1 = central, A2 = peripheral1, A3 = central_gluc)
    d/dt(depot)        <- -ka_weib * depot
    d/dt(central)      <-  ka_weib * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1)  <-  k12 * central - k21 * peripheral1
    d/dt(central_gluc) <-  kel * fm * central - kel_gluc * central_gluc

    # 4. Bioavailability (Supplement 1 MLXTRAN: depot(adm=2, target=A4, p=F))
    f(depot) <- fdepot

    # 5. Observations and proportional residual error
    Cc      <- central / vc
    Cc_gluc <- central_gluc / vc_gluc
    Cc      ~ prop(propSd)
    Cc_gluc ~ prop(propSd_gluc)
  })
}
