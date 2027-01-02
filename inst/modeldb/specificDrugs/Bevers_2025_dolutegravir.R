Bevers_2025_dolutegravir <- function() {
  description <- paste(
    "Two-compartment population PK model for oral dolutegravir (film-coated",
    "and dispersible tablets) in 235 children aged 3 months to 18 years with",
    "HIV, with or without rifampicin-based tuberculosis co-treatment, pooled",
    "across the ODYSSEY, CHAPAS-4 and EMPIRICAL trials (Bevers 2025, PAGE 33",
    "Abstract 11346 and poster). Absorption is an Erlang transit chain with",
    "two transit compartments (depot -> transit1 -> transit2 -> central) at",
    "rate constant KTR (3.12 1/h fasted at 19.8 kg; 0.466-fold with food).",
    "Clearance (0.705 L/h), central volume (6.21 L), intercompartmental",
    "clearance (0.265 L/h), peripheral volume (1.67 L) and KTR scale",
    "allometrically on total body weight referenced to 19.8 kg (fixed",
    "exponents 0.75, 1, and -0.25). Clearance matures linearly with postnatal",
    "age from 0.483 of the adult value at birth to full maturation at 2.67",
    "years (broken-stick maturation) and increases 1.6-fold with rifampicin",
    "coadministration. Relative bioavailability is anchored at 1 (fixed) for",
    "both fasted film-coated tablets and fed dispersible tablets, 1.22 for",
    "fed film-coated tablets and 1.47 for fasted dispersible tablets.",
    "Between-subject variability is on CL, bioavailability (inflated 1.57-fold",
    "for unobserved pre-dose occasions) and KTR; between-occasion variability",
    "is on bioavailability and KTR; residual error is combined proportional",
    "(29.6%) and additive (0.194 mg/L).",
    sep = " "
  )
  reference <- paste(
    "Bevers L, Colbers A, Burger D, Wasmann R, ter Heine R.",
    "A pooled population PK analysis investigating once-daily standard dosing",
    "of DTG in HIV/TB co-infected children weighing 3 kg or more.",
    "PAGE 33 (2025) Abstr 11346 [www.page-meeting.org/?abstract=11346].",
    sep = " "
  )
  vignette <- "Bevers_2025_dolutegravir"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dolutegravir",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on clearances (CL, Q; fixed exponent 0.75),",
        "volumes (Vc, Vp; fixed exponent 1) and the Erlang absorption rate",
        "constant (KTR; fixed exponent -0.25), referenced to the cohort median",
        "weight of 19.8 kg (poster Methods and Table 1). Scaling the poster",
        "estimates to 70 kg reproduces the abstract's 70-kg values within",
        "rounding: CL 1.82 vs 1.82 L/h, V1 21.95 vs 22 L, KTR 2.28 vs 2.27 1/h.",
        sep = " "
      ),
      source_name = "weight"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the broken-stick maturation of dolutegravir clearance: fraction",
        "of adult clearance rises linearly from 0.483 (95% CI 0.40-0.56) at",
        "birth (AGE = 0) to 1.0 at full maturation (AGE = 2.67 years, 95% CI",
        "2.66-2.68), and stays at 1.0 for AGE >= 2.67 years (poster Results",
        "and Table 1; abstract Results). A sigmoidal Emax maturation model was",
        "also tested by the authors but could not be estimated with precision.",
        sep = " "
      ),
      source_name = "age"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Concomitant rifampicin coadministration indicator (1 = on rifampicin co-treatment, 0 = no rifampicin)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no rifampicin)",
      notes = paste(
        "Multiplies dolutegravir clearance by 1.6 (95% CI 1.4-1.8) when",
        "CONMED_RIFAMPICIN = 1 (poster Table 1 'Rifampicin on CL'; the",
        "abstract reports '+61% (95% CI: 47% to 76%)'). Thirty-six of the 235",
        "pooled children received concomitant rifampicin for tuberculosis.",
        sep = " "
      ),
      source_name = "rifampicin coadministration"
    ),
    FED = list(
      description = "Food-state indicator at dosing (1 = dosed with food, 0 = dosed fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Two effects in poster Table 1: (1) multiplies the Erlang absorption",
        "rate constant KTR by 0.466 (95% CI 0.41-0.52) regardless of",
        "formulation ('Food on KTR (vs. fasted)'); (2) interacts with",
        "FORM_DTG_DT on relative bioavailability so that FCT fasted = 1 (FIX),",
        "FCT with food = 1.22 (1.05-1.37), DT fasted = 1.47 (1.32-1.61) and",
        "DT with food = 1 (FIX).",
        sep = " "
      ),
      source_name = "food"
    ),
    FORM_DTG_DT = list(
      description = "Dolutegravir formulation indicator (1 = dispersible tablet [DT], 0 = film-coated tablet [FCT])",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (film-coated tablet, FCT)",
      notes = paste(
        "Interacts with FED on relative bioavailability (poster Table 1):",
        "fasted DT has relative bioavailability 1.47 (95% CI 1.32-1.61)",
        "versus fasted FCT (1 FIX), whereas DT taken with food has relative",
        "bioavailability 1 (FIX), equal to fasted FCT. Note that the abstract",
        "text states 'DT with food had 47% (95% CI: 35% to 60%) lower",
        "bioavailability than without food', whereas poster Table 1 parameterises",
        "the ratio as DT fasted = 1.47 relative to DT with food = 1 FIX",
        "(i.e., DT fasted is 47% higher than DT with food, or DT with food is",
        "32% lower than DT fasted); poster Table 1 is used here and agrees",
        "with poster Figure 3.",
        sep = " "
      ),
      source_name = "formulation"
    ),
    SELFADMIN = list(
      description = "Unobserved dosing-occasion indicator (1 = unobserved dose preceding a pre-dose concentration, 0 = directly observed dose)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (directly observed dose)",
      notes = paste(
        "Inflates the between-subject bioavailability random effect by the",
        "multiplicative factor 1.57 (95% CI 1.36-1.75) when SELFADMIN = 1",
        "(poster Table 1, listed under IIV directly beneath BIO (%) as",
        "'Extra IIV on unobserved concentrations (pre-dose)'). Set SELFADMIN = 0",
        "to simulate supervised or adherent steady-state dosing (as in poster",
        "Figure 3).",
        sep = " "
      ),
      source_name = "unobserved concentrations (pre-dose)"
    ),
    OCC = list(
      description = "Integer dosing-occasion index (1-3) multiplexing between-occasion random effects on bioavailability and KTR",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Poster Table 1 reports inter-occasion variability on BIO (24.5% CV)",
        "and KTR (29.5% CV) without stating the exact number of occasions",
        "across the three pooled studies. Three occasion slots (OCC = 1, 2, 3)",
        "sharing one common variance per parameter ($OMEGA BLOCK(1) SAME)",
        "are provided; OCC = 0 (or any value outside 1-3) zeroes the",
        "between-occasion deviations (used for IIV-only steady-state",
        "simulations matching poster Figure 3).",
        sep = " "
      ),
      source_name = "occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 235L,
    n_studies = 3L,
    n_observations = 1942L,
    age_range = "3 months-18 years",
    weight_range = "children weighing 3 kg or more (cohort median 19.8 kg; upper range not reported)",
    weight_median = "19.8 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract or poster",
    disease_state = paste(
      "Children living with HIV (aged 3 months to 18 years), including 36",
      "children co-treated with rifampicin for HIV/TB co-infection, pooled",
      "from the ODYSSEY (NCT02259127), CHAPAS-4 (ISRCTN22964075) and",
      "EMPIRICAL (NCT03915366) trials.",
      sep = " "
    ),
    dose_range = paste(
      "WHO-recommended weight-band paediatric dosing of dolutegravir as",
      "dispersible tablets (5-30 mg) or film-coated tablets (50 mg), given",
      "once daily (without rifampicin) or twice daily (with rifampicin in",
      "observed studies); simulations evaluated once-daily standard dosing",
      "with rifampicin across 3-<40 kg weight bands.",
      sep = " "
    ),
    regions = "Multicentre paediatric clinical trials (ODYSSEY, CHAPAS-4, EMPIRICAL; specific countries not listed in abstract or poster)",
    notes = paste(
      "Source is PAGE 33 (2025) Abstract 11346 and its accompanying poster.",
      "The poster author list also includes S. N. de Wildt and lists",
      "R. E. Wasmann last ('on behalf of ODYSSEY, CHAPAS4 and EMPIRICAL",
      "trial teams'). Intensive PK data (1942 plasma concentrations from 235",
      "children) were modelled in NONMEM v7.5; 95% confidence intervals were",
      "obtained via Sampling Importance Resampling (SIR). Assessed covariates",
      "were age, weight, food, formulation, NRTI backbone (not retained in",
      "final model) and rifampicin coadministration. Primary simulation",
      "target: dolutegravir Ctrough >= PA-IC90 (0.064 mg/L).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at the cohort median weight of 19.8 kg,
    # fully mature (AGE >= 2.67 y), fasted film-coated tablet, no rifampicin
    # (poster Table 1, final estimates and SIR 95% CIs).
    lcl <- log(0.705)
    label("Apparent clearance CL/F at 19.8 kg, fully mature, no rifampicin (L/h)") # Poster Table 1: Clearance (CL, L/h) = 0.705 (0.66-0.75); scales to 1.82 L/h/70kg in abstract
    lvc <- log(6.21)
    label("Apparent central volume of distribution V1/F at 19.8 kg (L)") # Poster Table 1: Central volume of distribution (V1, L) = 6.21 (5.81-6.67); scales to 22 L/70kg in abstract
    lvp <- log(1.67)
    label("Apparent peripheral volume of distribution V2/F at 19.8 kg (L)") # Poster Table 1: Peripheral volume of distribution (V2, L) = 1.67 (1.23-2.21)
    lq <- log(0.265)
    label("Apparent intercompartmental clearance Q/F at 19.8 kg (L/h)") # Poster Table 1: Intercompartmental clearance (Q, L/h) = 0.265 (0.18-0.38)
    lktr <- log(3.12)
    label("Erlang absorption transit rate constant KTR at 19.8 kg, fasted (1/h)") # Poster Table 1: Absorption rate constant (KTR, 1/h) = 3.12 (2.92-3.31); scales to 2.27 1/h/70kg in abstract; NN = 2 FIX encoded structurally as transit1 and transit2
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability BIO for fasted FCT reference (unitless)") # Poster Table 1: Bioavailability (BIO), relative to FCT fasted = 1 FIX

    # Fixed allometric exponents on total body weight referenced to 19.8 kg
    # (poster Methods).
    cov_wt_cl <- fixed(0.75)
    label("Allometric weight exponent on CL and Q (unitless)") # Poster Methods: exponent 0.75 for clearance, ref 19.8 kg
    cov_wt_vc <- fixed(1)
    label("Allometric weight exponent on V1 and V2 (unitless)") # Poster Methods: exponent 1 for volume, ref 19.8 kg
    cov_wt_ktr <- fixed(-0.25)
    label("Allometric weight exponent on KTR (unitless)") # Poster Methods: exponent -0.25 for absorption rate constants, ref 19.8 kg

    # Broken-stick postnatal-age maturation of CL (poster Table 1).
    fbirth_cl <- 0.483
    label("Fraction of adult clearance at birth (fraction)") # Poster Table 1: Fraction of adult CL at birth = 0.483 (0.40-0.56)
    lage_hinge <- log(2.67)
    label("Postnatal age at full clearance maturation (year)") # Poster Table 1: Age at full maturation (y) = 2.67 (2.66-2.68); abstract: 2.67 years

    # Covariate effects on CL, KTR and BIO (poster Table 1).
    cov_rifampicin_cl <- 1.6
    label("Multiplicative effect of rifampicin coadministration on CL (unitless)") # Poster Table 1: Rifampicin on CL = 1.6 (1.4-1.8); abstract: +61% (47% to 76%)
    cov_fed_ktr <- 0.466
    label("Multiplicative effect of food on KTR vs fasted (unitless)") # Poster Table 1: Food on KTR (vs. fasted) = 0.466 (0.41-0.52)
    cov_fed_fdepot <- 1.22
    label("Relative bioavailability of FCT with food vs FCT fasted (unitless)") # Poster Table 1: Food on BIO (FCT with food) = 1.22 (1.05-1.37); abstract: +22% (7% to 40%)
    cov_form_dtg_dt_fdepot <- 1.47
    label("Relative bioavailability of DT fasted vs FCT fasted (unitless)") # Poster Table 1: Form on BIO (DT fasted) = 1.47 (1.32-1.61)
    cov_fed_form_dtg_dt_fdepot <- fixed(1)
    label("Relative bioavailability of DT with food vs FCT fasted (unitless)") # Poster Table 1: Food and form on BIO (DT with food) = 1 FIX

    # Extra IIV scaling factor on BIO for unobserved pre-dose occasions
    # (poster Table 1, under IIV directly beneath BIO).
    cov_selfadmin_iiv_fdepot <- 1.57
    label("Fold scaling of BIO IIV SD on unobserved pre-dose occasions (unitless)") # Poster Table 1: Extra IIV on unobserved concentrations (pre-dose) = 1.57 (1.36-1.75)

    # Inter-individual variability (poster Table 1; log-normal variance
    # omega^2 = log(1 + (CV%/100)^2)).
    etalcl ~ 0.043558 # Poster Table 1: IIV CL 21.1% (18.4-24.2); log(1 + 0.211^2)
    etalfdepot ~ 0.061569 # Poster Table 1: IIV BIO 25.2% (19.0-30.8); log(1 + 0.252^2)
    etalktr ~ 0.066389 # Poster Table 1: IIV KTR 26.2% (14.5-34.3); log(1 + 0.262^2)

    # Inter-occasion variability (poster Table 1; shared variance across 3
    # occasion slots, log(1 + (CV%/100)^2)).
    etaiov_fdepot_1 ~ 0.058292 # Poster Table 1: IOV BIO 24.5% CV (19.6-29.6); log(1 + 0.245^2)
    etaiov_fdepot_2 ~ fixed(0.058292) # Same variance as occasion 1
    etaiov_fdepot_3 ~ fixed(0.058292) # Same variance as occasion 1

    etaiov_ktr_1 ~ 0.083445 # Poster Table 1: IOV KTR 29.5% CV (22.2-36.7); log(1 + 0.295^2)
    etaiov_ktr_2 ~ fixed(0.083445) # Same variance as occasion 1
    etaiov_ktr_3 ~ fixed(0.083445) # Same variance as occasion 1

    # Residual variability: combined proportional and additive (poster Table 1).
    propSd <- 0.296
    label("Proportional residual error (fraction)") # Poster Table 1: Proportional error (%) = 29.6 (27.4-31.6)
    addSd <- 0.194
    label("Additive residual error (mg/L)") # Poster Table 1: Additive error (mg/L) = 0.194 (0.162-0.229)
  })

  model({
    # 1. Occasion multiplexing for between-occasion random effects.
    #    OCC = 0 (or any value outside 1-3) switches IOV off.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3
    iov_ktr <- oc1 * etaiov_ktr_1 + oc2 * etaiov_ktr_2 + oc3 * etaiov_ktr_3

    # 2. Broken-stick maturation of CL with postnatal age (years):
    #    linear from fbirth_cl at birth to 1 at age_hinge (2.67 years).
    age_hinge <- exp(lage_hinge)
    fmat <- 1
    if (AGE < age_hinge) {
      fmat <- fbirth_cl + (1 - fbirth_cl) * (AGE / age_hinge)
    }

    # 3. Formulation-by-food bioavailability table (poster Table 1):
    #    FCT fasted = 1, FCT fed = 1.22, DT fasted = 1.47, DT fed = 1.
    f_cov <- (1 - FORM_DTG_DT) * (1 - FED) +
      cov_fed_fdepot * (1 - FORM_DTG_DT) * FED +
      cov_form_dtg_dt_fdepot * FORM_DTG_DT * (1 - FED) +
      cov_fed_form_dtg_dt_fdepot * FORM_DTG_DT * FED

    # Unobserved pre-dose occasions inflate the BIO IIV SD by 1.57-fold.
    iiv_scale_f <- 1 + (cov_selfadmin_iiv_fdepot - 1) * SELFADMIN

    # 4. Individual PK parameters (allometric reference weight 19.8 kg).
    wt_ratio <- WT / 19.8
    cl <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl * fmat *
      (1 + (cov_rifampicin_cl - 1) * CONMED_RIFAMPICIN)
    vc <- exp(lvc) * wt_ratio^cov_wt_vc
    vp <- exp(lvp) * wt_ratio^cov_wt_vc
    q <- exp(lq) * wt_ratio^cov_wt_cl
    ktr <- exp(lktr + etalktr + iov_ktr) * wt_ratio^cov_wt_ktr *
      (1 + (cov_fed_ktr - 1) * FED)
    fdepot <- exp(lfdepot + etalfdepot * iiv_scale_f + iov_fdepot) * f_cov

    # 5. Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 6. ODE system: Erlang absorption with NN = 2 fixed transit compartments
    #    (depot -> transit1 -> transit2 -> central) and 2-compartment
    #    disposition with first-order elimination.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 7. Bioavailability applied to depot.
    f(depot) <- fdepot

    # 8. Observation (mg / L = mg/L) and combined residual error.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
