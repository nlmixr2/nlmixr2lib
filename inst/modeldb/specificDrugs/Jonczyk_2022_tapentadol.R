Jonczyk_2022_tapentadol <- function() {
  description <- "One-compartment population PK model for tapentadol oral solution and intravenous infusion in 158 children from birth (including preterm neonates) to <18 years with acute pain (Jonczyk 2022, updated tapentadol parent model pooling four single-dose pediatric trials from Khalil 2020 with a multiple-dose pediatric trial in children aged 2 to <7 years). First-order absorption from a depot preceded by an absorption lag time, first-order elimination. CL and V are systemic (IV data identify F) with theoretical allometric exponents fixed at 0.75 (CL) and 1 (V) referenced to 70 kg. CL carries a hyperbolic (Hill fixed to 1) postmenstrual-age maturation function; oral bioavailability decays exponentially with postnatal age from twice the adult value at birth to the adult value. Log-normal IIV on CL, V (correlated) and Ka; combined proportional plus additive residual error. Companion Jonczyk_2022_tapentadol_metabolites extends this model to a joint parent-metabolite model including tapentadol-O-glucuronide and tapentadol-O-sulfate."
  reference <- paste(
    "Jonczyk R, Beuter C, Bulawa B, Buller S, Eibl C, Elling C, Gautrois M,",
    "Rengelshausen J, Schmidt C, Thommes G, Khalil F.",
    "Multiple Dose Pharmacokinetics of Tapentadol Oral Solution for the Treatment",
    "of Moderate to Severe Acute Pain in Children Aged 2 to <7 Years.",
    "J Pain Res. 2022;15:3103-3114.",
    "doi:10.2147/JPR.S364902.",
    "Updated from Khalil et al. (2020) J Pain Res 13:3107-3123;",
    "see modellib('Khalil_2020_tapentadol_allometryFixed').",
    sep = " "
  )
  vignette <- "Jonczyk_2022_tapentadol"

  paper_specific_parameters <- c(
    "ltm50_cl"
  )

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "tapentadol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tapentadol", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size scaling (WT/70)^0.75 on CL and (WT/70)^1 on V, reference weight 70 kg",
        "(Jonczyk 2022 Results and Supplement Table S1; equations per Khalil 2020 ref 15).",
        "Pooled cohort spans 1.6-80 kg (Khalil 2020 Table 1) plus the 10 children in the multiple-dose",
        "trial (mean 16.6 +/- 5.9 kg, Jonczyk 2022 Table 1)."
      ),
      source_name = "WT (Supplement Table S1)"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "WEEKS, not the register-default months: the CL maturation function PMA / (PMA + PMA50)",
        "uses PMA and PMA50 in weeks (Supplement Table S1 'PMA50 (weeks)'; Khalil 2020 eq 1).",
        "PMA = gestational age + postnatal age, with gestational age set to 40 weeks for full-term",
        "children (Jonczyk 2022 Methods, 'Pharmacometric Assessment'). For a term-born child,",
        "PAGE = 40 + PNA_months * 30.4375 / 7."
      ),
      source_name = "PMA (Supplement Table S1)"
    ),
    PNA = list(
      description = "Postnatal age (chronological time since birth)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the exponential decay of oral bioavailability F = Fadult * (1 + exp(-KAGE-F * PNA))",
        "(Supplement Table S1 'KAGE-F (weeks -1)'; Khalil 2020 eq 3). The paper states PNA and",
        "KAGE-F in weeks; canonical PNA is in months, so model() converts with",
        "PNA_weeks = PNA * 30.4375 / 7. Only affects oral doses (depot)."
      ),
      source_name = "PNA (Khalil 2020 eq 3, cited as ref 15)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 158L,
    n_studies = 5L,
    n_observations = "613 quantifiable tapentadol serum samples (569 from four single-dose pediatric trials in Khalil 2020 plus 44 from 10 children in Jonczyk 2022)",
    age_range = "Birth (including preterm neonates, GA >=24 weeks) to <18 years in pooled dataset; multiple-dose trial enrolled 10 children aged 2 to <7 years (mean 3.8 +/- 1.8 years; Jonczyk 2022 Table 1)",
    weight_range = "1.6-80 kg in pooled dataset; multiple-dose trial mean 16.6 +/- 5.9 kg (exclusion <9 kg or obesity; Jonczyk 2022 Table 1 and Methods)",
    sex_female_pct = 43.7,
    disease_state = "Moderate to severe acute pain (postsurgical or procedural) requiring a strong opioid analgesic",
    dose_range = "Single-dose PO 0.5-1.0 mg/kg and IV 0.3-0.4 mg/kg across 4 prior trials (Khalil 2020 Table 1) plus multiple-dose oral solution 1.25 mg/kg every 4 h for up to 72 h (6-14 doses administered; Jonczyk 2022 Methods and Results)",
    regions = "Multinational (four prior trials) plus Poland (two clinical sites in the multiple-dose trial, EudraCT 2019-000205-77)",
    notes = paste(
      "Integrated analysis pooling 4 previous single-dose pediatric trials (n=148, 68 female, 569 samples;",
      "Khalil 2020) with the present open-label multiple-dose trial (n=10, 1 female / 90% male, 44 usable",
      "samples; Jonczyk 2022 Table 1 and Results 'Pharmacokinetics'); pooled sex_female_pct = 69/158 = 43.7%.",
      "Eight of 10 multiple-dose children were evaluable per protocol (6 received 6 doses, 1 received 7 doses,",
      "1 received 14 doses; 6 samples excluded for vomiting/spitting out and 1 discarded at laboratory).",
      "NONMEM 7.4 FOCE-I with PsN 3.6.2 (Supplement Table S1, Run 02)."
    )
  )

  ini({
    # ========================================================================
    # Structural parameters (Jonczyk 2022 Supplement Table S1, 'Final updated
    # tapentadol popPK model', Run 02). One-compartment model with first-order
    # absorption after a lag time. CL and V are systemic at 70 kg and full
    # maturation; main text Results reports CL = 93.7 L/h (CL/F = 272 L/h)
    # and V = 414 L (V/F = 1203 L).
    # ========================================================================
    lcl <- log(93.7); label("Clearance CL at 70 kg, full maturation (L/h)") # Supplement Table S1: CL = 93.7 L/h (RSE 8.8%; bootstrap 78.05-110.83)
    lvc <- log(414); label("Volume of distribution V at 70 kg (L)") # Supplement Table S1: V = 414 L (RSE 7.8%; bootstrap 351.96-479.17)
    lka <- log(2.2); label("Oral absorption rate constant Ka (1/h)") # Supplement Table S1: Ka = 2.2 h-1 (RSE 12.8%; bootstrap 1.68-3.16)
    lfdepot <- log(0.344); label("Oral bioavailability at full maturation, Fadult (fraction)") # Supplement Table S1: F = 0.344 (RSE 8.5%; bootstrap 0.29-0.41)
    ltlag <- log(0.266); label("Absorption lag time TLAG (h)") # Supplement Table S1: TLAG = 0.266 h (RSE 0.7%; bootstrap 0.26-0.29)

    # ---- Maturation (equations per Khalil 2020 ref 15) ----------------------
    # CL = CL_TV * PMA^HILL / (PMA^HILL + PMA50^HILL) * (WT/70)^0.75
    ltm50_cl <- log(34.4); label("Postmenstrual age at 50% CL maturation, PMA50 (week)") # Supplement Table S1: PMA50 = 34.4 weeks (RSE 17.2%; bootstrap 23.89-48.61)
    hill_mat <- fixed(1); label("Hill exponent of the CL maturation function (unitless)") # Supplement Table S1: HILL exponent = 1 FIXED
    # F = F_adult * (1 + exp(-KAGE-F * PNA_weeks))
    cov_pna_fdepot <- 0.117; label("Rate constant of postnatal-age decay of oral bioavailability, KAGE-F (1/week)") # Supplement Table S1: KAGE-F = 0.117 weeks^-1 (RSE 19.5%; bootstrap 0.06-1.66)

    # ---- Allometric exponents (fixed to theoretical values) -----------------
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Supplement Table S1: Exponent WT on CL = 0.75 FIXED
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V (unitless)") # Supplement Table S1: Exponent WT on V = 1 FIXED

    # ========================================================================
    # IIV: log-normal Pi = PTV * exp(eta_i). Table S1 reports variances
    # (omega^2) and CL-V covariance directly. CL-V correlation =
    # 0.0873 / sqrt(0.0931 * 0.13) = 0.794.
    # ========================================================================
    etalcl + etalvc ~ c(
      0.0931, # Supplement Table S1: IIV CL (omega^2) = 0.0931 (RSE 20.7%, shrinkage 15.8%)
      0.0873, 0.13 # Supplement Table S1: Cov CL-V = 0.0873 (RSE 27.3%); IIV V (omega^2) = 0.13 (RSE 29.1%, shrinkage 21.9%)
    )
    etalka ~ 1.94 # Supplement Table S1: IIV Ka (omega^2) = 1.94 (RSE 27.2%, shrinkage 27.1%)

    # ========================================================================
    # Residual error: combined proportional + additive. Table S1 reports
    # proportional sigma as % CV (32.2% = 0.322 fraction) and additive SD
    # in ng/mL (0.486 ng/mL).
    # ========================================================================
    propSd <- 0.322; label("Proportional residual error SD (fraction)") # Supplement Table S1: Proportional error (sigma) = 32.2 %CV (RSE 14.1%, shrinkage 20.6%)
    addSd <- 0.486; label("Additive residual error SD (ng/mL)") # Supplement Table S1: Additive error = 0.486 ng/mL (RSE 46.5%, shrinkage 20.1%)
  })

  model({
    # 1. Derived covariate terms: postnatal age in weeks from canonical months
    pna_wk <- PNA * 30.4375 / 7

    # Hyperbolic PMA maturation on clearance (Khalil 2020 eq 1, ref 15)
    tm50_cl <- exp(ltm50_cl)
    mat_cl <- PAGE^hill_mat / (PAGE^hill_mat + tm50_cl^hill_mat)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * mat_cl * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    # Oral bioavailability decays exponentially from 2 * Fadult at birth (Khalil 2020 eq 3)
    fdepot <- exp(lfdepot) * (1 + exp(-cov_pna_fdepot * pna_wk))

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (amounts in mg)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Bioavailability and absorption lag time (oral depot only)
    f(depot) <- fdepot
    alag(depot) <- tlag

    # 6. Observation (mg/L * 1000 = ng/mL) and residual error
    Cc <- central / vc * 1000
    Cc ~ prop(propSd) + add(addSd)
  })
}
