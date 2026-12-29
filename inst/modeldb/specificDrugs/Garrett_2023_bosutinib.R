Garrett_2023_bosutinib <- function() {
  description <- paste(
    "Two-compartment population PK model for bosutinib (a dual Src and",
    "Bcr-Abl tyrosine kinase inhibitor) in adults, pooled from 10 clinical",
    "studies (healthy volunteers, hepatic and renal impairment, advanced",
    "solid tumours, Ph-positive leukaemias and newly diagnosed chronic phase",
    "chronic myeloid leukaemia in BELA, BFORE and B1871048). First-order",
    "absorption with a lag time and an estimated absolute oral",
    "bioavailability (study B1871044 gave intravenous and oral doses), so CL,",
    "V2, Q and V3 are systemic values. Asian race and baseline creatinine",
    "clearance on CL; age, baseline body weight and Asian race on V2.",
    "Correlated between-subject variability on CL and V2, a fixed correlated",
    "block on Q and V3, variability on ka, and route-specific proportional",
    "residual errors. The model that supplied the exposure metrics of the",
    "Garrett 2023 exposure-response analysis (Garrett_2023_bosutinib_* files).",
    sep = " "
  )
  reference <- paste(
    "Garrett M, Knight B, Cortes JE, Deininger MW. Population modeling of",
    "bosutinib exposure-response in patients with newly diagnosed chronic",
    "phase chronic myeloid leukemia. Cancer Med. 2023;12(17):17981-17991.",
    "doi:10.1002/cam4.6439. Q, V3, their variability and the covariate",
    "exponents are taken from the tabulation of this model in Wu J-H et al.",
    "Clin Pharmacokinet. 2026;65(9):1389-1403 (Supplementary Table 2,",
    "'Population pharmacokinetics model of Bosutinib in adults (May Garrett",
    "et al. 2023)'), doi:10.1007/s40262-026-01672-y.",
    sep = " "
  )
  vignette <- "Garrett_2023_bosutinib_exposure_response"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "bosutinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bosutinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bosutinib", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V2 normalised to the 72.5 kg median: (WT/72.5)^0.499.",
        "Exponent from Wu 2026 Supplementary Table 2 ('BWT effect on V2'",
        "0.499); the 72.5 kg reference is the median stated in Garrett 2023",
        "Results, and the pair reproduces the printed -12.9% at 55 kg and",
        "+17.4% at 100 kg. Baseline value (BWT in the source)."
      ),
      source_name = "BWT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V2 normalised to 51 years: (AGE/51)^0.178. Exponent",
        "from Wu 2026 Supplementary Table 2 ('AGE effect on V2' 0.178); the",
        "51-year reference is the median stated in Garrett 2023 Results and",
        "is the (AGE/51.00) of the Wu 2026 control stream. Reproduces the",
        "printed -9.6% at 29 years and +5.5% at 69 years."
      ),
      source_name = "AGE"
    ),
    CRCL_BASE = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL normalised to 98.62 mL/min: (CRCL_BASE/98.62)^0.198.",
        "Exponent from Wu 2026 Supplementary Table 2 ('BCCL effect on CL'",
        "0.198); reference 98.62 from the Wu 2026 control stream",
        "(BCCL/98.62), printed as 98.6 mL/min in Garrett 2023 Results.",
        "Reproduces the printed CL decreases of 5.3% (75 mL/min), 14.4% (45),",
        "25.7% (22) and 31.1% (15). Absolute (not BSA-normalised) creatinine",
        "clearance, Garrett 2023 Table 1 units mL/min. The source control",
        "stream sets the factor to 1 when BCCL is missing (-99)."
      ),
      source_name = "BCCL"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "Proportional shifts (1 + theta * RACE_ASIAN): -18.4% on CL and",
        "-20.2% on V2 (Garrett 2023 Results; Wu 2026 Supplementary Table 2",
        "'ASIA effect on CL' -0.184 and 'ASIA effect on V2' -0.202)."
      ),
      source_name = "ASIA"
    ),
    ROUTE_IV = list(
      description = "Intravenous-administration indicator for the residual error",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral)",
      notes = paste(
        "1 = observation after intravenous bosutinib (study B1871044), 0 =",
        "after oral bosutinib. Selects the route-specific proportional",
        "residual error (oral 0.481, IV 0.399; Wu 2026 Supplementary Table",
        "2, which Garrett 2023 Results prints with the routes swapped). No",
        "structural parameter depends on route. The rxode2 cmt column, not",
        "this covariate, sends a dose to depot (oral) or central (IV)."
      ),
      source_name = "route of administration"
    )
  )

  population <- list(
    species = "human",
    n_studies = 10L,
    disease_state = paste(
      "Pooled: healthy adults (B1871021, B1871035, B1871044), hepatic",
      "impairment (B1871003) and renal impairment (B1871020) with matched",
      "healthy adults, advanced solid tumours (NCT00195260), Ph-positive",
      "leukaemias (NCT00261846), and newly diagnosed chronic phase chronic",
      "myeloid leukaemia (BELA, BFORE, B1871048)."
    ),
    age_range = "18-91 years in the CML exposure-response studies (Garrett 2023 Table 1)",
    age_median = "51 years (covariate reference, Garrett 2023 Results)",
    weight_range = "33.2-136.0 kg in the CML exposure-response studies (Garrett 2023 Table 1)",
    weight_median = "72.5 kg (covariate reference, Garrett 2023 Results)",
    sex_female_pct = 40.6,
    race_ethnicity = "CML studies: White 64.2%, Asian 27.4%, Black 2.1%, Other 6.3% (Garrett 2023 Table 1, N = 573)",
    dose_range = paste(
      "Oral bosutinib 200-600 mg once daily in the CML studies (starting",
      "dose 500 mg in BELA, 400 mg in BFORE and B1871048); single and",
      "repeated oral doses and an intravenous dose in the phase 1 studies."
    ),
    regions = "Multinational; B1871048 enrolled Japanese patients only.",
    notes = paste(
      "Garrett 2023 does not print the PK dataset size; the demographics",
      "above are those of the 573 CML patients of the exposure-response",
      "analysis (Table 1), who contributed sparse samples (BELA: predose and",
      "3 and 6 h postdose on Days 1 and 28, predose Days 56 and 84; BFORE",
      "and B1871048: predose Days 1, 28, 56, 84). Sex percentage computed",
      "from Table 1 counts (233 female / 573). Estimation by SAEM with",
      "importance sampling (Wu 2026 Supplementary Table 2)."
    )
  )

  ini({
    # Structural PK. CL, V2, ka, lag time and F are printed in Garrett 2023
    # Results; Q and V3 are not printed in Garrett 2023 and come from Wu 2026
    # Supplementary Table 2, which tabulates this adult model (same values
    # as the Wu 2026 control-stream $THETAP adult priors).
    lcl <- log(56.3); label("Systemic clearance CL (L/h)") # Garrett 2023 Results: CL = 56.3 L/h; Wu 2026 Supp Table 2 56.3 (RSE 4.30%)
    lvc <- log(1325.7); label("Central volume of distribution V2 (L)") # Garrett 2023 Results: V2 = 1325.7 L; Wu 2026 Supp Table 2 1330 (rounded, RSE 5.30%)
    lq <- log(37.0); label("Intercompartmental clearance Q (L/h)") # Wu 2026 Supp Table 2: Q = 37.0 L/h (RSE 7.10%)
    lvp <- log(1940); label("Peripheral volume of distribution V3 (L)") # Wu 2026 Supp Table 2: V3 = 1940 L (RSE 5.70%)
    lka <- log(0.358); label("First-order absorption rate constant ka (1/h)") # Garrett 2023 Results: ka = 0.358 1/h; Wu 2026 Supp Table 2 (RSE 6.40%)
    ltlag <- log(0.442); label("Absorption lag time (h)") # Garrett 2023 Results: lag time = 0.442 h; Wu 2026 Supp Table 2 (RSE 1.00%)
    lfdepot <- log(0.331); label("Absolute oral bioavailability F (fraction)") # Garrett 2023 Results: F = 33.1%; Wu 2026 Supp Table 2 (RSE 4.1%)

    # Covariate effects (Wu 2026 Supp Table 2; reference values and the
    # printed percentage shifts in Garrett 2023 Results).
    cov_race_asian_cl <- -0.184; label("Fractional change in CL for Asian race (unitless)") # Wu 2026 Supp Table 2 'ASIA effect on CL' -0.184 (RSE 13.2%); Garrett 2023 Results -18.4% (95% CI 13.7%, 23.2%)
    cov_crcl_base_cl <- 0.198; label("Power exponent of baseline creatinine clearance on CL (unitless)") # Wu 2026 Supp Table 2 'BCCL effect on CL' 0.198 (RSE 16.2%)
    cov_age_vc <- 0.178; label("Power exponent of age on V2 (unitless)") # Wu 2026 Supp Table 2 'AGE effect on V2' 0.178 (RSE 30.3%)
    cov_wt_vc <- 0.499; label("Power exponent of baseline body weight on V2 (unitless)") # Wu 2026 Supp Table 2 'BWT effect on V2' 0.499 (RSE 16.0%)
    cov_race_asian_vc <- -0.202; label("Fractional change in V2 for Asian race (unitless)") # Wu 2026 Supp Table 2 'ASIA effect on V2' -0.202 (RSE 19.1%); Garrett 2023 Results -20.2% (95% CI 12.7%, 27.8%)

    # Between-subject variability. IIV% is 100*sqrt(omega^2): the fixed Q
    # and V3 variances 0.4 (Wu 2026 control stream $OMEGA BLOCK(2) FIX) are
    # printed as 63.2%, and sqrt(0.4) = 0.632. So omega^2 = (IIV%/100)^2.
    etalcl + etalvc ~ c(0.188356, 0.145, 0.145161) # IIV CL 43.4% -> 0.434^2; Wu 2026 Supp Table 2 'Covariance (CL, V2)' 0.145; IIV V2 38.1% -> 0.381^2 (Garrett 2023 Results)
    etalq + etalvp ~ fixed(c(0.4, 0.1, 0.4)) # Wu 2026 Supp Table 2: IIV Q and V3 63.2% (FIX), 'Covariance (Q, V3)' 0.1 (FIX)
    etalka ~ 1.256641 # Garrett 2023 Results IIV ka 112.1% -> 1.121^2

    # Route-specific proportional residual error. Garrett 2023 Results reads
    # '48.1% and 39.9% for intravenous and oral administration, respectively';
    # Wu 2026 Supp Table 2 assigns the same two numbers the other way round
    # (oral 0.481, IV 0.399). The table's assignment is used here; see the
    # vignette's Assumptions and deviations.
    propSd_Cc_oral <- 0.481; label("Proportional residual SD after oral dosing (fraction)") # Wu 2026 Supp Table 2 'Proportional error (Oral)' 0.481 (RSE 2.50%); Garrett 2023 Results 48.1%
    propSd_Cc_iv <- 0.399; label("Proportional residual SD after intravenous dosing (fraction)") # Wu 2026 Supp Table 2 'Proportional error (IV)' 0.399 (RSE 4.80%); Garrett 2023 Results 39.9%
  })

  model({
    cl <- exp(lcl + etalcl) * (1 + cov_race_asian_cl * RACE_ASIAN) *
      (CRCL_BASE / 98.62)^cov_crcl_base_cl
    vc <- exp(lvc + etalvc) * (1 + cov_race_asian_vc * RACE_ASIAN) *
      (AGE / 51)^cov_age_vc * (WT / 72.5)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # Dose in mg and V2 in L give mg/L; x1000 gives ng/mL.
    Cc <- central / vc * 1000

    propSd <- propSd_Cc_oral + (propSd_Cc_iv - propSd_Cc_oral) * ROUTE_IV
    Cc ~ prop(propSd)
  })
}
