ResendizGalvan_2022_linezolid <- function() {
  description <- paste(
    "One-compartment population PK model for oral linezolid in Indian",
    "adolescents and adults treated for multidrug-resistant tuberculosis",
    "(Resendiz-Galvan 2022). Savic transit-compartment absorption (N = 20.5,",
    "MTT = 0.666 h) feeds first-order absorption into a one-compartment",
    "disposition model with first-order elimination. Clearance and volume are",
    "scaled allometrically by fat-free mass (reference 39.5 kg).",
    "Between-occasion variability on ka, MTT and bioavailability is inflated",
    "1.86-fold on occasions following unobserved doses taken at home.",
    sep = " "
  )
  reference <- paste(
    "Resendiz-Galvan JE, Arora PR, Abdelwahab MT, Udwadia ZF, Rodrigues C,",
    "Gupta A, Denti P, Ashavaid TF, Tornheim JA. Pharmacokinetic analysis of",
    "linezolid for multidrug resistant tuberculosis at a tertiary care centre",
    "in Mumbai, India. Front Pharmacol. 2022;13:1081123.",
    "doi:10.3389/fphar.2022.1081123. PMCID: PMC9846493.",
    sep = " "
  )
  vignette <- "ResendizGalvan_2022_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Resendiz-Galvan 2022 Methods ('Model building and analysis'):",
        "allometric scaling evaluated with total body weight and FFM",
        "(Anderson and Holford 2008); FFM gave the better fit (dOFV 15.6",
        "vs 8.57 for total body weight; Results). The paper does not print",
        "the FFM formula. Cohort median 38.5 kg (Table 1 sparse-sampling",
        "column, IQR 32.7-45.8); the typical individual of Table 2 has",
        "FFM 39.5 kg (Table 2 footnote c and Results), which is the value",
        "the model normalises by.",
        sep = " "
      ),
      source_name = "FFM"
    ),
    OCC = list(
      description = "Dose-observation occasion: 1 = occasion following unobserved doses taken at home (and the pre-dose concentration), 2 = occasion following a dose directly observed at the PK visit",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Resendiz-Galvan 2022 Methods: 'Non-observed doses and pre-dose",
        "concentrations were considered independent occasions from observed",
        "doses (during sample collection) and subsequent concentrations.'",
        "Decomposed inside model() into binary indicators oc1 (unobserved /",
        "home) and oc2 (observed / clinic) that (a) select the per-occasion",
        "BOV etas on ka, MTT and bioavailability and (b) apply the 1.86-fold",
        "inflation of those BOV standard deviations on the unobserved-dose",
        "occasion (Table 2, 'Variability factor for unobserved doses').",
        "For simulating a prescribed, fully-observed regimen set OCC = 2",
        "throughout.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 1L,
    n_observations = 1181L,
    age_range = "Adolescents (15-18 years) and adults; median 26 years (IQR 21-35)",
    weight_range = "Median 55.0 kg (IQR 45.6-65.8); Table 1 sparse column 54.8 kg (IQR 45.4-65.8)",
    height_range = "Table 1 sparse column: median 1.59 m (IQR 1.53-1.68)",
    ffm_range = "Median 38.7 kg (IQR 32.7-46.0; Abstract); model reference 39.5 kg",
    creat_range = "Table 1: median serum creatinine 0.7 (IQR 0.6-0.8)",
    sex_female_pct = 66.1,
    n_hiv_positive = 5L,
    disease_state = paste(
      "Treatment-naive multidrug-resistant tuberculosis on individualised,",
      "susceptibility-guided 24-month regimens. Of 166 cultured isolates,",
      "25% had linezolid MIC < 0.25 mg/L, 36.5% 0.25 mg/L, 29% 0.5 mg/L,",
      "3% 1 mg/L and 6.5% > 1 mg/L."
    ),
    dose_range = paste(
      "Oral linezolid 600 mg once daily, reduced to 300 mg once daily for",
      "toxicity (75% of participants by the intensive PK visit) or started",
      "at 300 mg in participants at higher toxicity risk. PK visits assessed",
      "300 mg QD (50.3%), 600 mg QD (48.6%) and 300 mg every other day",
      "(2 visits)."
    ),
    regions = "India (single tertiary hospital, Mumbai)",
    co_medication = paste(
      "Moxifloxacin (91%), cycloserine (86%), clofazimine (81%),",
      "pyrazinamide (44%), ethambutol (39%), kanamycin (27%),",
      "para-aminosalicylic acid (27%), bedaquiline (25%), ethionamide (23%).",
      "No co-medication effect on linezolid PK was identified."
    ),
    notes = paste(
      "Prospective observational cohort enrolled October 2015 - January 2022.",
      "1,181 serum linezolid concentrations (288 intensive: pre-dose, 1, 2,",
      "4, 6, 8 h in 48 participants at months 1-4; 893 sparse: pre-dose and",
      "2 h post-dose at months 1-15), including 74 below the LOQ",
      "(0.75 mg/L, kept as measured) and 123 below the LOD (0.071 mg/L,",
      "imputed at LOD/2 under an M6 adaptation). Enzyme immunoassay",
      "(ARK Linezolid Assay)."
    )
  )

  ini({
    # ---- Structural disposition parameters ------------------------------
    # FINAL estimates from Resendiz-Galvan 2022 Table 2, for a typical
    # participant with FFM 39.5 kg (Table 2 footnote c; Results).
    lcl <- log(3.81); label("Clearance at FFM 39.5 kg (L/h)")                  # Table 2: clearance 3.81 L/h (95% CI 3.41-4.25)
    lvc <- log(31.2); label("Volume of distribution at FFM 39.5 kg (L)")       # Table 2: volume of distribution 31.2 L (95% CI 29.3-33.4)

    # ---- Absorption ------------------------------------------------------
    lka  <- log(2.31);  label("Absorption rate constant ka out of the depot (1/h)") # Table 2: absorption rate constant 2.31 1/h (95% CI 1.89-4.32)
    lmtt <- log(0.666); label("Mean transit time of the Savic transit chain (h)")   # Table 2: mean transit time 0.666 h (95% CI 0.481-0.884)
    lntr <- log(20.5);  label("Number of transit compartments N (unitless)")        # Table 2: number of transit compartments 20.5 (95% CI 12.7-34.9), estimated

    # Bioavailability fixed to 1, so CL and V are apparent (CL/F, V/F).
    lfdepot <- fixed(log(1)); label("Bioavailability (unitless)")              # Table 2: bioavailability = 1 FIXED

    # ---- Allometric exponents -------------------------------------------
    # The paper applies allometric scaling by FFM to the disposition
    # parameters citing Anderson and Holford 2008, but Table 2 has no
    # exponent row and the text prints none, i.e. they were not estimated.
    # They are the standard theory-based values (flagged in the vignette).
    cov_ffm_cl <- fixed(0.75); label("FFM allometric exponent on clearance (unitless)")  # Methods: allometric scaling per Anderson and Holford 2008; standard value, not printed in the source
    cov_ffm_vc <- fixed(1.0);  label("FFM allometric exponent on volume (unitless)")     # Methods: allometric scaling per Anderson and Holford 2008; standard value, not printed in the source

    # ---- Effect of an unobserved dose on the BOV magnitude ---------------
    # Multiplies the BOV standard deviation of ka, MTT and bioavailability on
    # occasions following unobserved doses taken at home (same construction
    # as ResendizGalvan_2025_cycloserine.R from the same group).
    cov_occunobs_iov <- 1.86; label("Fold change in the BOV SD of the absorption parameters on unobserved-dose occasions (unitless)") # Table 2: variability factor for unobserved doses 1.86 (printed 95% CI '1.44-1.15', upper bound misprinted); Table 2 footnote on the unobserved-dose factor: applies to ka, MTT and bioavailability

    # ---- Between-subject variability ------------------------------------
    # Table 2 footnote: 'BSV, and BOV, were assumed to be log-normally distributed and reported as
    # approximate (%CV)', i.e. 100 * omega on the log scale. Variances are
    # therefore (CV/100)^2, not log((CV/100)^2 + 1).
    etalcl ~ 0.101761  # Table 2: BSV on clearance 31.9% (95% CI 23.4-42.4) -> omega^2 = 0.319^2
    # Volume carries no BSV (Table 2 variability column blank for volume).

    # ---- Between-occasion variability -----------------------------------
    # Two occasion types -- unobserved (home) and observed (clinic) -- each
    # with an independent draw of equal variance (NONMEM '$OMEGA BLOCK(1)
    # SAME' idiom, encoded with fix() on the second). The 1.86-fold
    # inflation on the unobserved occasion is applied to the SD in model().
    etaiov_ka_1 ~ 1.0816         # Table 2: BOV on ka 104% (95% CI 82.0-108) -> omega^2 = 1.04^2 (unobserved-dose occasion)
    etaiov_ka_2 ~ fix(1.0816)    # same BOV variance on the observed-dose occasion
    etaiov_mtt_1 ~ 0.648025      # Table 2: BOV on mean transit time 80.5% (95% CI 62.7-105) -> omega^2 = 0.805^2 (unobserved-dose occasion)
    etaiov_mtt_2 ~ fix(0.648025) # same BOV variance on the observed-dose occasion
    etaiov_fdepot_1 ~ 0.033856      # Table 2: BOV on bioavailability 18.4% (95% CI 10.1-24.4) -> omega^2 = 0.184^2 (unobserved-dose occasion)
    etaiov_fdepot_2 ~ fix(0.033856) # same BOV variance on the observed-dose occasion

    # ---- Residual unexplained variability --------------------------------
    # Combined proportional + additive on the linear concentration scale.
    # The record-specific inflation of the additive term by LOD/2 for
    # imputed below-LOD records (M6 adaptation, Methods) is not carried.
    propSd <- 0.0524; label("Proportional residual error (fraction)") # Table 2: proportional error 5.24% (95% CI 3.54-6.97)
    addSd  <- 0.362;  label("Additive residual error (mg/L)")         # Table 2: additive error 0.362 mg/L (95% CI 0.271-0.473)
  })

  model({
    # 1. Occasion indicators (binary decomposition of the OCC column).
    oc1 <- (OCC == 1) # occasion following unobserved doses taken at home
    oc2 <- (OCC == 2) # occasion following a dose observed at the PK visit

    # 2. Per-occasion BOV etas on the absorption parameters; the
    #    unobserved-dose occasion carries the 1.86-fold inflated SD.
    iov_ka     <- oc1 * cov_occunobs_iov * etaiov_ka_1     + oc2 * etaiov_ka_2
    iov_mtt    <- oc1 * cov_occunobs_iov * etaiov_mtt_1    + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * cov_occunobs_iov * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # 3. Allometric size scaling by FFM, referenced to 39.5 kg.
    cl <- exp(lcl + etalcl) * (FFM / 39.5)^cov_ffm_cl
    vc <- exp(lvc) * (FFM / 39.5)^cov_ffm_vc

    # 4. Absorption. Savic transit chain feeding a first-order depot;
    #    ktr = (N + 1) / MTT is derived inside rxode2's transit().
    ka   <- exp(lka + iov_ka)
    mtt  <- exp(lmtt + iov_mtt)
    ntr  <- exp(lntr)
    fbio <- exp(lfdepot + iov_fdepot)

    # 5. ODE system. The dose is recorded on depot but its bolus is
    #    suppressed with f(depot) <- 0, so the whole dose enters through the
    #    transit-chain input rate.
    kel <- cl / vc
    d/dt(depot)   <- transit(ntr, mtt, fbio) - ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- 0

    # 6. Observation and error: mg / L gives mg/L, the unit of Table 2 and
    #    Figure 2.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
