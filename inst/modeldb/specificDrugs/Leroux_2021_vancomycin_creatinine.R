Leroux_2021_vancomycin_creatinine <- function() {
  description <- "One-compartment IV population PK model for vancomycin in critically ill neonates (Leroux 2021, final 'CR' model based on serum creatinine). Clearance and volume are allometrically scaled to current body weight (fixed exponents 0.75 and 1; reference 1.925 kg); clearance also carries a power effect of postmenstrual age (reference 34 weeks) and an inverse power effect of serum creatinine (reference 41 umol/L). Inter-individual variability on CL only; proportional residual error."
  reference <- "Leroux S, Biran V, van den Anker J, Gotta V, Zhao W, Zhang D, Jacqz-Aigrain E, Pfister M. Serum Creatinine and Serum Cystatin C are Both Relevant Renal Markers to Estimate Vancomycin Clearance in Critically Ill Neonates. Front Pharmacol. 2021;12:634686. doi:10.3389/fphar.2021.634686"
  vignette <- "Leroux_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Current weight (CW) at the time of each record. Leroux 2021 Table 3 writes the allometric terms in grams, (CW/1925)^0.75 on CL and (CW/1925) on V; with WT in kg the reference is 1.925 kg (the Table 1 cohort median current weight of 1925 g). Cohort range 0.530-3.840 kg.",
      source_name = "CW"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Weeks, as in the source equation Effage = (PMA/34)^k1 (Leroux 2021 Table 3); the reference 34 weeks is the Table 1 cohort median. Cohort range 26-46 weeks.",
      source_name = "PMA"
    ),
    CREAT = list(
      description = "Serum creatinine (enzymatic assay)",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "umol/L. Enters CL as Effkidney = (1/(SCR/41))^k2 = (41/CREAT)^0.50 (Leroux 2021 Table 3); reference 41 umol/L is the Table 1 cohort median. Collected within 48 h of the TDM sample. Measured by an enzymatic method (Advia 1800), not the Jaffe method. Cohort range 12-153 umol/L.",
      source_name = "SCR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    n_observations = 108L,
    age_range = "GA 23-41 weeks; PNA 1-106 days; PMA 26-46 weeks",
    age_median = "GA 32 weeks; PNA 13 days; PMA 34 weeks",
    weight_range = "current weight 0.530-3.840 kg; birth weight 0.512-3.950 kg",
    weight_median = "current weight 1.925 kg; birth weight 1.590 kg",
    sex_female_pct = 56.1,
    race_ethnicity = "Not reported (single French neonatal intensive care unit)",
    disease_state = "Critically ill neonates in a neonatal intensive care unit receiving intravenous vancomycin as part of routine care. 48% mechanically ventilated, 23% on vasopressors and 59% on aminoglycosides at the time of first dosing; 70% had CRP > 10 mg/L.",
    dose_range = "Loading dose median 10.5 mg/kg (range 7.4-20.9) infused over 60 min, followed by a continuous 24-h infusion, first maintenance dose median 24.8 mg/kg/day (range 10.3-59.3).",
    renal_function = "Serum creatinine median 41 (range 12-153) umol/L; serum cystatin C median 1.43 (range 0.95-2.83) mg/L.",
    regions = "France (Robert Debre University Hospital, Paris)",
    notes = "Routine therapeutic-drug-monitoring samples, 1-5 per patient, drawn at a median of 33 h (range 5-354 h) after the start of treatment; vancomycin by fluorescence polarization immunoassay (LLOQ 0.74 mg/L). Demographics from Leroux 2021 Table 1; final estimates from Table 3. Sibling model Leroux_2021_vancomycin_cystatinc replaces serum creatinine with serum cystatin C."
  )

  ini({
    # Structural parameters at the reference covariates (CW = 1925 g,
    # PMA = 34 weeks, SCr = 41 umol/L). Leroux 2021 Table 3, final CR model.
    lcl <- log(0.11); label("Clearance at reference covariates (L/h)") # Leroux 2021 Table 3: CLTV = 0.11 L/h (RSE 4.4%)
    lvc <- log(0.47); label("Volume of distribution at reference weight (L)") # Leroux 2021 Table 3: VTV = 0.47 L (RSE 44.8%)

    # Allometric exponents fixed a priori (Leroux 2021 Results 'Model Building':
    # 'Allometric exponents of 0.75 and 1 were fixed for CL and volume of
    # distribution, respectively').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)") # Leroux 2021 Results and Table 3: (CW/1925)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V (unitless)") # Leroux 2021 Results and Table 3: V = VTV x (CW/1925)

    cov_page_cl <- 1.47; label("Power exponent of postmenstrual age on CL (unitless)") # Leroux 2021 Table 3: Effage = (PMA/34)^k1, k1 = 1.47 (RSE 23.3%)
    cov_creat_cl <- 0.50; label("Power exponent of (41/serum creatinine) on CL (unitless)") # Leroux 2021 Table 3: Effkidney = (1/(SCR/41))^k2, k2 = 0.50 (RSE 18.3%)

    # IIV on CL only (exponential model): 30.9% CV -> log(1 + 0.309^2)
    etalcl ~ 0.09119 # Leroux 2021 Table 3: IIV CL = 30.9 % (RSE 27.3%)

    propSd <- 0.298; label("Proportional residual error (fraction)") # Leroux 2021 Table 3: residual variability = 29.8 % (proportional model, Results 'Model Building')
  })

  model({
    # Leroux 2021 Table 3:
    #   CL = CLTV x (CW/1925)^0.75 x (PMA/34)^k1 x (1/(SCR/41))^k2
    #   V  = VTV x (CW/1925)
    # CW in grams in the paper; WT in kg here, so the reference is 1.925 kg.
    cl <- exp(lcl + etalcl) * (WT / 1.925)^cov_wt_cl * (PAGE / 34)^cov_page_cl * (41 / CREAT)^cov_creat_cl
    vc <- exp(lvc) * (WT / 1.925)^cov_wt_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # Dose in mg, volume in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
