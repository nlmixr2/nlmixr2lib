MartinLiberal_2014_gemcitabine <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous gemcitabine given",
    "at a fixed dose rate of 10 mg/m^2/min (800 or 1000 mg/m^2 on days 1",
    "and 8 of a 21-day cycle) with daily oral sirolimus (2 or 5 mg) to 19",
    "adults with advanced solid tumours in a phase I trial",
    "(Martin-Liberal 2014). First-order elimination from the central",
    "compartment, between-patient variability on clearance and central",
    "volume, between-occasion variability (day 1 without sirolimus and",
    "day 21 on sirolimus) on central volume, and proportional residual",
    "error. No covariate (sex, age, weight, height, body surface area or",
    "sirolimus trough concentration) was retained."
  )
  reference <- paste(
    "Martin-Liberal J, Gil-Martin M, Sainz-Jaspeado M, Gonzalo N,",
    "Rigo R, Colom H, Munoz C, Tirado OM, Garcia del Muro X. (2014).",
    "Phase I study and preclinical efficacy evaluation of the mTOR",
    "inhibitor sirolimus plus gemcitabine in patients with advanced solid",
    "tumours. Br J Cancer 111(5):858-865. doi:10.1038/bjc.2014.370.",
    sep = " "
  )
  vignette <- "MartinLiberal_2014_gemcitabine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "gemcitabine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gemcitabine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    OCC = list(
      description = "Occasion index (1-2): the gemcitabine PK sampling day, for between-occasion variability on the central volume",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Gemcitabine PK was sampled on two occasions per patient (Methods,",
        "Pharmacokinetics; Figure 1): OCC = 1 is the day-1 dose, given before",
        "sirolimus starts on day 2, and OCC = 2 is the day-21 dose, on",
        "sirolimus (the Methods text says day 24; Results and Figure 1 say",
        "day 21). Decomposed inside model() into the binary flags oc1 and oc2",
        "that select one of two BOV etas on V_C; occasion 1 carries the",
        "estimated variance and occasion 2 is fixed to the same value",
        "(NONMEM $OMEGA BLOCK(1) SAME). Records with any other OCC value carry",
        "no BOV. Required in every event table, also for zeroRe() runs.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "Male (SEXF = 0)",
      notes = "Tested on CL and V_C; not statistically significant (Results, Pharmacokinetics and pharmacodynamics).",
      source_name = "gender"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL and V_C; not statistically significant (P > 0.05).",
      source_name = "age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL and V_C; not statistically significant (P > 0.05).",
      source_name = "WGT"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL and V_C; not statistically significant (P > 0.05).",
      source_name = "HGT"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on CL and V_C; not statistically significant (P > 0.05).",
        "BSA still sets the dose: gemcitabine is dosed in mg/m^2 and infused",
        "at 10 mg/m^2/min, so the event table carries amt = dose x BSA and",
        "an infusion duration of dose / 10 min."
      ),
      source_name = "BSA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_range = "36-70 years",
    age_median = "51 years (Table 2); 54.5 years (Table 4)",
    weight_range = "44.2-107 kg",
    weight_median = "75 kg",
    height_range = "151-184 cm",
    bsa_range = "1.40-2.30 m^2",
    bsa_median = "1.90 m^2",
    sex_female_pct = 63.2,
    disease_state = paste(
      "Advanced solid tumours progressing on or ineligible for standard",
      "treatment, ECOG PS 0-1, creatinine clearance >= 60 mL/min; colorectal",
      "(7), gastric (3) and nine other tumour types (Table 2). 18 of 19 had",
      "prior chemotherapy (median 2.5 lines)."
    ),
    dose_range = paste(
      "Gemcitabine 800 or 1000 mg/m^2 IV at a fixed dose rate of",
      "10 mg/m^2/min (infusions 0.95-3.28 h) on days 1 and 8 of 21-day",
      "cycles, with oral sirolimus 2 or 5 mg once daily from day 2 of cycle 1",
      "(dose levels 1, 2, 2.A and 3; Table 1)."
    ),
    regions = "Spain (single centre).",
    co_medication = "Sirolimus 2 or 5 mg orally once daily (day-21 trough 0.90-28.50 ug/L, median 7.60).",
    n_observations = paste(
      "Gemcitabine plasma samples at 0.5, 1, 2.5, 4, 8, 10 and 24 h after the",
      "start of infusion on day 1 and day 21; quantifiable only up to",
      "2.5-4 h (HPLC-UV, LLOQ 200 ug/L)."
    ),
    notes = paste(
      "Demographics from Martin-Liberal 2014 Tables 2 and 4. The two tables",
      "disagree on sex (Table 2: 7 male / 12 female; Table 4: 13 male /",
      "6 female) and on median age (51 vs 54.5 years); sex_female_pct follows",
      "Table 2. Software: NONMEM 7.2 ADVAN3 TRANS4, bootstrap via PsN 3.2.4."
    )
  )

  ini({
    # Supplementary Table 1 (supplement3.doc): gemcitabine final-model
    # estimates. CLD is the inter-compartmental clearance.
    lcl <- log(157); label("Gemcitabine plasma clearance CL (L/h)") # Supplementary Table 1 'CL' = 157 L/h (RSE 5.6%)
    lvc <- log(25.4); label("Gemcitabine central volume V_C (L)") # Supplementary Table 1 'VC' = 25.4 L (RSE 28.6%)
    lq <- log(32.5); label("Gemcitabine inter-compartmental clearance CLD (L/h)") # Supplementary Table 1 'CLD' = 32.5 L/h (RSE 35.4%)
    lvp <- log(11.2); label("Gemcitabine peripheral volume V_P (L)") # Supplementary Table 1 'VP' = 11.2 L (RSE 21.4%)

    # Between-patient variability, reported as CV% (Supplementary Table 1
    # footnote: 'BPV and BOV were expressed as coefficients of variation
    # (%)'), converted with omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.146^2) # Supplementary Table 1 BPV CL = 14.6% (RSE 55.2%)
    etalvc ~ log(1 + 0.982^2) # Supplementary Table 1 BPV VC = 98.2% (RSE 5.5%)

    # Between-occasion variability on V_C (two occasions: day 1, day 21),
    # one shared variance: occasion 2 is fixed to occasion 1.
    etaiov_lvc_1 ~ log(1 + 0.471^2) # Supplementary Table 1 BOV VC = 47.1% (RSE 64.4%)
    etaiov_lvc_2 ~ fixed(log(1 + 0.471^2)) # same variance as occasion 1

    propSd <- 0.314; label("Proportional residual error (fraction)") # Supplementary Table 1 'Residual error' = 31.4% (RSE 21.5%)
  })

  model({
    # Occasion flags: one BOV eta applies per record.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_vc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc + iov_vc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # IV infusion into central via the event-table rate / duration.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
