Hodges_2023_ecg <- function() {
  description <- "Seven-compartment physiological model of epicatechin gallate (ECG) trafficking after an oral green tea extract confection in healthy adults (Hodges 2023): upper gastrointestinal tract to small intestine, which drains to the liver (absorption) and to the large intestine (faecal loss) in a fixed 1:2 ratio, liver to plasma, and irreversible transfer from plasma to extravascular tissues and to the kidney, which empties into cumulative urine. All transfers are first-order fractional transfer coefficients; typical values only (means of per-subject WinSAAM fits, no IIV or residual error reported)."
  reference <- paste(
    "Hodges JK, Sasaki GY, Vodovotz Y, Bruno RS. (2023).",
    "Gallation and B-Ring Dihydroxylation Increase Green Tea Catechin Residence Time in Plasma",
    "by Differentially Affecting Tissue-Specific Trafficking: Compartmental Model of Catechin",
    "Kinetics in Healthy Adults. Nutrients 15(18):4021. doi:10.3390/nu15184021"
  )
  vignette <- "Hodges_2023_green_tea_catechins"
  units <- list(time = "h", dosing = "mg")
  dosing <- "stomach"

  compartmentData <- list(
    stomach = list(analyte = "epicatechin gallate", units = "mg", specimen = "administration site", verified = TRUE),
    a_small_intestine = list(
      analyte = "epicatechin gallate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    a_large_intestine = list(analyte = "epicatechin gallate", units = "mg", specimen = "faeces", verified = TRUE),
    liver = list(analyte = "epicatechin gallate", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "epicatechin gallate", units = "mg", specimen = "plasma", verified = TRUE),
    other = list(analyte = "epicatechin gallate", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "epicatechin gallate", units = "mg", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "epicatechin gallate", units = "mg", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_mean = "27 years (SEM 2)",
    bmi_mean = "22 kg/m2 (SEM 0)",
    sex_female_pct = 47.4,
    disease_state = "Healthy, normotensive, normoglycaemic, normolipidaemic non-smoking adults; non-regular tea drinkers, no dietary supplements or medications.",
    dose_range = "Single oral dose of two gelatin confections containing 0.5 g decaffeinated green tea extract (290 mg EGCG, 87 mg EGC, 39 mg EC, 28 mg ECG; 445 mg total catechins) after a 10-12 h fast.",
    regions = "United States (Columbus, Ohio)",
    notes = "Hodges 2023 Section 2.1 (10 male, 9 female; mean +/- SEM). NCT03413735. Plasma sampled at 0-12 h and urine collected over 0-24 h; data expressed as fraction of the ingested dose. The four catechins (EGCG, EGC, ECG, EC) were fitted separately with the same structure."
  )

  ini({
    # Fractional transfer coefficients L(I,J) (from compartment J to I, pools
    # transferred per hour), Hodges 2023 Figure 3 structure. The paper prints
    # no parameter table: the values are the group means (n = 19) of the
    # per-subject WinSAAM estimates, digitised by the maintainers from the
    # Figure 6 bar charts (ECG bars). Uncertainty of the digitisation is about
    # one pixel (about 1-2 percent of each axis range).
    lkst <- log(17.0); label("Upper GI tract to small intestine transfer L(2,1) (1/h)") # Figure 6A ECG bar = 17.0 (digitised; SE 2.5)
    lka_small_intestine <- log(0.0819); label("Small intestine to liver absorption transfer L(4,2) (1/h)") # Figure 6B ECG bar = 0.0819 (digitised; SE 0.017)
    lk_liver_central <- log(0.302); label("Liver to plasma transfer L(5,4) (1/h)") # Figure 6C ECG bar = 0.302 (digitised; SE 0.09)
    lk_central_kidney <- log(0.0039); label("Plasma to kidney transfer L(7,5) (1/h)") # Figure 6D lower axis, ECG bar = 0.0039 (digitised; about +/- 0.002, bar is 2-3 pixels tall)
    lk_central_other <- log(6.21); label("Plasma to extravascular tissue transfer L(6,5) (1/h)") # Figure 6E ECG bar = 6.21 (digitised; SE 0.7)
    lk_kidney_urine <- log(0.482); label("Kidney to urine transfer L(9,7) (1/h)") # Figure 6F ECG bar = 0.482 (digitised; SE 0.34)
  })

  model({
    kst <- exp(lkst)
    ka_small_intestine <- exp(lka_small_intestine)
    # Section 2.5: "The ratio of fractional absorption to fractional excretion
    # in feces was fixed at 1:2", i.e. L(3,2) = 2 * L(4,2); one third of the
    # dose is absorbed for every catechin.
    kt_ileocolic <- 2 * ka_small_intestine
    k_liver_central <- exp(lk_liver_central)
    k_central_kidney <- exp(lk_central_kidney)
    k_central_other <- exp(lk_central_other)
    k_kidney_urine <- exp(lk_kidney_urine)

    # Figure 3 compartments: 1 upper GI tract (dose site) -> stomach,
    # 2 small intestine -> a_small_intestine, 3 large intestine ->
    # a_large_intestine, 4 liver, 5 plasma -> central, 6 extravascular
    # tissues -> other, 7 kidney, 9 cumulative urine -> urine. The large
    # intestine loss L(0,3) is not reported and is omitted (the state is a
    # terminal sink; no observed output depends on it). The kidney outflow
    # L(8,7) is balanced by L(0,7) = -L(8,7) in Figure 3, so it has no net
    # effect on the kidney and is omitted. The plasma and extravascular
    # compartments have no return flux.
    d/dt(stomach) <- -kst * stomach
    d/dt(a_small_intestine) <- kst * stomach - (ka_small_intestine + kt_ileocolic) * a_small_intestine
    d/dt(a_large_intestine) <- kt_ileocolic * a_small_intestine
    d/dt(liver) <- ka_small_intestine * a_small_intestine - k_liver_central * liver
    d/dt(central) <- k_liver_central * liver - (k_central_other + k_central_kidney) * central
    d/dt(other) <- k_central_other * central
    d/dt(kidney) <- k_central_kidney * central - k_kidney_urine * kidney
    d/dt(urine) <- k_kidney_urine * kidney
  })
}
