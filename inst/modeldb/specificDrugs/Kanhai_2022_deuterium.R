Kanhai_2022_deuterium <- function() {
  description <- "Precursor-product deuterium oxide (D2O) labeling turnover model for body water and the cerebrospinal fluid (CSF) myelin breakdown lipids beta-galactosylceramide (beta-GalC) and N-octadecanoyl-sulfatide (NO-Sulf) in healthy adults and patients with progressive multiple sclerosis (MS). Body water D2O enrichment is driven by daily oral pure D2O intake (DOSE_D2O_MLD, entering both input and the body-water turnover rate constant) with Watson total body water (BODYWATER_L) scaling daily water intake, and drives two independent fast-turnover CSF myelin lipid pools scaled by disease-dependent fast fractions."
  reference <- paste(
    "Kanhai KMS, Goulooze SC, van der Grond J, Harms AC, Hankemeier T, Verma A,",
    "Dent G, Chavez J, Meijering H, Groeneveld GJ. Kinetics of myelin breakdown",
    "products: A labeling study in patients with progressive multiple sclerosis.",
    "Clin Transl Sci. 2022;15(3):638-648. doi:10.1111/cts.13181.",
    "Structural equations (Eqs. 1-6) from Kanhai KMS et al.",
    "Clin Transl Sci. 2016;9(6):321-327. doi:10.1111/cts.12416 (Supplementary Material).",
    sep = " "
  )
  vignette <- "Kanhai_2022_deuterium"
  units <- list(time = "day", dosing = "mL/day", concentration = "fraction")

  covariateData <- list(
    DOSE_D2O_MLD = list(
      description = "Daily oral intake of pure deuterium oxide (D2O)",
      units = "mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying covariate (locf). Set to 84 mL/day during the 70-day labeling period (120 mL/day of 70% D2O) and 0 mL/day during washout. Divided by 1000 inside model() to match Kanhai 2016 Supplement Eqs. 1, 3 and 4 (DDD in L/day), where DDD enters both D2O influx and the body-water turnover rate constant Kbw = (DDD + DWI) / BW.",
      source_name = "DDD"
    ),
    BODYWATER_L = list(
      description = "Total body water volume estimated with the Watson (1980) formula",
      units = "L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline covariate normalized to the study population mean of 35.6 L (Kanhai 2022 Table 2 footnote a; Kanhai 2016 Supplement Eq. 2) and applied proportionally to daily water input/output DWI.",
      source_name = "TBW"
    ),
    DIS_MULTIPLE_SCLEROSIS = list(
      description = "Progressive multiple sclerosis disease-state indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy adult volunteer)",
      notes = "Time-fixed binary indicator: 1 = patient with primary or secondary progressive multiple sclerosis, 0 = healthy adult subject. Acts multiplicatively on the fast-turnover fractions of beta-GalC and NO-Sulf (Kanhai 2022 Table 2).",
      source_name = "MS"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "deuterium oxide",
      units = "L",
      specimen = "urine",
      verified = TRUE
    ),
    galactosylceramide_fast = list(
      analyte = "beta-galactosylceramide",
      units = "fraction",
      specimen = "CSF",
      verified = TRUE
    ),
    sulfatide_fast = list(
      analyte = "N-octadecanoyl-sulfatide",
      units = "fraction",
      specimen = "CSF",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 11L,
    n_studies = 2L,
    age_range = "19-67 years (healthy 19-67, mean 28.2; progressive MS 41-65, mean 54.6)",
    weight_range = "55.3-87.5 kg (healthy 56.8-87.5, mean 67.5; progressive MS 55.3-79.6, mean 69.1)",
    sex_female_pct = 45.5,
    disease_state = "Pooled healthy adult volunteers (n = 6, Kanhai 2016) and adult patients with primary or secondary progressive multiple sclerosis (n = 5 completers, MS duration 10-32 years, mean 17.8 years, Kanhai 2022)",
    dose_range = "120 mL of 70% D2O orally daily for 70 days (84 mL/day pure D2O)",
    regions = "The Netherlands (Centre for Human Drug Research, Leiden)",
    notes = "Pooled analysis of 6 healthy subjects (Kanhai 2016 Table 1: 2M/4F, height 1.64-1.90 m, BMI 19.3-25.3 kg/m^2) and 5 progressive MS completers (Kanhai 2022 Table 1: 4M/1F, height 1.65-1.84 m, BMI 18.3-24.1 kg/m^2; 6 enrolled plus 2 replacements, 3 dropouts excluded from analysis). Weekly urine samples measured body-water D2O enrichment; up to 5 lumbar punctures (days 35, 70, 94, 167, and 1-2 years) measured CSF beta-GalC and NO-Sulf deuterium enrichment."
  )

  ini({
    # Body water (precursor) structural parameters (Kanhai 2022 Table 2)
    lcl <- log(3.39)
    label("Daily water input/output at 35.6 L total body water (L/day)") # Table 2, 'Water intake, L/day' = 3.39 (RSE 8.7%)
    lvc <- log(38.7)
    label("Total body water pool volume (L)") # Table 2, 'Body water pool, L' = 38.7 (RSE 4.9%); Results text prints 38.9 L

    # Myelin lipid (product) structural parameters (Kanhai 2022 Table 2)
    lkout_galactosylceramide_fast <- log(0.00186)
    label("Turnover rate constant of fast beta-GalC fraction (1/day)") # Table 2, beta-GalC 'Turnover rate of non-negligible fraction' = 0.00186 day^-1 (RSE 11%)
    lkout_sulfatide_fast <- log(0.00714)
    label("Turnover rate constant of fast NO-Sulf fraction (1/day)") # Table 2, NO-Sulf 'Turnover rate of non-negligible fraction' = 0.00714 day^-1 (RSE 9.6%)
    frac_galactosylceramide_fast <- 0.344
    label("Fast-turnover fraction of CSF beta-GalC in healthy subjects (fraction)") # Table 2, beta-GalC 'Fraction with non-negligible turnover in healthy subjects' = 0.344 (RSE 12%)
    frac_sulfatide_fast <- 0.366
    label("Fast-turnover fraction of CSF NO-Sulf in healthy subjects (fraction)") # Table 2, NO-Sulf 'Fraction with non-negligible turnover in healthy subjects' = 0.366 (RSE 15%)

    # Disease covariate effects on fast-turnover fractions (Kanhai 2022 Table 2)
    cov_dis_multiple_sclerosis_frac_galactosylceramide_fast <- 0.817
    label("Relative fast-turnover fraction of beta-GalC in MS vs healthy (unitless)") # Table 2, beta-GalC 'Relative fraction with non-negligible turnover in MS patients' = 0.817 (RSE 6.8%)
    cov_dis_multiple_sclerosis_frac_sulfatide_fast <- 0.506
    label("Relative fast-turnover fraction of NO-Sulf in MS vs healthy (unitless)") # Table 2, NO-Sulf 'Relative fraction with non-negligible turnover in MS patients' = 0.506 (RSE 16%)

    # Inter-individual variability: omega^2 = log(CV^2 + 1) (Kanhai 2022 Table 2)
    etalcl ~ 0.07968393 # Table 2, 'Interindividual variability of water intake (CV%)' = 28.8% (RSE 45%): log(0.288^2 + 1)
    etafrac_galactosylceramide_fast ~ 0.00546107 # Table 2, beta-GalC 'Interindividual variability of fraction with fast turnover (CV%)' = 7.4% (RSE 93.1%): log(0.074^2 + 1)
    etafrac_sulfatide_fast ~ 0.05737128 # Table 2, NO-Sulf 'Interindividual variability of fraction with fast turnover (CV%)' = 24.3% (RSE 32%): log(0.243^2 + 1)

    # Additive residual errors (SD, deuterium fraction; Kanhai 2022 Table 2)
    addSd <- 0.00163
    label("Additive residual SD for body water deuterium fraction (fraction)") # Table 2, body water 'Additive residual error' = 0.00163 (RSE 39%)
    addSd_enrichment_galactosylceramide <- 0.00011
    label("Additive residual SD for CSF beta-GalC deuterium fraction (fraction)") # Table 2, beta-GalC 'Additive residual error' = 0.00011 (RSE 26%)
    addSd_enrichment_sulfatide <- 0.00044
    label("Additive residual SD for CSF NO-Sulf deuterium fraction (fraction)") # Table 2, NO-Sulf 'Additive residual error' = 0.00044 (RSE 44%)
  })

  model({
    # 1. Derived daily pure D2O intake in L/day (Kanhai 2016 Supplement Eqs. 1, 3)
    ddd <- DOSE_D2O_MLD / 1000

    # 2. Individual parameters (Kanhai 2016 Supplement Eq. 2; Kanhai 2022 Table 2)
    cl <- exp(lcl + etalcl) * (BODYWATER_L / 35.6)
    vc <- exp(lvc)
    kout_galactosylceramide_fast <- exp(lkout_galactosylceramide_fast)
    kout_sulfatide_fast <- exp(lkout_sulfatide_fast)
    frac_galc <- frac_galactosylceramide_fast *
      exp(etafrac_galactosylceramide_fast) *
      cov_dis_multiple_sclerosis_frac_galactosylceramide_fast^DIS_MULTIPLE_SCLEROSIS
    frac_sulf <- frac_sulfatide_fast *
      exp(etafrac_sulfatide_fast) *
      cov_dis_multiple_sclerosis_frac_sulfatide_fast^DIS_MULTIPLE_SCLEROSIS

    # 3. Body-water turnover rate constant (Kanhai 2016 Supplement Eq. 1)
    kbw <- (ddd + cl) / vc

    # 4. ODE system (Kanhai 2016 Supplement Eqs. 1-5; Kanhai 2022 Figure 1)
    # central holds pure D2O volume in body water (L); Cc = central / vc = A1
    # satisfies dA1/dt = kbw * (ddd / (ddd + cl)) - kbw * A1 = ddd / vc - kbw * A1
    d/dt(central) <- ddd - kbw * central
    d/dt(galactosylceramide_fast) <- kout_galactosylceramide_fast * (central / vc) -
      kout_galactosylceramide_fast * galactosylceramide_fast
    d/dt(sulfatide_fast) <- kout_sulfatide_fast * (central / vc) -
      kout_sulfatide_fast * sulfatide_fast

    # 5. Observations and residual error (Kanhai 2016 Supplement Eq. 6; Kanhai 2022 Figure 1)
    Cc <- central / vc
    enrichment_galactosylceramide <- galactosylceramide_fast * frac_galc
    enrichment_sulfatide <- sulfatide_fast * frac_sulf

    Cc ~ add(addSd)
    enrichment_galactosylceramide ~ add(addSd_enrichment_galactosylceramide)
    enrichment_sulfatide ~ add(addSd_enrichment_sulfatide)
  })
}
