Calderin_2026_dexamethasone <- function() {
  description <- paste(
    "One-compartment population PK model for oral dexamethasone with",
    "first-order absorption and elimination in South African adults with",
    "HIV-associated tuberculous meningitis (LASER-TBM PK substudy, Calderin",
    "2026) co-administered standard-dose (10 mg/kg) or high-dose (35 mg/kg",
    "oral or 20 mg/kg IV) rifampicin. Apparent oral clearance (131 L/h) and",
    "central volume of distribution (26.6 L) scale allometrically with",
    "fat-free mass (reference 45 kg, fixed exponents 0.75 and 1). Concomitant",
    "lopinavir/ritonavir-based antiretroviral therapy reduces apparent oral",
    "clearance to 11.5 L/h (approximately 91.2% reduction, 12-fold higher",
    "AUC0-12h), whereas high-dose rifampicin, efavirenz, and aspirin have no",
    "significant effect. Random effects include between-subject variability",
    "on clearance (61.8%), six-occasion between-occasion variability on",
    "relative bioavailability (43.2%) and absorption rate constant (27.0%),",
    "and combined proportional (33.4%) plus fixed additive (0.180 x 10^-3",
    "mg/L) residual error.",
    sep = " "
  )
  reference <- paste(
    "Calderin JM, Resendiz-Galvan JE, Abdelgawad N, Davis A, Stek C,",
    "Wiesner L, Meintjes G, Wilkinson RJ, Denti P, Wasserman S (2026).",
    "Pharmacokinetics of Dexamethasone in Tuberculous Meningitis.",
    "Clin Infect Dis 82(5):e1036-e1042.",
    "doi:10.1093/cid/ciaf642",
    sep = " "
  )
  vignette <- "Calderin_2026_dexamethasone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = paste(
        "Fat-free mass, computed with the Janmahasatian et al. (2005) formula",
        "from total body weight, height, and sex. Allometric scaling on FFM",
        "was retained over total body weight (dOFV -17.7 vs -12.3)."
      ),
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      default_value = 45,
      notes = paste(
        "Cohort median FFM 45 kg (range 30-59 kg, non-missing; Table 1).",
        "Disposition parameters are allometrically scaled as (FFM / 45)^0.75",
        "for CL/F and (FFM / 45)^1 for V/F (Table 2 footnote b). Missing",
        "heights were imputed using the Johansson and Karlsson (2013)",
        "regression given in Supplementary Material S2.1."
      ),
      source_name = "FFM"
    ),
    CONMED_LPV = list(
      description = paste(
        "Concomitant lopinavir/ritonavir-based antiretroviral therapy",
        "indicator: 1 = participant receiving lopinavir/ritonavir-based ART,",
        "0 = not receiving lopinavir/ritonavir-based ART."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir-based ART)",
      notes = paste(
        "Time-fixed per subject (n = 5 [11%] on double-dose",
        "lopinavir/ritonavir-based ART, Table 1). Reduces typical CL/F at",
        "FFM = 45 kg from 131 L/h to 11.5 L/h (dOFV = -34.6, 1 df, P < 0.001;",
        "Table 2), attributed to potent CYP3A4 inhibition by ritonavir",
        "counteracting rifampicin induction."
      ),
      source_name = "lopinavir/ritonavir-based ART"
    ),
    OCC = list(
      description = paste(
        "Occasion index for between-occasion variability on relative",
        "bioavailability and first-order absorption rate constant. An occasion",
        "is defined as a dosing event and its subsequent observations."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- selects per-occasion BOV etas",
      notes = paste(
        "The source paper does not publish a NONMEM control stream or state",
        "the exact occasion count. Six occasion slots (OCC = 1..6, covering",
        "3 days of q12h dosing up to the day-3 intensive PK visit) are",
        "provided via NONMEM $OMEGA BLOCK(1) SAME-equivalent indicator",
        "expansion (oc1..oc6); records with OCC outside 1-6 receive zero BOV."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as an alternative allometric body-size descriptor (dOFV = -12.3), but FFM (dOFV = -17.7) was selected instead (Results)."
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Median 94 mL/min (range 53-148 mL/min, Table 1); screened and not retained in the final model (Methods, Results)."
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Median 39 years (range 25-78 years, Table 1); screened and not retained in the final model (Methods, Results)."
    ),
    CONMED_EFV = list(
      description = "Concomitant efavirenz-based antiretroviral therapy indicator",
      units = "(binary)",
      type = "binary",
      notes = "n = 8 (18%, Table 1); screened and had no significant effect on dexamethasone PK (Results)."
    ),
    CONMED_RIFAMPICIN = list(
      description = "High-dose (35 mg/kg oral or 20 mg/kg IV) vs standard-dose (10 mg/kg) rifampicin treatment arm and duration on rifampicin",
      units = "(binary)",
      type = "binary",
      notes = "All participants received rifampicin (median 4 days, range 0-7 days, Table 1). High-dose rifampicin (n = 25) vs standard-dose (n = 18) had no significant effect on CL/F (dOFV = -1.54, P > 0.05) or bioavailability (dOFV = -0.09, P > 0.05), nor did time on rifampicin or concomitant aspirin 1000 mg daily (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_studies = 1L,
    n_observations = 261L,
    age_range = "25-78 years",
    age_median = "39 years",
    weight_range = "30-107 kg",
    weight_median = "60 kg",
    ffm_range = "30-59 kg",
    ffm_median = "45 kg",
    height_range = "148-180 cm (non-missing)",
    height_median = "160 cm",
    crcl_range = "53-148 mL/min",
    crcl_median = "94 mL/min",
    sex_female_pct = 48,
    race_ethnicity = "South African adults; not further reported",
    disease_state = "HIV-associated tuberculous meningitis (TBM)",
    dose_range = paste(
      "Oral dexamethasone every 12 h for 4 weeks starting at 0.4 mg/kg/day",
      "(tapered by 0.1 mg/kg per week). Day-3 single morning dose: median",
      "10.5 mg (range 6-20 mg) without lopinavir/ritonavir, 10 mg (range",
      "8-16 mg) with lopinavir/ritonavir; median 9 mg (range 6-16 mg) in",
      "high-dose rifampicin arm and 12 mg (range 8-20 mg) in standard-dose",
      "rifampicin arm.",
      sep = " "
    ),
    co_medication = paste(
      "All participants received rifampicin-based antituberculosis therapy",
      "(median 4 days on rifampicin, range 0-7 days): standard-dose",
      "rifampicin 10 mg/kg (n = 18) vs high-dose rifampicin (oral 35 mg/kg",
      "or IV 20 mg/kg) plus linezolid with or without aspirin 1000 mg daily",
      "(n = 25). Concomitant ART: 13 (30%) on ART, including 8 (18%) on",
      "efavirenz-based ART and 5 (11%) on double-dose lopinavir/ritonavir-",
      "based ART; 19 (43%) ART naive; 11 (27%) previous ART.",
      sep = " "
    ),
    regions = "South Africa",
    notes = paste(
      "PK substudy nested in the randomized controlled LASER-TBM trial",
      "(NCT03927313). Demographics from Calderin 2026 Table 1 and",
      "Supplementary Table S1 (22 males [52%], 21 females [48%]). Intensive",
      "plasma sampling on day 3 (+/- 2 days) after enrollment pre-dose and",
      "at 0.5, 1, 2, 3, 6, and 8-10 h post-morning dose (samples 12 h",
      "post-evening dose excluded due to unknown dose timing). 35/261 (13%)",
      "samples were BLQ (LC-MS/MS LLOQ 0.938 ng/mL; adapted M6 method of",
      "Wijk et al. 2025). NONMEM v7.5.1, FOCE-I, SIR 95% CIs.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at typical FFM = 45 kg (Table 2)
    lcl <- log(131)
    label("Log of apparent oral clearance without lopinavir/ritonavir at FFM 45 kg (L/h)") # Table 2 'Clearance (L/h)' = 131 (95% CI: 108-148)
    lvc <- log(26.6)
    label("Log of apparent central volume of distribution at FFM 45 kg (L)") # Table 2 'Volume of distribution (L)' = 26.6 (95% CI: 17.9-41.0)
    lka <- log(0.397)
    label("Log of first-order absorption rate constant (1/h)") # Table 2 'First-order absorption rate constant (h-1)' = 0.397 (95% CI: 0.359-0.437)
    lfdepot <- fixed(log(1))
    label("Log of relative oral bioavailability (fraction)") # Table 2 'Bioavailability (.)' = 1 Fixed

    # Allometric exponents on fat-free mass (Methods, Supplement S2, Table 2 footnote b)
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent on fat-free mass for clearance (unitless)") # Methods & Supplement S2 'exponents for clearance and volume were fixed to 0.75 and 1, respectively'
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent on fat-free mass for central volume (unitless)") # Methods & Supplement S2 'exponents for clearance and volume were fixed to 0.75 and 1, respectively'

    # Concomitant lopinavir/ritonavir effect on clearance (Table 2; dOFV = -34.6, 1 df, P < 0.001)
    # Table 2 reports typical CL/F = 131 L/h (no LPV/r) and 11.5 L/h (with LPV/r) at FFM = 45 kg;
    # encoded as multiplicative ratio 11.5 / 131 = 0.08779 (-91.2% change in CL/F).
    cov_lpv_cl <- 11.5 / 131
    label("Multiplicative factor on clearance with concomitant lopinavir/ritonavir (unitless)") # Table 2 'Clearance with lopinavir/ritonavir-based ART (L/h)' = 11.5 (95% CI: 6.15-20.2) / 131

    # Between-subject variability (Table 2)
    # Following the UCT / Denti group NONMEM reporting convention verified in sibling
    # LASER-TBM models (Calderin 2025 isoniazid/pyrazinamide, Calderin 2026 sorfequiline),
    # Table 2 percentages represent omega SD on the log scale (sqrt(omega^2) * 100):
    # 0.618^2 = 0.381924.
    etalcl ~ 0.381924 # Table 2 'Between-subject variability in clearance (%)' = 61.8% (95% CI: 45.9-81.6); 0.618^2 = 0.381924

    # Between-occasion variability on bioavailability and ka (Table 2; Supplement S2)
    # Six occasion slots covering 3 days of q12h dosing up to the day-3 PK visit;
    # occasions 2-6 repeat the occasion-1 variance (NONMEM $OMEGA BLOCK(1) SAME).
    etaiov_lfdepot_1 ~ 0.186624 # Table 2 'Between-occasion variability in bioavailability' = 43.2% (95% CI: 25.7-55.4); 0.432^2 = 0.186624
    etaiov_lfdepot_2 ~ fixed(0.186624) # Equal to occasion-1 BOV F variance (NONMEM SAME)
    etaiov_lfdepot_3 ~ fixed(0.186624) # Equal to occasion-1 BOV F variance (NONMEM SAME)
    etaiov_lfdepot_4 ~ fixed(0.186624) # Equal to occasion-1 BOV F variance (NONMEM SAME)
    etaiov_lfdepot_5 ~ fixed(0.186624) # Equal to occasion-1 BOV F variance (NONMEM SAME)
    etaiov_lfdepot_6 ~ fixed(0.186624) # Equal to occasion-1 BOV F variance (NONMEM SAME)

    etaiov_lka_1 ~ 0.0729 # Table 2 'Between-occasion variability in first-order absorption rate constant (%)' = 27.0% (95% CI: 17.9-35.1); 0.270^2 = 0.0729
    etaiov_lka_2 ~ fixed(0.0729) # Equal to occasion-1 BOV ka variance (NONMEM SAME)
    etaiov_lka_3 ~ fixed(0.0729) # Equal to occasion-1 BOV ka variance (NONMEM SAME)
    etaiov_lka_4 ~ fixed(0.0729) # Equal to occasion-1 BOV ka variance (NONMEM SAME)
    etaiov_lka_5 ~ fixed(0.0729) # Equal to occasion-1 BOV ka variance (NONMEM SAME)
    etaiov_lka_6 ~ fixed(0.0729) # Equal to occasion-1 BOV ka variance (NONMEM SAME)

    # Residual unexplained variability (Table 2, Methods, Supplement S2)
    propSd <- 0.334
    label("Proportional residual error SD (fraction)") # Table 2 'Proportional error (%)' = 33.4% (95% CI: 31.0-40.5)
    addSd <- fixed(0.00018)
    label("Additive residual error SD (mg/L)") # Table 2 'Additive error (x10-3 mg/L)' = 0.180 Fixed (footnote c: 20% LLOQ boundary; printed value 0.180e-3 mg/L)
  })

  model({
    # 1. Occasion indicators for between-occasion variability on F and ka
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)

    iov_fdepot <- oc1 * etaiov_lfdepot_1 + oc2 * etaiov_lfdepot_2 +
      oc3 * etaiov_lfdepot_3 + oc4 * etaiov_lfdepot_4 +
      oc5 * etaiov_lfdepot_5 + oc6 * etaiov_lfdepot_6
    iov_ka <- oc1 * etaiov_lka_1 + oc2 * etaiov_lka_2 +
      oc3 * etaiov_lka_3 + oc4 * etaiov_lka_4 +
      oc5 * etaiov_lka_5 + oc6 * etaiov_lka_6

    # 2. Individual PK parameters (allometric scaling on FFM, reference 45 kg)
    cl <- exp(lcl + etalcl) * (FFM / 45)^cov_ffm_cl * cov_lpv_cl^CONMED_LPV
    vc <- exp(lvc) * (FFM / 45)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (one-compartment oral model with first-order absorption and elimination)
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # 5. Bioavailability
    f(depot) <- fdepot

    # 6. Observation and combined residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
