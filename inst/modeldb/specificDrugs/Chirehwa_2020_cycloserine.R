Chirehwa_2020_cycloserine <- function() {
  description <- paste(
    "One-compartment population PK model for cycloserine after oral",
    "terizidone in adults with rifampicin-resistant tuberculosis",
    "(Chirehwa 2020). Terizidone doses enter as cycloserine equivalents",
    "(two cycloserine molecules per terizidone: 750 mg terizidone = 506 mg",
    "cycloserine). Absorption is a Savic chain of 4 transit compartments",
    "(mean transit time 0.785 h; 0.001 h when the capsules were opened and",
    "crushed) feeding a first-order absorption compartment (ka 0.832 1/h).",
    "Clearance is the sum of a non-renal arm (0.346 L/h at fat-free mass",
    "40.7 kg, allometric exponent 0.75, +41.1% in current smokers) and a",
    "renal arm (0.43 L/h at a Cockcroft-Gault creatinine clearance of",
    "100 mL/min); volume 23.2 L at fat-free mass 40.7 kg (exponent 1).",
    "Between-subject (32.7%) and between-visit (18.0%) variability on",
    "clearance, between-occasion variability on ka (50.7%), mean transit",
    "time (67.9%) and bioavailability (14.9%); combined proportional plus",
    "additive residual error."
  )
  reference <- paste(
    "Chirehwa MT, Court R, de Kock M, Wiesner L, de Vries N, Harding J,",
    "Gumbo T, Maartens G, Warren R, Denti P, McIlleron H (2020).",
    "Population pharmacokinetics of cycloserine and",
    "pharmacokinetic/pharmacodynamic target attainment in multidrug-resistant",
    "tuberculosis patients dosed with terizidone.",
    "Antimicrob Agents Chemother 64(11):e01381-20.",
    "doi:10.1128/AAC.01381-20",
    sep = " "
  )
  vignette <- "Chirehwa_2020_cycloserine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "depot"
  # The between-visit etas act on total clearance, i.e. on both arms
  # (lcl_nonren and lcl_renal), so there is no single `lcl` for
  # `etabvv_cl_<visit>` to pair with.
  paper_specific_etas <- c("etabvv_cl_1", "etabvv_cl_2")

  compartmentData <- list(
    depot = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "cycloserine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cycloserine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric body-size descriptor on non-renal clearance (exponent",
        "0.75, fixed) and volume of distribution (exponent 1, fixed)",
        "(Methods, Data analysis; Results, Pharmacokinetic model: FFM",
        "scaling dropped the OFV by 52 points). Reference 40.7 kg, the",
        "cohort median (Table 1; Table 2 footnote b). The paper cites its",
        "reference 38 for FFM, the Janmahasatian et al. formula used by this",
        "group. Supply FFM directly."
      ),
      source_name = "FFM"
    ),
    CRCL = list(
      description = "Creatinine clearance, Cockcroft-Gault, raw mL/min (NOT BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Renal function 'estimated using the Cockcroft and Gault formula'",
        "(Methods, Data analysis), so the values are raw mL/min and are",
        "not BSA-normalised. Scales the renal clearance arm linearly,",
        "cl_renal = 0.43 * CRCL / 100 (Table 2 footnote c: renal CL",
        "'reported for an individual with a creatinine clearance of",
        "100 ml/min'). The paper does not print the functional form; the",
        "proportional form is the one that reproduces the reported dose-",
        "group median AUC0-24 values (see the vignette). Cohort median",
        "97.3 mL/min (range 19.4-196), Table 1."
      ),
      source_name = "Creatinine clearance"
    ),
    SMOKE = list(
      description = "Current-smoker indicator (1 = current smoker, 0 = previous or never smoker)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Table 2 'Change in nonrenal clearance due to smoking (%)' +41.1;",
        "Results: 'a 41% increase in nonrenal clearance among current",
        "smokers'. Previous (35.6%) and never (19.7%) smokers form the",
        "reference group (Table 1 smoking status). Current smokers were",
        "44.7% of the cohort."
      ),
      source_name = "Current smoker"
    ),
    FORM_TERIZIDONE_CRUSHED = list(
      description = "Crushed-terizidone dose indicator (1 = capsules opened and dispersed in water with the other crushed TB drugs, 0 = whole capsules)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Per-dose record. When 1, the mean transit time is the fixed",
        "0.001 h of Table 2 'Mean transit time for crushed tablet (h)'",
        "instead of the estimated 0.785 h; the crushing effect on",
        "bioavailability was tested and not supported (Results). 20",
        "participants received crushed terizidone on their second PK visit",
        "(Table 1; Methods, Patient recruitment)."
      ),
      source_name = "crushed terizidone"
    ),
    OCC = list(
      description = "Dosing occasion for between-occasion and between-visit variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Methods: 'An occasion was defined as one dosing interval ... while",
        "a visit was defined as a set of consecutive occasions or dosing",
        "intervals with pharmacokinetic data.' The model carries six",
        "occasion slots: OCC 1-3 belong to PK visit 1 and OCC 4-6 to PK",
        "visit 2 (the pre-dose sample's preceding dose, the observed PK-day",
        "dose, and the next-day dose of the extended 24/26-h schedule). The",
        "between-visit eta on clearance is selected from the same OCC",
        "column through that map. The paper does not print the number of",
        "occasion slots; any OCC outside 1-6 (e.g. 0) switches the",
        "between-occasion and between-visit variability off."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Tested as the allometric size descriptor alongside FFM (Methods,",
        "Data analysis) and not retained in favour of FFM. Cohort median",
        "47.0 kg (range 32.0-84.0), Table 1."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 132L,
    n_studies = 1L,
    age_range = "18.8-68.9 years (median 35.7)",
    age_median = "35.7 years",
    weight_range = "32.0-84.0 kg (median 47.0)",
    weight_median = "47.0 kg",
    ffm_range = "23.5-58.9 kg (median 40.7)",
    height_range = "1.43-1.85 m (median 1.66)",
    bmi_range = "11.2-32.4 kg/m^2 (median 17.0)",
    sex_female_pct = 40.9,
    race_ethnicity = "Not reported (South African cohort, Cape Town).",
    disease_state = paste(
      "Rifampicin-resistant tuberculosis (rifampicin-monoresistant and",
      "multidrug-resistant), hospitalised for second-line treatment;",
      "79 (59.8%) HIV positive, 51 (38.6%) HIV negative, 2 unknown.",
      "Current smokers 44.7%, previous 35.6%, never 19.7%."
    ),
    renal_function = "Cockcroft-Gault creatinine clearance median 97.3 mL/min (range 19.4-196); serum creatinine median 59 umol/L (29-214).",
    dose_range = paste(
      "Terizidone once daily, weight-banded (<33 kg 15-20 mg/kg; 33-50 kg",
      "500 mg; >50 kg 750 mg): 250 mg (n = 2), 500 mg (n = 23) or 750 mg",
      "(n = 107) on the PK day, i.e. 169, 338 or 506 mg cycloserine",
      "equivalents. 20 participants received crushed terizidone on a second",
      "PK visit."
    ),
    regions = "South Africa",
    notes = paste(
      "Brooklyn Chest and DP Marais TB hospitals, Cape Town. PK sampling",
      "2-6 weeks after treatment start: pre-dose and 2, 4, 6, 8, 10 h",
      "post-dose, plus 12, 24 and 26 h in 8 participants. 155 PK profiles,",
      "927 plasma concentrations (5 below the LLOQ, handled with M6).",
      "NONMEM 7.4.3 FOCE-I; 95% CIs from a 500-sample nonparametric",
      "bootstrap (Table 2)."
    )
  )

  ini({
    # --- Structural parameters (Table 2; CIs from a 500-sample bootstrap).
    lcl_nonrenal <- log(0.346)
    label("Non-renal clearance at FFM 40.7 kg in a non-smoker (L/h)") # Table 2 'Nonrenal clearance (liter/h)' 0.346 (0.203, 0.516), footnote b FFM 40.7 kg
    lcl_renal <- log(0.43)
    label("Renal clearance at a creatinine clearance of 100 mL/min (L/h)") # Table 2 'Renal clearance (liter/h)' 0.43 (0.298, 0.558), footnote c CrCL 100 ml/min
    lvc <- log(23.2)
    label("Volume of distribution at FFM 40.7 kg (L)") # Table 2 'Volume of distribution (liter)' 23.2 (21.8, 24.6), footnote b
    lka <- log(0.832)
    label("First-order absorption rate constant (1/h)") # Table 2 'Absorption rate constant (h-1)' 0.832 (0.677, 1.07)
    lmtt <- log(0.785)
    label("Mean transit time, whole capsules (h)") # Table 2 'Mean transit time (h)' 0.785 (0.434, 1.1)
    lmtt_crushed <- fixed(log(0.001))
    label("Mean transit time, crushed terizidone (h)") # Table 2 'Mean transit time for crushed tablet (h)' 0.001, fixed
    lfdepot <- fixed(log(1))
    label("Oral bioavailability of cycloserine from terizidone (fraction)") # Table 2 'Bioavailability (%)' 100, fixed

    # --- Covariate effects.
    cov_ffm_cl_nonrenal <- fixed(0.75)
    label("Allometric exponent of FFM on non-renal clearance (unitless)") # Methods 'allometric exponents were fixed to 0.75 and 1'
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of FFM on volume of distribution (unitless)") # Methods 'allometric exponents were fixed to 0.75 and 1'
    cov_smoke_cl_nonrenal <- 0.411
    label("Fractional increase in non-renal clearance in current smokers (unitless)") # Table 2 'Change in nonrenal clearance due to smoking (%)' +41.1 (6.21, 94.5)

    # --- Variability. This group prints each variability as
    # sqrt(omega^2) * 100 (see vanderLaan_2023_levofloxacin.R and
    # Upton_2025_cycloserine.R, whose control streams confirm it), so
    # omega^2 = (pct / 100)^2. The between-subject eta multiplies both
    # clearance arms (Table 2 footnote d 'Estimated jointly for nonrenal and
    # renal pathways').
    etalcl ~ 0.106929 # Table 2 'Between-subject variability (%) for clearance' 32.7 -> 0.327^2

    # Between-visit variability on clearance, one slot per PK visit
    # ($OMEGA BLOCK(1) SAME).
    etabvv_cl_1 ~ 0.0324 # Table 2 'Between-visit variability (%) for clearance' 18.0 -> 0.180^2
    etabvv_cl_2 ~ fixed(0.0324) # visit 2; same magnitude

    # Between-occasion variability, one slot per occasion ($OMEGA BLOCK(1) SAME).
    etaiov_ka_1 ~ 0.257049 # Table 2 BOV 'Absorption rate constant' 50.7 -> 0.507^2
    etaiov_ka_2 ~ fixed(0.257049) # occasion 2; same magnitude
    etaiov_ka_3 ~ fixed(0.257049) # occasion 3; same magnitude
    etaiov_ka_4 ~ fixed(0.257049) # occasion 4; same magnitude
    etaiov_ka_5 ~ fixed(0.257049) # occasion 5; same magnitude
    etaiov_ka_6 ~ fixed(0.257049) # occasion 6; same magnitude
    etaiov_mtt_1 ~ 0.461041 # Table 2 BOV 'Mean transit time' 67.9 -> 0.679^2
    etaiov_mtt_2 ~ fixed(0.461041) # occasion 2; same magnitude
    etaiov_mtt_3 ~ fixed(0.461041) # occasion 3; same magnitude
    etaiov_mtt_4 ~ fixed(0.461041) # occasion 4; same magnitude
    etaiov_mtt_5 ~ fixed(0.461041) # occasion 5; same magnitude
    etaiov_mtt_6 ~ fixed(0.461041) # occasion 6; same magnitude
    etaiov_fdepot_1 ~ 0.022201 # Table 2 BOV 'Bioavailability' 14.9 -> 0.149^2
    etaiov_fdepot_2 ~ fixed(0.022201) # occasion 2; same magnitude
    etaiov_fdepot_3 ~ fixed(0.022201) # occasion 3; same magnitude
    etaiov_fdepot_4 ~ fixed(0.022201) # occasion 4; same magnitude
    etaiov_fdepot_5 ~ fixed(0.022201) # occasion 5; same magnitude
    etaiov_fdepot_6 ~ fixed(0.022201) # occasion 6; same magnitude

    # --- Residual error: additive plus proportional (Methods).
    propSd <- 0.0893
    label("Proportional residual error (fraction)") # Table 2 'Proportional error (%)' 8.93 (7.67, 9.96)
    addSd <- 1.58
    label("Additive residual error (mg/L)") # Table 2 'Additive error (mg/liter)' 1.58 (1.18, 1.95)
  })

  model({
    # 1. Occasion indicators. OCC 1-3 are the occasions of PK visit 1 and
    # OCC 4-6 those of PK visit 2; any other OCC switches the occasion and
    # visit etas off.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3 +
      oc4 * etaiov_ka_4 + oc5 * etaiov_ka_5 + oc6 * etaiov_ka_6
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 + oc3 * etaiov_mtt_3 +
      oc4 * etaiov_mtt_4 + oc5 * etaiov_mtt_5 + oc6 * etaiov_mtt_6
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 + oc5 * etaiov_fdepot_5 +
      oc6 * etaiov_fdepot_6
    bvv_cl <- (oc1 + oc2 + oc3) * etabvv_cl_1 + (oc4 + oc5 + oc6) * etabvv_cl_2

    # 2. Individual parameters. Both clearance arms share the subject and
    # visit etas; renal clearance scales linearly with Cockcroft-Gault
    # creatinine clearance relative to 100 mL/min.
    cl_nonrenal <- exp(lcl_nonrenal + etalcl + bvv_cl) * (FFM / 40.7)^cov_ffm_cl_nonrenal *
      (1 + cov_smoke_cl_nonrenal * SMOKE)
    cl_renal <- exp(lcl_renal + etalcl + bvv_cl) * (CRCL / 100)
    cl <- cl_nonrenal + cl_renal
    vc <- exp(lvc) * (FFM / 40.7)^cov_ffm_vc
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt * (1 - FORM_TERIZIDONE_CRUSHED) +
      lmtt_crushed * FORM_TERIZIDONE_CRUSHED + iov_mtt)
    fdepot <- exp(lfdepot + iov_fdepot)

    # Table 2 'No. of transit compartments' = 4, fixed. With Savic's
    # parameterisation the dose compartment and the 4 transit compartments
    # all empty at ktr = (4 + 1) / MTT into the absorption compartment
    # (transit5), which is emptied by ka.
    ktr <- (4 + 1) / mtt
    kel <- cl / vc

    # 3. ODEs: explicit transit chain, which superposes doses exactly and
    # stays accurate at the very short crushed-dose MTT.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ka * transit5
    d/dt(central) <- ka * transit5 - kel * central

    f(depot) <- fdepot

    # 4. Observation. Doses are cycloserine-equivalent mg and V is in L,
    # so Cc is cycloserine in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
