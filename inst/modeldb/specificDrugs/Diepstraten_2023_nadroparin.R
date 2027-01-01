Diepstraten_2023_nadroparin <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and first-order elimination for prophylactic nadroparin (a low-molecular-weight heparin) in critically ill adult ICU patients with and without continuous venovenous hemodialysis (CVVHD) (Diepstraten 2023). The model is fitted to plasma anti-Xa activity (IU/mL), with relative bioavailability fixed to 1 so clearance and volume are apparent anti-Xa quantities. Allometric scaling to 70 kg total body weight (exponents 0.75 on clearance, 1 on volume, -0.25 on ka). Clearance off CVVHD is a weight-scaled non-renal term (26.7 mL/min) plus 0.328 times the absolute (BSA-de-normalised) CKD-EPI eGFR, with inter-individual variability (166%) on the renal term only; clearance on CVVHD is a fixed 49.5 mL/min with no variability. Central volume (11300 mL at 70 kg) increases by 2.03 mL per mL of positive day-1 net fluid balance. Inter-occasion variability (40.2%) on relative bioavailability and a proportional residual error (46.4%)."
  reference <- paste(
    "Diepstraten J, van Rongen A, Zijlstra MP, Kruip MJHA, van der Heiden PLJ, ter Heine R.",
    "Low and Highly Variable Exposure to Prophylactic LMWH Nadroparin in Critically Ill",
    "Patients: Back to the Drawing Board for Prophylactic Dosing?",
    "Clin Pharmacokinet. 2023;62(2):297-305.",
    "doi:10.1007/s40262-022-01202-6",
    sep = " "
  )
  vignette <- "Diepstraten_2023_nadroparin"

  units <- list(
    time = "min",
    dosing = "IU",
    concentration = "IU/mL"
  )

  compartmentData <- list(
    depot = list(analyte = "nadroparin", units = "IU", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nadroparin", units = "IU", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to 70 kg (Supplement 1 control stream ALLOV = WT/70, ALLOCL = (WT/70)**0.75,",
        "ALLOK = (WT/70)**(-0.25)). Also enters the DuBois body-surface-area formula used to de-normalise",
        "eGFR. Table 1 median 84 kg (range 51-128).",
        sep = " "
      ),
      source_name = "WT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only in the DuBois body-surface-area formula, BSA = 0.007184 * WT^0.425 * HT^0.725 (m^2),",
        "which converts the BSA-normalised eGFR to an absolute value (Supplement 1 control stream",
        "BSA=((WT**0.425)*(LENGTH**0.725))*0.007184; EGFR2=EGFR*(BSA/1.73)). The DuBois constant",
        "0.007184 requires height in cm. Height is not tabulated in Table 1.",
        sep = " "
      ),
      source_name = "LENGTH"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate, CKD-EPI 2009 creatinine equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Serum-creatinine-based CKD-EPI 2009 eGFR (Supplement 1 Results; Table 1 'eGFR CKD-EPI'",
        "median 42, range 2-129; the table labels the unit mL/min). The control stream multiplies it",
        "by BSA/1.73 to obtain an absolute eGFR in mL/min before applying the 0.328 slope, so the",
        "column is supplied BSA-normalised and de-normalised inside model(). Ignored when",
        "RRT_CRRT_STATUS = 1.",
        sep = " "
      ),
      source_name = "EGFR"
    ),
    FLUID_NET_24H = list(
      description = "Net fluid balance (intake minus output) on study day 1",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 'Fluid balance day 1 (mL)': median 885 mL (range -3946 to 10,123) overall, 284 mL",
        "(-2592 to 10,123) on CVVHD and 1524 mL (-3946 to 5863) off CVVHD. Enters the central volume",
        "additively and uncentred, V = 11300 * (WT/70) + 2.03 * FLUID (Supplement 1 control stream",
        "TVV=(THETA(3)*ALLOV)+(THETA(7)*FLUID)); negative balances lower V. Treated as time-fixed per",
        "subject; the paper reports a single day-1 value.",
        sep = " "
      ),
      source_name = "FLUID"
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous venovenous hemodialysis (CVVHD); 1 = on CVVHD, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CVVHD)",
      notes = paste(
        "All 12 patients on renal replacement therapy received purely diffusive CVVHD (Ultraflux",
        "AV1000S high-flux filter, dialysate flow 2000 mL/h, regional citrate anticoagulation;",
        "Methods). The control stream sets DIAL = 1 when CVVH > 0, and then replaces the whole",
        "clearance with THETA(6) = 49.5 mL/min with no inter-individual variability (the IIV on",
        "CVVHD clearance is $OMEGA 0 FIX). Subject-level indicator for the sampling period.",
        sep = " "
      ),
      source_name = "CVVH"
    ),
    OCC = list(
      description = "Dosing occasion (1, 2 or 3)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Selects the inter-occasion eta on relative bioavailability (Supplement 1 control stream",
        "IF (OCC.EQ.1) IOV=ETA(7), OCC.EQ.2 -> ETA(8), OCC.EQ.3 -> ETA(9)). Samples were drawn after",
        "the first and second doses (Methods). Each dose record and the observations that follow it",
        "up to the next dose carry that dose's occasion.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_INOTROPE = list(
      description = "Vasopressor (noradrenaline) use; 1 = in use, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no vasopressor)",
      notes = "Tested on bioavailability and clearance (Methods, Pharmacokinetic Analysis) and not retained; no estimate is reported. Table 1: noradrenaline use on day 1 in 17 of 30 patients.",
      source_name = "vasopressor use (Methods)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = "192 anti-Xa samples (Figure 1); samples below the limit of quantitation but above the limit of detection were kept ('all data' approach)",
    age_range = "28-83 years",
    age_median = "63 years",
    weight_range = "51-128 kg",
    weight_median = "84 kg",
    sex_female_pct = 30,
    race_ethnicity = "Not reported (the Netherlands)",
    disease_state = "Critically ill adults in the intensive care unit receiving prophylactic nadroparin; 12 of 30 on continuous venovenous hemodialysis (CVVHD). Median APACHE IV score 81 (range 28-147); noradrenaline on day 1 in 17 patients. Morbid obesity (BMI >= 40) and routine post-operative monitoring admissions excluded.",
    dose_range = "Nadroparin 2850 IU (0.3 mL) subcutaneously once daily, or 5700 IU (0.6 mL) for body weight >= 100 kg; 89% of doses were 2850 IU and the mean dose was 38 IU/kg",
    regions = "The Netherlands",
    renal_function = "CKD-EPI eGFR median 42 (range 2-129) overall, 24 (5-129) on CVVHD, 77 (2-102) off CVVHD; serum creatinine day 1 median 148 umol/L (range 34-1647)",
    fluid_balance = "Day-1 net fluid balance median 885 mL (range -3946 to 10,123)",
    notes = paste(
      "Prospective clinical PK study in Dutch ICUs (Table 1). Anti-Xa sampled at 0, 0.5, 1, 3, 6, 12 and",
      "24 h after the first dose and 0.5, 1, 3, 6, 12 and 24 h after the second dose (STA-Liquid",
      "Anti-Xa, linear calibration 0.1-2.00 IU/mL). NONMEM 7.4.3, FOCE-I; parameter uncertainty by",
      "sampling importance resampling (Supplement 1).",
      sep = " "
    )
  )

  ini({
    # Supplement 1 'NONMEM CODE final model' ($THETA) and Table 2 'Final model'
    # column. Typical values are for a 70 kg patient (Table 2 footnote a).
    # Dose in IU and volume in mL give anti-Xa activity in IU/mL.
    lfdepot <- fixed(log(1)); label("Relative bioavailability (fraction)") # Supplement 1 $THETA '1 FIX ; 1 F1'
    lka <- log(0.00345); label("Absorption rate constant at 70 kg (1/min)") # Table 2 final model absorption rate 0.00345 min-1 (RSE 37.7%); $THETA 2 = 0.00345
    lvc <- log(11300); label("Central volume of distribution at 70 kg and zero fluid balance (mL)") # Table 2 final model volume of distribution 11,300 mL (RSE 38.1%); $THETA 3 = 11300
    lcl_nonrenal <- log(26.7); label("Non-renal (base) clearance off CVVHD at 70 kg (mL/min)") # Table 2 base clearance not undergoing CVVHD 26.7 mL/min (RSE 41.2%); $THETA 4 = 26.7
    lcl_renal <- log(0.328); label("Renal clearance off CVVHD as a fraction of absolute eGFR in mL/min (unitless)") # Table 2 increase in clearance due to eGFR 0.328 mL/min per mL/min (RSE 77.7%); $THETA 5 = 0.328
    lcl_crrt_on <- log(49.5); label("Total clearance on CVVHD (mL/min)") # Table 2 clearance in patients undergoing CVVHD 49.5 mL/min (RSE 18.9%); $THETA 6 = 49.5
    cov_fluid_net_24h_vc <- 2.03; label("Increase in central volume per mL of net fluid balance (mL/mL)") # Table 2 increase in volume of distribution due to fluid balance 2.03 mL per mL (RSE 60.6%); $THETA 7 initial is 2

    # Allometric exponents (Supplement 1 Methods: flow and volume parameters
    # scaled to 70 kg with exponents 0.75 and 1; control stream ALLOK = (WT/70)**(-0.25)).
    cov_wt_ka <- fixed(-0.25); label("Allometric exponent of weight on ka (unitless)") # Supplement 1 control stream ALLOK=(WT/70)**(-0.25)
    cov_wt_vc <- fixed(1); label("Allometric exponent of weight on Vc (unitless)") # Supplement 1 control stream ALLOV=WT/70
    cov_wt_cl_nonrenal <- fixed(0.75); label("Allometric exponent of weight on non-renal clearance (unitless)") # Supplement 1 control stream ALLOCL=(WT/70)**0.75

    # Random effects. $OMEGA values are log-scale variances; Table 2 reports
    # sqrt(omega^2) x 100: sqrt(0.406) = 63.7%, sqrt(2.74) = 166%, sqrt(0.162) = 40.2%.
    # IIV on F1, ka and CVVHD clearance is $OMEGA 0 FIX and is omitted.
    etalvc ~ 0.406 # Supplement 1 $OMEGA 0.406 '3 IIV V'; Table 2 IIV volume of distribution 63.7% (RSE 30.5%)
    etalcl_renal ~ 2.74 # Supplement 1 $OMEGA 2.74 '4 IIV CL NO CVVH', applied to CLRENAL only; Table 2 IIV clearance not on CVVHD 166% (RSE 45.6%)
    etaiov_fdepot_1 ~ 0.162 # Supplement 1 $OMEGA BLOCK(1) 0.162 on F1 via IOV; Table 2 intra-individual variability in relative bioavailability 40.2% (RSE 18.1%)
    etaiov_fdepot_2 ~ fix(0.162) # Supplement 1 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fix(0.162) # Supplement 1 $OMEGA BLOCK(1) SAME

    # $ERROR Y = IPRED + IPRED*ERR(1) with $SIGMA 0.215 (variance): sqrt(0.215) = 0.464.
    propSd <- 0.464; label("Proportional residual error (fraction)") # Table 2 residual variability 46.4% (RSE 14.5%); Supplement 1 $SIGMA 0.215
  })

  model({
    # Inter-occasion variability on relative bioavailability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3

    # DuBois body surface area (m^2) and absolute eGFR (mL/min), exactly as the
    # Supplement 1 control stream: BSA=((WT**0.425)*(LENGTH**0.725))*0.007184;
    # EGFR2=EGFR*(BSA/1.73).
    bsa <- 0.007184 * WT^0.425 * HT^0.725
    egfr_abs <- CRCL * bsa / 1.73

    # Clearance (Supplement 1 control stream):
    #   off CVVHD: CL = THETA(4)*(WT/70)**0.75 + THETA(5)*EGFR2*EXP(ETA(4))
    #   on CVVHD:  CL = THETA(6)*EXP(ETA(5)), with ETA(5) variance 0 FIX
    cl_nonrenal <- exp(lcl_nonrenal) * (WT / 70)^cov_wt_cl_nonrenal
    cl_renal <- exp(lcl_renal + etalcl_renal) * egfr_abs
    cl_crrt_on <- exp(lcl_crrt_on)
    cl <- (cl_nonrenal + cl_renal) * (1 - RRT_CRRT_STATUS) + cl_crrt_on * RRT_CRRT_STATUS

    # Volume: TVV = THETA(3)*(WT/70) + THETA(7)*FLUID; V = TVV*EXP(ETA(3)).
    vc <- (exp(lvc) * (WT / 70)^cov_wt_vc + cov_fluid_net_24h_vc * FLUID_NET_24H) * exp(etalvc)
    ka <- exp(lka) * (WT / 70)^cov_wt_ka

    kel <- cl / vc

    # ADVAN2 TRANS2: depot -> central, first-order elimination from central.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot + iov_fdepot)

    # Dose in IU and volume in mL, so central / vc is anti-Xa activity in IU/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
