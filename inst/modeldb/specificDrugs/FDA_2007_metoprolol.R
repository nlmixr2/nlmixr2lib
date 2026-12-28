FDA_2007_metoprolol <- function() {
  description <- paste(
    "Two-compartment population PK model with flip-flop first-order",
    "absorption and an absorption lag time for metoprolol after once-daily",
    "oral metoprolol succinate extended-release tablets (Toprol-XL) in",
    "hypertensive children and adolescents aged 6 to 17 years (Studies 307A",
    "and 307B), fitted by the sponsor (AstraZeneca) with NONMEM FO and",
    "reported in the FDA Clinical Pharmacology Review of NDA 19-962 pediatric",
    "supplement 033. Apparent clearance increases linearly with body weight",
    "(centred on 70 kg) and the apparent inter-compartmental clearance",
    "increases with age as a power function (centred on 14 years). Log-normal",
    "IIV on ka, CL/F, Q/F, V3/F and the lag time (none on V2/F); additive",
    "residual error on log-transformed concentrations with separate",
    "magnitudes for serial (intensive) and trough (sparse) samples."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 19-962 SE5-033",
    "(Toprol-XL, metoprolol succinate extended-release tablets; AstraZeneca),",
    "pediatric supplement, Clinical Pharmacology Review dated 2006-10-18",
    "(action date 2007-07-18). Pharmacometrics review section 4.1.1:",
    "final-model equations p. 77, Table 5 'PK Parameter Estimates using",
    "Final Model' p. 79, final NONMEM control stream (Appendix) pp. 94-95,",
    "Table A covariate summary p. 67. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/019962s033_metoprolol_ToprolXL-ClinPharmRev.pdf"
  )
  vignette <- "FDA_2007_metoprolol"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "metoprolol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metoprolol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "metoprolol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear additive effect on apparent clearance: CL/F = (0.0467 * 96.1 + 223 + 3.32 * (WT - 70)) * exp(eta), i.e. 227.5 L/h at 70 kg plus 3.32 L/h per kg (review p. 77 and Table 5). Observed range in the PK dataset 22.0-165 kg (median 73.5 kg; Table A).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on apparent inter-compartmental clearance: Q/F = 675 * (AGE / 14.0)^4.41 (review p. 77, Table 5 and Figure 9). Observed range 6.7-17.5 years (median 14.0; Table A).",
      source_name = "AGE"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Per-observation sampling-design indicator: 1 = serial (intensive) post-dose sample, 0 = trough (sparse) sample.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (trough sample)",
      notes = "Selects one of the two residual errors of the control stream (Y = IPRE + (1-QQ)*ERR(1) + QQ*ERR(2), QQ = 1 when the data column TYPE = 2). The review states that one error term is for serial samples and the other for trough samples but does not print the TYPE coding; the smaller variance (0.0194) is assigned to the serial samples and the larger (0.225) to the trough samples. See the vignette for the reasoning.",
      source_name = "TYPE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 2L,
    studies = "AstraZeneca Study 307A (4-week dose-ranging, trough samples at week 4) and Study 307B (52-week open-label extension, trough samples; 27 patients with serial samples after a single 25 mg dose following a 48-h washout).",
    age_range = "6.7-17.5 years",
    age_median = "14.0 years",
    weight_range = "22.0-165 kg",
    weight_median = "73.5 kg",
    height_range = "115-192 cm",
    sex_female_pct = 34.2,
    race_ethnicity = c(White = 68.3, Black = 27.5, Asian = 2.5, Other = 1.7),
    disease_state = "Pediatric hypertension",
    dose_range = "Toprol-XL 12.5-200 mg orally once daily (target 0.2, 1.0 or 2.0 mg/kg); serial-sampling subset received a single 25 mg dose.",
    regions = "United States (36 sites) and Dominican Republic (1 site) for Study 307A.",
    notes = "Demographics from Table A of the review (p. 67): 82/33/3/2 White/Black/Asian/Other and 79/41 male/female. One apparent CYP2D6 poor metabolizer and concentrations below the 1 ng/mL LOQ were excluded."
  )

  ini({
    # Final model (sponsor), Table 5 p. 79 and equations p. 77 of the review.
    lka <- log(0.0467)
    label("First-order absorption rate constant ka (1/h)") # Table 5 theta1 Ka = 0.0467 1/h (SE 19.2%)

    # CL/F = theta1 * theta2 + theta3 + theta7 * (WT - 70) with the typical
    # values of theta1 (ka) and theta2 (V2/F). The review prints the 70 kg
    # value 0.0467 x 96.1 + 223 = 227.5 L/h (p. 77); it is written out here.
    lcl <- log(0.0467 * 96.1 + 223)
    label("Apparent clearance CL/F at WT = 70 kg (L/h)") # p. 77 and Table 5: theta1*theta2 + theta3 = 0.0467 x 96.1 + 223 = 227.5 L/h

    lvc <- log(96.1)
    label("Apparent central volume V2/F (L)") # Table 5 theta2 V2 = 96.1 L (SE 20.3%)

    lq <- log(675)
    label("Apparent inter-compartmental clearance Q/F at AGE = 14 years (L/h)") # Table 5 theta4 Q = 675 L/h (SE 20.4%)

    lvp <- log(620)
    label("Apparent peripheral volume V3/F (L)") # Table 5 theta5 V3 = 620 L (SE 25.5%)

    ltlag <- log(0.853)
    label("Absorption lag time ALAG1 (h)") # Table 5 theta6 ALAG1 = 0.853 h (SE 2.97%)

    cov_wt_cl <- 3.32
    label("Linear slope of body weight on CL/F, centred on 70 kg (L/h/kg)") # Table 5 theta7 'Linear coefficient of WT on CL/F' = 3.32 (SE 19.9%)

    cov_age_q <- 4.41
    label("Power exponent of age on Q/F, reference 14.0 years (unitless)") # Table 5 theta8 'Power coefficient of AGE on Q/F' = 4.41 (SE 13.6%)

    # IIV (exponential), omega^2 from Table 5; no eta on V2/F in the final model.
    etalka ~ 0.493 # Table 5 omega1^2 Ka = 0.493 (SE 62.1%)
    etalcl ~ 0.613 # Table 5 omega2^2 CL = 0.613 (SE 15.7%)
    etalq ~ 6.71 # Table 5 omega3^2 Q = 6.71 (SE 53.5%)
    etalvp ~ 1.48 # Table 5 omega4^2 V3 = 1.48 (SE 51.5%)
    etaltlag ~ 0.0105 # Table 5 omega5^2 ALAG1 = 0.0105 (SE 90.6%)

    # Additive error on ln(concentration): SD = sqrt(sigma^2).
    expSd_Cc_intensive <- sqrt(0.0194)
    label("Residual SD of ln(concentration), serial (intensive) samples (unitless)") # Table 5 sigma1^2 'Residual variance 1' = 0.0194 (SE 16.6%)
    expSd_Cc_sparse <- sqrt(0.225)
    label("Residual SD of ln(concentration), trough (sparse) samples (unitless)") # Table 5 sigma2^2 'Residual variance 2' = 0.225 (SE 36.0%)
  })

  model({
    ka <- exp(lka + etalka)
    # Control stream: CL = (THETA(1)*THETA(2)+THETA(3)+EWT)*EXP(ETA(2)),
    # EWT = THETA(7)*(WT-70); the eta multiplies the whole sum.
    cl <- (exp(lcl) + cov_wt_cl * (WT - 70)) * exp(etalcl)
    vc <- exp(lvc)
    # Control stream: Q = THETA(4)*EAGE*EXP(ETA(3)), EAGE = (AGE/14)**THETA(8)
    q <- exp(lq + etalq) * (AGE / 14)^cov_age_q
    vp <- exp(lvp + etalvp)
    # Control stream: ALAG1 = THETA(6)*EXP(ETA(5)), capped at 2 h
    tlag <- exp(ltlag + etaltlag)
    if (tlag > 2) {
      tlag <- 2
    }

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # Dose in mg, volume in L; S2 = V2/1000 gives ng/mL.
    Cc <- 1000 * central / vc

    # Y = LOG(F) + ERR: additive on the log scale, i.e. log-normal.
    expSd <- expSd_Cc_intensive * SAMPLE_INTENSIVE + expSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    Cc ~ lnorm(expSd)
  })
}
