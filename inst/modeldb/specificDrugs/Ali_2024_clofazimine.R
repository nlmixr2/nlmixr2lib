Ali_2024_clofazimine <- function() {
  description <- paste(
    "Population PK and concentration-QTcF model for oral clofazimine in",
    "South African children (<18 years) treated for rifampicin-resistant",
    "tuberculosis. One-compartment disposition with first-order absorption",
    "and linear elimination; CL/F and V/F allometrically scaled on body",
    "weight (fixed exponents 0.75 and 1, 13.3 kg reference); HIV-positive",
    "status raises CL/F (1 + 2.91); linear age effects (centred on 3.35",
    "years) on V/F and on relative bioavailability. IIV on CL/F and",
    "inter-occasion variability on bioavailability; combined",
    "proportional + additive residual error. QTcF is a linear direct-effect",
    "model on the plasma concentration with an age-scaled baseline,",
    "additive IIV on the baseline and additive inter-occasion variability",
    "on the slope.",
    sep = " "
  )

  reference <- paste(
    "Ali AM, Solans BP, Hesseling AC, Winckler J, Schaaf HS, Draper HR,",
    "van der Laan L, Hughes J, Fourie B, Nielsen J, Wiesner L,",
    "Garcia-Prats AJ, Savic RM. Pharmacokinetics and cardiac safety of",
    "clofazimine in children with rifampicin-resistant tuberculosis.",
    "Antimicrob Agents Chemother. 2024;68(1):e00794-23.",
    "doi:10.1128/aac.00794-23",
    sep = " "
  )

  vignette <- "Ali_2024_clofazimine"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L (clofazimine, Cc); QTcF in ms"
  )

  compartmentData <- list(
    depot = list(analyte = "clofazimine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "clofazimine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL/F (exponent 0.75) and V/F (exponent 1), normalised to 13.3 kg, the median weight in the dataset (Table 2 footnotes a and b).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters linearly, centred on 3.35 years (the population median quoted in the Table 2 footnotes),",
        "on V/F (1 + 0.318 * (AGE - 3.35)), on relative bioavailability (1 + 0.19 * (AGE - 3.35))",
        "and on the QTcF baseline (1 + 0.009 * (AGE - 3.35)).",
        "The V/F factor falls to zero at about 0.2 years, below the youngest children studied (2.5th centile 0.5 years); do not extrapolate below the studied range."
      ),
      source_name = "age"
    ),
    HIV_POS = list(
      description = "HIV status: 1 = living with HIV, 0 = HIV-negative",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "CL/F is multiplied by (1 + 2.91) in children living with HIV (Table 2 footnote a; about four times higher, Results). Only 5 of 54 children were living with HIV, all on antiretroviral therapy.",
      source_name = "HIV"
    ),
    OCC = list(
      description = "PK sampling occasion (PK day) for the inter-occasion variability on bioavailability and on the QTcF slope: 1, 2 or 3.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Children had one to three PK/ECG sampling days (Table S2). Three occasions are encoded (OCC = 1, 2, 3), sharing one variance per parameter;",
        "any other value (for example 0) switches the inter-occasion random effects off, which is the typical-value prediction.",
        "The bioavailability draw applies to every dose record carrying that OCC value, so set OCC on the dose records as well as on the observations."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    n_observations = "370 clofazimine concentrations; 1156 QTcF measurements",
    age_range = "median 3.3 years (2.5th-97.5th centiles 0.5-15.6); 36 (67%) under 5 years",
    weight_range = "median 13.3 kg (2.5th-97.5th centiles 6.7-51.2)",
    sex_female_pct = 54,
    race_ethnicity = "Not tabulated (ethnicity tested as a covariate, not retained)",
    disease_state = "Rifampicin-resistant tuberculosis; 5 (9%) living with HIV, all on antiretroviral therapy; 6 (11%) undernourished",
    dose_range = paste(
      "Clofazimine 100 mg soft gelatin capsules (target about 2-5 mg/kg/day) on an empty stomach:",
      "once daily (>= 20 kg; 35%), every second day (10-20 kg; 46%), Monday/Wednesday/Friday (< 10 kg; 17%),",
      "every third day (2%); median weekly dose 31 (14-48) mg/kg. 6 (11%) took opened capsules in yoghurt."
    ),
    regions = "South Africa (Western Cape)",
    notes = paste(
      "Prospective observational cohort, 2016-2020 (Table 1). PK sampled pre-dose and 1, 4 and 10 h post dose",
      "at least 2 weeks after treatment start, with triplicate ECGs at the same times; 34 and 5 children had",
      "two and three sampling occasions. 11 children (20%) also received bedaquiline, delamanid and/or moxifloxacin."
    )
  )

  ini({
    # ---- Clofazimine PK (Ali 2024 Table 2, 'Pharmacokinetic model') ----
    lcl <- log(4.74)
    label("Apparent clearance CL/F for a 13.3 kg HIV-negative child (L/h)") # Table 2 'CL/F (L/h)' = 4.74 (RSE 20.4%)
    lvc <- log(3200)
    label("Apparent volume of distribution V/F for a 13.3 kg child aged 3.35 years (L)") # Table 2 'Vd/F (L)' = 3200 (RSE 22.4%)
    lka <- log(1.02)
    label("First-order absorption rate constant (1/h)") # Table 2 'Ka (1/h)' = 1.02 (RSE 66.6%)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability at age 3.35 years (fraction)") # Table 2 'Bioavailability' = 1, footnote f 'fixed to 1'

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Table 2 footnote a: (WT/13.3)^(3/4)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Table 2 footnote b: (WT/13.3)^1
    cov_hiv_pos_cl <- 2.91
    label("Fractional increase in CL/F for HIV-positive children (unitless)") # Table 2 'Effect of HIV on CL/F' = 2.91 (RSE 68.4%); footnote a (1 + theta_HIV)
    cov_age_vc <- 0.318
    label("Linear effect of age on V/F, per year from 3.35 years (1/year)") # Table 2 'Effect of age on Vd/F' = 0.318 (RSE 4.8%); footnote b
    cov_age_fdepot <- 0.19
    label("Linear effect of age on bioavailability, per year from 3.35 years (1/year)") # Table 2 'Effect of age on bioavailability' = 0.19 (RSE 27.7%); footnote c

    # IIV and IOV on PK parameters are exponential and printed as %CV;
    # variance = log(1 + CV^2).
    etalcl ~ 0.47233154 # Table 2 CL/F IIV = 77.7% CV
    etaiov_lfdepot_1 ~ 0.14090998 # Table 2 Bioavailability BOV (footnote g) = 38.9% CV
    etaiov_lfdepot_2 ~ fixed(0.14090998) # same variance as occasion 1
    etaiov_lfdepot_3 ~ fixed(0.14090998) # same variance as occasion 1

    propSd <- 0.164
    label("Proportional residual error on clofazimine concentration (fraction)") # Table 2 'Residual error, proportional (%)' = 16.4
    addSd <- 24.6
    label("Additive residual error on clofazimine concentration (ug/L)") # Table 2 'Residual error, additive (ug/L)' = 24.6

    # ---- Concentration-QTcF model (Ali 2024 Table 2, 'QTcF model') ----
    e0 <- 360
    label("Baseline QTcF at age 3.35 years (ms)") # Table 2 'Baseline parameter (ms)' = 360 (RSE 1.4%)
    slope <- 0.050
    label("Slope of QTcF on clofazimine plasma concentration (ms/(ug/L))") # Table 2 'Slope (ms/ug/L)' = 0.050 (RSE 26.0%)
    cov_age_e0 <- 0.009
    label("Linear effect of age on the QTcF baseline, per year from 3.35 years (1/year)") # Table 2 'Effect of age on baseline parameters' = 0.009 (RSE 17.3%); footnote d

    # QTcF random effects are additive (Table 2 footnote e) and printed in the
    # parameter's own units, read as SDs; variance = SD^2.
    etae0 ~ 228.01 # Table 2 Baseline IIV = 15.1 ms (SD)
    etaiov_slope_1 ~ 0.000784 # Table 2 Slope BOV (footnote g) = 0.028 ms per ug/L (SD)
    etaiov_slope_2 ~ fixed(0.000784) # same variance as occasion 1
    etaiov_slope_3 ~ fixed(0.000784) # same variance as occasion 1

    addSd_QTcF <- 15.3
    label("Additive residual error on QTcF (ms)") # Table 2 'Residual error, additive (ms)' = 15.3
  })

  model({
    # Occasion indicators (PK sampling days, Table S2).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_lfdepot <- oc1 * etaiov_lfdepot_1 + oc2 * etaiov_lfdepot_2 + oc3 * etaiov_lfdepot_3
    iov_slope <- oc1 * etaiov_slope_1 + oc2 * etaiov_slope_2 + oc3 * etaiov_slope_3

    # Table 2 footnotes a-c.
    age_c <- AGE - 3.35
    cl <- exp(lcl + etalcl) * (WT / 13.3)^cov_wt_cl * (1 + cov_hiv_pos_cl * HIV_POS)
    vc <- exp(lvc) * (WT / 13.3)^cov_wt_vc * (1 + cov_age_vc * age_c)
    ka <- exp(lka)
    fdepot <- exp(lfdepot + iov_lfdepot) * (1 + cov_age_fdepot * age_c)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot

    # Dose in mg, volume in L: mg/L * 1000 = ug/L.
    Cc <- central / vc * 1000

    # Table 2 footnote d: QTcF = Baseline * [1 + theta_age * (age - 3.35)] +
    # Slope * Cp, with additive random effects on the baseline and the slope.
    QTcF <- (e0 + etae0) * (1 + cov_age_e0 * age_c) + (slope + iov_slope) * Cc

    Cc ~ add(addSd) + prop(propSd)
    QTcF ~ add(addSd_QTcF)
  })
}
