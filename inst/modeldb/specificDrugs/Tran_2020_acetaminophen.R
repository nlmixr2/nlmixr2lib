Tran_2020_acetaminophen <- function() {
  description <- "One-compartment oral population PK model for acetaminophen in healthy Korean men given acetaminophen alone or with the herbal medicine Galgeuntang (Tran 2020). Absorption is two sequential first-order processes, a fast rate up to a switch time after each dose and a slow rate after it; elimination is first-order. The ephedrine dose of the co-administered Galgeuntang (the only Galgeuntang component quantifiable in plasma) enters as a linear covariate that increases V/F and the fast absorption rate and decreases the slow absorption rate."
  reference <- "Tran QT, Park SJ, Back HM, Ngo LT, Cao DT, Nguyen HV, Jung S, Chae JW, Park YC, Yun HY. Clinical Evaluation of Acetaminophen-Galgeuntang Interaction Based on Population Approaches. Pharmaceutics. 2020;12(12):1182. doi:10.3390/pharmaceutics12121182"
  vignette <- "Tran_2020_acetaminophen"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "acetaminophen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "acetaminophen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    DOSE_EPHEDRINE_MG = list(
      description = "Ephedrine dose co-administered with acetaminophen, as the ephedrine content of the Galgeuntang taken with the acetaminophen dose",
      units = "mg",
      type = "continuous",
      reference_category = "0 mg (acetaminophen alone)",
      notes = "Tran 2020 equations 3-5 enter 'DOSE_EPD' linearly on V/F, ka-fast and ka-slow. The paper does not print the units of DOSE_EPD. The Discussion's with-Galgeuntang values (V/F 84.6 L, ka-fast 7.60 /h, ka-slow 0.0901 /h) each back-solve from Table 5 to DOSE_EPD = 0.315, i.e. the 31.5 mg ephedrine in 12 Galgeuntang tablets (Table 1: 2.63 mg per tablet) divided by 100. model() therefore uses DOSE_EPHEDRINE_MG / 100. Only two values occur in the data (0 and about 31.5 mg), so the linear dose dependence is the authors' assumption rather than an observation; ka_late becomes negative above about 43.9 mg ephedrine (16-17 tablets), outside the studied dose.",
      source_name = "DOSE_EPD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "20-45 years (inclusion criterion; Supplementary Table S1)",
    weight_range = ">= 55 kg and within 20% of ideal body weight (inclusion criterion; Supplementary Table S1)",
    sex_female_pct = 0,
    race_ethnicity = "Korean (single-centre study in Daejeon, Republic of Korea)",
    disease_state = "Healthy volunteers",
    dose_range = "Single oral acetaminophen 1000 mg (2 x 500 mg Tylenol tablets) alone (period 1) and with 12 Galgeuntang 640 mg tablets (7680 mg; 31.5 mg ephedrine) (period 2), after an overnight fast",
    regions = "Republic of Korea",
    notes = "Open-label, three-treatment, three-period, one-sequence trial with a 7 +/- 1 day washout (Section 2.3). Period 3 gave Galgeuntang alone and contributes no acetaminophen data. Eleven of twelve subjects completed period 2 (Table 2). Demographic summaries beyond the inclusion criteria are not reported. Acetaminophen assayed by HPLC-MS/MS, linear range 50-10,000 ng/mL. NONMEM 7.4.1, FOCE with interaction."
  )

  ini({
    # Table 5, final covariate model ('Final Model Estimate' column).
    lcl <- log(22.5); label("Apparent clearance CL/F (L/h)")                 # Table 5: CL/F = 22.5 L/h (RSE 5.60%)
    lvc <- log(16.3); label("Apparent volume V/F without ephedrine (L)")     # Table 5: V/F = 16.3 L (RSE 57.3%)

    # Sequential two-phase absorption (Section 3.2.1 and Figure 3; Discussion:
    # 'f1 is quickly absorbed into SC with rapid absorption rate (ka-fast), and
    # after the amount of time (MTIME), f2 enters SC with lower absorption rate
    # (ka-slow)'). No fraction parameter is estimated: a single depot is
    # emptied at ka-fast until MTIME and at ka-slow afterwards.
    lka_early <- log(0.970); label("Fast absorption rate constant ka-fast, before the switch time, without ephedrine (1/h)") # Table 5: Ka-fast = 0.970 1/h (RSE 53.4%)
    lka_late  <- log(0.320); label("Slow absorption rate constant ka-slow, after the switch time, without ephedrine (1/h)")  # Table 5: Ka-slow = 0.320 1/h (RSE 9.50%)
    tkacut    <- 0.294;      label("Time after dose at which absorption switches from ka-fast to ka-slow, MTIME (h)")       # Table 5: MTIME = 0.294 h (RSE 18.1%)

    # Linear ephedrine-dose effects (equations 3-5), per DOSE_EPD unit
    # (= 100 mg ephedrine; see covariateData notes).
    e_dose_ephedrine_vc       <- 13.3; label("Linear effect of ephedrine dose on V/F, per 100 mg ephedrine (unitless)")                   # Table 5: COV V/F = 13.3 (RSE 75.0%)
    e_dose_ephedrine_ka_early <- 21.7; label("Linear effect of ephedrine dose on ka-fast, per 100 mg ephedrine (unitless)")               # Table 5: COV Ka-fast = 21.7 (RSE 95.9%)
    e_dose_ephedrine_ka_late  <- 2.28; label("Linear decrease of ka-slow with ephedrine dose, subtracted, per 100 mg ephedrine (unitless)") # Table 5: COV Ka-slow = 2.28 (RSE 11.2%)

    # IIV, exponential (equation 1). Table 5 reports omega as %CV; converted
    # with omega^2 = log(1 + CV^2). IIV on V/F and ka-slow fell to 0% once the
    # ephedrine covariate was added (Section 3.2.2) and is absent.
    etalcl       ~ 0.03846  # Table 5: omega CL/F = 19.8% CV -> log(1 + 0.198^2) = 0.03846
    etalka_early ~ 0.10512  # Table 5: omega Ka-fast = 33.3% CV -> log(1 + 0.333^2) = 0.10512

    # Proportional residual error (equation 2).
    propSd <- 0.196; label("Proportional residual error (fraction)") # Table 5: Prop.RE = 0.196 (RSE 2.70%)
  })

  model({
    # Ephedrine dose on the paper's DOSE_EPD scale (100 mg units).
    dose_epd <- DOSE_EPHEDRINE_MG / 100

    cl <- exp(lcl + etalcl)
    vc <- exp(lvc) * (1 + e_dose_ephedrine_vc * dose_epd)                        # equation 3
    ka_early <- exp(lka_early + etalka_early) * (1 + e_dose_ephedrine_ka_early * dose_epd) # equation 4
    ka_late <- exp(lka_late) * (1 - e_dose_ephedrine_ka_late * dose_epd)        # equation 5

    # The switch is measured from each dose, so every administration starts
    # with the fast phase.
    ka <- ka_early
    if (tad(depot) >= tkacut) ka <- ka_late

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 for ng/mL as reported in the paper.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
