Kang_2020_oxygen <- function() {
  description <- paste(
    "Indirect-response (turnover) model of peripheral oxygen saturation",
    "(SpO2, pulse oximetry) driven by the fraction of inspired oxygen (FiO2)",
    "in healthy adult volunteers undergoing a controlled desaturation study",
    "(Kang 2020). The exposure is 'processed FiO2' = 100 - FiO2 (%), which",
    "inhibits the zero-order production of SpO2 through a sigmoidal Imax",
    "function (Imax 0.802, IC50 85.3% processed FiO2, i.e. FiO2 14.7%, Hill",
    "27.3); first-order loss kout = 0.942 1/min and baseline SpO2 fixed at",
    "100%. Log-normal IIV on kout, Imax, IC50 and Hill; additive residual",
    "error. No covariates were retained. FiO2 enters as a time-varying",
    "covariate; there are no dosing events."
  )
  reference <- paste(
    "Kang BJ, Kim M, Bang JY, Lee EK, Choi BM, Noh GJ. Quantitative analysis",
    "of the effect of fraction of inspired oxygen on peripheral oxygen",
    "saturation in healthy volunteers. J Dent Anesth Pain Med.",
    "2020;20(2):73-81. doi:10.17245/jdapm.2020.20.2.73"
  )
  vignette <- "Kang_2020_oxygen"
  units <- list(time = "min", dosing = "none", concentration = "%")

  compartmentData <- list(
    spo2 = list(
      analyte = "peripheral oxygen saturation (pulse oximetry)",
      units = "%",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    FIO2 = list(
      description = "Fraction of inspired oxygen",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying; recorded every 10 s by the anaesthesia monitor and",
        "sampled every 20 s for the analysis (Methods 2). The NONMEM data",
        "column CP holds 'processed FiO2' = 100 - FiO2 (%) (Methods 3 and",
        "Appendix $INPUT); this model takes the raw FiO2 and forms",
        "100 - FIO2 in model(). Room air is about 21%; the hypoxic rounds",
        "ran at roughly 8-15% and recovery at up to 100% (Figure 1)."
      ),
      source_name = "CP (as 100 - FiO2)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened (Methods 3) but not retained: 'No significant covariates for the pharmacodynamic parameters were observed' (Results)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Screened as SEX (1 = male, 0 = female; Methods 3 and Appendix $INPUT); not retained."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "African",
      notes = "Screened as RACE (1 = Asian, 0 = African; Methods 3 and Appendix $INPUT); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 2L,
    age_range = "mean 23.7 (SD 4.2) years; inclusion 20-50 years",
    weight_range = "mean 66.9 (SD 10.8) kg",
    height_range = "mean 173.1 (SD 7.7) cm",
    sex_female_pct = 25,
    race_ethnicity = c(Asian = 90, African = 10),
    complexion = "light 2, medium 16, dark 2",
    disease_state = "Healthy volunteers (no respiratory or cardiovascular disease, non-smokers, BMI < 35 kg/m^2)",
    dose_range = paste(
      "Hypoxic gas mixture (medical air, oxygen, nitrogen, carbon dioxide)",
      "titrated to arterial saturation plateaus over 70-100%; two rounds of",
      "hypoxia separated by room air."
    ),
    regions = "South Korea (Asan Medical Center, Seoul)",
    notes = paste(
      "Retrospective analysis of two controlled desaturation (pulse-oximeter",
      "accuracy) studies (IRB 2014-1194 and 2016-0069). 24 volunteers",
      "enrolled, 4 excluded for FiO2 file-storage errors; 2899 SpO2",
      "observations (Results; Table 1)."
    )
  )

  ini({
    lkout <- log(0.942); label("Fractional turnover rate constant of SpO2 kout (1/min)") # Table 2 'kout (1/min)' = 0.942 (RSE 8.6%)
    lrbase <- fixed(log(100)); label("Baseline SpO2 (%)") # Table 2 'SpO2_baseline' = 100 (-); Methods 3 'set to 100'; Appendix '100 FIX; BRSPO'
    limax <- log(0.802); label("Maximum fractional inhibition of SpO2 production Imax (fraction)") # Table 2 'Imax' = 0.802 (RSE 4.2%)
    lic50 <- log(85.3); label("Processed FiO2 (100 - FiO2) at half-maximal inhibition IC50 (%)") # Table 2 'IC50 (%)' = 85.3 (RSE 3.0%)
    lhill <- log(27.3); label("Hill coefficient of the processed-FiO2 inhibition (unitless)") # Table 2 'gamma' = 27.3 (RSE 13.0%)

    # Table 2 CV (%) column, log-normal IIV (footnote); omega^2 = log(1 + CV^2).
    # Appendix $OMEGA has 0 FIX on baseline SpO2, so it carries no eta.
    etalkout ~ 0.2073 # Table 2 kout CV 48.0%; log(1 + 0.480^2)
    etalimax ~ 0.2289 # Table 2 Imax CV 50.8%; log(1 + 0.508^2)
    etalic50 ~ 0.1804 # Table 2 IC50 CV 44.5%; log(1 + 0.445^2)
    etalhill ~ 0.0830 # Table 2 gamma CV 29.4%; log(1 + 0.294^2)

    # Table 2 row 'sigma' = 32.8 (RSE 0.2%) is the NONMEM $SIGMA variance
    # (Appendix: W = 1, Y = IPRED + W*EPS(1), $SIGMA 40); SD = sqrt(32.8).
    addSd <- 5.727; label("Additive residual error of SpO2 (%)") # Table 2 'sigma' = 32.8 as variance; sqrt(32.8) = 5.727
  })

  model({
    kout <- exp(lkout + etalkout)
    rbase <- exp(lrbase)
    imax <- exp(limax + etalimax)
    ic50 <- exp(lic50 + etalic50)
    hill <- exp(lhill + etalhill)
    kin <- kout * rbase # Appendix $PK 'KIN = KOUT*BRSPO'

    # Processed FiO2 (Methods 3): the inhibitory 'concentration' rises as FiO2 falls.
    pfio2 <- 100 - FIO2
    # Sigmoidal inhibition of production (Equation 4; Appendix $DES), written as
    # a ratio so the Hill power (about 27) does not overflow.
    ratio_ic50 <- (pfio2 / ic50)^hill
    inh <- 1 - imax * ratio_ic50 / (1 + ratio_ic50)

    spo2(0) <- rbase # Appendix $PK 'IF(A_0FLG.EQ.1) A_0(1)=BRSPO'
    d/dt(spo2) <- kin * inh - kout * spo2 # Equation 1; Appendix $DES

    spo2 ~ add(addSd)
  })
}
