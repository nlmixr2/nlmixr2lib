Church_2014_umeclidinium_fev1 <- function() {
  description <- paste(
    "Population Emax dose-response model for day-8 trough forced expiratory",
    "volume in 1 s (FEV1) after 7 days of inhaled umeclidinium (ELLIPTA) in",
    "patients with COPD (Church 2014, GSK AC4115321 / NCT01372410, a",
    "three-period incomplete-block cross-over study). A landmark (static,",
    "time-independent) model: the response is driven by the total daily dose",
    "rather than by a plasma concentration and the model carries no ODE state.",
    "The zero-dose (placebo) trough FEV1 is log-normal with an exponential",
    "effect of the patient's mean baseline FEV1, and the drug effect is an",
    "Emax term in total daily dose with a proportional individual shift on",
    "Emax and log-normal inter-individual variability on ED50."
  )

  reference <- paste(
    "Church A, Beerahee M, Brooks J, Mehta R, Shah P. Dose response of",
    "umeclidinium administered once or twice daily in patients with COPD: a",
    "randomised cross-over study. BMC Pulm Med. 2014;14:2.",
    "doi:10.1186/1471-2466-14-2. PMID 24393134; PMCID PMC4029330."
  )

  vignette <- "Church_2014_umeclidinium"

  units <- list(
    time = "day (placeholder; this is a day-8 landmark dose-response and carries no time dimension)",
    dosing = "ug/day (total daily umeclidinium dose supplied as the DOSE_UMECLIDINIUM_UGD covariate; the model consumes no rxode2 dose events)",
    concentration = "L (day-8 trough FEV1, a lung volume rather than a drug concentration)"
  )

  covariateData <- list(
    DOSE_UMECLIDINIUM_UGD = list(
      description = "Total daily inhaled umeclidinium dose",
      units = "ug/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The 'Dose' regressor of the Emax term (Additional file 2 equation).",
        "Set to 0 for placebo. Once-daily arms 15.6, 31.25, 62.5 and 125 ug",
        "give 15.6, 31.25, 62.5 and 125 ug/day; twice-daily arms 15.6 and",
        "31.25 ug give 31.25 and 62.5 ug/day. The fractional change in",
        "potency for the twice-daily regimen, Theta(BID), is not in the final",
        "parameter table (Additional file 1, Table S1), and the Discussion",
        "states that 'the model-based analysis did not find dose regimen (QD",
        "versus BID) to be an important factor influencing dose response', so",
        "both regimens share one total-daily-dose axis here."
      ),
      source_name = "Dose (Additional file 2); 'ED50 (C50 - mcg)' axis of Figure 2 and Table S1"
    ),
    FEV1_BL = list(
      description = "Patient's mean baseline FEV1 across treatment periods",
      units = "L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The mean of the per-period baseline FEV1 values, each period's",
        "baseline being the mean of the FEV1 values 30 and 5 minutes before",
        "the Day 1 morning dose (Table 1 footnote and Methods). Table 1",
        "reports 1.408 +/- 0.5282 L (mean +/- SD, n = 163). Enters the",
        "zero-dose trough FEV1 as exp(beta * (FEV1_BL - 1.4)); neither the",
        "functional form nor the centring value is printed in the source, and",
        "the choice is explained in the ini() block and the vignette.",
        "Named FEV1_BL rather than the bare FEV1 covariate canonical because",
        "the model also OUTPUTS FEV1."
      ),
      source_name = "beta-FEV1 MB-S0 (Table S1); 'Mean baseline FEV1 (L)' (Table 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 163L,
    n_studies = 1L,
    age_range = "40-80 years (inclusion criterion)",
    age_mean_sd = "59.5 +/- 9.21 years",
    weight_mean_sd = "79.55 +/- 17.539 kg",
    height_mean_sd = "170.2 +/- 9.20 cm",
    bmi_mean_sd = "27.36 +/- 5.115 kg/m2",
    sex_female_pct = 52,
    race_ethnicity = c(
      White = 89,
      `African American/African heritage` = 10,
      `African American/African heritage and White` = 0.6,
      `American Indian or Alaskan native` = 0.6
    ),
    disease_state = paste(
      "COPD (ATS/ERS definition); current or former smokers with at least",
      "10 pack-years; post-salbutamol FEV1/FVC below 0.70 and post-salbutamol",
      "FEV1 35-70% of predicted. Pre-salbutamol FEV1 1.429 +/- 0.5179 L",
      "(47.0% predicted); mean baseline FEV1 1.408 +/- 0.5282 L"
    ),
    dose_range = paste(
      "Umeclidinium 15.6, 31.25, 62.5 and 125 ug once daily and 15.6 and",
      "31.25 ug twice daily for 7 days via ELLIPTA, plus placebo and",
      "open-label tiotropium 18 ug once daily (tiotropium not modelled)"
    ),
    regimens = "Inhaled dry powder, once or twice daily for 7 days in each of three treatment periods",
    regions = "United States (15 centres)",
    notes = paste(
      "Randomised, double-blind, placebo-controlled, three-period",
      "incomplete-block cross-over study (each patient received three of",
      "eight treatments; 10-14 day washouts), 25 July - 27 October 2011.",
      "Demographics are for the mITT population (Table 1). The dose-response",
      "model was fitted in NONMEM to day-8 trough FEV1 (mean of the 23 h and",
      "24 h post-dose values after the Day 7 morning dose) and included",
      "inter-occasion variability in baseline FEV1 across treatment periods",
      "(Additional file 2), whose magnitude is not reported."
    )
  )

  ini({
    # ================================================================
    # Additional file 2 equation (an image in the docx supplement):
    #
    #   FEV1_ij = E0 * exp(eta1_j)
    #             + Emax * Dose_ij / (Dose_ij + ED50 * Theta(BID))
    #               * (1 + eta2_j) + eps_ij
    #
    # 'The Emax model was parameterised with a log normal distribution
    # for parameters E0, Emax and ED50'; 'eta1 is a proportional
    # individual baseline (placebo) shift and eta2 is a proportional
    # individual drug response shift'. Final estimates: Additional
    # file 1, Table S1 (Day 8 dataset, mITT). Its 95% CIs are
    # 'estimate +/- 1.96 * SE' on the reported (linear) scale.
    # ================================================================
    le0 <- log(1.24)
    label("Zero-dose (placebo) day-8 trough FEV1 at a mean baseline FEV1 of 1.4 L, S0 (L)") # Table S1, row 'S0 (L) placebo' = 1.24 (95% CI 1.21-1.27, RSE 1%)

    # Table S1 'beta-FEV1 MB-S0' = 0.691 (p < 1e-10, Wald test). The
    # source prints the coefficient but not the equation it enters.
    # Read as the NONMEM MU-referenced linear-in-log form
    # S0_i = S0 * exp(beta * (MB - ref)) * exp(eta1), because:
    #  (i) S0 is stated to be log-normal, which is the parameterisation
    #      that form belongs to;
    #  (ii) the supplement's observed-vs-PRED plot (Additional file 3,
    #      Figure S1) has PRED spanning about 0.75-3.5 L, as wide as the
    #      observations, and PRED above the observations at the top of
    #      the range. A linear (slope 0.691 L/L) or power (exponent
    #      0.691) covariate would compress PRED towards the centre and
    #      put it BELOW the observations at the top;
    #  (iii) with ref = 1.4 L and a log-normal baseline distribution of
    #      1.408 +/- 0.528 L (Table 1), the implied population-mean
    #      placebo trough is 1.42 L, matching the Day 7 placebo LS mean
    #      trough of 1.401 L (Table 4); the power and linear readings
    #      give 1.30 and 1.25-1.32 L.
    # The centring value is not printed; 1.4 L is the Table 1 mean of
    # the mean baseline FEV1 (1.408 L), rounded.
    cov_fev1_bl_e0 <- 0.691
    label("Exponential effect of mean baseline FEV1 on the zero-dose trough FEV1, per L above 1.4 L (1/L)") # Table S1, row 'beta-FEV1 MB-S0' = 0.691 (95% CI 0.65-0.73, RSE 3%)

    # Emax is kept on its natural scale because its individual shift
    # enters additively-proportionally, Emax * (1 + eta2), not as exp(eta).
    emax <- 0.185
    label("Maximum increase in day-8 trough FEV1 above placebo, Emax (L)") # Table S1, row 'Emax (L)' = 0.185 (95% CI 0.154-0.216, RSE 9%); Figure 2a inset; Results 'predicted Emax was 0.185 L'

    led50 <- log(37.4)
    label("Total daily dose giving half of Emax, ED50 (ug/day)") # Table S1, row 'ED50 (C50 - mcg)' = 37.4 (95% CI 17.8-57.0, RSE 28%); Figure 2a inset; Abstract 'ED50 of UMEC was 37 ug'

    # ================================================================
    # Inter-individual variability (Table S1, reported as percentages;
    # the third column is the %RSE of the variance estimate).
    #  - S0: exp(eta) in the equation -> omega^2 = log(1 + CV^2).
    #  - Emax: (1 + eta2) in the equation -> eta2 is the fractional
    #    shift itself, so omega = 0.47 and omega^2 = 0.47^2.
    #  - ED50: listed in Table S1 although the equation omits it; the
    #    text states ED50 is log-normal -> omega^2 = log(1 + CV^2).
    # Covariances are not reported; the etas are independent
    # ('assumed to be independent multivariate normally distributed').
    # The inter-occasion variability in baseline FEV1 that Additional
    # file 2 says was included is not reported and is not encoded.
    # ================================================================
    etale0 ~ 0.10942 # Table S1 'eta S0' 34% (RSE 9) -> log(1 + 0.34^2)
    etaemax ~ 0.2209 # Table S1 'eta Emax' 47% (RSE 40) -> 0.47^2, eta enters as (1 + eta)
    etaled50 ~ 0.22314 # Table S1 'eta ED50' 50% (RSE 54) -> log(1 + 0.50^2)

    # Table S1, row 'Residual (eps)' = 'Proportional 33%' (RSE 5). The
    # equation writes an additive eps and the text mentions 'a
    # combination of exponential and additive error', but the final
    # table names a single proportional term, which is what is encoded.
    propSd_FEV1 <- 0.33
    label("Proportional residual SD on day-8 trough FEV1 (fraction)") # Table S1, row 'Residual (eps)' = 'Proportional 33%' (RSE 5)
  })

  model({
    # Zero-dose (placebo) trough FEV1 of the individual (Table S1 S0 and
    # beta; Additional file 2 E0 * exp(eta1)).
    e0 <- exp(le0 + cov_fev1_bl_e0 * (FEV1_BL - 1.4) + etale0)

    # Drug response with the proportional individual shift (1 + eta2)
    # of Additional file 2, and log-normal ED50 (Table S1).
    emax_ind <- emax * (1 + etaemax)
    ed50 <- exp(led50 + etaled50)

    # Additional file 2 equation with Theta(BID) = 1 (not retained in
    # the final model; see covariateData).
    FEV1 <- e0 + emax_ind * DOSE_UMECLIDINIUM_UGD / (DOSE_UMECLIDINIUM_UGD + ed50)

    FEV1 ~ prop(propSd_FEV1)
  })
}
