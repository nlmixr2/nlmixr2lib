Ogasawara_2021_lisocabtageneMaraleucel <- function() {
  description <- "Population cellular kinetic model of lisocabtagene maraleucel (liso-cel) transgene levels in adults with relapsed/refractory large B-cell lymphoma (Ogasawara 2021). Closed-form piecewise model with lag, base-2 exponential growth, and biexponential decay phases."
  reference <- paste(
    "Ogasawara K, Dodds M, Mack T, Lymp J, Dell'Aringa J, Smith J.",
    "Population Cellular Kinetics of Lisocabtagene Maraleucel, an Autologous",
    "CD19-Directed Chimeric Antigen Receptor T-Cell Product, in Patients with",
    "Relapsed/Refractory Large B-Cell Lymphoma. Clin Pharmacokinet.",
    "2021;60(12):1621-1633. doi:10.1007/s40262-021-01039-5.",
    "Correction (corresponding author affiliation only): Clin Pharmacokinet.",
    "2021;60(12):1635. doi:10.1007/s40262-021-01055-5.",
    sep = " "
  )
  vignette <- "Ogasawara_2021_lisocabtageneMaraleucel"
  units <- list(
    time = "day",
    dosing = "10^6 CAR+ T cells",
    concentration = "copies/ug"
  )

  covariateData <- list(
    AGE = list(
      description = "Baseline patient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline. Centered at the study median of 63 years (range 18-86 years; Table 1) with linear multiplicative effects on Cmax and Tdbl (Eq. 2, Table 2). Extrapolating above 93.3 years yields non-positive Cmax under the linear formulation.",
      source_name = "Age"
    ),
    TUMSZ = list(
      description = "Baseline tumor burden: sum of the product of perpendicular diameters (SPD) per Independent Review Committee (IRC) before lymphodepleting chemotherapy",
      units = "mm^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline. Table 1 reports SPD in cm^2 (median 22.5, range 0.8-419 cm^2), converted here to the canonical TUMSZ unit mm^2 (median 2250, range 80-41900 mm^2). Enters HLalpha as a linear effect on the natural-log scale, 1 + 0.187 * (log(TUMSZ) - log(2250)), which is invariant to unit conversion because log(TUMSZ / 2250) equals log(SPD_cm2 / 22.5).",
      source_name = "SPD (per IRC) before LDC"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase before lymphodepleting chemotherapy",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed at baseline. Centered on the study median of 269 U/L (range 112-11900 U/L; Table 1) on the natural-log scale: 1 + 0.294 * (log(LDH) - log(269)) on Tlag (Eq. 2, Table 2).",
      source_name = "LDH before LDC"
    ),
    CONMED_TOCILIZUMAB_OR_STEROID = list(
      description = "Tocilizumab and/or systemic corticosteroid use for cytokine release syndrome (CRS) and/or neurological event (NE) treatment",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (neither tocilizumab nor corticosteroids)",
      notes = "Time-fixed per subject. 1 = received tocilizumab, corticosteroids, or both (73/261 = 28%); 0 = received neither (188/261 = 72%; Table 1). Multiplicative effects (1 + theta) on Cmax, HLalpha, and Tlag (Eq. 3, Table 2).",
      source_name = "Toci|CS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 261L,
    n_studies = 1L,
    n_observations = 2524L,
    age_range = "18-86 years",
    age_median = "63 years",
    weight_range = "40.1-182 kg",
    weight_median = "76.1 kg",
    sex_female_pct = 36,
    race_ethnicity = c(
      White = 86,
      Black = 5,
      Asian = 4,
      Other = 1,
      Multiple = 0.4,
      Unknown = 4
    ),
    disease_state = "Relapsed/refractory large B-cell lymphoma (LBCL): DLBCL NOS 52%, DLBCL transformed from FL 23%, DLBCL transformed from other iNHL 6%, HGBCL 13%, PMBCL 6%, FL grade 3B 1%",
    dose_range = "Single IV infusion targeting 50, 100, or 150 x 10^6 CAR+ T cells (actual total administered dose median 91.1, range 43.9-156 x 10^6 cells; 17% DL1, 67% DL2, 16% DL3)",
    studies = "TRANSCEND NHL 001 (NCT02631044)",
    notes = "Table 1 baseline demographics (N = 261, 2524 post-infusion WPRE qPCR transgene observations in copies/ug genomic DNA; 394 [16%] below LOD of 5 copies/reaction flagged missing). Ethnicity: Hispanic/Latino 10%, Non-Hispanic/Latino 87%, Unknown 3%. Baseline medians (ranges): BMI 25.6 (16.8-51.6) kg/m^2, CrCL 92.2 (24.7-351) mL/min, AST 22 (9-133) U/L, ALT 17 (3-157) U/L, LDH before LDC 269 (112-11900) U/L, SPD per IRC before LDC 22.5 (0.8-419) cm^2 (2250 [80-41900] mm^2), CRP 27.3 (0.25-2160) mg/L. Tocilizumab and/or corticosteroids for CRS/NE: 73 (28%). Screened covariates not retained in the final model: body weight, BMI, sex, race, ethnicity, CrCL, AST, ALT, LVEF, CRP, LBCL subtype, secondary CNS lymphoma, ECOG PS, prior lines of systemic therapy, prior response status, prior chemotherapy response status, prior HSCT, administered liso-cel dose, and bridging therapy."
  )

  paper_specific_parameters <- c("ltgrowth")

  ini({
    # Structural cellular kinetic parameters (Table 2, importance sampling estimates)
    ltlag <- log(3.27); label("Lag phase duration (day)") # Table 2 'Tlag, days' = 3.27 (RSE 10.8%, 95% CI 2.71-3.97)
    ltgrowth <- log(6.02); label("Growth phase duration (day)") # Table 2 'Tgro, days' = 6.02 (RSE 5.6%, 95% CI 5.27-6.53)
    lcmax <- log(23600); label("Maximum liso-cel transgene level (copies/ug)") # Table 2 'Cmax, copies/ug' = 23,600 (RSE 10.4%, 95% CI 18,900-29,900)
    ltdoubling <- log(0.755); label("Doubling time during growth phase (day)") # Table 2 'Tdbl, days' = 0.755 (RSE 5.3%, 95% CI 0.667-0.821)
    lf_peak_persistent <- log(0.00659); label("Fraction of Cmax appearing in the terminal beta phase (fraction)") # Table 2 'Fbeta, fraction' = 0.00659 (RSE 12.1%, 95% CI 0.00529-0.00820)
    lthalf_alpha <- log(5.00); label("Initial alpha-phase decline half-life (day)") # Table 2 'HLalpha, days' = 5.00 (RSE 9.1%, 95% CI 4.15-5.90)
    lthalf_beta <- log(352); label("Terminal beta-phase half-life (day)") # Table 2 'HLbeta, days' = 352 (RSE 23.0%, 95% CI 241-647)

    # Covariate effects (Table 2, bottom panel; Eqs. 2-3)
    cov_age_cmax <- -0.0330; label("Linear fractional change in Cmax per year of age relative to 63 years (1/year)") # Table 2 'Cmax~Age' = -0.0330 (RSE 14.4%, 95% CI -0.0401 to -0.0201)
    cov_conmed_tocilizumab_or_steroid_cmax <- 0.670; label("Fractional change in Cmax with tocilizumab and/or corticosteroid use for CRS/NE (unitless)") # Table 2 'Cmax~Toci|CS' = 0.670 (RSE 43.1%, 95% CI 0.172-1.42)
    cov_tumsz_thalf_alpha <- 0.187; label("Linear fractional change in HLalpha per unit natural-log SPD relative to log(2250 mm^2) (unitless)") # Table 2 'HLalpha~SPD' = 0.187 (RSE 19.0%, 95% CI 0.108-0.256)
    cov_conmed_tocilizumab_or_steroid_thalf_alpha <- 1.31; label("Fractional change in HLalpha with tocilizumab and/or corticosteroid use for CRS/NE (unitless)") # Table 2 'HLalpha~Toci|CS' = 1.31 (RSE 26.5%, 95% CI 0.744-2.25)
    cov_age_tdoubling <- 0.00660; label("Linear fractional change in Tdbl per year of age relative to 63 years (1/year)") # Table 2 'Tdbl~Age' = 0.00660 (RSE 27.3%, 95% CI 0.00308-0.00968)
    cov_ldh_tlag <- 0.294; label("Linear fractional change in Tlag per unit natural-log LDH relative to log(269 U/L) (unitless)") # Table 2 'Tlag~LDH' = 0.294 (RSE 29.8%, 95% CI 0.137-0.499)
    cov_conmed_tocilizumab_or_steroid_tlag <- -0.384; label("Fractional change in Tlag with tocilizumab and/or corticosteroid use for CRS/NE (unitless)") # Table 2 'Tlag~Toci|CS' = -0.384 (RSE 18.5%, 95% CI -0.502 to -0.199)

    # Between-subject variability (Table 2; diagonal OMEGA matrix).
    # Reported BSV values are 100*sqrt(omega^2), verified against Figure 4 simulated percentiles.
    etaltlag ~ 0.442225 # Table 2 'Tlag' BSV = 66.5% (RSE 13.5%, 95% CI 49.7-79.6%); 0.665^2
    etalcmax ~ 0.837225 # Table 2 'Cmax' BSV = 91.5% (RSE 6.9%, 95% CI 78.4-105%); 0.915^2
    etaltdoubling ~ 0.0441 # Table 2 'Tdbl' BSV = 21.0% (RSE 13.6%, 95% CI 14.6-26.4%); 0.210^2
    etalthalf_alpha ~ 0.954529 # Table 2 'HLalpha' BSV = 97.7% (RSE 7.2%, 95% CI 83.9-114%); 0.977^2

    # Residual unexplained variability (Table 2; additive on natural-log scale)
    expSd <- 0.915; label("Additive residual SD on the natural-log scale (unitless)") # Table 2 'RUV, %' = 91.5% (RSE 3.0%, 95% CI 86.2-97.9%)
  })

  model({
    # Individual parameters (Eqs. 1-3, Table 2)
    tlag <- exp(ltlag + etaltlag) *
      (1 + cov_ldh_tlag * (log(LDH) - log(269))) *
      (1 + cov_conmed_tocilizumab_or_steroid_tlag * CONMED_TOCILIZUMAB_OR_STEROID)
    tgrowth <- exp(ltgrowth)
    cmax <- exp(lcmax + etalcmax) *
      (1 + cov_age_cmax * (AGE - 63)) *
      (1 + cov_conmed_tocilizumab_or_steroid_cmax * CONMED_TOCILIZUMAB_OR_STEROID)
    tdoubling <- exp(ltdoubling + etaltdoubling) *
      (1 + cov_age_tdoubling * (AGE - 63))
    f_peak_persistent <- exp(lf_peak_persistent)
    thalf_alpha <- exp(lthalf_alpha + etalthalf_alpha) *
      (1 + cov_tumsz_thalf_alpha * (log(TUMSZ) - log(2250))) *
      (1 + cov_conmed_tocilizumab_or_steroid_thalf_alpha * CONMED_TOCILIZUMAB_OR_STEROID)
    thalf_beta <- exp(lthalf_beta)

    # Derived timing and initial transgene level (Eq. 4, Fig. 1)
    tmax_ck <- tlag + tgrowth
    c0 <- cmax / (2^(tgrowth / tdoubling))

    # Piecewise cellular kinetics (Eqs. 4-6, Fig. 1):
    # lag phase (0 <= t < Tlag), base-2 exponential growth (Tlag <= t < Tmax),
    # and biexponential decay (t >= Tmax)
    if (t < tlag) {
      Cc <- c0
    } else if (t < tmax_ck) {
      Cc <- c0 * 2^((t - tlag) / tdoubling)
    } else {
      Cc <- cmax *
        ((1 - f_peak_persistent) * 2^(-(t - tmax_ck) / thalf_alpha) +
          f_peak_persistent * 2^(-(t - tmax_ck) / thalf_beta))
    }

    Cc ~ lnorm(expSd)
  })
}
