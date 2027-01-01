Budiansah_2026_lu177psma617 <- function() {
  description <- paste(
    "Nonlinear mixed-effects sum-of-exponentials fit function for the renal",
    "time-activity curve of the PSMA-targeted radioligand [177Lu]Lu-PSMA-617",
    "in men with low-volume metastatic hormone-sensitive prostate cancer, fitted",
    "to SPECT/CT kidney activity over two treatment cycles (~3 and ~6 GBq). The",
    "output is the percentage of injected activity in one kidney: three",
    "biological exponentials plus a one-minute blood-circulation uptake term,",
    "each also decaying at the physical rate of 177Lu, so that the curve starts",
    "at zero at injection. The model is algebraic in the time since the current",
    "cycle's injection (T_LASTDOSE). A random effect combining inter-individual",
    "and inter-cycle variability (one independent eta per cycle) sits on A1, A2,",
    "lambda2 and lambda3, a left/right kidney random effect on A2, and the",
    "proportional residual error is estimated separately for each cycle. One",
    "simulated subject is one kidney.",
    sep = " "
  )
  reference <- paste(
    "Budiansah I, Peters SMB, Prive BM, Nagarajah J, Konijnenberg MW,",
    "Glatting G, Hardiansyah D. Single-time-point renal dosimetry for",
    "[177Lu]Lu-PSMA-617: incorporating multi-cycle population data using",
    "nonlinear mixed-effects models. Med Phys. 2026. doi:10.1002/mp.70736",
    sep = " "
  )
  vignette <- "Budiansah_2026_lu177psma617"
  units <- list(
    time = "h",
    dosing = paste(
      "(none; dose-normalised fit function of time since injection, supplied",
      "as the T_LASTDOSE covariate)"
    ),
    concentration = "% of injected activity (decay-included, one kidney)"
  )

  covariateData <- list(
    T_LASTDOSE = list(
      description = "Time since the [177Lu]Lu-PSMA-617 injection of the current treatment cycle",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The fit function f(t) of Budiansah 2026 Eq. 1 is a function of time",
        "after injection alone; the model carries no dosing records, so the",
        "time since the current cycle's injection is supplied as this",
        "covariate (actual acquisition time; the paper's SPECT/CT time points",
        "were 2.5, 23, 47, 71 and 167 h after injection, mean). It resets to",
        "0 at the second cycle's injection, 8 weeks after the first. The",
        "curve is 0 at T_LASTDOSE = 0 and must not be evaluated at negative",
        "values."
      ),
      source_name = "t (time after injection)"
    ),
    OCC = list(
      description = "Treatment-cycle occasion index (1 = first cycle, 2 = second cycle)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Decomposed inside model() into binary indicators that select the",
        "per-cycle eta of the combined inter-individual / inter-cycle random",
        "effect (kappa_kipq of Eq. 2) and the per-cycle proportional residual",
        "SD (Table 1, eps1 / eps2). Only cycles 1 and 2 were studied; records",
        "with any other OCC value carry neither an eta nor a residual SD."
      ),
      source_name = "cycle q (C1 / C2)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = "Low-volume metastatic hormone-sensitive prostate cancer (mHSPC)",
    dose_range = paste(
      "Two cycles of [177Lu]Lu-PSMA-617 8 weeks apart: 3.1 +/- 0.1 GBq in",
      "cycle 1 and 5.9 +/- 0.4 GBq in cycle 2 (mean +/- SD)"
    ),
    regions = "Netherlands (Radboud university medical center, Nijmegen)",
    n_kidney_cycle_datasets = 40,
    sampling = paste(
      "Three-bed-position quantitative SPECT/CT at five time points per",
      "cycle: 2.5 +/- 0.9, 23 +/- 2, 47 +/- 2, 71 +/- 2 and 167 +/- 2 h after",
      "injection"
    ),
    notes = paste(
      "Prospective study NCT03828838. Left and right kidneys of each patient",
      "were analysed as separate datasets (10 patients x 2 kidneys x 2 cycles",
      "= 40 kidney-cycle datasets; Methods, 'Biokinetic data'). Age, weight",
      "and renal function are not reported in this paper and no covariate",
      "was tested. Fitted in NONMEM 7.6.0."
    )
  )

  paper_specific_parameters <- c("lsoe_a1", "lsoe_a2", "lsoe_a3", "lsoe_lambda1", "lsoe_lambda2", "lsoe_lambda3")

  ini({
    # Fixed effects (Table 1, 'Fixed effects'). The coefficients A1-A3 are in
    # percent of injected activity, the biological rate constants in 1/h.
    lsoe_a1 <- log(2.93); label("Log SOE coefficient A1, percent of injected activity (%)") # Table 1, A1 = 2.93 % (RSE 15%)
    lsoe_a2 <- log(0.94); label("Log SOE coefficient A2, percent of injected activity (%)") # Table 1, A2 = 0.94 % (RSE 10%)
    lsoe_a3 <- log(1.83); label("Log SOE coefficient A3 of the subtracted term, percent of injected activity (%)") # Table 1, A3 = 1.83 % (RSE 22%)
    lsoe_lambda1 <- log(6.64e-2); label("Log biological rate constant lambda1 (1/h)") # Table 1, lambda1 = 6.64e-2 1/h (RSE 7%)
    lsoe_lambda2 <- log(9.30e-3); label("Log biological rate constant lambda2 (1/h)") # Table 1, lambda2 = 9.30e-3 1/h (RSE 4%)
    lsoe_lambda3 <- log(1.09e-1); label("Log biological rate constant lambda3 (1/h)") # Table 1, lambda3 = 1.09e-1 1/h (RSE 11%)

    # Left/right kidney variability (phi_kip of Eq. 2), constant across cycles
    # for a given kidney. Table 1 prints CV; omega^2 = log(CV^2 + 1).
    etalsoe_a2 ~ 0.00995 # Table 1, 'Kidney variability' on A2 = 0.10 CV (RSE 24%): log(0.10^2 + 1)

    # Combined inter-individual / inter-cycle variability (Table 1 footnote:
    # one combined term varying across individuals and cycles), one
    # independent eta per cycle; the second cycle repeats the first cycle's
    # variance. omega^2 = log(CV^2 + 1).
    etaiov_lsoe_a1_1 ~ 0.07548 # Table 1, 'IIV + Inter-cycle variability' on A1 = 0.28 CV (RSE 20%): log(0.28^2 + 1)
    etaiov_lsoe_a1_2 ~ fixed(0.07548) # same variance as cycle 1
    etaiov_lsoe_a2_1 ~ 0.15538 # Table 1, 'IIV + Inter-cycle variability' on A2 = 0.41 CV (RSE 17%): log(0.41^2 + 1)
    etaiov_lsoe_a2_2 ~ fixed(0.15538) # same variance as cycle 1
    etaiov_lsoe_lambda2_1 ~ 0.014297 # Table 1, 'IIV + Inter-cycle variability' on lambda2 = 0.12 CV (RSE 21%): log(0.12^2 + 1)
    etaiov_lsoe_lambda2_2 ~ fixed(0.014297) # same variance as cycle 1
    etaiov_lsoe_lambda3_1 ~ 0.043155 # Table 1, 'IIV + Inter-cycle variability' on lambda3 = 0.21 CV (RSE 41%): log(0.21^2 + 1)
    etaiov_lsoe_lambda3_2 ~ fixed(0.043155) # same variance as cycle 1

    # Proportional residual error, one SD per cycle (Eq. 4; Table 1).
    propSd_kidney_cycle1 <- 4.53e-2; label("Proportional residual SD, first cycle (fraction)") # Table 1, eps1 on the first cycle = 4.53e-2 (RSE 12%)
    propSd_kidney_cycle2 <- 6.44e-2; label("Proportional residual SD, second cycle (fraction)") # Table 1, eps2 on the second cycle = 6.44e-2 (RSE 12%)
  })
  model({
    # Physical decay constant of 177Lu, lambda_phys = ln2 / T1/2 with
    # T1/2 = 6.6443 d (Hardiansyah 2024 Z Med Phys, ref 31 of the paper, the
    # same group's fit-function definitions), converted to 1/h.
    lambda_phys <- log(2) / (6.6443 * 24)
    # Blood-circulation uptake, lambda_bc = ln2 / 1 min (Eq. 1 text), in 1/h.
    lambda_bc <- log(2) * 60

    # Treatment-cycle indicators.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_a1 <- oc1 * etaiov_lsoe_a1_1 + oc2 * etaiov_lsoe_a1_2
    iov_a2 <- oc1 * etaiov_lsoe_a2_1 + oc2 * etaiov_lsoe_a2_2
    iov_lambda2 <- oc1 * etaiov_lsoe_lambda2_1 + oc2 * etaiov_lsoe_lambda2_2
    iov_lambda3 <- oc1 * etaiov_lsoe_lambda3_1 + oc2 * etaiov_lsoe_lambda3_2

    # Individual parameters, theta_k * exp(eta) (Eq. 2).
    soe_a1 <- exp(lsoe_a1 + iov_a1)
    soe_a2 <- exp(lsoe_a2 + etalsoe_a2 + iov_a2)
    soe_a3 <- exp(lsoe_a3)
    soe_lambda1 <- exp(lsoe_lambda1)
    soe_lambda2 <- exp(lsoe_lambda2 + iov_lambda2)
    soe_lambda3 <- exp(lsoe_lambda3 + iov_lambda3)

    # Eq. 1: percent of injected activity in one kidney.
    kidney <- soe_a1 * exp(-(soe_lambda1 + lambda_phys) * T_LASTDOSE) +
      soe_a2 * exp(-(soe_lambda2 + lambda_phys) * T_LASTDOSE) -
      soe_a3 * exp(-(soe_lambda3 + lambda_phys) * T_LASTDOSE) -
      (soe_a1 + soe_a2 - soe_a3) * exp(-(lambda_bc + lambda_phys) * T_LASTDOSE)

    # Time-integrated activity coefficient of the current cycle (h), the
    # integral of Eq. 1 from 0 to infinity divided by 100 (percent to
    # fraction), as the paper computes its reference TIACs.
    tiac <- (soe_a1 / (soe_lambda1 + lambda_phys) +
      soe_a2 / (soe_lambda2 + lambda_phys) -
      soe_a3 / (soe_lambda3 + lambda_phys) -
      (soe_a1 + soe_a2 - soe_a3) / (lambda_bc + lambda_phys)) / 100

    # Proportional residual error, Y = Ypred * (1 + eps), per cycle (Eq. 4).
    propSd <- oc1 * propSd_kidney_cycle1 + oc2 * propSd_kidney_cycle2
    kidney ~ prop(propSd)
  })
}
