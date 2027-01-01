Ma_2020_sarilumab_anc <- function() {
  description <- "Indirect-response PopPK/PD model for absolute neutrophil count (ANC) following subcutaneous sarilumab in adults with rheumatoid arthritis (Ma 2020). Sarilumab concentrations drive stimulation of ANC elimination (margination); PK backbone is Xu 2019."
  reference <- paste(
    "Ma L, Xu C, Paccaly A, Kanamaluru V. Population Pharmacokinetic-Pharmacodynamic Relationships of Sarilumab Using Disease Activity Score 28-Joint C-Reactive Protein and Absolute Neutrophil Counts in Patients with Rheumatoid Arthritis. Clin Pharmacokinet. 2020;59(11):1451-1466. doi:10.1007/s40262-020-00899-7 (PMID 32451909). PK backbone:",
    "Xu C, Su Y, Paccaly A, Kanamaluru V. Population Pharmacokinetics of Sarilumab in Patients with Rheumatoid Arthritis. Clin Pharmacokinet. 2019;58(11):1455-1467. doi:10.1007/s40262-019-00765-1 (PMID 31055792)."
  )
  vignette <- "Ma_2020_sarilumab_anc"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L", ANC = "10^9/L")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    depot = list(analyte = "sarilumab", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "sarilumab", units = "mg", specimen = "plasma", verified = FALSE),
    peripheral1 = list(analyte = "sarilumab", units = "mg", specimen = "plasma", verified = FALSE),
    effect = list(analyte = "ANC", units = "mg", specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline weight for PD (Kout power function centred at 71 kg, Ma 2020 Table 4 footnote b) and time-varying body weight for PK (power effects on CLO/F and Vm centred at 71 kg, Xu 2019 Table 3).",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; SEXF term evaluates to 1 and has no effect)",
      notes = "Xu 2019 codes SEX=1 for female in the final-model equation for CLO/F. The maintainers confirmed this encoding based on the paper's narrative that male patients have higher apparent clearance and lower AUC0-14d than female patients.",
      source_name = "SEX"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity (time-varying in final PK model)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative; typical patient)",
      notes = "Time-varying ADA indicator on CLO/F (primary covariate assessment in Xu 2019). The typical patient is ADA-negative.",
      source_name = "ADA"
    ),
    FORM_SAR_DP2 = list(
      description = "Sarilumab drug product 2 indicator (DP2 formulation)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (DP1 or DP3; DP3 is the commercial product)",
      notes = "DP2 was used in some phase I studies and the dose-ranging phase II study; it is not the marketed formulation. Affects both Ka and CLO/F in the Xu 2019 PK backbone. Set to 0 for routine commercial-formulation simulation.",
      source_name = "DP2"
    ),
    ALBR = list(
      description = "Serum albumin normalized to the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Applied as (ALBR / 0.78)^cov_albr_vmax on Vmax in the Xu 2019 PK backbone. Reference 0.78 corresponds to a median serum albumin of 38 g/L at a typical ULN of ~48.7 g/L per Xu 2019 final-model narrative.",
      source_name = "ALBR"
    ),
    CRCL = list(
      description = "Body-surface-area-normalized creatinine clearance (measured CrCl; CRCL = 1.73 * CrCl / BSA)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Xu 2019 defines the Vm covariate term as (1.73 * CrCl / BSA / 100)^theta13 where CrCl is in mL/min and BSA in m^2; this canonical column carries the precomputed 1.73*CrCl/BSA value with reference 100 mL/min/1.73 m^2. Mapped to the canonical general-scope CRCL covariate (which also accepts MDRD-estimated eGFR in the same units); the measured-CrCl vs estimated-eGFR distinction is documented here in the description.",
      source_name = "1.73*CrCl/BSA"
    ),
    CRP = list(
      description = "Baseline (pre-treatment) C-reactive protein; time-fixed per subject",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Applied as (CRP / 14.2)^cov_crp_vmax on Vmax per Xu 2019 Table 3 and the Vmax equation. Reference 14.2 mg/L is the median of the Xu 2019 Pop-PK dataset. Source column 'BLCRP' (baseline CRP) maps to the canonical general-scope CRP covariate; the baseline-only semantics are documented here in the covariateData entry.",
      source_name = "BLCRP"
    ),
    SMOKE = list(
      description = "Current smoker at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Power-form covariate on baseline ANC: BASE = BASE_typ * 1.15^SMOKE (Ma 2020 Table 4).",
      source_name = "Smoking"
    ),
    PRICORT = list(
      description = "Prior corticosteroid treatment at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior corticosteroid)",
      notes = "Power-form covariate on Emax: Emax = Emax_typ * 0.819^PRICORT (Ma 2020 Table 4).",
      source_name = "PRICORT"
    )
  )

  population <- list(
    n_subjects = 1672,
    n_studies = 5,
    age_mean_sd = "51.7 (12.1) years",
    weight_mean_sd = "74.1 (18.7) kg",
    weight_median = "71 kg (reference for Kout)",
    sex_female_pct = 82.2,
    race_ethnicity = c(Caucasian = 84.8),
    disease_state = "Moderate-to-severe rheumatoid arthritis (MTX-IR or TNF-IR)",
    dose_range = "Sarilumab 50-150 mg SC qw, or 100-200 mg SC q2w (labelled dose is 200 mg q2w with step-down to 150 mg q2w for neutropenia)",
    regions = "Pooled phase I-III studies (NCT01011959, NCT01061736, NCT01709578, NCT01768572)",
    baseline_anc = "Mean 5.38 x 10^9/L (CV 32.1%)",
    smokers_pct = 14.2,
    mtx_pct = 97.7,
    pri_cort_pct = 63.8,
    notes = "Demographics from Ma 2020 Table 2 (ANC final dataset, n = 1672). Baseline ANC summary from Table 4."
  )

  ini({
    # ---------------------------------------------------------------------
    # PK backbone (final PopPK model from Xu 2019 Table 3; Ma 2020 ran
    # sequentially using individual PK parameters derived from Xu 2019).
    # Reference covariate values: 71 kg, SEXF = 0 (male; female multiplier
    # 0.846 on CLO/F), ALBR = 0.78 (38 g/L at typical ULN ~48.7 g/L),
    # CRCL = 100 mL/min/1.73 m^2, baseline CRP = 14.2 mg/L, ADA-negative,
    # non-DP2 drug product (DP1 or DP3).
    # ---------------------------------------------------------------------
    lvmax <- log(8.06);   label("Sarilumab Michaelis-Menten maximum elimination rate (mg/day)")      # Xu 2019 Table 3
    lkm   <- log(0.939);  label("Sarilumab Michaelis-Menten constant (mg/L)")                        # Xu 2019 Table 3
    lvc   <- log(2.08);   label("Apparent central volume of distribution (L)")                     # Xu 2019 Table 3
    lcl   <- log(0.260);  label("Apparent linear clearance (L/day)")                              # Xu 2019 Table 3
    lka   <- log(0.136);  label("Absorption rate constant (1/day)")                                  # Xu 2019 Table 3
    lq    <- log(0.156);  label("Apparent intercompartmental clearance (L/day)")                    # Xu 2019 Table 3
    lvp   <- log(5.23);   label("Apparent peripheral volume of distribution (L)")                  # Xu 2019 Table 3

    # PK covariate exponents and multiplicative effects (Xu 2019 Table 3 and
    # final-model equations for Vm, CLO/F, and Ka)
    cov_wt_cl     <-  0.885;  label("Power exponent of WT/71 on CLO/F (unitless)")                 # Xu 2019 Table 3: WT effect on CLO/F
    cov_wt_vmax   <-  0.516;  label("Power exponent of WT/71 on Vmax (unitless)")                  # Xu 2019 Table 3: WT effect on Vm
    cov_albr_vmax <- -0.844;  label("Power exponent of ALBR/0.78 on Vmax (unitless)")              # Xu 2019 Table 3: ALBR effect on Vm
    cov_crcl_vmax <-  0.212;  label("Power exponent of CRCL/100 on Vmax (unitless)")               # Xu 2019 Table 3: CrCl effect on Vm
    cov_crp_vmax  <-  0.0299; label("Power exponent of CRP/14.2 on Vmax (unitless)")               # Xu 2019 Table 3: baseline CRP effect on Vm
    cov_dp2_ka    <-  0.663;  label("Multiplier on Ka for drug product DP2 (unitless)")            # Xu 2019 Table 3: DP2 effect on Ka
    cov_ada_cl    <-  1.43;   label("Multiplier on CLO/F for ADA-positive (unitless)")             # Xu 2019 Table 3: ADA effect on CLO/F
    cov_dp2_cl    <-  1.30;   label("Multiplier on CLO/F for drug product DP2 (unitless)")         # Xu 2019 Table 3: DP2 effect on CLO/F
    cov_sexf_cl   <-  0.846;  label("Multiplier on CLO/F for female sex (unitless)")               # Xu 2019 Table 3: SEX effect on CLO/F; SEX=1=female as confirmed by the maintainers

    # ---------------------------------------------------------------------
    # PD parameters (Ma 2020 Table 4 ANC PopPK/PD)
    # ---------------------------------------------------------------------
    lrbase  <- log(5.38); label("Typical baseline ANC (10^9/L)")                            # Ma 2020 Table 4
    lemax  <- log(1.50); label("Maximum drug-induced stimulation of ANC elimination (unitless)")  # Ma 2020 Table 4
    lec50  <- log(10.3); label("Sarilumab concentration at 50% of Emax (mg/L)")      # Ma 2020 Table 4

    # NOTE: Ma 2020 Table 4 prints this parameter as
    #       "211 (1.67-2.88)"
    # which is almost certainly a decimal-point typo: the bootstrap
    # 95% CI brackets 2.11 but not 211 (a 100x discrepancy). A neutrophil
    # turnover rate constant of ~2/day (half-life ~8 h) is physiologically
    # consistent; 211/day is not. We implement Kout=2.11 as the point
    # estimate; the CI from Table 4 is preserved as published.
    # See vignette Assumptions and deviations for full discussion.
    lkout <- log(2.11);   label("First-order ANC elimination rate constant (1/day)")  # Ma 2020 Table 4 (corrected decimal typo; published bootstrap median "211" -> 2.11)

    lhill <- log(0.862); label("Hill coefficient for sigmoidicity of ANC effect (unitless)")  # Ma 2020 Table 4

    # PD covariate effect parameters (power-form exponents)
    cov_wt_kout       <- 0.875; label("Weight exponent on Kout; ref 71 kg (unitless)")                           # Ma 2020 Table 4
    cov_smoke_rbase    <- 1.15;  label("Smoking multiplier on baseline ANC, power form on SMOKE (unitless)")      # Ma 2020 Table 4
    cov_pricort_emax  <- 0.819; label("Prior corticosteroid multiplier on Emax, power form on PRICORT (unitless)")  # Ma 2020 Table 4

    # ---------------------------------------------------------------------
    # Inter-individual variability (omega^2 = log(CV^2 + 1))
    # ---------------------------------------------------------------------
    # PK IIV (Xu 2019 Table 3)
    # Vm 32.4% CV, CLO 55.3% CV with correlation r = -0.566 (block); Vc 37.3%
    # CV; Ka 32.1% CV.
    # Block covariance = r * sqrt(omega2_vm * omega2_cl)
    #                  = -0.566 * sqrt(0.09982 * 0.26691) = -0.09238
    etalvmax + etalcl ~ c(0.09982,
                         -0.09238, 0.26691)                                                    # Xu 2019 Table 3
    etalvc  ~ 0.13023  # 37.3% CV                                                              # Xu 2019 Table 3
    etalka  ~ 0.09807  # 32.1% CV                                                              # Xu 2019 Table 3

    # PD IIV (Ma 2020 Table 4)
    # BASE 32.1%, Emax 61.9%, EC50 36.9%, Kout 227% (very high; preserved as
    # reported), hill 80.4%.
    etalrbase  ~ 0.09807                                                                        # Ma 2020 Table 4 (32.1% CV)
    etalemax  ~ 0.32423                                                                        # Ma 2020 Table 4 (61.9% CV)
    etalec50  ~ 0.12762                                                                        # Ma 2020 Table 4 (36.9% CV)
    etalkout  ~ 1.81707                                                                        # Ma 2020 Table 4 (227% CV)
    etalhill ~ 0.49851                                                                        # Ma 2020 Table 4 (80.4% CV)

    # ---------------------------------------------------------------------
    # Residual error
    # ---------------------------------------------------------------------
    # PK: Xu 2019 fitted log-transformed concentrations with an additive error
    # on the log-scale of variance sigma^2 = 0.395; the log-scale SD is
    # sqrt(0.395) = 0.6285.
    expSd <- 0.6285; label("Residual SD on the log scale (unitless)") # Xu 2019 Table 3
    # PD: Ma 2020 Table 4 reports a proportional residual error of 28.2%.
    propSd_ANC <- 0.282;  label("Proportional residual error on ANC (fraction)")                      # Ma 2020 Table 4
  })

  model({
    # -------------------------------------------------------------------
    # PK: 2-compartment with first-order absorption and parallel linear
    # + Michaelis-Menten elimination from the central compartment
    # (Xu 2019 final covariate model).
    # -------------------------------------------------------------------
    vmax <- exp(lvmax + etalvmax) *
      (WT / 71)^cov_wt_vmax *
      (ALBR / 0.78)^cov_albr_vmax *
      (CRCL / 100)^cov_crcl_vmax *
      (CRP / 14.2)^cov_crp_vmax
    km   <- exp(lkm)
    vc   <- exp(lvc + etalvc)
    cl   <- exp(lcl + etalcl) *
      (WT / 71)^cov_wt_cl *
      cov_ada_cl^ADA_POS *
      cov_dp2_cl^FORM_SAR_DP2 *
      cov_sexf_cl^SEXF
    ka   <- exp(lka + etalka) * cov_dp2_ka^FORM_SAR_DP2
    q    <- exp(lq)
    vp   <- exp(lvp)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    Cc  <- central / vc

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1 - vmax * Cc / (km + Cc)
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # -------------------------------------------------------------------
    # PD: indirect-response model, sarilumab stimulates ANC elimination
    # (margination of functional neutrophils out of circulation). The
    # `effect` compartment holds ANC; its initial value is baseline.
    #   d/dt(effect) = Kin - Kout * (1 + Eff) * effect
    #   Eff          = Emax * Cc^hill / (EC50^hill + Cc^hill)
    # At baseline (Cc = 0): Kin = Kout * BASE, so effect(0) = BASE.
    # -------------------------------------------------------------------
    rbase  <- exp(lrbase  + etalrbase)  * (cov_smoke_rbase)^SMOKE
    emax  <- exp(lemax  + etalemax)  * (cov_pricort_emax)^PRICORT
    ec50  <- exp(lec50  + etalec50)
    kout  <- exp(lkout  + etalkout)  * (WT / 71)^cov_wt_kout
    hill <- exp(lhill + etalhill)

    kin <- kout * rbase

    # Cc can dip just below zero in the solve, and a fractional hill then gives NaN.
    eff <- emax * max(Cc, 0)^hill / (ec50^hill + max(Cc, 0)^hill)

    d/dt(effect) <- kin - kout * (1 + eff) * effect
    effect(0)    <- rbase

    ANC <- effect

    Cc  ~ lnorm(expSd)
    ANC ~ prop(propSd_ANC)
  })
}
