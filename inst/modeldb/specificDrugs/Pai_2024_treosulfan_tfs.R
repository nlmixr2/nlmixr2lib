Pai_2024_treosulfan_tfs <- function() {
  description <- paste0(
    "Multivariable Cox proportional-hazards exposure-response model for ",
    "1-year THALASSEMIA-FREE SURVIVAL (TFS; composite of primary graft ",
    "rejection/failure or death up to 1 year post-HCT) in patients with ",
    "beta-thalassemia major undergoing allogeneic peripheral blood stem ",
    "cell transplantation after treosulfan/fludarabine/thiotepa ",
    "conditioning (Pai 2024, n = 77, Table 3). Predictors: Day-1 ",
    "single-dose treosulfan plasma AUC(0-inf) below 1,660 mg*h/L ",
    "(HR = 3.23 vs >= 1,660 mg*h/L) and GSTA1*B promoter haplotype ",
    "variant carrier status (*A/*B or *B/*B; HR = 3.75 vs *A/*A ",
    "wild-type). Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: ",
    "the Cox fit leaves h0(t) nonparametric and the paper does not ",
    "print it, so the model returns the RELATIVE hazard against the ",
    "reference group (AUC_TREOSULFAN_FIRST >= 1,660 mg*h/L and ",
    "GSTA1_PM = 0), not an absolute survivor function. Algebraic and ",
    "deterministic (no PK layer, no ODE, no dose, no BSV, no residual ",
    "error). Pai 2024's own popPK model is not packaged because only ",
    "clearance (14.02 L/h/70 kg) was reported; Day-1 treosulfan AUC ",
    "can be generated with shipped pediatric treosulfan popPK models ",
    "such as Danielak_2017_treosulfan, Chiesa_2020_treosulfan, or ",
    "vanderStoep_2019_treosulfan."
  )
  reference <- paste(
    "Pai AA, Mohanan E, Panetta JC, Kulkarni UP, Illangeswaran RS,",
    "Balakrishnan B, Jayaraman A, Edison ES, Kavitha ML, Devasia AJ,",
    "Fouzia NA, Korula A, Abraham A, George B, Srivastava A, Mathews V,",
    "Standing JF, Balasubramanian P. Treosulfan Exposure Predicts",
    "Thalassemia-Free Survival in Patients with Beta Thalassemia Major",
    "Undergoing Allogeneic Hematopoietic Cell Transplantation.",
    "Clin Pharmacol Ther. 2024;115(1):116-125. doi:10.1002/cpt.3078.",
    "Hazard ratios from Table 3 (multivariate Cox regression for 1-year TFS).",
    sep = " "
  )
  vignette <- "Pai_2024_treosulfan"
  units <- list(
    time = "n/a (semiparametric Cox proportional-hazards regression; the baseline hazard and hence the time scale are unspecified by the fit; follow-up was 1 year post-HCT)",
    dosing = "n/a (exposure-response model; Day-1 treosulfan exposure enters as the AUC_TREOSULFAN_FIRST covariate, not as a dose record)",
    concentration = "hr (hazard of a 1-year TFS event relative to AUC_TREOSULFAN_FIRST >= 1,660 mg*h/L and GSTA1*B wild-type, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_TREOSULFAN_FIRST = list(
      description = "Day-1 (single-dose) treosulfan plasma AUC(0-inf), computed as the Day-1 dose divided by individual empirical-Bayes clearance",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Day-1 single-dose AUC(0-inf) after 14 g/m^2 IV treosulfan at 5 g/h",
        "(Supplement R code: auc <- DOSEMG / cl; Table S4 row 7 'Day 1 Treo",
        "Exposure (AUC) mg*h/L'). Cohort median 1,993 mg*h/L, range",
        "1,286-3,886 mg*h/L (Results; Table S4). Consumed only through the",
        "indicator AUC_TREOSULFAN_FIRST < auc_cut (1,660 mg*h/L): 16 patients",
        "had AUC < 1,660 mg*h/L and 61 had AUC >= 1,660 mg*h/L (Figure 4).",
        "Do NOT pass a 3-day cumulative course AUC (AUC_TREOSULFAN_COURSE).",
        "Because Pai 2024 reported only CL (14.02 L/h/70 kg) from its own",
        "popPK fit, generate individual Day-1 exposures with a shipped",
        "pediatric treosulfan popPK model such as",
        "modellib('Danielak_2017_treosulfan'),",
        "modellib('Chiesa_2020_treosulfan'), or",
        "modellib('vanderStoep_2019_treosulfan')."
      ),
      source_name = "Treosulfan AUC"
    ),
    GSTA1_PM = list(
      description = "GSTA1*B promoter haplotype variant carrier indicator (1 = heterozygous *A/*B or homozygous *B/*B; 0 = wild-type homozygous reference *A/*A)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (GSTA1*B wild-type, homozygous reference *A/*A)",
      notes = paste(
        "Time-fixed germline genotype (Methods 'Pharmacogenetic evaluation'):",
        "genotyped the two-SNP GSTA1*B promoter haplotype (rs3957356 and",
        "rs3957357) and pooled heterozygous (n = 35, 45%) and homozygous",
        "variant (n = 6, 8%) carriers (total n = 41) against homozygous",
        "reference wild-type (n = 36, 47%; Table 2, Figure S3B). Matches",
        "the Yuan_2021_busulfan.R precedent and the GSTA1_PM register entry,",
        "which prescribes GSTA1_PM alone when a study resolves only the",
        "reduced-activity *B haplotype versus wild-type without a separate",
        "rapid-metabolizer stratum. Table 3 prints 'GSTA*B variant genotype'",
        "(typographical omission of the '1'; text and Table 2 read 'GSTA1*B')."
      ),
      source_name = "GSTA1*B variant genotype"
    )
  )

  # Screened in Table 3 univariate Cox regression for 1-year TFS and not
  # retained in the stepwise multivariate model (dashes in Table 3
  # Multivariate column). Documented here to preserve covariate-screening
  # provenance without triggering unused-covariate convention warnings.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age at HCT",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in Table 3 univariate Cox regression for 1-year TFS ('Higher age': HR 1.09, 95% CI 0.97-1.23, P = 0.13); not retained in the multivariate model. Cohort median 8 years, range 2-21 (Table 1).",
      source_name = "Higher age"
    ),
    VELLORE_RISK_CLASS = list(
      description = "Vellore risk classification for beta-thalassemia major",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened in Table 3 univariate Cox regression for 1-year TFS (HR 1.00, 95% CI 1.00-1.00, P = 0.94); not retained. Cohort distribution (Table 1): class III high risk 19 (25%), class III low risk 41 (53%); remaining 17 patients were Lucarelli class I (2) or II (15).",
      source_name = "Vellore risk classification"
    ),
    CD34_DOSE = list(
      description = "Infused CD34+ haematopoietic stem cell dose",
      units = "10^6 cells/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in Table 3 univariate Cox regression for 1-year TFS (HR 1.13, 95% CI 0.93-1.37, P = 0.21); not retained. Cohort median 10 x 10^6/kg, range 3-19 (Table 1).",
      source_name = "CD34+ cell dose"
    ),
    HCT_DONOR_MATCHED_UNRELATED = list(
      description = "Donor source (matched unrelated donor vs matched sibling donor)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (matched sibling donor)",
      notes = "Screened in Table 3 univariate Cox regression for 1-year TFS ('Donor source': HR 2.16, 95% CI 0.60-7.75, P = 0.23); not retained. Cohort (Table 1): matched sibling donor 68 (88%), matched unrelated donor 9 (12%).",
      source_name = "Donor source"
    ),
    FERRITIN_BL = list(
      description = "Pre-HCT serum ferritin concentration",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in Table 3 univariate Cox regression for 1-year TFS ('Pre-HCT serum ferritin levels': HR 1.00, 95% CI 1.00-1.00, P = 0.06); not retained. Cohort median 2,654 ng/mL, range 100-9,812 (Table 1).",
      source_name = "Pre-HCT serum ferritin levels"
    ),
    SNP_NQO1_RS10517 = list(
      description = "NQO1 3'UTR rs10517 variant genotype carrier indicator (1 = heterozygous variant; 0 = homozygous reference wild-type)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (wild-type)",
      notes = "Significant in Table 3 univariate Cox regression for 1-year TFS (HR 2.98, 95% CI 1.03-8.61, P = 0.04; 1-year TFS 69.2% vs 88.2%, Figure S3A) and entered stepwise selection, but was NOT retained in the final multivariate model (dash in Table 3 Multivariate column; no multivariate HR printed). Cohort (Table 2): 51 wild-type (66%), 26 heterozygous (34%), 0 homozygous variant.",
      source_name = "NQO1 rs10517 variant genotype"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 77L,
    n_studies = 1L,
    age_range = "2-21 years (median 8)",
    weight_range = "11-67 kg (median 21)",
    sex_female_pct = 45.5,
    disease_state = "Beta-thalassemia major undergoing allogeneic peripheral blood stem cell HCT (Lucarelli class I/II/III: 2/15/60 [3%/19%/78%]; Vellore class III high/low risk: 19/41 [25%/53%]; matched sibling donor 88%, matched unrelated donor 12%; HLA full match 97%)",
    dose_range = "Treosulfan 14 g/m^2/day IV at 5 g/h on Days -5 to -3 (42 g/m^2 total), with fludarabine 40 mg/m^2/day (1 h IV, Days -5 to -2) and single-dose thiotepa on Day -6; generic treosulfan 58%, innovator 42%",
    regions = "India (Christian Medical College, Vellore; March 2017 to April 2021)",
    notes = paste(
      "Demographics from Table 1 (n = 77; 42 male, 35 female; CD34+ cell dose",
      "median 10 x 10^6/kg, range 3-19; serum ferritin median 2,654 ng/mL,",
      "range 100-9,812; serum creatinine median 0.26 mg/dL, range 0.13-0.74).",
      "Observed Day-1 treosulfan AUC(0-inf) median 1,993 mg*h/L (range",
      "1,286-3,886; Table S4) and S,S-EBDM AUC median 143 mg*h/L (range",
      "64-706). Outcomes (Results 'HCT outcomes'): 1-year OS 83%, 1-year TFS",
      "82%, 5 graft rejections within 1 year (4 died), early/late TRM 5.2%/",
      "10.4%. Exposure split at 1,660 mg*h/L (Figure 4): 16 patients < 1,660",
      "mg*h/L (1-year TFS 62.5%) vs 61 >= 1,660 mg*h/L (1-year TFS 88.5%,",
      "P = 0.029). GSTA1*B haplotype (Table 2): 36 wild-type (47%), 35",
      "heterozygous (45%), 6 homozygous variant (8%)."
    )
  )

  ini({
    # Exposure cutoff identified empirically via Kaplan-Meier / PD analysis
    # (Results 'PD modeling and optimal exposure prediction'; Figure 4;
    # Table 3). Held constant because it was chosen as a threshold rather
    # than estimated with an SE.
    auc_cut <- fixed(1660); label("Day-1 treosulfan AUC(0-inf) cut point separating low-exposure from reference group (mg*h/L)") # Results 'PD modeling and optimal exposure prediction'; Figure 4; Table 3

    # Table 3 multivariate Cox regression for 1-year TFS (stepwise Cox
    # proportional hazards in SPSS). Reference patient: Day-1 treosulfan
    # AUC >= 1,660 mg*h/L and GSTA1*B wild-type (*A/*A). Log-CI midpoints
    # verify both printed HRs:
    #   Treosulfan AUC < 1,660: (log(1.12) + log(9.34)) / 2 = 1.1738 vs log(3.23) = 1.1725
    #   GSTA1*B variant:        (log(1.04) + log(13.47)) / 2 = 1.3198 vs log(3.75) = 1.3218
    # Note: the univariate row in Table 3 prints HR 0.32 (0.11-0.92), which
    # is the reciprocal (>= 1,660 vs < 1,660: 1/0.32 = 3.13); the
    # multivariate row encodes < 1,660 vs >= 1,660 (HR 3.23), matching the
    # Abstract, Results text, and Figure 4.
    cov_auc_treosulfan_low_haz <- log(3.23); label("Log hazard ratio for 1-year TFS event, Day-1 treosulfan AUC < 1,660 vs >= 1,660 mg*h/L (unitless)") # Table 3 multivariate 'Treosulfan AUC <1,660 mg*hour/L': HR 3.23 (95% CI 1.12-9.34), P = 0.03
    cov_gsta1_pm_haz <- log(3.75); label("Log hazard ratio for 1-year TFS event, GSTA1*B variant (*A/*B or *B/*B) vs wild-type (*A/*A) (unitless)") # Table 3 multivariate 'GSTA*B variant genotype': HR 3.75 (95% CI 1.04-13.47), P = 0.04
  })

  model({
    # Reference group: Day-1 treosulfan AUC >= 1,660 mg*h/L and GSTA1*B
    # wild-type (*A/*A) (Pai 2024 Table 3). Under proportional hazards,
    # h(t) = h0(t) * hr for the unspecified nonparametric baseline hazard
    # h0(t).
    aucLow <- (AUC_TREOSULFAN_FIRST < auc_cut)

    lhr <- cov_auc_treosulfan_low_haz * aucLow + cov_gsta1_pm_haz * GSTA1_PM
    hr <- exp(lhr)
  })
}
