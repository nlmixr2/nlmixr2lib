Lundgren_2022_aavFviii_auc_d10 <- function() {
  description <- paste0(
    "Preclinical (mouse). Simple logistic-regression exposure-response ",
    "model for anti-FVIII inhibitor incidence after liver-directed ",
    "AAV-FVIII gene therapy in FVIII-naive male exon-16-disrupted ",
    "hemophilia A mice (Lundgren 2022, n = 66 animals across 4 AAV2/8 ",
    "vectors and 6 doses). The predictor is the cumulative FVIII ",
    "exposure AUCFVIII through day 10 (IU). The probability of ",
    "developing an inhibitor is expit(log(0.0024) + log(1.127) * ",
    "AUC_FVIII_D10), i.e. a baseline odds of 0.0024 multiplied by 1.127 ",
    "for each 1 IU increase in cumulative day-10 exposure (Lundgren ",
    "2022 Figure 4Biv; ID50 = 50.22 IU, matching the paper's ~50 IU ",
    "immunogenicity threshold over the first 10 days). AUC_FVIII_D10 is ",
    "a cumulative amount of FVIII produced/exposed (IU), NOT a ",
    "concentration-time AUC: it is the integral through day 10 of the ",
    "back-calculated production rate kFVIII (IU/day), computed per ",
    "animal with a literature single-compartment, ",
    "first-order-elimination PK model (CL = 3.857 mL/day, ke = 2.373 ",
    "/day for a 0.025 kg mouse; Lundgren 2022 Equations 1-4, ",
    "supplemental Table 2) -- the vignette demonstrates that ",
    "computation. There is no PK layer and no ODE in this file. No ",
    "between-subject random effect and no residual error are estimated ",
    "(Bernoulli likelihood). Three companion models cover the ",
    "day-5/day-10 kFVIII and the day-5 AUCFVIII ",
    "(Lundgren_2022_aavFviii_* family)."
  )
  reference <- paste(
    "Lundgren TS, Denning G, Stowell SR, Spencer HT, Doering CB.",
    "Pharmacokinetic analysis identifies a factor VIII immunogenicity",
    "threshold after AAV gene therapy in hemophilia A mice.",
    "Blood Adv. 2022;6(8):2628-2645.",
    "doi:10.1182/bloodadvances.2021006359.",
    sep = " "
  )
  vignette <- "Lundgren_2022_aav_fviii_immunogenicity"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension. The predictor is a per-animal cumulative exposure through day 10 post-AAV)",
    dosing = "n/a (no dose events; the predictor AUC_FVIII_D10 is an exposure covariate, not a dose)",
    concentration = "prob_fviii_inhibitor (probability that the animal develops an anti-FVIII inhibitor, 0-1; also logit_fviii_inhibitor)"
  )

  covariateData <- list(
    AUC_FVIII_D10 = list(
      description = "Cumulative FVIII exposure (total FVIII produced/exposed) from day 0 through day 10 after AAV-FVIII delivery (AUCFVIII).",
      units = "IU",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "A cumulative AMOUNT of FVIII (IU), not a concentration-time AUC",
        "(IU*day/mL): it is the time integral from 0 to 10 days of the",
        "back-calculated production rate kFVIII (IU/day), AUCFVIII =",
        "integral_0^t C * CL * (1 - exp(-ke * s)) ds with CL = 3.857",
        "mL/day and ke = 2.373 /day (Lundgren 2022 Equation 4,",
        "supplemental Table 2). Enters LINEARLY and uncentred on the",
        "logit, so the intercept log(0.0024) = -6.032 is the log-odds at",
        "AUC_FVIII_D10 = 0 IU. The ID50 of 50.22 IU matches the paper's",
        "~50 IU immunogenicity threshold over the first 10 days. Member",
        "of the AUC_FVIII_<day> landmark family; see AUC_FVIII_D5 for the",
        "day-5 sibling."
      ),
      source_name = "day 10 AUCFVIII (IU)"
    )
  )

  population <- list(
    species = "mouse (FVIII-naive male exon-16-disrupted hemophilia A, back-crossed onto C57BL/6)",
    n_subjects = 66L,
    n_studies = 1L,
    n_observations = "66 animals with a binary inhibitor outcome (20 developed inhibitors, 46 did not); FVIII activity data through day 168. Animal 1457B was excluded from the PK/PD analysis for loss of FVIII activity with no detectable antibody response (supplemental Methods)",
    age_range = "8-12 weeks at AAV delivery",
    weight_range = "0.025 kg average at AAV delivery (used as the reference mouse weight for the PK constants)",
    sex_female_pct = 0.0,
    disease_state = "severe hemophilia A (exon-16-disrupted F8-null), FVIII-naive (no prior exogenous FVIII exposure) at AAV delivery",
    dose_range = "AAV2/8-FVIII at 6 doses, 2.46E11 to 6E13 vg/kg in threefold intervals, across 4 vector designs (E06.TTR-ET3, HCB-ET3, E06.TTR-HSQ, HCB-HSQ) pairing 2 liver-directed promoters with 2 BDD-FVIII transgenes",
    regions = "single-centre preclinical study (Emory University)",
    notes = paste0(
      "Follow-up 43-53 weeks with dense early plasma sampling (every 5 ",
      "days for the first 35 days). The immunogenicity threshold over the ",
      "first 10 days corresponds to an AUCFVIII of ~50 IU (Lundgren 2022 ",
      "Results, 'PK analysis defines an immunogenicity threshold')."
    )
  )

  paper_specific_compartments <- c("prob_fviii_inhibitor")

  ini({
    # ==================================================================
    # Lundgren 2022 Figure 4Biv, "Day 10 AUCFVIII" simple logistic
    # regression (GraphPad Prism), reported in ODDS form:
    #   logit(p) = log(beta0 Odds) + log(beta1 Odds) * AUC_FVIII_D10,
    # so the printed odds appear below as log(0.0024) and log(1.127).
    # LRT of beta1 P < 0.0001; ROC AUC 0.9705-0.9826 across the four
    # Figure 4B models. Uncentred predictor, so the intercept is an
    # extrapolated anchor (AUC_FVIII_D10 = 0).
    #
    # Internal corroboration: ID50 = -log(0.0024)/log(1.127) = 50.45 IU,
    # reproducing the paper's printed day-10 AUCFVIII ID50 of 50.22 IU
    # to rounding of the two odds.
    # ==================================================================

    # ----- Logit intercept -----
    logit_ref <- log(0.0024) ; label("Logit of the inhibitor probability at AUC_FVIII_D10 = 0 IU (unitless)")  # Lundgren 2022 Figure 4Biv, beta0 Odds = 0.0024 (95% CI 1.97E-5, 0.032)

    # ----- Exposure effect on the logit -----
    cov_auc_fviii_d10_logit <- log(1.127) ; label("Log-odds of inhibitor development per 1 IU increase in cumulative day-10 FVIII exposure (unitless)")  # Lundgren 2022 Figure 4Biv, beta1 Odds = 1.127 (95% CI 1.069, 1.241), LRT P < 0.0001

    # ----- No between-subject variability, no residual error -----
    # Simple (Bernoulli) logistic regression: no sigma, no random
    # effects. The fixed additive residual below exists only so rxode2
    # has an error model to attach to the typical-value probability; it
    # is NOT a published quantity. See the vignette's Assumptions.
    addSd_prob_fviii_inhibitor <- fixed(0.001) ; label("Placeholder additive residual SD on the typical-value probability; source likelihood is Bernoulli; not paper-derived (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # ----- Linear predictor (Lundgren 2022 Figure 4Biv) -----
    logit_fviii_inhibitor <- logit_ref + cov_auc_fviii_d10_logit * AUC_FVIII_D10

    prob_fviii_inhibitor <- expit(logit_fviii_inhibitor)

    # ----- Observation -----
    prob_fviii_inhibitor ~ add(addSd_prob_fviii_inhibitor)
  })
}
