Lundgren_2022_aavFviii_kfviii_d5 <- function() {
  description <- paste0(
    "Preclinical (mouse). Simple logistic-regression exposure-response ",
    "model for anti-FVIII inhibitor incidence after liver-directed ",
    "AAV-FVIII gene therapy in FVIII-naive male exon-16-disrupted ",
    "hemophilia A mice (Lundgren 2022, n = 66 animals across 4 AAV2/8 ",
    "vectors and 6 doses). The predictor is the day-5 apparent FVIII ",
    "production/exposure rate kFVIII (IU/day), the single strongest ",
    "indicator of immunogenicity in the paper. The probability of ",
    "developing an inhibitor is expit(log(0.0054) + log(3.2) * ",
    "KFVIII_D5), i.e. a baseline odds of 0.0054 multiplied by 3.2 for ",
    "each 1 IU/day increase in the day-5 rate (Lundgren 2022 Figure 4Bi; ",
    "ID50 = 4.49 IU/day). KFVIII_D5 is NOT a drug concentration: it is ",
    "back-calculated per animal from the measured plasma FVIII activity ",
    "with a literature single-compartment, first-order-elimination PK ",
    "model (CL = 3.857 mL/day, ke = 2.373 /day for a 0.025 kg mouse; ",
    "Lundgren 2022 Equations 1-3, supplemental Table 2) -- the vignette ",
    "demonstrates that computation. There is no PK layer and no ODE in ",
    "this file. No between-subject random effect and no residual error ",
    "are estimated (Bernoulli likelihood). Three companion models cover ",
    "the day-10 kFVIII and the day-5/day-10 cumulative FVIII exposure ",
    "AUCFVIII (Lundgren_2022_aavFviii_* family)."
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
    time = "n/a (static landmark exposure-response regression; no time dimension. The predictor is a per-animal scalar read at day 5 post-AAV)",
    dosing = "n/a (no dose events; the predictor KFVIII_D5 is an exposure covariate, not a dose)",
    concentration = "prob_fviii_inhibitor (probability that the animal develops an anti-FVIII inhibitor, 0-1; also logit_fviii_inhibitor)"
  )

  covariateData <- list(
    KFVIII_D5 = list(
      description = "Apparent FVIII production/exposure rate at day 5 after AAV-FVIII delivery (kFVIII).",
      units = "IU/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY and uncentred on the logit, so the intercept",
        "log(0.0054) = -5.221 is the log-odds at KFVIII_D5 = 0 IU/day (no",
        "detectable FVIII activity at day 5) rather than at any typical",
        "animal. Back-calculated per animal from the plasma FVIII activity",
        "C (IU/mL) measured at day 5 via the constant-rate IV-infusion",
        "relation C = kFVIII / CL * (1 - exp(-ke * t)) (Lundgren 2022",
        "Equation 3), rearranged to kFVIII = C * CL / (1 - exp(-ke * t))",
        "with CL = 3.857 mL/day and ke = 2.373 /day (supplemental Table 2).",
        "Lundgren 2022 Figure 4A shows the day-0-to-15 kFVIII curves and",
        "Figure 4F the day-5 medians by vector/dose; the immunogenicity",
        "threshold is a daily increase of ~1 IU/day. The vignette",
        "demonstrates the back-calculation. Member of the KFVIII_<day>",
        "landmark family; see KFVIII_D10 for the day-10 sibling."
      ),
      source_name = "day 5 kFVIII (IU/day)"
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
      "days for the first 35 days). All four vectors share capsid ",
      "serotype 8, a liver-directed promoter, liver codon optimization ",
      "and ~0.5 full/empty particle ratio, so AAV capsid exposure and ",
      "cell entry are assumed similar between vectors (Lundgren 2022 ",
      "Results, 'PK analysis defines an immunogenicity threshold'). Of ",
      "the 45 of 66 animals below the immunogenic threshold, 44 (97.8%) ",
      "were immune non-responsive."
    )
  )

  paper_specific_compartments <- c("prob_fviii_inhibitor")

  ini({
    # ==================================================================
    # Lundgren 2022 Figure 4Bi, "Day 5 kFVIII" simple logistic
    # regression (GraphPad Prism). The paper reports the fit in ODDS
    # form: a baseline odds (beta0 Odds) and a per-unit odds multiplier
    # (beta1 Odds). On the logit scale this is
    #   logit(p) = log(beta0 Odds) + log(beta1 Odds) * KFVIII_D5,
    # so the two printed odds appear literally below as log(0.0054) and
    # log(3.2). Likelihood ratio test of beta1 P < 0.0001; ROC AUC
    # 0.9705-0.9826 across the four Figure 4B models (supplemental
    # Methods). The predictor is uncentred, so the intercept is an
    # extrapolated anchor (KFVIII_D5 = 0), not a typical-animal
    # probability.
    #
    # Internal corroboration: ID50 = -log(0.0054)/log(3.2) = 4.49 IU/day
    # reproduces the paper's printed day-5 kFVIII ID50 of 4.49 IU/day
    # exactly, which cross-checks both odds against the figure.
    # ==================================================================

    # ----- Logit intercept -----
    logit_ref <- log(0.0054) ; label("Logit of the inhibitor probability at KFVIII_D5 = 0 IU/day (unitless)")  # Lundgren 2022 Figure 4Bi, beta0 Odds = 0.0054 (95% CI 7.22E-5, 0.0504)

    # ----- Exposure effect on the logit -----
    cov_kfviii_d5_logit <- log(3.2) ; label("Log-odds of inhibitor development per 1 IU/day increase in the day-5 FVIII exposure rate (unitless)")  # Lundgren 2022 Figure 4Bi, beta1 Odds = 3.2 (95% CI 1.860, 8.818), LRT P < 0.0001

    # ----- No between-subject variability, no residual error -----
    # The source is a simple (Bernoulli) logistic regression; it has no
    # sigma and estimates no random effects. The tiny fixed additive
    # residual below exists only so rxode2 has an error model to attach
    # to the typical-value probability; it is NOT a published quantity.
    # See the vignette's Assumptions and deviations.
    addSd_prob_fviii_inhibitor <- fixed(0.001) ; label("Placeholder additive residual SD on the typical-value probability; source likelihood is Bernoulli; not paper-derived (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # ----- Linear predictor (Lundgren 2022 Figure 4Bi) -----
    logit_fviii_inhibitor <- logit_ref + cov_kfviii_d5_logit * KFVIII_D5

    prob_fviii_inhibitor <- expit(logit_fviii_inhibitor)

    # ----- Observation -----
    prob_fviii_inhibitor ~ add(addSd_prob_fviii_inhibitor)
  })
}
