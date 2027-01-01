Sethi_2024_acetaminophen_liver_mbma <- function() {
  description <- "MBMA. Model-based meta-analysis of the liver safety of oral acetaminophen, fit to arm-level summary data from 15 randomized controlled trials (35 treatment arms, 4869 subjects; 8 in osteoarthritis, 4 in healthy volunteers, 3 in other conditions) of 2 to 26 weeks' duration. The endpoint is the study-arm probability of an alanine and/or aspartate aminotransferase (ALT/AST) elevation above three thresholds of the upper limit of normal (ULN), modelled jointly: > 0-1 x ULN (mild), > 1.5-2 x ULN (moderate) and > 3 x ULN (severe). The final model is ADDITIVE on the probability scale (paper Eqs 3-4): P_k = e0_k + f(drug) + pi_k, where e0_k is the background (placebo) probability for threshold k, f(drug) is a dose-independent drug effect at the reference > 0-1 x ULN threshold, and pi_k is a constant shift of the drug effect for the two higher thresholds (pi = 0 for the reference). Two drug effects were estimated: acetaminophen, and one effect shared by all non-acetaminophen active comparators (oral diclofenac + misoprostol, ibuprofen, naproxen and topical levobunolol). The paper prints no parameter-estimate table; the drug and threshold parameters here were back-solved by the maintainers from the simulated placebo-adjusted (Table 3) and absolute (Supplementary Table S4) risks, which they reproduce to the printed 0.01-percentage-point rounding, and the background probabilities are the typical values Table S4 prints. IMPORTANT SCOPE LIMITS. (1) No dose-response: every acetaminophen arm from 1500 to 4000 mg/day receives the same effect, and no prediction is valid above 4000 mg/day. (2) No time course: each prediction is the trial's primary time point (2-26 weeks, mean about 7.5 weeks). (3) The trial-specific background response was fit non-parametrically and its per-trial values are not printed; e0 is fixed to the typical background Table S4 reports. (4) No variance-covariance matrix is printed, so the paper's confidence intervals cannot be reproduced. (5) Topical diclofenac, the combination the title refers to, is NOT in the fitted data: the only diclofenac arm was oral diclofenac + misoprostol. The model is for typical study-arm event probabilities, NOT individual-patient predictions."

  reference <- paste(
    "Sethi V, Qin L, Troconiz IF, Van der Laan L, Cox E, Della Pasqua O.",
    "Model-Based Assessment of the Liver Safety Profile of Acetaminophen to Support",
    "its Combination Use with Topical Diclofenac in Mild-to-Moderate Osteoarthritis Pain.",
    "Pain Ther. 2024 Feb;13(1):127-143.",
    "doi:10.1007/s40122-023-00566-2.",
    sep = " "
  )
  vignette <- "Sethi_2024_acetaminophen_liver_mbma"

  paper_specific_parameters <- c("pi_add_gt1p5uln", "pi_add_gt3uln")

  units <- list(
    time = "week (placeholder; the model is time-independent and every prediction is the trial's primary time point, 2-26 weeks)",
    dosing = "mg (acetaminophen doses are NOT model inputs; the drug effects are dose-independent binary study-arm indicators covering 1500-4000 mg/day. The model does not consume rxode2 dose events)",
    concentration = "probability/arm (the three outputs are study-arm probabilities, 0-1, of an ALT/AST elevation above the named ULN threshold; they are not drug concentrations. The slash satisfies checkModelConventions parsing)"
  )

  covariateData <- list(
    ACETAMINOPHEN = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received oral acetaminophen, 0 = it did not. A property of the trial arm in a model-based meta-analysis, not of an individual patient.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (arm did not receive acetaminophen)",
      notes = "Enters as cov_acetaminophen_e0 * ACETAMINOPHEN. Dose-independent: arms at 1500, 2000, 3000 and 4000 mg/day all receive the same effect (Results: 'no dose response for liver abnormality was observed for the acetaminophen dose range (1500-4000 mg/day)'). The single ibuprofen + acetaminophen combination arm (Doherty 2011) was 'treated as acetaminophen in the final analysis', so set ACETAMINOPHEN = 1 for it; the model gives an arm with ACETAMINOPHEN = 1 the acetaminophen effect whatever TRT_COMPARATOR is.",
      source_name = "ace (Sethi 2024 Fig 3 labels; 'Acetaminophen' rows of Table 3 and Supplementary Table S4)"
    ),
    TRT_COMPARATOR = list(
      description = "Binary study-arm treatment indicator: 1 = the arm received one of the non-acetaminophen active treatments pooled by the source (oral diclofenac + misoprostol, oral ibuprofen, oral naproxen, or topical levobunolol), 0 = it did not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (arm did not receive a non-acetaminophen active treatment)",
      notes = "Member of the TRT_<treatment> pattern family. The source estimated one shared effect for these four drugs 'due to the limited number of studies and no distinct differences in the reported liver abnormality event rates for drugs other than acetaminophen' and labels it 'Other drugs' in Table 3 and Supplementary Table S4. Enters as cov_trt_comparator_e0 * TRT_COMPARATOR * (1 - ACETAMINOPHEN). The comparators contributed 880 subjects in 6 arms (Table 2).",
      source_name = "Other drugs (Sethi 2024 Table 3 and Supplementary Table S4); dic / ibu / lev / nap (Fig 3 labels)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4869L,
    n_studies = 15L,
    n_arms = 35L,
    age_range = "trial mean ages 29-70.3 years (Table 1); healthy-volunteer trials mean 31.7 years, patient trials mean 60 years (Discussion)",
    weight_range = "not reported",
    race_ethnicity = "not reported",
    disease_state = "osteoarthritis of the hip and/or knee (8 trials), healthy volunteers (4 trials), and mild-to-moderate asthma, open-angle glaucoma, and patients stabilized on warfarin therapy (1 trial each)",
    dose_range = "oral acetaminophen 1500-4000 mg/day (1500 mg in 1 trial, 2000 mg in 3, 3000 mg in 3, 4000 mg in 11, counting trials with more than one acetaminophen arm once per arm)",
    regions = "not reported",
    notes = "Study-arm-level MBMA. Arm and subject counts are Table 2 totals: acetaminophen 2920 subjects in 20 arms, diclofenac 227 (1 arm), ibuprofen 353 (3 arms), levobunolol 9 (1 arm), naproxen 291 (1 arm), placebo 1069 (9 arms). By threshold, 13 arms (6 trials) reported > 0-1 x ULN, 24 arms (10 trials) > 1.5-2 x ULN and 21 arms (9 trials) > 3 x ULN; three trials reported all three. Treatment duration 2-4 weeks in 8 trials, 6-8 weeks in 2 and 12-26 weeks in 5. Time to outcome, population type (healthy vs diseased) and age were tested as covariates and none was significant. Event counts were modelled as binomial, fit by generalized least squares (R nlme::gnls) with the normal approximation and per-arm variance P(1 - P) / N (Eqs 5-6)."
  )

  paper_specific_compartments <- c("prob_aminotransferase_gt1uln")

  ini({
    # ==================================================================
    # Sethi 2024 liver-safety MBMA, final model (Eqs 3-4, Methods):
    #
    #   P(event)_ijk = eo_ik + ( f(Drug_ij) + f(threshold, beta)_add )   (3)
    #   f(threshold)_add = pi1.add * (threshold = '>1.5-2uln')
    #                    + pi2.add * (threshold = '> 3uln')              (4)
    #
    # The ADDITIVE form (Eqs 3-4), not the multiplicative form of Eqs 1-2,
    # is the final model: only the additive form reproduces Table S4 for
    # both drug classes. Under Eqs 1-2 the ratio of the > 1.5-2 x ULN to the
    # > 0-1 x ULN drug effect would be the same for acetaminophen and the
    # comparators, but it is 1.35/23.58 = 0.0573 and 1.30/23.54 = 0.0552,
    # and at > 3 x ULN the two drugs' effects even differ in sign
    # (+0.01 and -0.03 percentage points). Under Eqs 3-4 the differences are
    # constant: -22.23 / -22.24 and -23.57 / -23.57.
    #
    # NO PARAMETER TABLE IS PRINTED. Table 3 (placebo-adjusted risk) and
    # Supplementary Table S4 (absolute risk) give the model's simulated
    # typical predictions, in percent, as the 'mean parameter estimates
    # based on maximum likelihood model predictions' over 1000 draws from
    # the variance-covariance matrix. In a model that is additive in its
    # parameters these means equal the predictions at the estimates, so the
    # parameters are recovered exactly (to print rounding) by differences
    # of the printed cells. Values are converted from percent to
    # probability (divided by 100).
    # ==================================================================

    # Background (placebo) probability per threshold. The source fits these
    # non-parametrically per trial (eo_ik) and does not print the per-trial
    # values; the typical background used for the paper's own simulations
    # is printed, so each is fixed to that value.
    e0_gt1uln <- fixed(0.0548)
    label("Background (placebo) probability of an ALT/AST elevation > 0-1 x ULN (fraction)") # Supplementary Table S4, 'Placebo/background' > 0-1 ULN = 5.48 %
    e0_gt1p5uln <- fixed(0.006)
    label("Background (placebo) probability of an ALT/AST elevation > 1.5-2 x ULN (fraction)") # Supplementary Table S4, 'Placebo/background' > 1.5-2 ULN = 0.6 %
    e0_gt3uln <- fixed(0.0025)
    label("Background (placebo) probability of an ALT/AST elevation > 3 x ULN (fraction)") # Supplementary Table S4, 'Placebo/background' > 3 ULN = 0.25 %

    # Drug effects at the reference > 0-1 x ULN threshold, where the
    # threshold shift is zero, so Table 3's placebo-adjusted risk at that
    # threshold IS the drug parameter.
    cov_acetaminophen_e0 <- 0.2358
    label("Additive acetaminophen effect on the event probability at the > 0-1 x ULN reference threshold (fraction)") # back-solved by the maintainers (not a printed parameter): Table 3, Acetaminophen 1500-4000 mg/day > 0-1 x ULN placebo-adjusted = 23.58 % (= S4 29.06 - 5.48)
    cov_trt_comparator_e0 <- 0.2354
    label("Additive effect of the pooled non-acetaminophen active treatments on the event probability at the > 0-1 x ULN reference threshold (fraction)") # back-solved by the maintainers (not a printed parameter): Table 3, 'Other drugs' > 0-1 x ULN placebo-adjusted = 23.54 % (= S4 29.02 - 5.48)

    # Threshold shifts of the drug effect (pi1.add, pi2.add), from the
    # acetaminophen rows. The comparator rows give -22.24 and -23.57.
    pi_add_gt1p5uln <- -0.2223
    label("Additive shift of the drug effect at the > 1.5-2 x ULN threshold relative to > 0-1 x ULN; paper: pi1.add (fraction)") # back-solved by the maintainers (not a printed parameter): Table 3 Acetaminophen 1.35 - 23.58 = -22.23 %
    pi_add_gt3uln <- -0.2357
    label("Additive shift of the drug effect at the > 3 x ULN threshold relative to > 0-1 x ULN; paper: pi2.add (fraction)") # back-solved by the maintainers (not a printed parameter): Table 3 Acetaminophen 0.01 - 23.58 = -23.57 %

    # ==================================================================
    # Residual error. The source weights each arm by the binomial variance
    # sigma^2 = P (1 - P) / N (Eq 6) and estimates no residual parameter, so
    # nothing here is source-derived. The placeholder lets the nlmixr2
    # observation machinery accept the model for forward simulation, as in
    # the other prob_<endpoint> models (Checchio_2017_psoriasis_pasi_landmark_mbma).
    # To simulate an observed arm proportion, draw the event count from
    # binomial(N, P) instead.
    # ==================================================================
    addSd_prob_aminotransferase_gt1uln <- fixed(0.001)
    label("Placeholder additive residual SD on prob_aminotransferase_gt1uln; NOT from the source, which uses binomial weighting P(1 - P)/N (fraction)")
  })

  model({
    # Arm classification used by the final model: an arm with acetaminophen
    # (including the ibuprofen + acetaminophen combination) takes the
    # acetaminophen effect; any other active arm takes the shared
    # comparator effect; a placebo arm takes neither.
    comparatorOnly <- TRT_COMPARATOR * (1 - ACETAMINOPHEN)
    activeArm <- ACETAMINOPHEN + comparatorOnly

    # f(Drug) at the reference threshold, Eq 3
    f_drug <- cov_acetaminophen_e0 * ACETAMINOPHEN + cov_trt_comparator_e0 * comparatorOnly

    # Eqs 3-4: the threshold shift applies to the drug effect only, so a
    # placebo arm returns e0_k for every threshold.
    prob_aminotransferase_gt1p5uln <- e0_gt1p5uln + f_drug + pi_add_gt1p5uln * activeArm
    prob_aminotransferase_gt3uln <- e0_gt3uln + f_drug + pi_add_gt3uln * activeArm

    prob_aminotransferase_gt1uln <- e0_gt1uln + f_drug
    prob_aminotransferase_gt1uln ~ add(addSd_prob_aminotransferase_gt1uln)
  })
}
