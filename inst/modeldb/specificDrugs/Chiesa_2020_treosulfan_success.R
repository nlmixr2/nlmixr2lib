Chiesa_2020_treosulfan_success <- function() {
  description <- paste(
    "Exposure-response model for the probability of transplant success",
    "(alive at last follow-up with myeloid donor engraftment above 20%) as a",
    "quadratic function of the natural log of the cumulative treosulfan",
    "AUC(0-inf) over the three conditioning doses, in children receiving",
    "treosulfan-fludarabine conditioning before allogeneic haematopoietic",
    "stem cell transplantation (Chiesa 2020). Binomial generalised linear",
    "model with a complementary log-log link, so",
    "prob = 1 - exp(-exp(b0 + b1 * log(AUC) + b2 * log(AUC)^2)); the",
    "probability peaks at 82% at a cumulative AUC of 4,829 mg*h/L, the basis",
    "of the proposed 4,800 mg*h/L target (range 3,840-6,000).",
    "The printed coefficients are rounded too coarsely to reproduce that",
    "maximum (they place it at 5,460 mg*h/L with a probability of essentially 1), so b2 and b0 are",
    "recovered from the paper's own stated predictions, each still rounding",
    "to its printed value; see the ini() comments and the vignette.",
    "The cumulative AUC is an input covariate, computed per patient as the",
    "sum of the three doses divided by individual clearance from",
    "modellib('Chiesa_2020_treosulfan'). Algebraic and deterministic: no",
    "ODE, no IIV."
  )
  reference <- "Chiesa R, Standing JF, Winter R, Nademi Z, Chu J, Pinner D, Kloprogge F, McLellen S, Amrolia PJ, Rao K, Lucchini G, Silva J, Ciocarlie O, Lazareva A, Gennery AR, Doncheva B, Cant AJ, Hambleton S, Flood T, Rogerson E, Devine K, Prunty H, Heales S, Veys P, Slatter M. Proposed Therapeutic Range of Treosulfan in Reduced Toxicity Pediatric Allogeneic Hematopoietic Stem Cell Transplant Conditioning: Results From a Prospective Trial. Clin Pharmacol Ther. 2020;108(2):264-273. doi:10.1002/cpt.1715. Coefficients from Table 2 'Quadratic model parameters' and the Results section 'PD modeling and dosing simulations'."
  vignette <- "Chiesa_2020_treosulfan"
  units <- list(
    time = "day",
    dosing = "n/a (exposure-response model; treosulfan exposure enters as the AUC_TREOSULFAN_COURSE covariate, not as a dose record)",
    concentration = "prob_hsct_success (probability, 0-1); not a drug concentration"
  )

  covariateData <- list(
    AUC_TREOSULFAN_COURSE = list(
      description = "Cumulative treosulfan plasma AUC(0-inf) over the whole three-dose conditioning course",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Chiesa 2020 Methods 'PK model building': 'A cumulative AUC(0-inf) calculated from the sum of all three doses administered divided by the individual clearance estimate was generated for each patient.' Generate it with modellib('Chiesa_2020_treosulfan') as (dose1 + dose2 + dose3) / cl. Entered as its natural logarithm (Methods: 'logAUC was the natural logarithm of cumulative AUC(0-inf)'). Cohort range about 2,300-14,650 mg*h/L; medians 4,521 / 5,204 / 4,590 mg*h/L for the 30 / 36 / 42 g/m^2 dose groups (Results 'PK modeling'). Must be > 0.",
      source_name = "cumulative AUC(0-inf)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    age_range = "2-200 months (median 19)",
    weight_range = "4.3-55.5 kg (median 10)",
    disease_state = "Children receiving treosulfan-fludarabine conditioning before allogeneic haematopoietic stem cell transplantation, 91% for primary immune deficiency. 11 of 87 died and 12 of 87 had myeloid donor engraftment of 20% or less at last follow-up.",
    dose_range = "Treosulfan 10, 12 or 14 g/m^2 per dose by age band, 2 h IV infusion once daily for 3 days (30, 36 or 42 g/m^2 total).",
    regions = "United Kingdom (multicentre)",
    notes = "Prospective phase II trial, follow-up at least 1 year (median 16 months). The probability of success was fitted to the binary outcome with a generalised linear model in R; logit, probit and complementary log-log links were compared and the complementary log-log had the lowest AIC (Results). Bootstrap (10,000 samples) median of the AUC maximising success 4,876 mg*h/L (95% CI 1,623-10,839)."
  )

  paper_specific_parameters <- c("cloglog_ref")

  ini({
    # Linear predictor (Methods): rho = b0 + b1 * logAUC + b2 * logAUC^2,
    # complementary log-log link, so prob = 1 - exp(-exp(rho)). The
    # maximising log AUC is -b1 / (2 * b2).
    #
    # Table 2 prints b0 = -138, b1 = 32.7, b2 = -1.9. At those values the
    # maximum lies at exp(32.7 / 3.8) = 5,460 mg*h/L with probability 1.000,
    # not at the 4,829 mg*h/L and 82% that the Results report, because the
    # curve is a small difference of two large terms. The Results also
    # state 82% at 4,800 and 78% / 79% at the 80% / 125% bounds of that
    # target (3,840 / 6,000 mg*h/L). b1 is kept as printed. b2 is set so the
    # maximum falls at 4,829: -32.7 / (2 * log(4829)) = -1.92752 (prints as
    # -1.9). b0 is then pinned by the four printed probabilities, which all
    # round correctly only for b0 in [-138.164, -138.156]; the midpoint
    # -138.16 is used (prints as -138). The resulting curve also runs from
    # 0.45 at 2,321 to 0.15 at 14,647 mg*h/L, the ends of the Figure 3a
    # fitted line.
    cloglog_ref <- -138.16; label("Intercept of the complementary log-log linear predictor for transplant success (unitless)") # Table 2 'Quadratic model parameters' b0 -138 (RSE 56%; 95% CI -310, -2.81); refined to -138.16 from the Results probabilities 82% at 4,829 and 4,800, 78% at 3,840 and 79% at 6,000 mg*h/L
    cov_logauc_cloglog <- 32.7; label("Linear coefficient of log cumulative AUC on the complementary log-log scale, per natural-log unit of AUC in mg*h/L (unitless)") # Table 2 'Quadratic model parameters' b1 32.7 (RSE 55%; 95% CI 1.27, 72.7)
    cov_logauc_cloglog_quad <- -1.92752; label("Quadratic coefficient of log cumulative AUC on the complementary log-log scale, per squared natural-log unit of AUC in mg*h/L (unitless)") # Table 2 'Quadratic model parameters' b2 -1.9 (RSE 54%; 95% CI -4.25, -0.105); refined to -32.7 / (2 * log(4829)) so the maximum lies at the Results value 4,829 mg*h/L

    addSd_prob_hsct_success <- fixed(0.001); label("Placeholder additive residual SD on the success probability; the source likelihood is binomial, so there is no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    log_auc <- log(AUC_TREOSULFAN_COURSE)
    cloglog_hsct_success <- cloglog_ref + cov_logauc_cloglog * log_auc + cov_logauc_cloglog_quad * log_auc^2
    prob_hsct_success <- 1 - exp(-exp(cloglog_hsct_success))

    prob_hsct_success ~ add(addSd_prob_hsct_success)
  })
}
