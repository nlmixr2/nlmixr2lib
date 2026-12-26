Burger_2015_hrze_bacterialload <- function() {
  description <- "Biphasic (smooth bilinear) model for the decline in sputum log10 colony-forming-unit (CFU) count of Mycobacterium tuberculosis over the first 14 days of treatment with the standard four-drug fixed-dose combination Rifafour e-275 (rifampicin, isoniazid, pyrazinamide and ethambutol; the control arm), in adults with sputum-smear-positive pulmonary tuberculosis in the NC001 early-bactericidal-activity (EBA) trial. The rate of decline lambda(t) moves smoothly from an early rate lambda1 to a late rate lambda2 along a hyperbolic tangent centred on a node kappa with width gamma; integrating it gives log10 CFU(t) = alpha - beta1 * t - beta2 * gamma * log(cosh((t - kappa) / gamma) / cosh(kappa / gamma)), with beta1 = (lambda1 + lambda2) / 2 and beta2 = (lambda2 - lambda1) / 2. Treatment arm 'Rifafour' of Model 1 (Student t errors, 'default' Wishart prior), a Bayesian nonlinear mixed-effects model fitted in OpenBUGS jointly to all six NC001 arms with every parameter arm-specific; the typical values are the posterior means. Only the between-subject variance of beta2 can be recovered from the publication (back-solved from the posterior predictive interval of beta2); the other random effects and the residual error are not reported and are fixed to zero. A regression on time since the start of treatment with no differential equations, no drug exposure and no dosing events."
  reference <- paste(
    "Burger DA, Schall R. A Bayesian nonlinear mixed-effects regression",
    "model for the characterization of early bactericidal activity of",
    "tuberculosis drugs. J Biopharm Stat. 2015;25(6):1247-1271.",
    "doi:10.1080/10543406.2014.971170.",
    "Structure from Equations 12-17; posterior means from Supplementary",
    "Table B.1 (arm 'Rifafour (N=10)').",
    sep = " "
  )
  vignette <- "Burger_2015_tb_eba"
  paper_specific_parameters <- c("node_time", "node_width")
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "log10 CFU count in sputum (log_cfu); no drug concentration"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    disease_state = "Adults with sputum-smear-microscopy-positive pulmonary tuberculosis enrolled in the NC001 14-day early-bactericidal-activity trial (Diacon et al. 2012, Lancet 380:986-993).",
    dose_range = "the standard four-drug fixed-dose combination Rifafour e-275 (rifampicin, isoniazid, pyrazinamide and ethambutol; the control arm) for 14 days, at the NC001 doses (reported in Diacon et al. 2012, not restated in Burger 2015). The arm is fixed by the model file; there is no dose input.",
    sampling = "Overnight sputum collected daily from Day -2 to Day 14 for CFU count on solid medium (Burger 2015 Table 1, trial NC001).",
    notes = "Burger 2015 Section 4.2 and Table 4: all randomized patients of the arm were used ('Rifafour (N=10)'). Zero CFU counts were treated as left-censored at log10 CFU < 1. The NC001 trial comprised 85 randomized patients in six arms (15 per experimental arm, 10 on Rifafour); the six arms were fitted jointly but share no parameter."
  )

  ini({
    # -----------------------------------------------------------------------
    # Typical values: posterior means of Model 1, Supplementary Table B.1
    # ('Model 1 - Inferential Statistics for Regression Model Parameters'),
    # arm 'Rifafour (N=10)'. Time is in days since the start of treatment; log is
    # log10 (Section 2.1). The random effects of alpha, beta1 and beta2 are
    # ADDITIVE normal (Equation 16), and kappa and gamma are truncated normal
    # (Equation 17), so all five are carried untransformed.
    # -----------------------------------------------------------------------
    e0_cfu <- 5.507; label("Intercept alpha: log10 CFU count at the start of treatment (log10 CFU)") # Table B.1 'alpha Rifafour (N=10) 5.507 [4.923; 6.094]'
    slope_avg_cfu <- 0.150; label("beta1: mean of the early and late rates of decline, (lambda1 + lambda2) / 2 (log10 CFU/day)") # Table B.1 'beta1 Rifafour (N=10) 0.150 [0.072; 0.230]'
    slope_hdiff_cfu <- -0.004; label("beta2: half the late-minus-early difference in the rate of decline, (lambda2 - lambda1) / 2 (log10 CFU/day)") # Table B.1 'beta2 Rifafour (N=10) -0.004 [-0.128; 0.118]'
    node_time <- 5.446; label("Node kappa: time at which the rate of decline is midway between lambda1 and lambda2 (day)") # Table B.1 'kappa Rifafour (N=10) 5.446 [2.116; 10.570]'; prior Uniform(2, 11) (Section 3.1)
    node_width <- 1.069; label("Smoothness gamma: width of the transition from lambda1 to lambda2 (day)") # Table B.1 'gamma Rifafour (N=10) 1.069 [0.151; 1.955]'; prior Uniform(0.1, 2) (Section 3.1); the posterior is essentially the prior

    # -----------------------------------------------------------------------
    # Between-subject variability. Model 1 has an unstructured 3 x 3
    # covariance Omega_j for (alpha, beta1, beta2) (Equation 16) and
    # truncated-normal variances for kappa and gamma (Equation 17); none is
    # printed. The beta2 variance alone is recoverable: Table B.1 row
    # 'beta2f' is the posterior predictive distribution of a future
    # patient's beta2 (Section 3.9), marginally N(mu_beta2, omega^2) mixed
    # over the posterior, so omega^2 = SD(beta2f)^2 - SD(beta2)^2 with each
    # SD = 95% BCI width / (2 * 1.96). The others are fixed to zero.
    # -----------------------------------------------------------------------
    etae0_cfu ~ fixed(0) # Omega_j[alpha, alpha] not reported in Burger 2015
    etaslope_avg_cfu ~ fixed(0) # Omega_j[beta1, beta1] not reported in Burger 2015
    etaslope_hdiff_cfu ~ 0.03455 # Table B.1 'beta2f Rifafour (N=10) -0.003 [-0.381; 0.388]' and 'beta2 -0.004 [-0.128; 0.118]': (width_f / 3.92)^2 - (width / 3.92)^2, SD 0.186 log10 CFU/day
    etanode_time ~ fixed(0) # sigma_kappa_j not reported in Burger 2015
    etanode_width ~ fixed(0) # sigma_gamma_j not reported in Burger 2015

    # -----------------------------------------------------------------------
    # Residual error: Student t with arm-specific scale sigma_epsilon_j and
    # degrees of freedom nu_j (Equation 18), neither reported. Encoded as an
    # additive error on the log10 scale, fixed to zero.
    # -----------------------------------------------------------------------
    addSd_log_cfu <- fixed(0); label("Additive residual error on log10 CFU; not reported in source (log10 CFU)") # sigma_epsilon_j and nu_j of Equation 18 not reported in Burger 2015
  })

  model({
    # 1. Individual parameters, additive random effects (Equations 16-17).
    alpha <- e0_cfu + etae0_cfu
    beta1 <- slope_avg_cfu + etaslope_avg_cfu
    beta2 <- slope_hdiff_cfu + etaslope_hdiff_cfu
    kappa <- node_time + etanode_time
    gam <- node_width + etanode_width

    # Early and late rates of decline (Section 2.2.1): for this arm the
    # typical values are lambda1 = 0.155 and lambda2 = 0.146 log10 CFU/day
    # (Table B.1 'lambda1' and 'lambda2' rows).
    slope1_cfu <- beta1 - beta2
    slope2_cfu <- beta1 + beta2

    # 2. Equation 15. log(cosh(x)) is written as |x| + log(1 + exp(-2|x|))
    #    (the log(2) terms cancel in the ratio), which equals the printed
    #    log((e^x + e^-x) / (e^y + e^-y)) and does not overflow for a narrow
    #    transition far from the node.
    xa <- abs((time - kappa) / gam)
    xb <- abs(kappa / gam)
    lcosh_ratio <- (xa + log(1 + exp(-2 * xa))) - (xb + log(1 + exp(-2 * xb)))

    # 3. Prediction; time is days since the start of treatment, and the
    #    model gives log_cfu = alpha at time 0.
    log_cfu <- alpha - beta1 * time - beta2 * gam * lcosh_ratio

    log_cfu ~ add(addSd_log_cfu)
  })
}
