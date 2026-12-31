Zhang_2022_hpa_axis_qsp <- function() {
  description <- paste(
    "QSP. Zhang and Tyson 2022 phenomenological model of the",
    "hypothalamic-pituitary-adrenal (HPA) axis stress response, used to",
    "generate and analyse virtual patients (VPs). Four ODE states in the",
    "'standard form' dX/dt = k*(F(W) - X), F(W) = 1/(1 + exp(-sigma*W)),",
    "W = R0 + sum(R_j*X_j): corticotropin-releasing hormone (CRH), ACTH,",
    "cortisol and glucocorticoid-receptor activity (GR), each a normalised",
    "activity between 0 and 1. Stress drives CRH; CRH drives ACTH; ACTH drives",
    "cortisol; cortisol drives GR. GR represses CRH and ACTH (negative",
    "feedback), and CRH and GR each activate themselves (positive feedback),",
    "which makes the axis bistable or oscillatory for some parameter sets. A",
    "fifth state carries the stress signal: 0.1 at rest, rising exponentially",
    "at rate 0.6 from t = 10 to a peak of about 2 at t = 15 and falling at the",
    "same rate back to 0.1 at t = 20. Default parameters are virtual patient",
    "VP1 ('higher': cortisol stays high after the stress); the other four",
    "published VPs are parameter overrides (see the vignette). Time and all",
    "states are dimensionless. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Zhang T, Tyson JJ. Understanding virtual patients efficiently and",
    "rigorously by combining machine learning with dynamical modelling.",
    "J Pharmacokinet Pharmacodyn. 2022;49(1):117-131.",
    "doi:10.1007/s10928-021-09798-1. PMCID: PMC8837571.",
    "Model equations from Methods Eq. 1-3 and Supplementary Table 1 (the",
    "authors' XPPaut ODE file); parameter values from Supplementary Table 2;",
    "stress time course from Methods and Supplementary Figure 1.",
    sep = " "
  )
  vignette <- "Zhang_2022_hpa_axis_qsp"

  # The four network states are normalised activities of the HPA-axis species
  # of the paper's Fig. 1A; 'stress' is the external stress signal, carried as
  # an ODE state exactly as in the authors' XPPaut file (dStress/dt =
  # kStr*Stress). None maps onto a canonical PK compartment role.
  paper_specific_compartments <- c("crh", "acth", "cortisol", "gr", "stress")
  paper_specific_parameters <- c(
    "k_acth",
    "k_cor",
    "k_crh",
    "k_relaxation_gr",
    "kstress",
    "r0_acth",
    "r0_cor",
    "r0_crh",
    "r0_gr",
    "r_acth_cor",
    "r_cor_gr",
    "r_crh_acth",
    "r_crh_crh",
    "r_gr_acth",
    "r_gr_crh",
    "r_gr_gr",
    "r_stress_crh",
    "sigma_acth",
    "sigma_cor",
    "sigma_crh",
    "sigma_gr",
    "stress0",
    "t_stress_off",
    "t_stress_on",
    "t_stress_peak"
  )

  units <- list(
    time = "time_unit",
    dosing = "none",
    concentration = "unitless (normalised activity between 0 and 1)"
  )

  compartmentData <- list(
    crh = list(
      analyte = "corticotropin-releasing hormone (normalised activity)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    acth = list(
      analyte = "adrenocorticotropic hormone (normalised activity)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    cortisol = list(
      analyte = "cortisol (normalised activity)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    gr = list(
      analyte = "glucocorticoid receptor (normalised activity)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    stress = list(
      analyte = "external stress signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (virtual patients)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Virtual patients representing the cortisol response to a transient",
      "stress, as a theoretical model of post-traumatic stress disorder",
      "(PTSD): 'control' VPs return to their pre-stress cortisol level,",
      "'higher' VPs settle at a higher and 'lower' VPs at a lower level.",
      sep = " "
    ),
    dose_range = "No drug. A transient stress pulse (peak about 2, baseline 0.1) is the only input.",
    notes = paste(
      "Theoretical model, not fitted to data. Virtual patients were generated",
      "by drawing every parameter from a uniform distribution over the ranges",
      "of Supplementary Table 2 and classified by their steady-state cortisol",
      "before vs after the stress (1000 VPs per class, 3000 in total). Five",
      "representative VPs are tabulated: VP1 (higher), VP2 (control; VP1 with",
      "R_CRH^CRH lowered to 5), VP3 (lower), VP4 (control; VP3 with R0_ACTH",
      "lowered to -2.5) and VP5 (control; VP3 with R_GR^GR lowered to 0.7).",
      "This file carries VP1.",
      sep = " "
    )
  )

  ini({
    # Every value is virtual patient VP1 of Supplementary Table 2 (column
    # 'VP1 (higher)'). Nothing in this model was estimated; the authors drew
    # VPs from the ranges in that table, so every parameter is fixed().

    # Basal inputs R0_i: the pseudo-steady state of species i when every
    # regulator is zero. Sampling range [-5, 0].
    r0_crh <- fixed(-4.769)
    label("Basal input to CRH, R0_CRH (unitless)") # Supplementary Table 2, VP1
    r0_acth <- fixed(-4.6243)
    label("Basal input to ACTH, R0_ACTH (unitless)") # Supplementary Table 2, VP1
    r0_cor <- fixed(-0.13298)
    label("Basal input to cortisol, R0_COR (unitless)") # Supplementary Table 2, VP1
    r0_gr <- fixed(-3.934)
    label("Basal input to GR, R0_GR (unitless)") # Supplementary Table 2, VP1

    # Interaction weights R_j^i: influence of species j on species i.
    # Activating weights are sampled from [0, 10], inhibitory GR weights on
    # CRH and ACTH from [-10, 0].
    r_stress_crh <- fixed(4.4088)
    label("Activation of CRH by stress, R_SS^CRH (unitless)") # Supplementary Table 2, VP1
    r_crh_crh <- fixed(6.7519)
    label("CRH positive feedback on itself, R_CRH^CRH (unitless)") # Supplementary Table 2, VP1
    r_gr_crh <- fixed(-7.0634)
    label("GR negative feedback on CRH, R_GR^CRH (unitless)") # Supplementary Table 2, VP1
    r_crh_acth <- fixed(5.3218)
    label("Activation of ACTH by CRH, R_CRH^ACTH (unitless)") # Supplementary Table 2, VP1
    r_gr_acth <- fixed(-8.1015)
    label("GR negative feedback on ACTH, R_GR^ACTH (unitless)") # Supplementary Table 2, VP1
    r_acth_cor <- fixed(4.1263)
    label("Activation of cortisol by ACTH, R_ACTH^COR (unitless)") # Supplementary Table 2, VP1
    r_cor_gr <- fixed(0.10454)
    label("Activation of GR by cortisol, R_COR^GR (unitless)") # Supplementary Table 2, VP1
    r_gr_gr <- fixed(5.1742)
    label("GR positive feedback on itself, R_GR^GR (unitless)") # Supplementary Table 2, VP1

    # Relaxation rate constants k_i: rate of approach of species i to its
    # pseudo-steady state F(W_i). Sampling range [0, 10].
    k_crh <- fixed(8.3713)
    label("CRH relaxation rate constant, k_CRH (1/time_unit)") # Supplementary Table 2, VP1
    k_acth <- fixed(9.6369)
    label("ACTH relaxation rate constant, k_ACTH (1/time_unit)") # Supplementary Table 2, VP1
    k_cor <- fixed(4.3075)
    label("Cortisol relaxation rate constant, k_COR (1/time_unit)") # Supplementary Table 2, VP1
    k_relaxation_gr <- fixed(5.4486)
    label("GR relaxation rate constant, k_GR (1/time_unit)") # Supplementary Table 2, VP1

    # Steepness sigma of the logistic F(W, sigma). Methods Eq. 2 writes a
    # single sigma; the authors' ODE file uses 2 for CRH, ACTH and cortisol and
    # 5 for GR. Not part of the VP sampling.
    sigma_crh <- fixed(2)
    label("Logistic steepness for CRH (unitless)") # Supplementary Table 1, F(W_CRH, 2)
    sigma_acth <- fixed(2)
    label("Logistic steepness for ACTH (unitless)") # Supplementary Table 1, F(W_ACTH, 2)
    sigma_cor <- fixed(2)
    label("Logistic steepness for cortisol (unitless)") # Supplementary Table 1, F(W_COR, 2)
    sigma_gr <- fixed(5)
    label("Logistic steepness for GR (unitless)") # Supplementary Table 1, F(W_GR, 5)

    # Stress signal, identical for every VP. Resting level 0.1; from
    # t_stress_on it grows exponentially at kstress until t_stress_peak
    # (0.1*exp(0.6*5) = 2.01), then decays at the same rate until
    # t_stress_off, where it is back at 0.1 and stays there.
    stress0 <- fixed(0.1)
    label("Resting stress level (unitless)") # Methods; Supplementary Table 1, Stress(0) = 0.1
    kstress <- fixed(0.6)
    label("Exponential rise and decay rate of the stress pulse (1/time_unit)") # Methods; Supplementary Table 1, kStr = 0.6 and -0.6
    t_stress_on <- fixed(10)
    label("Time the stress pulse starts to rise (time_unit)") # Methods; Supplementary Table 1
    t_stress_peak <- fixed(15)
    label("Time the stress pulse peaks and starts to decay (time_unit)") # Methods; Supplementary Table 1
    t_stress_off <- fixed(20)
    label("Time the stress pulse is back at its resting level (time_unit)") # Supplementary Figure 1; Results, Stress = 0.1 before and after
  })

  model({
    # Piecewise growth rate of the stress signal (Supplementary Table 1:
    # kStr = 0 before t = 10, +0.6 from 10 to 15, -0.6 after 15). The decay
    # stops at t_stress_off, where stress is back at stress0 (Supplementary
    # Figure 1); set t_stress_off very large for the literal reading of the
    # table, in which stress keeps decaying towards zero.
    kstr <- 0
    if (t >= t_stress_on & t < t_stress_peak) {
      kstr <- kstress
    }
    if (t >= t_stress_peak & t < t_stress_off) {
      kstr <- -kstress
    }
    d/dt(stress) <- kstr * stress
    stress(0) <- stress0

    # Net inputs W_i = R0_i + sum_j R_j^i * X_j (Methods Eq. 3; Supplementary
    # Table 1).
    w_crh <- r0_crh + r_crh_crh * crh + r_stress_crh * stress + r_gr_crh * gr
    w_acth <- r0_acth + r_crh_acth * crh + r_gr_acth * gr
    w_cor <- r0_cor + r_acth_cor * acth
    w_gr <- r0_gr + r_cor_gr * cortisol + r_gr_gr * gr

    # Pseudo-steady states F(W_i, sigma) = 1/(1 + exp(-sigma*W_i)) = expit(sigma*W_i) (Methods
    # Eq. 2).
    f_crh <- expit(sigma_crh * w_crh)
    f_acth <- expit(sigma_acth * w_acth)
    f_cor <- expit(sigma_cor * w_cor)
    f_gr <- expit(sigma_gr * w_gr)

    # Standard-form ODEs dX_i/dt = k_i*(F_i - X_i) (Methods Eq. 1).
    # Initial activities are not reported; all start at zero, which puts each
    # VP on the low (unstressed) branch the paper assumes before the stress
    # ('position 1' of Fig. 4 and 8). The pre-stress window (t < 10) lets the
    # state settle to that steady state.
    d/dt(crh) <- k_crh * (f_crh - crh)
    d/dt(acth) <- k_acth * (f_acth - acth)
    d/dt(cortisol) <- k_cor * (f_cor - cortisol)
    d/dt(gr) <- k_relaxation_gr * (f_gr - gr)
  })
}
