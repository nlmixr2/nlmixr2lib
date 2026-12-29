Xu_2023_sarscov2_antibody_clones <- function() {
  description <- "QSP (theoretical viral dynamics; no data fit). Simplified multi-antibody model of SARS-CoV-2 infection (Xu 2023 Equations 19-21) with five antibody clones that compete for the same virus. Each clone binds free virus reversibly with its own association and dissociation rate constants; its virus-antibody complex is removed first-order and stimulates production of that clone (positive feedback). Each clone decays first-order towards its own floor w_i, which stands in for maintenance by environmental antigen-like substances. Used by the authors to show selection of fast-binding antibodies (Figure 6), protection by a high level of a weakly binding antibody (Figure 7), self-reinfection and chronic infection (Figure 11). A clone with zero initial amount and zero floor stays identically zero, so fewer than five clones are simulated by zeroing the unused ones. Every value is an author-chosen illustrative constant, so all parameters are fixed and the model carries no IIV and no residual error. The virus inoculum is a dose into the virus compartment."
  reference <- paste(
    "Xu Y, Wang L, Xu D, Zeng Y, Cao M, Gao X, Chen Y, Sun J, Ruan J, Liu W, Wang X, Yang Q.",
    "A Novel Mathematical Model That Predicts the Protection Time of SARS-CoV-2 Antibodies.",
    "Viruses. 2023;15(2):586. doi:10.3390/v15020586"
  )
  vignette <- "Xu_2023_sarscov2_antibody_dynamics"

  dosing <- c("virus")

  # One free-antibody state and one virus-antibody complex per clone i
  # (the paper's y_i and x_i, i = 1..5). The clone index is the paper's own
  # antibody numbering, not a compartment ordinal.
  paper_specific_compartments <- c(
    "complex_ab1",
    "igg_ab1",
    "complex_ab2",
    "igg_ab2",
    "complex_ab3",
    "igg_ab3",
    "complex_ab4",
    "igg_ab4",
    "complex_ab5",
    "igg_ab5"
  )

  # Paper-specific constants with no registered stem: each clone's floor
  # w_i (maintenance by environmental antigen-like substances) and its
  # initial free amount y_i(0).
  paper_specific_parameters <- c(
    "w_ab1",
    "w_ab2",
    "w_ab3",
    "w_ab4",
    "w_ab5",
    "igg0_ab1",
    "igg0_ab2",
    "igg0_ab3",
    "igg0_ab4",
    "igg0_ab5"
  )

  units <- list(
    time = "day",
    dosing = "virions",
    concentration = "virions for virus and the complexes; antibody molecules for igg_ab1-igg_ab5 (Xu 2023 gives no units: the axes read 'Concentration' and 'Simulation Time', and Section 3.7 reads the simulation time as days)"
  )

  compartmentData <- list(
    complex_ab1 = list(
      analyte = "SARS-CoV-2 virus bound to antibody clone 1 (the paper's x_1)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg_ab1 = list(
      analyte = "free neutralising antibody clone 1 (the paper's y_1)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_ab2 = list(
      analyte = "SARS-CoV-2 virus bound to antibody clone 2 (the paper's x_2)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg_ab2 = list(
      analyte = "free neutralising antibody clone 2 (the paper's y_2)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_ab3 = list(
      analyte = "SARS-CoV-2 virus bound to antibody clone 3 (the paper's x_3)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg_ab3 = list(
      analyte = "free neutralising antibody clone 3 (the paper's y_3)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_ab4 = list(
      analyte = "SARS-CoV-2 virus bound to antibody clone 4 (the paper's x_4)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg_ab4 = list(
      analyte = "free neutralising antibody clone 4 (the paper's y_4)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_ab5 = list(
      analyte = "SARS-CoV-2 virus bound to antibody clone 5 (the paper's x_5)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg_ab5 = list(
      analyte = "free neutralising antibody clone 5 (the paper's y_5)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus (the paper's z)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = "None (theoretical model; no individual or summary data were fitted)",
    n_studies = 0L,
    disease_state = "Natural SARS-CoV-2 infection (illustrative typical host)",
    dose_range = "Virus inoculum of 1 virion at time 0 (Figures 6, 7 and 11)",
    regions = "not applicable (fully in silico)",
    notes = paste(
      "Xu 2023 is a theoretical model with author-chosen illustrative constants listed in figure",
      "captions; nothing is fitted. The ini() defaults are the five-clone parameter set of Figure 6:",
      "every clone has dissociation constant k-2/k2 = 1e-9 but a different association rate constant.",
      "Figure 7 (two clones) and Figure 11 (one clone) set the unused clones to zero."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # ALL PARAMETERS ARE fixed(): Xu 2023 fits nothing. Values are the
    # Figure 6 caption set. Shared constants k1, k3, k4, k5 and k6 take
    # the same values in Figures 6, 7 and 11.
    # ------------------------------------------------------------------
    lkgrow <- fixed(log(0.1))
    label("Virus replication rate constant, k1 (1/day)") # Figure 6 caption: k1 = 0.1
    lkel_complex <- fixed(log(1))
    label("Removal rate constant of the virus-antibody complexes, k3 (1/day)") # Figure 6 caption: k3 = 1
    lkstim <- fixed(log(2))
    label("Antibody induction rate constant per virus-antibody complex, k4 (1/day)") # Figure 6 caption: k4 = 2
    lkel_virus <- fixed(log(0.02))
    label("Virus degradation rate constant, k5 (1/day)") # Figure 6 caption: k5 = 0.02
    lkdeg <- fixed(log(0.02))
    label("Antibody degradation rate constant towards the floor w_i, k6 (1/day)") # Figure 6 caption: k6 = 0.02

    lkon_ab1 <- fixed(log(1e-5))
    label("Association rate constant of antibody clone 1 with virus, K1on (1/(virions*day))") # Figure 6 caption: k2 = 1 x 10^-5 for antibody 1
    lkoff_ab1 <- fixed(log(1e-14))
    label("Dissociation rate constant of the clone-1 complex, K1off (1/day)") # Figure 6 caption: k-2 = 1 x 10^-14 for antibody 1
    lkon_ab2 <- fixed(log(9e-6))
    label("Association rate constant of antibody clone 2 with virus, K2on (1/(virions*day))") # Figure 6 caption: k2 = 9 x 10^-6 for antibody 2
    lkoff_ab2 <- fixed(log(9e-15))
    label("Dissociation rate constant of the clone-2 complex, K2off (1/day)") # Figure 6 caption: k-2 = 9 x 10^-15 for antibody 2
    lkon_ab3 <- fixed(log(8e-6))
    label("Association rate constant of antibody clone 3 with virus, K3on (1/(virions*day))") # Figure 6 caption: k2 = 8 x 10^-6 for antibody 3
    lkoff_ab3 <- fixed(log(8e-15))
    label("Dissociation rate constant of the clone-3 complex, K3off (1/day)") # Figure 6 caption: k-2 = 8 x 10^-15 for antibody 3
    lkon_ab4 <- fixed(log(7e-6))
    label("Association rate constant of antibody clone 4 with virus, K4on (1/(virions*day))") # Figure 6 caption: k2 = 7 x 10^-6 for antibody 4
    lkoff_ab4 <- fixed(log(7e-15))
    label("Dissociation rate constant of the clone-4 complex, K4off (1/day)") # Figure 6 caption: k-2 = 7 x 10^-15 for antibody 4
    lkon_ab5 <- fixed(log(6e-6))
    label("Association rate constant of antibody clone 5 with virus, K5on (1/(virions*day))") # Figure 6 caption: k2 = 6 x 10^-6 for antibody 5
    lkoff_ab5 <- fixed(log(6e-15))
    label("Dissociation rate constant of the clone-5 complex, K5off (1/day)") # Figure 6 caption: k-2 = 6 x 10^-15 for antibody 5

    # Floors w_i and initial amounts y_i(0). They can be zero for an unused
    # clone, so they are on the natural scale.
    w_ab1 <- fixed(1)
    label("Floor of antibody clone 1 maintained by environmental antigen-like substances, w1 (molecules)") # Figure 6 caption: w = 1
    w_ab2 <- fixed(1)
    label("Floor of antibody clone 2, w2 (molecules)") # Figure 6 caption: w = 1
    w_ab3 <- fixed(1)
    label("Floor of antibody clone 3, w3 (molecules)") # Figure 6 caption: w = 1
    w_ab4 <- fixed(1)
    label("Floor of antibody clone 4, w4 (molecules)") # Figure 6 caption: w = 1
    w_ab5 <- fixed(1)
    label("Floor of antibody clone 5, w5 (molecules)") # Figure 6 caption: w = 1
    igg0_ab1 <- fixed(1)
    label("Initial free amount of antibody clone 1, y1(0) (molecules)") # Figure 6 caption: y(0) = 1
    igg0_ab2 <- fixed(1)
    label("Initial free amount of antibody clone 2, y2(0) (molecules)") # Figure 6 caption: y(0) = 1
    igg0_ab3 <- fixed(1)
    label("Initial free amount of antibody clone 3, y3(0) (molecules)") # Figure 6 caption: y(0) = 1
    igg0_ab4 <- fixed(1)
    label("Initial free amount of antibody clone 4, y4(0) (molecules)") # Figure 6 caption: y(0) = 1
    igg0_ab5 <- fixed(1)
    label("Initial free amount of antibody clone 5, y5(0) (molecules)") # Figure 6 caption: y(0) = 1
  })

  model({
    kgrow <- exp(lkgrow)
    kel_complex <- exp(lkel_complex)
    kstim <- exp(lkstim)
    kel_virus <- exp(lkel_virus)
    kdeg <- exp(lkdeg)
    kon_ab1 <- exp(lkon_ab1)
    koff_ab1 <- exp(lkoff_ab1)
    kon_ab2 <- exp(lkon_ab2)
    koff_ab2 <- exp(lkoff_ab2)
    kon_ab3 <- exp(lkon_ab3)
    koff_ab3 <- exp(lkoff_ab3)
    kon_ab4 <- exp(lkon_ab4)
    koff_ab4 <- exp(lkoff_ab4)
    kon_ab5 <- exp(lkon_ab5)
    koff_ab5 <- exp(lkoff_ab5)

    # Net binding flux of each clone (association minus dissociation), the
    # summand of Xu 2023 Equation 21.
    bind_ab1 <- kon_ab1 * igg_ab1 * virus - koff_ab1 * complex_ab1
    bind_ab2 <- kon_ab2 * igg_ab2 * virus - koff_ab2 * complex_ab2
    bind_ab3 <- kon_ab3 * igg_ab3 * virus - koff_ab3 * complex_ab3
    bind_ab4 <- kon_ab4 * igg_ab4 * virus - koff_ab4 * complex_ab4
    bind_ab5 <- kon_ab5 * igg_ab5 * virus - koff_ab5 * complex_ab5

    # Xu 2023 Equations 19 and 20, one pair per clone.
    d/dt(complex_ab1) <- bind_ab1 - kel_complex * complex_ab1
    d/dt(igg_ab1) <- -bind_ab1 + kstim * complex_ab1 - kdeg * (igg_ab1 - w_ab1)
    d/dt(complex_ab2) <- bind_ab2 - kel_complex * complex_ab2
    d/dt(igg_ab2) <- -bind_ab2 + kstim * complex_ab2 - kdeg * (igg_ab2 - w_ab2)
    d/dt(complex_ab3) <- bind_ab3 - kel_complex * complex_ab3
    d/dt(igg_ab3) <- -bind_ab3 + kstim * complex_ab3 - kdeg * (igg_ab3 - w_ab3)
    d/dt(complex_ab4) <- bind_ab4 - kel_complex * complex_ab4
    d/dt(igg_ab4) <- -bind_ab4 + kstim * complex_ab4 - kdeg * (igg_ab4 - w_ab4)
    d/dt(complex_ab5) <- bind_ab5 - kel_complex * complex_ab5
    d/dt(igg_ab5) <- -bind_ab5 + kstim * complex_ab5 - kdeg * (igg_ab5 - w_ab5)

    # Xu 2023 Equation 21.
    d/dt(virus) <- -(bind_ab1 + bind_ab2 + bind_ab3 + bind_ab4 + bind_ab5) - kel_virus * virus + kgrow * virus

    igg_ab1(0) <- igg0_ab1
    igg_ab2(0) <- igg0_ab2
    igg_ab3(0) <- igg0_ab3
    igg_ab4(0) <- igg0_ab4
    igg_ab5(0) <- igg0_ab5
  })
}
