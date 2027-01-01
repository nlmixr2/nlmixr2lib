Xu_2023_sarscov2_antibody_envantigen <- function() {
  description <- "QSP (theoretical viral dynamics; no data fit). Antibody-virus interaction model for a natural SARS-CoV-2 infection with environmental antigen-like substances (Xu 2023 Equations 14-18). Free virus replicates first-order and binds free neutralising antibody reversibly; the virus-antibody complex is removed first-order and stimulates the production of new antibody (positive feedback). A constant pool of environmental antigen-like substances binds the same antibody reversibly, and that complex is removed and stimulates antibody production in the same way, which slows the waning of antibody after the infection resolves. With the environmental antigen level set to zero the model reduces exactly to the authors' first model (Equations 11-13). Every value is an author-chosen illustrative constant, so all parameters are fixed and the model carries no IIV and no residual error. The virus inoculum is a dose into the virus compartment; the initial free antibody amount is igg0."
  reference <- paste(
    "Xu Y, Wang L, Xu D, Zeng Y, Cao M, Gao X, Chen Y, Sun J, Ruan J, Liu W, Wang X, Yang Q.",
    "A Novel Mathematical Model That Predicts the Protection Time of SARS-CoV-2 Antibodies.",
    "Viruses. 2023;15(2):586. doi:10.3390/v15020586"
  )
  vignette <- "Xu_2023_sarscov2_antibody_dynamics"

  # The virus inoculum (the paper's z(0), and the re-inoculations of its
  # Section 3.5 protection-time calculation) is dosed into `virus`.
  dosing <- c("virus")

  # Antibody bound to environmental antigen-like substances (the paper's q)
  # has no canonical analogue.
  paper_specific_compartments <- c("complex_env")

  # Paper-specific constants with no registered stem: the constant
  # environmental antigen level p and the initial free antibody y(0).
  paper_specific_parameters <- c("env_antigen")

  units <- list(
    time = "day",
    dosing = "virions",
    concentration = "virions for virus; antibody molecules for igg, complex and complex_env (Xu 2023 gives no units: the axes read 'Concentration' and 'Simulation Time', and Section 3.7 reads the simulation time as days)"
  )

  compartmentData <- list(
    complex = list(
      analyte = "SARS-CoV-2 virus-antibody complex (the paper's x)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    igg = list(
      analyte = "free neutralising anti-SARS-CoV-2 antibody (the paper's y)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus (the paper's z)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_env = list(
      analyte = "antibody bound to environmental antigen-like substances (the paper's q)",
      units = "antibody molecules",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = "None (theoretical model; no individual or summary data were fitted)",
    n_studies = 0L,
    disease_state = "Natural SARS-CoV-2 infection and reinfection (illustrative typical host)",
    dose_range = "Virus inoculum of 10 virions at time 0 (Figures 3, 5, 8 and 9)",
    regions = "not applicable (fully in silico)",
    notes = paste(
      "Xu 2023 is a theoretical model: the Discussion states that it 'still lacks an in vivo experiment",
      "data fitting process'. Every value is an author-chosen illustrative constant listed in a figure",
      "caption, solved in MATLAB with ode15s. The ini() defaults are the parameter set of Figure 5",
      "(k1 = 0.1 arm), which is also the p(0) = 1000 arm of Figure 3A. The 10,000-subject population",
      "simulation of Figure 10 varied k2 and k7 between individuals but reports neither the",
      "distributions nor their means and variances, so it is not encoded."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # ALL PARAMETERS ARE fixed(): Xu 2023 fits nothing. Values are the
    # Figure 5 caption set (k1 = 0.1 arm), identical to the p(0) = 1000
    # arm of the Figure 3A caption. Other figures change one or two of
    # them; the vignette lists each set.
    # ------------------------------------------------------------------
    lkgrow <- fixed(log(0.1))
    label("Virus replication rate constant, k1 (1/day)") # Figure 5 caption: k1 = 0.1 (high-virulence arm)
    lkon <- fixed(log(1e-5))
    label("Virus-antibody association rate constant, k2 (1/(virions*day))") # Figure 5 caption: k2 = 1 x 10^-5
    lkoff <- fixed(log(1e-14))
    label("Virus-antibody complex dissociation rate constant, k-2 (1/day)") # Figure 5 caption: k-2 = 1 x 10^-14
    lkel_complex <- fixed(log(1))
    label("Removal rate constant of antibody complexes (virus and environmental antigen), k3 (1/day)") # Figure 5 caption: k3 = 1
    lkprod_igg <- fixed(log(2))
    label("Antibody induction rate constant per antibody complex, k4 (1/day)") # Figure 5 caption: k4 = 2
    lkel_virus <- fixed(log(0.02))
    label("Virus degradation rate constant, k5 (1/day)") # Figure 5 caption: k5 = 0.02
    lkdeg <- fixed(log(0.02))
    label("Antibody degradation rate constant, k6 (1/day)") # Figure 5 caption: k6 = 0.02
    lkon_env <- fixed(log(1e-8))
    label("Antibody association rate constant with environmental antigen-like substances, k7 (1/(molecules*day))") # Figure 5 caption: k7 = 1 x 10^-8
    lkoff_env <- fixed(log(1e-14))
    label("Dissociation rate constant of the antibody-environmental antigen complex, k-7 (1/day)") # Figure 5 caption: k-7 = 1 x 10^-14
    env_antigen <- fixed(1000)
    label("Constant amount of environmental antigen-like substances, p (antigens)") # Figure 5 caption: p(0) = 1000; Equation 17: dp/dt = 0
    rbase_igg <- fixed(100)
    label("Initial free antibody amount, y(0) (molecules)") # Figure 5 caption: y(0) = 100
  })

  model({
    kgrow <- exp(lkgrow)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kel_complex <- exp(lkel_complex)
    kprod_igg <- exp(lkprod_igg)
    kel_virus <- exp(lkel_virus)
    kdeg <- exp(lkdeg)
    kon_env <- exp(lkon_env)
    koff_env <- exp(lkoff_env)

    # Xu 2023 Equations 14-18 with x = complex, y = igg, z = virus,
    # q = complex_env and the constant p = env_antigen (Equation 17).
    # The complexes are removed at k3 and each induces new antibody at k4
    # (Section 2.1, reaction 4, and Section 2.2, reactions 8 and 9).
    d/dt(complex) <- kon * igg * virus - koff * complex - kel_complex * complex
    d/dt(igg) <- koff * complex - kon * igg * virus + kprod_igg * complex - kdeg * igg -
      kon_env * env_antigen * igg + koff_env * complex_env + kprod_igg * complex_env
    d/dt(virus) <- koff * complex - kon * igg * virus - kel_virus * virus + kgrow * virus
    d/dt(complex_env) <- kon_env * env_antigen * igg - koff_env * complex_env - kel_complex * complex_env

    igg(0) <- rbase_igg
  })
}
