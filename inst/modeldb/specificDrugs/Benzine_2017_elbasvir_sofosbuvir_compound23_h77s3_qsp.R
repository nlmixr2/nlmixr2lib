Benzine_2017_elbasvir_sofosbuvir_compound23_h77s3_qsp <- function() {
  description <- paste(
    "QSP. In vitro (Huh7.5 human hepatoma cells infected with hepatitis C virus",
    "genotype 1a strain H77S.3, a moderately replicating, lipid peroxidation",
    "sensitive [LPOS] isoclonal variant). Mechanistic five-ODE model of",
    "intracellular HCV positive-strand RNA (+RNA) trafficking, functional",
    "replicase complex (RC) turnover, and extracellular Gaussia luciferase",
    "(GLuc) reporter dynamics under treatment with the NS5A inhibitor elbasvir,",
    "the NS5B RdRP nucleotide analog sofosbuvir, and the PI4K-IIIa inhibitor",
    "Compound 23. Elbasvir blocks both new RC formation and virion assembly and",
    "export; Compound 23 blocks new RC formation; sofosbuvir blocks both +RNA",
    "and -RNA synthesis after a strain-specific pharmacological delay (tau_SOF =",
    "9.1 h, encoded via alag(sofosbuvir)). Fitted simultaneously to GLuc",
    "inhibition time-course data across all three antivirals, yielding an RC",
    "degradation rate constant of 0.07 1/h (functional RC half-life 9.9 h) and",
    "a larger lipid-droplet-to-cytosol redirection rate (eta = 0.09 1/h) that",
    "explains the transient 4-8 h increase in GLuc activity after elbasvir",
    "addition. Static bath concentrations (nmol/L) are dosed into elbasvir,",
    "sofosbuvir, and/or compound23 at time 0; periodic medium harvests in the",
    "GLuc assay are reproduced by resetting gluc to 0 (evid = 5) immediately",
    "after each collection time point. Deterministic typical-value model",
    "(least-squares RSS fit; no BSV and no residual error). Companion model for",
    "the isoclonal LPOR strain H77D:",
    "modellib('Benzine_2017_elbasvir_sofosbuvir_compound23_h77d_qsp').",
    sep = " "
  )
  reference <- paste(
    "Benzine T, Brandt R, Lovell WC, Yamane D, Neddermann P, De Francesco R,",
    "Lemon SM, Perelson AS, Ke R, McGivern DR. (2017). NS5A inhibitors unmask",
    "differences in functional replicase complex half-life between different",
    "hepatitis C virus strains. PLoS Pathog 13(6):e1006343.",
    "doi:10.1371/journal.ppat.1006343. PMID: 28594932. PMCID: PMC5464671.",
    "ODEs and Emax drug-effect equations from Methods 'Model construction'",
    "(Equations 1-6) and Figure 6; fixed and fitted H77S.3 parameters from",
    "Table 2; analytical eigenvalue analysis in S1 Text; model fits in Figure 4",
    "and S5-S7 Figs.",
    sep = " "
  )
  vignette <- "Benzine_2017_hcv_replicase_complex"
  paper_specific_parameters <- c(
    "lk_er_mw",
    "lk_export",
    "lk_gluc_deg",
    "lk_gluc_syn",
    "lk_ld_er",
    "lk_mw_er",
    "lk_mw_ld",
    "lk_rc_deg",
    "lk_rc_form",
    "lk_rna_deg",
    "lk_rna_syn",
    "rc_max"
  )
  units <- list(time = "h", dosing = "nmol/L", concentration = "nmol/L")

  # Static in vitro bath concentrations are placed directly into the three
  # drug compartments at time 0 (or any treatment-start time).
  dosing <- c("elbasvir", "sofosbuvir", "compound23")

  # Static extracellular drug-bath states and intracellular HCV replication /
  # GLuc reporter states have no canonical PK compartment analogues.
  paper_specific_compartments <- c(
    "elbasvir",
    "sofosbuvir",
    "compound23",
    "rna_er",
    "rna_mw",
    "rc",
    "rna_ld",
    "gluc"
  )

  compartmentData <- list(
    elbasvir = list(
      analyte = "elbasvir",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    sofosbuvir = list(
      analyte = "sofosbuvir (effective concentration after pharmacological delay tau_SOF)",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    compound23 = list(
      analyte = "Compound 23 (PI4K-IIIa inhibitor)",
      units = "nmol/L",
      specimen = "administration site",
      verified = TRUE
    ),
    rna_er = list(
      analyte = "positive-strand HCV RNA (+RNA) available for translation in the cytosol/ER (T)",
      units = "copies/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    rna_mw = list(
      analyte = "positive-strand HCV RNA (+RNA) available for replication in the membranous web (R)",
      units = "copies/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    rc = list(
      analyte = "functional HCV replicase complex containing dsRNA in the membranous web (C)",
      units = "complexes/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    rna_ld = list(
      analyte = "positive-strand HCV RNA (+RNA) associated with lipid droplets for virion assembly and export (A)",
      units = "copies/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gluc = list(
      analyte = "extracellular Gaussia luciferase (GLuc) reporter protein (G)",
      units = "molecules/cell",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Huh7.5 human hepatoma cell line infected with HCV gt1a strain H77S.3/GLuc2A)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    virus_strain = "H77S.3/GLuc2A (genotype 1a, lipid peroxidation sensitive [LPOS]; differs from H77D by 12 non-synonymous amino acids in non-structural proteins)",
    disease_state = "Hepatitis C virus (HCV) in vitro cell-culture infection",
    system = "Huh7.5 human hepatoma cells electroporated with H77S.3/GLuc2A RNA, cultured 120 h in medium supplemented with 1 uM vitamin E (shown in S2 Fig not to affect inhibition kinetics) to reach stable steady-state replication (>70% core-positive), seeded into 96-well plates at 1e4 cells/well, and treated with antiviral-containing DMEM + 10% FBS with medium harvested and replaced at 4, 8, 12, 16, 20, 24, 48, and 72 h",
    dose_range = "Elbasvir 2.5e-5 to 50000 nmol/L (29 nonzero levels + 0 nmol/L control); sofosbuvir 2.5 to 50000 nmol/L (14 nonzero levels + control); Compound 23 0.25 to 5000 nmol/L (14 nonzero levels + control)",
    notes = paste(
      "Deterministic ODE model fitted by minimizing residual sum of squares (RSS)",
      "between predicted and measured GLuc activity (% of untreated control)",
      "simultaneously across elbasvir (S5 Fig), sofosbuvir (S6 Fig), and",
      "Compound 23 (S7 Fig) time-course experiments. Nine literature/structural",
      "parameters were held constant (Table 2, top) and seven strain-specific",
      "parameters were estimated (Table 2, H77S.3 column). No parameter SE/RSE,",
      "inter-replicate variance, or residual error SD were reported.",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # Fixed literature and structural parameters (Table 2, top section;
    # shared by H77D and H77S.3)
    # ==================================================================
    lk_rna_syn <- fixed(log(1.7))
    label("Rate constant of +RNA synthesis by the replicase complex, alpha (1/h)") # Table 2: alpha = 1.7 hour-1, Ref [21]
    lk_rc_form <- fixed(log(1))
    label("Combined rate constant of replicase complex formation and -RNA synthesis, r (1/h)") # Table 2: r = 1 hour-1, Fixed*
    rc_max <- fixed(40)
    label("Maximum number of replicase complexes per cell, Cmax (complexes/cell)") # Table 2: Cmax = 40, Ref [27]
    lk_gluc_syn <- fixed(log(1))
    label("Rate constant of GLuc protein translation and secretion, w (1/h)") # Table 2: W = 1 hour-1, Ref [21]
    lk_mw_er <- fixed(log(0.31))
    label("Translocation rate constant of +RNA from membranous web to cytosol, theta (1/h)") # Table 2: theta = 0.31 hour-1, Ref [21]
    lk_rna_deg <- fixed(log(0.18))
    label("Degradation rate constant of +RNA, delta (1/h)") # Table 2: delta = 0.18 hour-1, Ref [21]
    lk_mw_ld <- fixed(log(1))
    label("Transport rate constant of +RNA from membranous web to lipid droplets, k (1/h)") # Table 2: K = 1 hour-1, Fixed*
    lk_export <- fixed(log(0.34))
    label("Rate constant of virion assembly and export, rho (1/h)") # Table 2: rho = 0.34 hour-1, Ref [3]
    lk_gluc_deg <- fixed(log(0.35))
    label("Degradation rate constant of GLuc protein, d (1/h)") # Table 2: d = 0.35 hour-1, Ref [36, 37]

    # ==================================================================
    # Fitted strain-specific parameters for H77S.3 (Table 2, H77S.3 column)
    # ==================================================================
    lk_rc_deg <- log(0.07)
    label("Rate constant at which replicase complexes become non-functional and degraded, mu (1/h)") # Table 2 (H77S.3): mu = 0.07 hour-1 (t1/2 = 9.9 h)
    lk_er_mw <- log(0.8)
    label("Translocation rate constant of +RNA from cytosol to membranous web, sigma (1/h)") # Table 2 (H77S.3): sigma = 0.8 hour-1
    lk_ld_er <- log(0.09)
    label("Translocation rate constant of +RNA from lipid droplets to cytosol, eta (1/h)") # Table 2 (H77S.3): eta = 0.09 hour-1
    lec50_c23 <- log(18.7)
    label("Half-maximal response concentration of Compound 23, EC50,C23 (nmol/L)") # Table 2 (H77S.3): EC50,C23 = 18.7 nM
    lec50_elb <- log(1.7e-04)
    label("Half-maximal response concentration of elbasvir, EC50,ELB (nmol/L)") # Table 2 (H77S.3): EC50,ELB = 1.7e-04 nM
    lec50_sof <- log(1812)
    label("Half-maximal response concentration of sofosbuvir, EC50,SOF (nmol/L)") # Table 2 (H77S.3): EC50,SOF = 1812 nM
    ltlag_sofosbuvir <- log(9.1)
    label("Pharmacological delay of sofosbuvir, tau_SOF (h)") # Table 2 (H77S.3): tau_SOF = 9.1 hour
  })

  model({
    # ---- 1. Back-transformed structural and PD parameters ----
    k_rna_syn <- exp(lk_rna_syn)
    k_rc_form <- exp(lk_rc_form)
    k_gluc_syn <- exp(lk_gluc_syn)
    k_mw_er <- exp(lk_mw_er)
    k_rna_deg <- exp(lk_rna_deg)
    k_mw_ld <- exp(lk_mw_ld)
    k_export <- exp(lk_export)
    k_gluc_deg <- exp(lk_gluc_deg)

    k_rc_deg <- exp(lk_rc_deg)
    k_er_mw <- exp(lk_er_mw)
    k_ld_er <- exp(lk_ld_er)
    ec50_c23 <- exp(lec50_c23)
    ec50_elb <- exp(lec50_elb)
    ec50_sof <- exp(lec50_sof)
    tlag_sofosbuvir <- exp(ltlag_sofosbuvir)

    # ---- 2. Static bath concentrations and Emax drug efficacies (Eq. 6) ----
    # Floor at 0 to guard against tiny negative numerical noise in empty drug
    # compartments. alag(sofosbuvir) reproduces the pharmacological delay:
    # effective sofosbuvir concentration is 0 for t < t_dose + tau_SOF and
    # [SOF] for t >= t_dose + tau_SOF (Methods 'Model construction').
    c_elb <- max(elbasvir, 0)
    c_sof <- max(sofosbuvir, 0)
    c_c23 <- max(compound23, 0)

    eps_elb <- c_elb / (ec50_elb + c_elb)
    eps_sof <- c_sof / (ec50_sof + c_sof)
    eps_c23 <- c_c23 / (ec50_c23 + c_c23)

    d/dt(elbasvir) <- 0
    d/dt(sofosbuvir) <- 0
    d/dt(compound23) <- 0
    alag(sofosbuvir) <- tlag_sofosbuvir

    # ---- 3. Intracellular HCV replication and GLuc dynamics (Eqs. 1-5) ----
    rc_form_rate <- (1 - eps_sof) * (1 - eps_elb) * (1 - eps_c23) *
      k_rc_form * (1 - rc / rc_max) * rna_mw

    # Eq. 1: dT/dt = theta*R - sigma*T + eta*A - delta*T
    d/dt(rna_er) <- k_mw_er * rna_mw - k_er_mw * rna_er +
      k_ld_er * rna_ld - k_rna_deg * rna_er

    # Eq. 2: dR/dt = sigma*T - theta*R - (1-eSOF)(1-eELB)(1-eC23)*r*(1-C/Cmax)*R
    #                + (1-eSOF)*alpha*C - k*R - delta*R
    d/dt(rna_mw) <- k_er_mw * rna_er - k_mw_er * rna_mw - rc_form_rate +
      (1 - eps_sof) * k_rna_syn * rc - k_mw_ld * rna_mw - k_rna_deg * rna_mw

    # Eq. 3: dC/dt = (1-eSOF)(1-eELB)(1-eC23)*r*(1-C/Cmax)*R - mu*C
    d/dt(rc) <- rc_form_rate - k_rc_deg * rc

    # Eq. 4: dA/dt = k*R - eta*A - delta*A - (1-eELB)*rho*A
    d/dt(rna_ld) <- k_mw_ld * rna_mw - k_ld_er * rna_ld -
      k_rna_deg * rna_ld - (1 - eps_elb) * k_export * rna_ld

    # Eq. 5: dG/dt = w*T - d*G
    d/dt(gluc) <- k_gluc_syn * rna_er - k_gluc_deg * gluc

    # ---- 4. Exact untreated non-zero steady-state initial conditions ----
    # Methods 'Simulation and data fitting': cells are run without drug to
    # their non-zero steady state prior to adding DAAs.
    p_return <- (k_er_mw / (k_er_mw + k_rna_deg)) *
      (k_mw_er + k_ld_er * k_mw_ld / (k_ld_er + k_rna_deg + k_export))
    q_loss <- k_mw_er + k_mw_ld + k_rna_deg - p_return
    rc_ss <- max(0, rc_max * (1 - k_rc_deg * q_loss / (k_rc_form * (k_rna_syn - k_rc_deg))))
    rna_mw_ss <- (k_rna_syn - k_rc_deg) / q_loss * rc_ss
    rna_ld_ss <- k_mw_ld / (k_ld_er + k_rna_deg + k_export) * rna_mw_ss
    rna_er_ss <- (k_mw_er * rna_mw_ss + k_ld_er * rna_ld_ss) / (k_er_mw + k_rna_deg)
    gluc_ss <- k_gluc_syn / k_gluc_deg * rna_er_ss

    rna_er(0) <- rna_er_ss
    rna_mw(0) <- rna_mw_ss
    rc(0) <- rc_ss
    rna_ld(0) <- rna_ld_ss
    gluc(0) <- gluc_ss

    # ---- 5. Derived observables ----
    rna_total <- rna_er + rna_mw + rna_ld
    gluc_rel_ss <- gluc / gluc_ss * 100
  })
}
