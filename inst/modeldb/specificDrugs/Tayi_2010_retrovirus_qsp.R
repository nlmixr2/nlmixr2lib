Tayi_2010_retrovirus_qsp <- function() {
  description <- paste(
    "QSP. In vitro (human K562 myeloid leukemia cell line). Mechanistic",
    "mass-transport and intracellular-kinetics model of MSCV-GALV env",
    "retroviral vector-mediated gene transfer into mammalian cells",
    "(Tayi 2010). Combines a 1D extracellular convection-diffusion-decay PDE",
    "for active retroviral vectors in the overlying virus-containing medium",
    "(VCM; discretized across medium depth h into 20 uniform layers",
    "medium_slab1..medium_slab20 using Patankar's 1980 exponential",
    "differencing scheme for high-Peclet spinoculation accuracy, zero net",
    "flux at the upper medium surface z = h, and irreversible reaction-limited",
    "cell-surface binding at z = 0) with six intracellular and cell-population",
    "ODEs tracking virus-free cells (cells_free), virus-carrying unintegrated",
    "cells (cells_carrying), chromosomally integrated cells (cells_integrated),",
    "total cytoplasmic vectors (vec_cyto), cytoplasmic vectors in unintegrated",
    "cells (vec_cyto_unint), and integrated proviral genomes (vec_integrated).",
    "Multiple-infection copy partitioning during mitosis follows the modified",
    "Poisson distribution (Eqs. 7, 10-12), whose infinite sum simplifies",
    "analytically to delta2 = exp(-(nv - 1) / 2). Cytoplasmic trafficking",
    "delay (tau = 11.2 h) gates nuclear import via t >= tau, matching the",
    "authors' MATLAB Runge-Kutta ODE implementation, non-negativity, Figure 4",
    "pulse-chase onset, and Figure 8 sensitivity shifts. Deterministic",
    "typical-value model: no between-subject variability and no residual",
    "error. Default protocol reproduces the Figure 5 static-gravity (1g,",
    "24 h exposure, 1/4-diluted VCM) experiment; override g_force, vm_init,",
    "cf_init, t_exp, and use_ctmax to simulate centrifugation (2000g) or",
    "other transduction protocols.",
    sep = " "
  )
  reference <- paste(
    "Tayi VS, Bowen BD, Piret JM.",
    "Mathematical Model of the Rate-Limiting Steps for Retrovirus-Mediated",
    "Gene Transfer Into Mammalian Cells.",
    "Biotechnol Bioeng. 2010;105(1):195-209.",
    "doi:10.1002/bit.22515.",
    "Model equations: Eqs. 1-18 and 20-25 (pp. 196-206);",
    "kinetic parameter estimates: Table I (p. 206) and Results (pp. 201-203).",
    sep = " "
  )
  vignette <- "Tayi_2010_retrovirus_qsp"

  # Exposure is set by initial vector concentration (vm_init) in the overlying
  # medium slabs over the window [0, t_exp]; no bolus dosing records are used.
  units <- list(
    time = "h",
    dosing = "none",
    concentration = "virions/cm^3 (medium); cells/cm^2 (cell populations); virions/cm^2 (intracellular and integrated vectors)"
  )

  # Cell-population and intracellular/integrated viral vector states with no
  # canonical PK compartment analogue. The 20 extracellular medium layers
  # medium_slab1..medium_slab20 follow the registered <tissue>_slab<n>
  # method-of-lines family.
  paper_specific_compartments <- c(
    "cells_uninfected",
    "cells_carrying",
    "cells_integrated",
    "vec_cyto",
    "vec_cyto_unint",
    "vec_integrated"
  )
  paper_specific_parameters <- c(
    "cf_init",
    "ct_max",
    "g_force",
    "ldiam_v",
    "ldiff_v",
    "lkdeg_intracellular_vector",
    "t_exp",
    "use_ctmax",
    "visc_m",
    "vm_init",
    "lk_binding_vector",
    "lk_nuclear_import"
  )

  # Protocol settings (g_force, h_vcm, vm_init, cf_init, t_exp, use_ctmax) are
  # encoded as fixed() parameters in ini() so any experimental protocol can be
  # simulated without requiring custom subject-level covariate columns.
  covariateData <- list()

  # Every ODE state checked against Tayi 2010 Nomenclature (p. 207) and
  # Model Formulation (pp. 196-199).
  compartmentData <- list(
    medium_slab1 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab2 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab3 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab4 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab5 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab6 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab7 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab8 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab9 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab10 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab11 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab12 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab13 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab14 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab15 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab16 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab17 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab18 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab19 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    medium_slab20 = list(
      analyte = "active MSCV-GALV env retroviral vectors",
      units = "virions/cm^3",
      specimen = "culture medium",
      verified = TRUE
    ),
    cells_uninfected = list(
      analyte = "virus-free K562 target cells (Cf)",
      units = "cells/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    cells_carrying = list(
      analyte = "unintegrated virus-carrying K562 target cells (Cc)",
      units = "cells/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    cells_integrated = list(
      analyte = "transduced K562 target cells with integrated provirus (Ci)",
      units = "cells/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    vec_cyto = list(
      analyte = "cytoplasmic retroviral vectors in all K562 cells (Vc)",
      units = "virions/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    vec_cyto_unint = list(
      analyte = "cytoplasmic non-integrated retroviral vectors in virus-carrying cells (Vf)",
      units = "virions/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    vec_integrated = list(
      analyte = "chromosomally integrated proviral genomes (Vi)",
      units = "virions/cm^2",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (human K562 myeloid leukemia cell line)",
    n_subjects = "In vitro suspension cell line (K562) assayed across duplicate independent experiments per protocol; RAT1 indicator cells used for viral titration",
    n_studies = 1L,
    disease_state = "Human myeloid leukemia cell line (ATCC K562; doubling time 20.8 h, cell diameter ~17 um) transduced with MSCV-GALV env retroviral vector carrying EGFP (produced in PG13 packaging cells)",
    dose_range = "Vector-to-cell ratio 0.5 to 17 active vectors/cell (serially diluted stock VCM, stock titer 9.24e6 active virions/cm^3; Fig. 5 uses 1/4-diluted VCM at 2.31e6 active virions/cm^3), medium depth h = 0.2 cm (2 mm), static gravity (1g) or centrifugation (2000g) for 0.5-24 h followed by 72-96 h culture",
    regions = "Canada (University of British Columbia, Vancouver)",
    notes = paste(
      "Experimental methods on pp. 199-200; parameter estimation on pp. 201-203",
      "and Table I (p. 206). Decay and binding were measured in 25 mL shake",
      "flasks at 37 degC and 130 rpm (K562 average density 1.19e6 cells/cm^3;",
      "Fig. 2). Intracellular degradation was measured in serum-starved K562",
      "cells transferred to DMEM + 10% FBS at 0-26 h (Fig. 3). Cytoplasmic",
      "trafficking time was measured after a 30 min 1000g pulse (Fig. 4).",
      "Time-course transduction at 1g used 35 x 10 mm dishes with 1.7 mL VCM",
      "(h = 0.2 cm, Cf0 = 1.12e5 cells/cm^2; Fig. 5). Dosage validation at 1g",
      "and 2000g for 6 h used 24-well plates with 400 uL VCM (h = 0.2 cm,",
      "~5e5 cells/mL = 1e5 cells/cm^2; Fig. 6). Integrated copy number was",
      "quantified by real-time PCR of EGFP vs ERV3 after 2 weeks of culture",
      "(Fig. 7). Viability exceeded 98% across all FACS samples."
    )
  )

  ini({
    # ==================================================================
    # Estimated kinetic parameters -- Tayi 2010 Table I (p. 206) and
    # Results (pp. 201-202). Fitted by nonlinear least squares /
    # Levenberg-Marquardt in MATLAB; no standard errors were reported.
    # ==================================================================
    lkdeg_medium_vector <- log(0.112)
    label("Extracellular retroviral vector decay rate constant, kde (1/h)") # Table I p. 206 & Results p. 201 (Fig. 2, t1/2 = 6.2 h)
    lk_binding_vector <- log(3.38e-8)
    label("Cell-surface irreversible vector binding rate constant, Kb (cm^3/(cell*h))") # Table I p. 206 & Results p. 201 (Fig. 2, Xavg = 1.19e6 cells/cm^3)
    lkdeg_intracellular_vector <- log(0.0012)
    label("Intracellular retroviral vector degradation rate constant, kdi (1/h)") # Table I p. 206 & Results p. 202 (Fig. 3, t1/2 ~= 600 h)
    ltau_traff <- log(11.2)
    label("Cytoplasmic trafficking time for uncoating, reverse transcription and nuclear transport, tau (h)") # Table I p. 206 & Results p. 202 (Fig. 4)

    # ==================================================================
    # Calculated kinetic parameters -- Tayi 2010 Table I (p. 206) and
    # Eq. 23 (p. 202), derived from K562 doubling time td = 20.8 h.
    # ==================================================================
    lk_nuclear_import <- fixed(log(0.067))
    label("Oncovirus nuclear import rate constant, kn = ln(2)/(td/2) with td = 20.8 h (1/h)") # Table I p. 206 & Eq. 23 p. 202
    lkgrow <- fixed(log(0.033))
    label("Target K562 cell exponential growth rate constant, mu = ln(2)/td with td = 20.8 h (1/h)") # Table I p. 206

    # ==================================================================
    # Physical and biophysical properties -- Tayi 2010 Results (pp. 201, 203).
    # ==================================================================
    ldiam_v <- fixed(log(1.15e-5))
    label("Average retroviral vector spherical diameter from TEM, dv = 115 nm (cm)") # Results p. 201
    ldiff_v <- fixed(log(1.98e-4))
    label("Retroviral vector Brownian diffusivity in medium at 37 degC, Dv from Eq. 20 (cm^2/h)") # Results p. 201
    density_vector <- fixed(1.16)
    label("Retroviral vector particle density, from Fassati and Goff 1999 (g/cm^3)") # Results p. 201
    density_medium <- fixed(1.01)
    label("Virus-containing culture medium density at 37 degC (g/cm^3)") # Results p. 201
    visc_m <- fixed(25.6)
    label("Virus-containing culture medium dynamic viscosity at 37 degC, eta (g/(cm*h))") # Results p. 201
    ct_max <- fixed(4.4e5)
    label("Confluent K562 monolayer target cell density for static 1g boundary Eq. 3, cell diameter 17 um (cells/cm^2)") # Results p. 203

    # ==================================================================
    # Experimental protocol settings -- default to Figure 5 static 1g
    # experiment (Eq. 24, p. 203). vm_init = 2.31e6 virions/cm^3 was
    # estimated by fitting Fig. 5 (1/4-diluted VCM; stock = 9.24e6).
    # Override these parameters to simulate other protocols (e.g. Fig. 6
    # spinoculation with g_force = 2000, t_exp = 6, use_ctmax = 0).
    # ==================================================================
    g_force <- fixed(1)
    label("Relative gravitational or centrifugal force multiple, g'/g (unitless)") # Methods p. 200; Results p. 203 (1g static, 2000g spinoculation)
    h_vcm <- fixed(0.2)
    label("Height of overlying virus-containing medium layer, h = 2 mm (cm)") # Methods p. 200
    vm_init <- fixed(2.31e6)
    label("Initial active retroviral vector concentration in medium, Vm,0; fitted to Fig. 5 1/4-diluted VCM (virions/cm^3)") # Results p. 203 & Eq. 24
    cf_init <- fixed(1.12e5)
    label("Initial virus-free K562 target cell surface density, Cf,0; Fig. 5 reference (cells/cm^2)") # Results p. 203 & Eq. 24
    t_exp <- fixed(24)
    label("Duration of cell exposure to virus-containing medium before washout, tf (h)") # Methods p. 200; Fig. 5 p. 203
    use_ctmax <- fixed(1)
    label("Indicator using confluent monolayer Ct,max in Eq. 3 at 1g (1) vs dynamic Ct at 2000g (0) (unitless)") # Results p. 203
  })

  model({
    kdeg_medium_vector <- exp(lkdeg_medium_vector)
    k_binding_vector <- exp(lk_binding_vector)
    kdeg_intracellular_vector <- exp(lkdeg_intracellular_vector)
    tau_traff <- exp(ltau_traff)
    k_nuclear_import <- exp(lk_nuclear_import)
    kgrow <- exp(lkgrow)
    diam_v <- exp(ldiam_v)
    diff_v <- exp(ldiff_v)

    # Stokes settling velocity magnitude (Eq. 21, p. 201); downward in the
    # -z direction of Figure 1A. Standard gravity g = 981 cm/s^2 =
    # 1.271376e10 cm/h^2 (floating-point literal avoids 32-bit C int overflow).
    # Yields 5.47e-4 cm/h at 1g and 1.094 cm/h (~1.1 cm/h) at 2000g (p. 205).
    u_settle <- g_force * 1.271376e10 * (density_vector - density_medium) * diam_v^2 / (18 * visc_m)

    # Patankar (1980) exponential differencing scheme across N = 20 uniform
    # slabs of thickness dz = h_vcm / 20 (Numerical Methods, p. 200).
    # Cell Peclet number Pe = u_settle * dz / diff_v.
    dz <- h_vcm / 20
    d_cond <- diff_v / dz
    pe_cell <- u_settle * dz / diff_v
    if (pe_cell > 1e-6) {
      a_up <- u_settle / (1 - exp(-pe_cell))
      a_dn <- u_settle / (exp(pe_cell) - 1)
      a_bot_in <- u_settle / (1 - exp(-pe_cell / 2))
      a_bot_out <- u_settle / (exp(pe_cell / 2) - 1)
    } else {
      a_up <- d_cond + u_settle / 2
      a_dn <- d_cond - u_settle / 2
      a_bot_in <- 2 * d_cond + u_settle / 2
      a_bot_out <- 2 * d_cond - u_settle / 2
    }

    # Total target cell density (Eq. 17, p. 199) and Eq. 3 boundary cell
    # density (Ct,max under static 1g monolayer settling, dynamic Ct under
    # centrifugation; Results p. 203).
    c_total <- cells_uninfected + cells_carrying + cells_integrated
    c_t_bc <- ifelse(use_ctmax > 0.5, ct_max, c_total)

    # Exposure window [0, t_exp]: cells are washed into virus-free growth
    # medium at t = t_exp (Methods p. 200). Solving the half-cell Patankar
    # flux balance at z = 0 against Eq. 3 gives the wall concentration Vm(t, 0).
    mtime(t_exp_ev) <- t_exp
    mtime(tau_ev) <- tau_traff
    exposed <- ifelse(t <= t_exp, 1, 0)
    vm_wall <- exposed * (a_bot_in * medium_slab1) / (a_bot_out + k_binding_vector * c_t_bc)
    j_bot <- k_binding_vector * c_t_bc * vm_wall

    # Discretized extracellular convection-diffusion-decay PDE (Eqs. 1-3).
    # medium_slab1 borders the target cells (z = 0); medium_slab20 borders
    # the zero-flux air-medium interface (z = h_vcm).
    d/dt(medium_slab1) <- exposed * (((a_up * medium_slab2 - a_dn * medium_slab1) - j_bot) / dz - kdeg_medium_vector * medium_slab1)
    d/dt(medium_slab2) <- exposed * (((a_up * medium_slab3 - a_dn * medium_slab2) - (a_up * medium_slab2 - a_dn * medium_slab1)) / dz - kdeg_medium_vector * medium_slab2)
    d/dt(medium_slab3) <- exposed * (((a_up * medium_slab4 - a_dn * medium_slab3) - (a_up * medium_slab3 - a_dn * medium_slab2)) / dz - kdeg_medium_vector * medium_slab3)
    d/dt(medium_slab4) <- exposed * (((a_up * medium_slab5 - a_dn * medium_slab4) - (a_up * medium_slab4 - a_dn * medium_slab3)) / dz - kdeg_medium_vector * medium_slab4)
    d/dt(medium_slab5) <- exposed * (((a_up * medium_slab6 - a_dn * medium_slab5) - (a_up * medium_slab5 - a_dn * medium_slab4)) / dz - kdeg_medium_vector * medium_slab5)
    d/dt(medium_slab6) <- exposed * (((a_up * medium_slab7 - a_dn * medium_slab6) - (a_up * medium_slab6 - a_dn * medium_slab5)) / dz - kdeg_medium_vector * medium_slab6)
    d/dt(medium_slab7) <- exposed * (((a_up * medium_slab8 - a_dn * medium_slab7) - (a_up * medium_slab7 - a_dn * medium_slab6)) / dz - kdeg_medium_vector * medium_slab7)
    d/dt(medium_slab8) <- exposed * (((a_up * medium_slab9 - a_dn * medium_slab8) - (a_up * medium_slab8 - a_dn * medium_slab7)) / dz - kdeg_medium_vector * medium_slab8)
    d/dt(medium_slab9) <- exposed * (((a_up * medium_slab10 - a_dn * medium_slab9) - (a_up * medium_slab9 - a_dn * medium_slab8)) / dz - kdeg_medium_vector * medium_slab9)
    d/dt(medium_slab10) <- exposed * (((a_up * medium_slab11 - a_dn * medium_slab10) - (a_up * medium_slab10 - a_dn * medium_slab9)) / dz - kdeg_medium_vector * medium_slab10)
    d/dt(medium_slab11) <- exposed * (((a_up * medium_slab12 - a_dn * medium_slab11) - (a_up * medium_slab11 - a_dn * medium_slab10)) / dz - kdeg_medium_vector * medium_slab11)
    d/dt(medium_slab12) <- exposed * (((a_up * medium_slab13 - a_dn * medium_slab12) - (a_up * medium_slab12 - a_dn * medium_slab11)) / dz - kdeg_medium_vector * medium_slab12)
    d/dt(medium_slab13) <- exposed * (((a_up * medium_slab14 - a_dn * medium_slab13) - (a_up * medium_slab13 - a_dn * medium_slab12)) / dz - kdeg_medium_vector * medium_slab13)
    d/dt(medium_slab14) <- exposed * (((a_up * medium_slab15 - a_dn * medium_slab14) - (a_up * medium_slab14 - a_dn * medium_slab13)) / dz - kdeg_medium_vector * medium_slab14)
    d/dt(medium_slab15) <- exposed * (((a_up * medium_slab16 - a_dn * medium_slab15) - (a_up * medium_slab15 - a_dn * medium_slab14)) / dz - kdeg_medium_vector * medium_slab15)
    d/dt(medium_slab16) <- exposed * (((a_up * medium_slab17 - a_dn * medium_slab16) - (a_up * medium_slab16 - a_dn * medium_slab15)) / dz - kdeg_medium_vector * medium_slab16)
    d/dt(medium_slab17) <- exposed * (((a_up * medium_slab18 - a_dn * medium_slab17) - (a_up * medium_slab17 - a_dn * medium_slab16)) / dz - kdeg_medium_vector * medium_slab17)
    d/dt(medium_slab18) <- exposed * (((a_up * medium_slab19 - a_dn * medium_slab18) - (a_up * medium_slab18 - a_dn * medium_slab17)) / dz - kdeg_medium_vector * medium_slab18)
    d/dt(medium_slab19) <- exposed * (((a_up * medium_slab20 - a_dn * medium_slab19) - (a_up * medium_slab19 - a_dn * medium_slab18)) / dz - kdeg_medium_vector * medium_slab19)
    d/dt(medium_slab20) <- exposed * (-(a_up * medium_slab20 - a_dn * medium_slab19) / dz - kdeg_medium_vector * medium_slab20)

    # Uniform initial viral concentration Vm(0, z) = Vm,0 (Eq. 15, p. 199).
    medium_slab1(0) <- vm_init
    medium_slab2(0) <- vm_init
    medium_slab3(0) <- vm_init
    medium_slab4(0) <- vm_init
    medium_slab5(0) <- vm_init
    medium_slab6(0) <- vm_init
    medium_slab7(0) <- vm_init
    medium_slab8(0) <- vm_init
    medium_slab9(0) <- vm_init
    medium_slab10(0) <- vm_init
    medium_slab11(0) <- vm_init
    medium_slab12(0) <- vm_init
    medium_slab13(0) <- vm_init
    medium_slab14(0) <- vm_init
    medium_slab15(0) <- vm_init
    medium_slab16(0) <- vm_init
    medium_slab17(0) <- vm_init
    medium_slab18(0) <- vm_init
    medium_slab19(0) <- vm_init
    medium_slab20(0) <- vm_init

    # Average vectors per virus-carrying cell (Eq. 8, p. 198), clamped at >= 1
    # per text ('nv is always >1'; Eq. 7 modified so f(1) = 1 at nv = 1).
    nv <- ifelse(cells_carrying > 1e-12, max(1, vec_cyto_unint / cells_carrying), 1)

    # Fraction of virus-carrying cells with exactly 1 vector (Eq. 10, p. 198).
    delta1 <- exp(-(nv - 1))

    # Fraction of dividing virus-carrying cells producing a virus-free daughter
    # (Eqs. 7, 11, 12, p. 198): exact closed-form evaluation of the infinite
    # Poisson sum sum_{k=1}^inf [(nv-1)^(k-1)*exp(-(nv-1))/(k-1)!] * 2^(1-k).
    delta2 <- exp(-(nv - 1) / 2)

    # Nuclear import gated by cytoplasmic trafficking time tau (11.2 h).
    # See vignette Assumptions and deviations for comparison against the
    # literal DDE notation Vc^(t-tau) / Cc^(t-tau) in Eqs. 5, 6, 9, 13, 14.
    k_nuclear_import_eff <- ifelse(t >= tau_traff, k_nuclear_import, 0)

    # Target-cell population balances (Eqs. 4, 6, 14, pp. 197-199).
    d/dt(cells_uninfected) <- -k_binding_vector * cells_uninfected * vm_wall +
      delta1 * kdeg_intracellular_vector * cells_carrying +
      delta2 * kgrow * cells_carrying +
      kgrow * cells_uninfected
    d/dt(cells_carrying) <- k_binding_vector * cells_uninfected * vm_wall -
      delta1 * kdeg_intracellular_vector * cells_carrying +
      (1 - delta2) * kgrow * cells_carrying -
      k_nuclear_import_eff * cells_carrying
    d/dt(cells_integrated) <- k_nuclear_import_eff * cells_carrying + kgrow * cells_integrated

    # Intracellular and integrated viral vector balances (Eqs. 5, 9, 13).
    d/dt(vec_cyto) <- k_binding_vector * c_total * vm_wall - kdeg_intracellular_vector * vec_cyto - k_nuclear_import_eff * vec_cyto
    d/dt(vec_cyto_unint) <- k_binding_vector * (cells_uninfected + cells_carrying) * vm_wall -
      kdeg_intracellular_vector * vec_cyto_unint -
      k_nuclear_import_eff * nv * cells_carrying
    d/dt(vec_integrated) <- k_nuclear_import_eff * vec_cyto + kgrow * vec_integrated

    # Initial cell and intracellular-vector conditions (Eqs. 15 and 24).
    cells_uninfected(0) <- cf_init
    cells_carrying(0) <- 0
    cells_integrated(0) <- 0
    vec_cyto(0) <- 0
    vec_cyto_unint(0) <- 0
    vec_integrated(0) <- 0

    # Observables: transduction efficiency (Eq. 16), integrated copy number per
    # transduced cell (Eq. 18), and % gene transfer efficiency (Eq. 25, p. 206).
    pct_transduced <- 100 * cells_integrated / c_total
    copy_number <- ifelse(cells_integrated > 1e-12, vec_integrated / cells_integrated, 0)
    pct_gene_transfer <- ifelse(vm_init > 0, (vec_integrated / c_total) * 100 / (vm_init * h_vcm / cf_init), 0)
  })
}
