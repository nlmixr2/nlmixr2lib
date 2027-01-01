Italia_2023_vincristine_cyclophosphamide_qsp <- function() {
  description <- "QSP. Deterministic clonal-evolution model of a high-risk neuroblastoma tumour treated with vincristine (VCR) and cyclophosphamide (CPM) (Italia 2023). Nine clones carry none / mild / strong genetic resistance to each drug and compete for one logistic carrying capacity; each clone mutates to its resistance-level neighbours, and each drug kills with a saturable concentration-dependent rate. Phenotypic adaptation is a memory state that grows while the summed drug concentration exceeds a threshold and slows both growth and drug kill. Each drug follows one-compartment first-order PK in total body water, with the clearances per m^2 scaled to the patient's body surface area. No IIV and no residual error: the paper simulates one virtual 3-year-old child (80 cm, 15 kg). Implemented from the authors' published MATLAB code, which works in ng/mL (VCR) and umol/L (CPM); the cytotoxicity values printed in Table 1 are the code values rescaled to dose-per-m^2 units and do not reproduce the published results as printed, and the code feeds the strongly VCR- and mildly CPM-resistant clone differently from paper Eq. 1; the code form, which reproduces Table 2, is kept (see the vignette)."
  reference <- paste(
    "Italia M, Wertheim KY, Taschner-Mandl S, Walker D, Dercole F. Mathematical",
    "Model of Clonal Evolution Proposes a Personalised Multi-Modal Therapy for",
    "High-Risk Neuroblastoma. Cancers (Basel). 2023;15(7):1986.",
    "doi:10.3390/cancers15071986. Model code: Simulation.m and GA.m in",
    "https://github.com/kywertheim/OptimiseChemoNeuroblastoma.",
    sep = " "
  )
  vignette <- "Italia_2023_vincristine_cyclophosphamide_qsp"
  # Time is in hours. Doses are absolute amounts in mg (dose per m^2 times the
  # body surface area); the paper's maximum tolerated doses are 2 mg/m^2 VCR
  # infused over the first 48 h of a 336-h cycle and 2 g/m^2 CPM infused over
  # the first 96 h of the cycle (96 h in the authors' code; the paper text says
  # 56 h). Give both as zero-order infusions (`dur` in the event table). The
  # clone states hold cell counts; seed them at time 0 through `inits`.
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (vincristine, Cc_vcr); umol/L (cyclophosphamide, Cc_cpm)"
  )
  dosing <- c("central_vcr", "central_cpm")

  paper_specific_compartments <- c(
    "central_vcr",
    "central_cpm",
    "cells_v0_c0",
    "cells_v1_c0",
    "cells_v2_c0",
    "cells_v0_c1",
    "cells_v1_c1",
    "cells_v2_c1",
    "cells_v0_c2",
    "cells_v1_c2",
    "cells_v2_c2",
    "tau_adapt"
  )
  paper_specific_parameters <- c(
    "fgrow_mild",
    "fgrow_strong",
    "fslope_cpm_c1",
    "fslope_cpm_c2",
    "lcarrycap",
    "lsat_cpm",
    "lsat_vcr",
    "ldur_adapt_max",
    "satexp_vcr"
  )

  compartmentData <- list(
    central_vcr = list(analyte = "vincristine", units = "mg", specimen = "plasma", verified = TRUE),
    central_cpm = list(analyte = "cyclophosphamide", units = "mg", specimen = "plasma", verified = TRUE),
    cells_v0_c0 = list(
      analyte = "fully sensitive neuroblastoma cells (n0,0)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v1_c0 = list(
      analyte = "mildly VCR-resistant cells (n1,0; VCR-10)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v2_c0 = list(
      analyte = "strongly VCR-resistant cells (n2,0; VCR-20)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v0_c1 = list(
      analyte = "mildly CPM-resistant cells (n0,1; CPM-20)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v1_c1 = list(
      analyte = "mildly VCR- and mildly CPM-resistant cells (n1,1)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v2_c1 = list(
      analyte = "strongly VCR- and mildly CPM-resistant cells (n2,1)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v0_c2 = list(
      analyte = "strongly CPM-resistant cells (n0,2; CPM-32)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v1_c2 = list(
      analyte = "mildly VCR- and strongly CPM-resistant cells (n1,2)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    cells_v2_c2 = list(
      analyte = "strongly VCR- and strongly CPM-resistant cells (n2,2)",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tau_adapt = list(
      analyte = "phenotypic-adaptation memory level tau",
      units = "day",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Sets the distribution volume (total body water = 0.58 x WT, L) and, with HT, the Mosteller body surface area sqrt(HT x WT / 3600) (m^2) that scales the per-m^2 clearances. The paper and code use one child of 15 kg.",
      source_name = "kg_child"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the Mosteller body surface area sqrt(HT x WT / 3600) (m^2). The paper and code use one child of 80 cm.",
      source_name = "h_child"
    )
  )

  population <- list(
    species = "human (one virtual 3-year-old child; parameters calibrated from in vitro neuroblastoma cell-line and Th-MYCN mouse data)",
    n_subjects = 1L,
    n_studies = NA_integer_,
    age_range = "3 years (single virtual patient)",
    weight_range = "15 kg (single virtual patient)",
    disease_state = "High-risk neuroblastoma during induction chemotherapy (rapid COJEC-like two-week cycles of vincristine and cyclophosphamide).",
    dose_range = "Per 14-day cycle: vincristine 0-2 mg/m^2 over the first 48 h and cyclophosphamide 0-2 g/m^2 over the first 96 h; 1 to 12 cycles.",
    regions = "Model built in Italy and the UK; no clinical cohort.",
    notes = "No patient data were fitted. Growth rates come from in vitro doubling times (IMR-32, Be2c and VCR-resistant Be2c lines), the VCR kill function from an in vitro dose-response and IC50 values, the CPM kill function from a Th-MYCN mouse dose-response and an 11-cycle CPM tumour-growth experiment, and the adaptation parameters from in vitro Be2c data (Supplementary Section S3). The clearances per m^2 are literature values for a 3-year-old child of 80 cm and 15 kg. The initial tumour holds K/2 = 5e9 cells (about 5 cm^3) split between the fully sensitive clone and 5-25% resistant cells."
  )

  ini({
    # ---- Clonal growth (Supplementary S3.1). Values from the authors'
    # Simulation.m; Table 1 prints the rounded rates r0,0 = 8.5e-3,
    # r1,0 = r0,1 = 7.7e-3, r2,0 = r0,2 = 7.5e-3, r1,1 = 7e-3,
    # r1,2 = r2,1 = 6.8e-3, r2,2 = 6.6e-3 1/h, which these reproduce.
    lkgrow_sensitive <- fixed(log(0.008506304804128)); label("Growth rate of the fully sensitive clone r0,0 (1/h)") # Table 1: r0,0 = 8.5e-3; code r_00 = 0.008506304804128
    fgrow_mild <- fixed(0.905192485664634); label("Growth-rate multiplier, no to mild resistance (fraction)") # code a = alpha_01/alpha_00 = 0.028724723932730/0.031733277051719; Table 1 r1,0/r0,0 = 7.7e-3/8.5e-3
    fgrow_strong <- fixed(0.971584698330661); label("Growth-rate multiplier, mild to strong resistance (fraction)") # code b = alpha_02/alpha_01 = 0.027908502236813/0.028724723932730; Table 1 r2,0/r1,0 = 7.5e-3/7.7e-3
    lcarrycap <- fixed(log(1e10)); label("Tumour carrying capacity K (cells)") # Table 1: K = 1e10 cells; code K = 1e10
    f_mutation <- fixed(1e-4); label("Mutation probability per division mu (fraction)") # Table 1: mu = 1e-4; code mu = 1e-4

    # ---- Vincristine kill m1(c) = m1,0 * c / (1 + alpha1 * c^beta1), c in
    # ng/mL. Values from Simulation.m; Table 1 prints these divided by
    # 1000 * BSA / TBW = 66.4 (see the vignette).
    lslope_vcr_v0 <- fixed(log(2681.9104898293)); label("VCR kill-rate slope, VCR-sensitive clones (mL/ng/h)") # code m1_00 = 2681.9104898293; Table 1 m1(0,0) = 40.4 = 2681.9/66.4
    lslope_vcr_v1 <- fixed(log(450)); label("VCR kill-rate slope, mildly VCR-resistant clones (mL/ng/h)") # code m1_01 = 450; Table 1 m1 VCR-10 = 6.8 = 450/66.4
    lslope_vcr_v2 <- fixed(log(400)); label("VCR kill-rate slope, strongly VCR-resistant clones (mL/ng/h)") # code m1_02 = 400; Table 1 m1 VCR-20 = 6 = 400/66.4
    lsat_vcr <- fixed(log(1.868604957378585e+05)); label("VCR kill saturation coefficient alpha1, multiplying the ng/mL concentration raised to beta1 (unitless)") # code alpha_1 = 1.868604957378585e+05; Table 1 alpha1 = 1.122e4 = 1.8686e5/66.4^0.6704
    satexp_vcr <- fixed(0.6690469279); label("VCR kill saturation exponent beta1 (unitless)") # code beta_1 = 0.6690469279; Table 1 beta1 = 0.6704 (first VCR fit, Supplementary S3.3.1)

    # ---- Cyclophosphamide kill m2(c) = m2,0 * c / (1 + alpha2 * c), c in
    # umol/L (beta2 = 1, Table 1). Values from Simulation.m; Table 1 prints
    # these divided by about 252.8 (see the vignette).
    lslope_cpm_c0 <- fixed(log(0.000795477343442)); label("CPM kill-rate slope, CPM-sensitive clones (L/umol/h)") # code m2_00 = 0.000795477343442; Table 1 m2(0,0) = 3.1474e-6
    fslope_cpm_c1 <- fixed(0.5); label("CPM kill-slope ratio, mildly vs not CPM-resistant (fraction)") # code m2_01 = 0.5*m2_00; Supplementary S3.3.2 'm(0,1) = 0.5 m(0,0)'; Table 1 1.5737e-6/3.1474e-6
    fslope_cpm_c2 <- fixed(0.3); label("CPM kill-slope ratio, strongly vs not CPM-resistant (fraction)") # code m2_02 = 0.3*m2_00; Supplementary S3.3.2 'm(0,2) = 0.3 m(0,0)'; Table 1 9.4422e-7/3.1474e-6
    lsat_cpm <- fixed(log(0.007458099157534)); label("CPM kill saturation coefficient alpha2 (L/umol)") # code alpha_2 = 0.007458099157534; Table 1 alpha2 = 2.9507e-5

    # ---- Phenotypic adaptation (Supplementary S1 and S3.4).
    emax_adapt_growth <- fixed(1); label("Maximum adaptation effect on growth Phi1max (unitless)") # Table 1: Phi1max = 1; code 'R_max*(tau/gg_pr)/R_max' fixes it at 1
    emax_adapt_kill <- fixed(2); label("Maximum adaptation effect on drug kill Phi2max (unitless)") # Table 1: Phi2max = 2; code phi2_max = 2
    ldur_adapt_max <- fixed(log(10)); label("Maximum adaptation memory period Tmax (day)") # Table 1: Tmax = 10 days; code tau_max = 10
    cthres <- fixed(0.01); label("Adaptation trigger on the numeric sum of VCR in ng/mL and CPM in umol/L (unitless)") # code drug_c_th = 0.01; Supplementary S3.4 'c1 + c2 > 0.01'

    # ---- Pharmacokinetics (Supplementary S3): clearance per m^2 times
    # BSA / TBW gives the elimination rate (z1 = 0.91, z2 = 0.12 1/h for the
    # 80-cm, 15-kg child).
    lcl_vcr <- fixed(log(13.68)); label("Vincristine clearance per body surface area (L/h/m^2)") # Supplementary S3: 13.68 L/h/m^2; code CL_VCR_child = 0.228*60
    lcl_cpm <- fixed(log(1.77)); label("Cyclophosphamide clearance per body surface area (L/h/m^2)") # Supplementary S3: 1.77 L/h/m^2; code CL_CPM_child = 1.77
    lv_total_body_water <- fixed(log(0.58)); label("Total body water, the distribution volume of both drugs (L/kg)") # Supplementary S3: 'total body water is 58 % of the total body weight'; code TBW = 0.58*kg_child
    mw_cpm <- fixed(261.086); label("Cyclophosphamide molar mass (g/mol)") # code CPM_molar_mass = 261.086
  })

  model({
    # Body size: Mosteller BSA and total body water (code Step 6).
    bsa <- sqrt(HT * WT / 3600)
    vd <- exp(lv_total_body_water) * WT

    kgrow_sensitive <- exp(lkgrow_sensitive)
    carrycap <- exp(lcarrycap)
    dur_adapt_max <- exp(ldur_adapt_max)

    # Growth rate of clone (i, j) = r0,0 * g_i * g_j, where g_0 = 1,
    # g_1 = fgrow_mild, g_2 = fgrow_mild * fgrow_strong; i indexes VCR
    # resistance and j CPM resistance (code Step 2).
    g1 <- fgrow_mild
    g2 <- fgrow_mild * fgrow_strong
    r_v0_c0 <- kgrow_sensitive
    r_v1_c0 <- kgrow_sensitive * g1
    r_v2_c0 <- kgrow_sensitive * g2
    r_v0_c1 <- kgrow_sensitive * g1
    r_v1_c1 <- kgrow_sensitive * g1 * g1
    r_v2_c1 <- kgrow_sensitive * g2 * g1
    r_v0_c2 <- kgrow_sensitive * g2
    r_v1_c2 <- kgrow_sensitive * g1 * g2
    r_v2_c2 <- kgrow_sensitive * g2 * g2

    # PK: elimination rate constants (1/h) and concentrations.
    kel_vcr <- exp(lcl_vcr) * bsa / vd
    kel_cpm <- exp(lcl_cpm) * bsa / vd
    d/dt(central_vcr) <- -kel_vcr * central_vcr
    d/dt(central_cpm) <- -kel_cpm * central_cpm
    Cc_vcr <- central_vcr / vd * 1000
    Cc_cpm <- central_cpm / mw_cpm / vd * 1000
    cvcr <- max(Cc_vcr, 0)
    ccpm <- max(Cc_cpm, 0)

    # Saturable kill rates (1/h). VCR acts by VCR-resistance level i,
    # CPM by CPM-resistance level j.
    satv <- 1 + exp(lsat_vcr) * cvcr^satexp_vcr
    kv0 <- exp(lslope_vcr_v0) * cvcr / satv
    kv1 <- exp(lslope_vcr_v1) * cvcr / satv
    kv2 <- exp(lslope_vcr_v2) * cvcr / satv
    satc <- 1 + exp(lsat_cpm) * ccpm
    kc0 <- exp(lslope_cpm_c0) * ccpm / satc
    kc1 <- exp(lslope_cpm_c0) * fslope_cpm_c1 * ccpm / satc
    kc2 <- exp(lslope_cpm_c0) * fslope_cpm_c2 * ccpm / satc

    # Phenotypic adaptation: phi1 divides growth and mutation, phi2 the
    # drug kill (paper Eq. 1).
    tau <- max(tau_adapt, 0)
    phi1 <- emax_adapt_growth * tau / dur_adapt_max
    phi2 <- emax_adapt_kill * tau / dur_adapt_max
    rp <- 1 + phi1
    rd <- 1 + phi2

    tumor_cells <- cells_v0_c0 + cells_v1_c0 + cells_v2_c0 + cells_v0_c1 +
      cells_v1_c1 + cells_v2_c1 + cells_v0_c2 + cells_v1_c2 + cells_v2_c2
    crowd <- (1 - tumor_cells / carrycap) / rp

    # Proliferation of each clone; a fraction fmut of each division moves to
    # each resistance-level neighbour (paper Eq. 1, terms G and M).
    gr_v0_c0 <- r_v0_c0 * cells_v0_c0
    gr_v1_c0 <- r_v1_c0 * cells_v1_c0
    gr_v2_c0 <- r_v2_c0 * cells_v2_c0
    gr_v0_c1 <- r_v0_c1 * cells_v0_c1
    gr_v1_c1 <- r_v1_c1 * cells_v1_c1
    gr_v2_c1 <- r_v2_c1 * cells_v2_c1
    gr_v0_c2 <- r_v0_c2 * cells_v0_c2
    gr_v1_c2 <- r_v1_c2 * cells_v1_c2
    gr_v2_c2 <- r_v2_c2 * cells_v2_c2

    d/dt(cells_v0_c0) <- crowd * (gr_v0_c0 * (1 - 2 * f_mutation) + f_mutation * (gr_v1_c0 + gr_v0_c1)) -
      (kv0 + kc0) * cells_v0_c0 / rd
    d/dt(cells_v1_c0) <- crowd * (gr_v1_c0 * (1 - 3 * f_mutation) + f_mutation * (gr_v0_c0 + gr_v2_c0 + gr_v1_c1)) -
      (kv1 + kc0) * cells_v1_c0 / rd
    d/dt(cells_v2_c0) <- crowd * (gr_v2_c0 * (1 - 2 * f_mutation) + f_mutation * (gr_v1_c0 + gr_v2_c1)) -
      (kv2 + kc0) * cells_v2_c0 / rd
    d/dt(cells_v0_c1) <- crowd * (gr_v0_c1 * (1 - 3 * f_mutation) + f_mutation * (gr_v0_c0 + gr_v0_c2 + gr_v1_c1)) -
      (kv0 + kc1) * cells_v0_c1 / rd
    d/dt(cells_v1_c1) <- crowd * (gr_v1_c1 * (1 - 4 * f_mutation) + f_mutation * (gr_v1_c0 + gr_v0_c1 + gr_v2_c1 + gr_v1_c2)) -
      (kv1 + kc1) * cells_v1_c1 / rd
    # As run in the authors' code, which produced the published results: the
    # mutation inflow from n2,0 enters as r2,0 * n2,1 instead of paper Eq. 1's
    # r2,0 * n2,0 (code 'dot N12' line), so n2,1 is fed only through n1,1 and
    # n2,2. With the Eq. 1 form n2,1 is selected under VCR and the final sizes
    # of VCR-resistant tumours move by up to about 2-fold (see the vignette).
    d/dt(cells_v2_c1) <- crowd * (gr_v2_c1 * (1 - 3 * f_mutation) + f_mutation * (r_v2_c0 * cells_v2_c1 + gr_v1_c1 + gr_v2_c2)) -
      (kv2 + kc1) * cells_v2_c1 / rd
    d/dt(cells_v0_c2) <- crowd * (gr_v0_c2 * (1 - 2 * f_mutation) + f_mutation * (gr_v0_c1 + gr_v1_c2)) -
      (kv0 + kc2) * cells_v0_c2 / rd
    d/dt(cells_v1_c2) <- crowd * (gr_v1_c2 * (1 - 3 * f_mutation) + f_mutation * (gr_v0_c2 + gr_v2_c2 + gr_v1_c1)) -
      (kv1 + kc2) * cells_v1_c2 / rd
    d/dt(cells_v2_c2) <- crowd * (gr_v2_c2 * (1 - 2 * f_mutation) + f_mutation * (gr_v1_c2 + gr_v2_c1)) -
      (kv2 + kc2) * cells_v2_c2 / rd

    # Adaptation memory (days): rises at 1 day/day while the summed drug
    # concentration exceeds cthres, up to taumax, and falls at the same rate
    # to 0 otherwise (code 'days under drug stress'). The code stops the
    # memory at its bounds with step switches (tau < taumax, tau > 0); here
    # the rate tapers linearly over the last 1e-4 day before each bound,
    # because the step switch at tau = 0 makes the stiff solver stall. The
    # taper moves tau by at most 1e-4 day (phi1 and phi2 by at most 2e-5).
    dstress <- cvcr + ccpm
    stress <- dstress > cthres
    d/dt(tau_adapt) <- (1 / 24) *
      (stress * min(1, (dur_adapt_max - tau_adapt) / 1e-4) - (1 - stress) * min(1, tau_adapt / 1e-4))

    frac_sens <- cells_v0_c0 / tumor_cells
  })
}
