Guo_2026_colistin_biofilm <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa PAO1 alginate-bead biofilm culture).",
    "Semi-mechanistic PK/PD time-kill model for colistin against biofilm-embedded",
    "P. aeruginosa PAO1 (Guo 2026). Combines an in vitro colistin loss model",
    "(instantaneous irreversible plate binding F1, reversible saturable binding",
    "to polystyrene microwells, and first-order degradation) with a 1-compartment",
    "biofilm diffusion-retardation transit delay (MTT = 0.5 h) driving a",
    "two-subpopulation (susceptible S, resistant R) logistic-growth bacterial",
    "model with drug-induced S-to-R transfer (ksr) and linear killing of both",
    "S and R. One of four independent in vitro drug-by-lifestyle models from",
    "this paper (companions: Guo_2026_colistin_planktonic,",
    "Guo_2026_imipenem_planktonic, Guo_2026_imipenem_biofilm)."
  )
  reference <- paste(
    "Guo Y, Yin J, Aulin LBS, Ciofu O, Moser C, Upadhyay PJ, Hoiby N,",
    "Wang H, Guo T, van Hasselt JGC. Pharmacodynamic modeling of colistin",
    "and imipenem against in vitro Pseudomonas aeruginosa biofilms.",
    "Biofilm. 2026;12:100387. doi:10.1016/j.bioflm.2026.100387.",
    "PMID:42598182; PMCID:PMC13471946.",
    "Structural PD equations: Eqs. 1, 2, 5, 6, 7, 8 and Fig. 1;",
    "PD parameter estimates: Table 1 (Biofilm, Colistin column);",
    "in vitro colistin binding and degradation model: Supplementary Eqs. S1-S2",
    "and Table S3 (fitted to Karvanen et al. 2017, doi:10.1128/AAC.00857-17)."
  )
  vignette <- "Guo_2026_colistin_imipenem_biofilm"
  dosing <- c("cdrug")
  units <- list(time = "h", dosing = "mg/L", concentration = "mg/L")

  # In vitro assay states for unbound colistin in broth (Cdrug_exp) and
  # colistin reversibly bound to the polystyrene microwell plate (Cbind).
  paper_specific_compartments <- c("cdrug", "cdrug_bound")
  paper_specific_parameters <- c(
    "m_bind",
    "neglog10ksr"
  )

  compartmentData <- list(
    cdrug = list(
      analyte = "colistin (unbound in time-kill broth)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdrug_bound = list(
      analyte = "colistin (reversibly bound to polystyrene microwell surface)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect1 = list(
      analyte = "colistin (biofilm diffusion-retardation transit compartment 1)",
      units = "mg/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    S = list(
      analyte = "Pseudomonas aeruginosa PAO1, colistin-susceptible biofilm subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    R = list(
      analyte = "Pseudomonas aeruginosa PAO1, colistin-resistant biofilm subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PAO1 alginate-bead biofilm)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa reference strain PAO1 embedded in 50-100 um seaweed alginate beads (colistin MBIC = 8 mg/L, Hengzhuang et al. 2011, 2013)",
    model_system = paste(
      "Static in vitro alginate-bead biofilm time-kill assay in lysogeny broth",
      "(LB) medium over 24 h with nominal starting inoculum 10^6 CFU/mL; 126 CFU",
      "samples across colistin concentrations 0, 1, 4, 16, 64, and 256 mg/L",
      "sampled at 1, 2, 4, 8, 12, and 24 h (Table S1; 0 h also shown in Fig. 2);",
      "LLOQ = 10 CFU/mL (1 log10 CFU/mL)."
    ),
    disease_state = "In vitro P. aeruginosa PAO1 alginate-bead biofilm time-kill assay",
    dose_range = "Nominal colistin 0, 1, 4, 16, 64, and 256 mg/L added at t = 0 h (Table S1)",
    regions = "Denmark and The Netherlands (University of Copenhagen / Leiden University)",
    notes = paste(
      "Estimated in NONMEM 7.5 on log10 CFU/mL observations with Beal M3 BLQ",
      "handling (LLOQ = 10 CFU/mL). Natural growth parameters (kgs, B0, Bmax)",
      "were estimated first on pooled biofilm control data from colistin and",
      "imipenem experiments and then held constant during treated-group PD",
      "estimation (Table 1 footnote a). Biofilm diffusion delay uses n = 1",
      "transit compartment (effect1) with ktr = 4.27 h^-1, giving MTT = (n+1)/ktr",
      "= 0.47 h (reported as 0.5 h). No inter-individual variability was",
      "estimated for the in vitro PD model. In vitro colistin plate-binding",
      "and degradation parameters (Table S3) were fitted separately to",
      "Karvanen et al. (2017) data and fixed during PD modeling. Companion",
      "models: Guo_2026_colistin_planktonic, Guo_2026_imipenem_planktonic,",
      "Guo_2026_imipenem_biofilm."
    )
  )

  ini({
    # --- In vitro colistin PK: plate binding and degradation (Suppl. Eqs. S1-S2, Table S3) ---
    fu_plastic <- fixed(0.836); label("Unbound colistin fraction after instantaneous irreversible plastic binding, F1 (fraction)") # Table S3, Colistin: F1 = 0.836 (RSE 1%)
    kon <- fixed(10.4); label("Colistin reversible plastic-binding association rate constant, kon (L/(mg*h))") # Table S3, Colistin: kon = 10.4 (RSE 47%); units verified via Eqs. S1-S2 and Figs. S2, S12
    koff <- fixed(0.602); label("Colistin reversible plastic-binding dissociation rate constant, koff (1/h)") # Table S3, Colistin: koff = 0.602 (RSE 144%); units verified via Eqs. S1-S2 and Figs. S2, S12
    m_bind <- fixed(0.656); label("Total concentration of reversible plastic binding sites, M (mg/L)") # Table S3, Colistin: M = 0.656 (RSE 19%); units verified via Eqs. S1-S2 and Figs. S2, S12
    lkel <- fixed(log(0.005)); label("First-order in vitro colistin degradation rate constant, k (1/h)") # Table S3, Colistin: k = 0.005 (RSE 22%)

    # --- Biofilm natural growth kinetics (Eq. 1, Table 1, pooled control fit) ---
    kgrow_susceptible <- 0.572; label("Maximal growth rate constant of susceptible biofilm bacteria, kgs (1/h)") # Table 1, Biofilm (pooled controls, footnote a): kgs = 0.572 h^-1 (RSE 8%)
    kgrow_resistant <- 0.6; label("Maximal growth rate constant of resistant biofilm bacteria, kgr (1/h)") # Table 1, Biofilm Colistin: kgr = 0.6 h^-1 (RSE 5%)
    log10_cfu0 <- 5.9; label("Baseline biofilm bacterial count, B0 (log10 CFU/mL)") # Table 1, Biofilm (pooled controls, footnote a): B0 = 5.9 log10 CFU/mL (RSE 2%)
    log10_cfumax <- 9.24; label("Stationary-phase biofilm bacterial count, Bmax (log10 CFU/mL)") # Table 1, Biofilm (pooled controls, footnote a): Bmax = 9.24 log10 CFU/mL (RSE 2%)

    # --- Biofilm diffusion-retardation transit delay (Eqs. 5-6, Table 1, N = 1) ---
    lktr <- log(4.27); label("Biofilm diffusion-retardation transit rate constant, ktr (1/h)") # Table 1, Biofilm Colistin: ktr = 4.27 h^-1 (RSE 27%), N = 1 transit compartment

    # --- Colistin PD on biofilm bacteria (Eqs. 2, 7, 8, Table 1) ---
    neglog10ksr <- 4.14; label("Negative log10 susceptible-to-resistant transfer rate constant, -log10(ksr) (unitless)") # Table 1, Biofilm Colistin: ksr = 4.14 (-log10 h^-1, RSE 4%); Discussion confirms 10^-4.14 h^-1
    slope_s <- 0.831; label("Linear drug-effect coefficient in susceptible biofilm bacteria, SlopeS (L/(mg*h))") # Table 1, Biofilm Colistin: SlopeS = 0.831 L/(mg*h) (RSE 3%)
    slope_r <- 0.0054; label("Linear drug-effect coefficient in resistant biofilm bacteria, SlopeR (L/(mg*h))") # Table 1, Biofilm Colistin: SlopeR = 0.0054 L/(mg*h) (RSE 6%)

    # --- Residual error (Table 1; verified against Fig. 2A 10th-90th VPC width as SD) ---
    addSd <- 0.788; label("Additive residual SD on log10 bacterial count, RES (log10 CFU/mL)") # Table 1, Biofilm Colistin: RES = 0.788 (RSE 8%); Fig. 2A 10th-90th VPC ribbon confirms SD = 0.788
  })

  model({
    kel <- exp(lkel)
    ktr <- exp(lktr)
    bmax <- 10^log10_cfumax

    # In vitro colistin kinetics (Suppl. Eqs. S1-S2): dose nominal C0 (mg/L)
    # into cdrug at t = 0; f(cdrug) = f1 applies instantaneous irreversible loss.
    f(cdrug) <- fu_plastic
    d/dt(cdrug) <- -kon * cdrug * (m_bind - cdrug_bound) + koff * cdrug_bound - kel * cdrug
    d/dt(cdrug_bound) <- kon * cdrug * (m_bind - cdrug_bound) - koff * cdrug_bound

    # Biofilm diffusion-retardation transit compartment (Eq. 5, n = 1)
    d/dt(effect1) <- ktr * cdrug - ktr * effect1

    # Linear drug killing driven by effect1; drug-induced S-to-R transfer active
    # only when antibiotic is present in the assay (Eqs. 2, 7, 8).
    c_eff <- max(effect1, 0)
    edrug_s <- slope_s * c_eff
    edrug_r <- slope_r * c_eff
    if (cdrug > 0) {
      ksr_eff <- 10^(-neglog10ksr)
    } else {
      ksr_eff <- 0
    }

    # Bacterial growth and killing ODEs (Eqs. 7-8)
    d/dt(S) <- (1 - (S + R) / bmax) * kgrow_susceptible * S - ksr_eff * S - edrug_s * S
    d/dt(R) <- (1 - (S + R) / bmax) * kgrow_resistant * R + ksr_eff * S - edrug_r * R

    # Initial conditions
    S(0) <- 10^log10_cfu0
    R(0) <- 0
    cdrug(0) <- 0
    cdrug_bound(0) <- 0
    effect1(0) <- 0

    # Observation: log10 total viable count (CFU/mL), floored to stay finite
    log_cfu <- log10(max(S + R, 1e-30))
    log_cfu ~ add(addSd)
  })
}
