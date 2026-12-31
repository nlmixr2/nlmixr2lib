Guo_2026_colistin_planktonic <- function() {
  description <- paste(
    "In vitro (Pseudomonas aeruginosa PAO1 planktonic culture).",
    "Semi-mechanistic PK/PD time-kill model for colistin against planktonic",
    "P. aeruginosa PAO1 (Guo 2026). Combines an in vitro colistin loss model",
    "(instantaneous irreversible plate binding F1, reversible saturable binding",
    "to polystyrene microwells, and first-order degradation) with a",
    "two-subpopulation (susceptible S, resistant R) logistic-growth bacterial",
    "model featuring drug-induced S-to-R transfer (ksr, active only when",
    "colistin is present), power-law killing of S, and Emax killing of R.",
    "One of four independent in vitro drug-by-lifestyle models from this paper",
    "(companions: Guo_2026_colistin_biofilm, Guo_2026_imipenem_planktonic,",
    "Guo_2026_imipenem_biofilm)."
  )
  reference <- paste(
    "Guo Y, Yin J, Aulin LBS, Ciofu O, Moser C, Upadhyay PJ, Hoiby N,",
    "Wang H, Guo T, van Hasselt JGC. Pharmacodynamic modeling of colistin",
    "and imipenem against in vitro Pseudomonas aeruginosa biofilms.",
    "Biofilm. 2026;12:100387. doi:10.1016/j.bioflm.2026.100387.",
    "PMID:42598182; PMCID:PMC13471946.",
    "Structural PD equations: Eqs. 1, 3, 4, 7, 8 and Fig. 1;",
    "PD parameter estimates: Table 1 (Planktonic, Colistin column);",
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
    "neglog10ksr",
    "power_s"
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
    S = list(
      analyte = "Pseudomonas aeruginosa PAO1, colistin-susceptible planktonic subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    R = list(
      analyte = "Pseudomonas aeruginosa PAO1, colistin-resistant planktonic subpopulation",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PAO1 planktonic)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa reference strain PAO1 (planktonic culture; colistin MIC = 2 mg/L, Hengzhuang et al. 2011)",
    model_system = paste(
      "Static in vitro time-kill assay in lysogeny broth (LB) medium over 24 h",
      "with nominal starting inoculum 10^6 CFU/mL; 126 CFU samples across",
      "colistin concentrations 0, 1, 4, 16, 64, and 256 mg/L sampled at",
      "0, 1, 2, 4, 8, 12, and 24 h (Table S1); LLOQ = 10 CFU/mL (1 log10 CFU/mL)."
    ),
    disease_state = "In vitro P. aeruginosa PAO1 planktonic time-kill assay",
    dose_range = "Nominal colistin 0, 1, 4, 16, 64, and 256 mg/L added at t = 0 h (Table S1)",
    regions = "Denmark and The Netherlands (University of Copenhagen / Leiden University)",
    notes = paste(
      "Estimated in NONMEM 7.5 on log10 CFU/mL observations with Beal M3 BLQ",
      "handling (LLOQ = 10 CFU/mL). Natural growth parameters (kgs, B0, Bmax)",
      "were estimated first on pooled planktonic control data from colistin and",
      "imipenem experiments and then held constant during treated-group PD",
      "estimation (Table 1 footnote a). Resistant-subpopulation growth rate kgr",
      "was assumed equal to kgs (Table 1 footnote b). No inter-individual",
      "variability was estimated for the in vitro PD model.",
      "In vitro colistin plate-binding and degradation parameters (Table S3)",
      "were fitted separately to Karvanen et al. (2017) data and fixed during",
      "PD modeling. Companion models: Guo_2026_colistin_biofilm,",
      "Guo_2026_imipenem_planktonic, Guo_2026_imipenem_biofilm."
    )
  )

  ini({
    # --- In vitro colistin PK: plate binding and degradation (Suppl. Eqs. S1-S2, Table S3) ---
    fu_plastic <- fixed(0.836); label("Unbound colistin fraction after instantaneous irreversible plastic binding, F1 (fraction)") # Table S3, Colistin: F1 = 0.836 (RSE 1%)
    kon <- fixed(10.4); label("Colistin reversible plastic-binding association rate constant, kon (L/(mg*h))") # Table S3, Colistin: kon = 10.4 (RSE 47%); units verified via Eqs. S1-S2 and Figs. S2, S12
    koff <- fixed(0.602); label("Colistin reversible plastic-binding dissociation rate constant, koff (1/h)") # Table S3, Colistin: koff = 0.602 (RSE 144%); units verified via Eqs. S1-S2 and Figs. S2, S12
    m_bind <- fixed(0.656); label("Total concentration of reversible plastic binding sites, M (mg/L)") # Table S3, Colistin: M = 0.656 (RSE 19%); units verified via Eqs. S1-S2 and Figs. S2, S12
    lkel <- fixed(log(0.005)); label("First-order in vitro colistin degradation rate constant, k (1/h)") # Table S3, Colistin: k = 0.005 (RSE 22%)

    # --- Planktonic natural growth kinetics (Eq. 1, Table 1, pooled control fit) ---
    kgrow_susceptible <- 0.9; label("Maximal growth rate constant of susceptible planktonic bacteria, kgs (1/h)") # Table 1, Planktonic (pooled controls, footnote a): kgs = 0.9 h^-1 (RSE 8%); kgr assumed equal to kgs (footnote b)
    log10_cfu0 <- 5.67; label("Baseline planktonic bacterial count, B0 (log10 CFU/mL)") # Table 1, Planktonic (pooled controls, footnote a): B0 = 5.67 log10 CFU/mL (RSE 2%)
    log10_cfumax <- 9.52; label("Stationary-phase planktonic bacterial count, Bmax (log10 CFU/mL)") # Table 1, Planktonic (pooled controls, footnote a): Bmax = 9.52 log10 CFU/mL (RSE 1%)

    # --- Colistin PD on planktonic bacteria (Eqs. 3, 4, 7, 8, Table 1) ---
    neglog10ksr <- 3.79; label("Negative log10 susceptible-to-resistant transfer rate constant, -log10(ksr) (unitless)") # Table 1, Planktonic Colistin: ksr = 3.79 (-log10 h^-1, RSE 9%); Discussion confirms 10^-3.79 h^-1
    slope_s <- 1.21; label("Power-law drug-effect coefficient in susceptible bacteria, SlopeS (L/(mg*h))") # Table 1, Planktonic Colistin: SlopeS = 1.21 L/(mg*h) (RSE 11%)
    power_s <- 1.39; label("Power-law drug-effect exponent in susceptible bacteria, PowerS (unitless)") # Table 1, Planktonic Colistin: PowerS = 1.39 (RSE 8%)
    emax_r <- 9.33; label("Maximal kill rate constant in resistant bacteria, EmaxR (1/h)") # Table 1, Planktonic Colistin: EmaxR = 9.33 h^-1 (RSE 30%)
    ec50_r <- 35.1; label("Colistin concentration giving 50% of EmaxR in resistant bacteria, EC50R (mg/L)") # Table 1, Planktonic Colistin: EC50R = 35.1 mg/L (RSE 37%)

    # --- Residual error (Table 1; verified against Fig. 2A 10th-90th VPC width as SD) ---
    addSd <- 0.537; label("Additive residual SD on log10 bacterial count, RES (log10 CFU/mL)") # Table 1, Planktonic Colistin: RES = 0.537 (RSE 10%); Fig. 2A 10th-90th VPC ribbon confirms SD = 0.537
  })

  model({
    kel <- exp(lkel)
    bmax <- 10^log10_cfumax
    # Table 1 footnote b: kgr assumed equal to kgs for colistin planktonic
    kgr <- kgrow_susceptible

    # In vitro colistin kinetics (Suppl. Eqs. S1-S2): dose nominal C0 (mg/L)
    # into cdrug at t = 0; f(cdrug) = f1 applies instantaneous irreversible loss.
    f(cdrug) <- fu_plastic
    d/dt(cdrug) <- -kon * cdrug * (m_bind - cdrug_bound) + koff * cdrug_bound - kel * cdrug
    d/dt(cdrug_bound) <- kon * cdrug * (m_bind - cdrug_bound) - koff * cdrug_bound

    # Drug-effect and drug-induced S-to-R transfer (Eqs. 3, 4, 7, 8).
    # Guard c_eff >= 0 so fractional power c_eff^power_s never evaluates on a
    # negative solver undershoot; ksr is active only when antibiotic is present.
    c_eff <- max(cdrug, 0)
    if (c_eff > 0) {
      edrug_s <- slope_s * c_eff^power_s
      edrug_r <- emax_r * c_eff / (ec50_r + c_eff)
      ksr_eff <- 10^(-neglog10ksr)
    } else {
      edrug_s <- 0
      edrug_r <- 0
      ksr_eff <- 0
    }

    # Bacterial growth and killing ODEs (Eqs. 7-8)
    d/dt(S) <- (1 - (S + R) / bmax) * kgrow_susceptible * S - ksr_eff * S - edrug_s * S
    d/dt(R) <- (1 - (S + R) / bmax) * kgr * R + ksr_eff * S - edrug_r * R

    # Initial conditions: all bacteria initially susceptible; plate initially empty
    S(0) <- 10^log10_cfu0
    R(0) <- 0
    cdrug(0) <- 0
    cdrug_bound(0) <- 0

    # Observation: log10 total viable count (CFU/mL), floored to stay finite
    log_cfu <- log10(max(S + R, 1e-30))
    log_cfu ~ add(addSd)
  })
}
