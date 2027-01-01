Lorenzutti_2021_marbofloxacin_invitro_tkc <- function() {
  description <- paste(
    "In vitro (coagulase-negative staphylococci isolated from goat mastitis).",
    "Semi-mechanistic static time-kill curve (TKC) pharmacodynamic model of",
    "unbound marbofloxacin against 13 regional coagulase-negative staphylococci",
    "(CNS) isolates (MIC 0.4 or 0.8 ug/mL) in cation-adjusted Mueller-Hinton",
    "broth (CAMHB) and HEPES-buffered goat milk over 24 h (Monolix Suite",
    "2020R1). The bacterial state `bacteria` is modelled directly on the",
    "log10 CFU/mL scale with logistic net growth kg * (1 - N / Nmax) * N and a",
    "sigmoidal Emax drug-killing rate Kmax * C^gamma / (C^gamma + EC50^gamma)",
    "* N driven by exogenous unbound marbofloxacin concentration",
    "(CONC_MARBOFLOXACIN_MGL). Goat milk (MEDIUM_MILK = 1 vs CAMHB = 0)",
    "increases EC50 exponentially (beta = 0.453); isolate MIC (mg/L) increases",
    "EC50 (beta = 2.13) and slightly lowers initial inoculum N0 (beta = -0.129).",
    "Log-normal inter-individual variability is carried on all six structural",
    "parameters with strong positive correlation between kg and Kmax (r = 0.988),",
    "paired with an additive residual error (0.512 log10 CFU/mL). Sibling models:",
    "Lorenzutti_2021_marbofloxacin_goat_pk (goat serum and milk PK) and",
    "Lorenzutti_2021_marbofloxacin_pkpd_index (0-24 h fAUC/MIC sigmoid Imax)."
  )
  reference <- paste(
    "Lorenzutti AM, Vico JP, Serrano-Rodriguez JM, Himelfarb MA,",
    "San Andres-Larrea MI, de Lucas-Burneo JJ, Litterio NJ.",
    "PK/PD Analysis by Nonlinear Mixed-Effects Modeling of a Marbofloxacin Dose",
    "Regimen for Treatment of Goat Mastitis Produced by Coagulase-Negative",
    "Staphylococci. Animals (Basel). 2021;11(11):3098.",
    "doi:10.3390/ani11113098. PMID: 34827830. PMCID: PMC8614466.",
    "Semi-mechanistic PD structure: Section 2.5 and Figure 2; final parameter",
    "estimates: Table 4; observed TKC profiles and VPC: Figure 6.",
    sep = " "
  )
  vignette <- "Lorenzutti_2021_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "mg/L (unbound marbofloxacin concentration supplied as covariate)",
    concentration = "log10 CFU/mL"
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "coagulase-negative staphylococci (CNS) from goat mastitis",
      units = "log10 CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_MARBOFLOXACIN_MGL = list(
      description = "Unbound marbofloxacin concentration in the in-vitro time-kill assay medium",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Section 2.4 converts nominal total marbofloxacin concentrations (0, 0.5,",
        "1, 2, 4 and 8 x MIC) to unbound concentrations using fu = 0.923 in",
        "CAMHB and fu = 0.71 in goat milk before PD fitting. Supply 0 for",
        "drug-free growth controls; units mg/L are numerically equal to ug/mL."
      ),
      source_name = "C (Section 2.5 ODE; unbound marbofloxacin concentration)"
    ),
    MIC = list(
      description = "Marbofloxacin minimum inhibitory concentration against the challenge CNS isolate",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Microdilution MIC of each CNS isolate; Lorenzutti 2021 enrolled 13",
        "isolates with MIC = 0.4 ug/mL (regional MIC90) or 0.8 ug/mL. Enters",
        "rbase (N0) and ec50 through uncentered exponential terms exp(beta * MIC)."
      ),
      source_name = "MIC (Table 4: beta_N0_MIC, beta_EC50_MIC)"
    ),
    MEDIUM_MILK = list(
      description = "Indicator for goat milk as the in-vitro culture medium (1 = HEPES-buffered goat milk, 0 = CAMHB)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (cation-adjusted Mueller-Hinton broth, CAMHB)",
      notes = paste(
        "Goat milk was buffered with 100 mM HEPES to prevent pH drop during the",
        "24 h assay (Section 2.4). Even on unbound concentrations, goat milk",
        "shifts EC50 upward by exp(0.453) = 1.57-fold relative to CAMHB."
      ),
      source_name = "MILK (Table 4: beta_EC50_MILK)"
    )
  )

  population <- list(
    species = "in vitro (coagulase-negative staphylococci isolated from goat mastitis)",
    n_subjects = 13L,
    n_studies = 1L,
    organism = "13 regional coagulase-negative staphylococci (CNS) strains isolated from goats with mastitis (Lorenzutti 2017); MIC = 0.4 ug/mL (MIC90) or 0.8 ug/mL",
    system = "Static 24 h time-kill curves in 10 mL test tubes at 37 C; 1 mL bacterial suspension (~5e7 CFU/mL) added to 9 mL CAMHB or 100 mM HEPES-buffered goat milk (~5e6 CFU/mL starting density); counts at 0, 2, 5, 8, 12 and 24 h",
    concentration_range = "0, 0.5, 1, 2, 4 and 8 x MIC nominal (transformed to unbound via fu = 0.923 in CAMHB, fu = 0.71 in goat milk)",
    disease_state = "in vitro static time-kill model of goat CNS mastitis",
    regions = "Argentina (Catholic University of Cordoba)",
    notes = "Fitted in Monolix Suite 2020R1 with log-normal IIV on all six parameters, correlated kg and Kmax (r = 0.988), and constant (additive) residual error on log10 CFU/mL."
  )

  ini({
    # =====================================================================
    # Structural PD parameters -- Lorenzutti 2021 Table 4
    # ODE (Section 2.5): dN/dt = kg*(1 - N/Nmax)*N - Kmax*C^gamma/(C^gamma + EC50^gamma)*N
    # where N is bacterial count directly in log10 CFU/mL.
    # =====================================================================
    lbmax  <- log(7.51);  label("Maximum bacterial count at stationary phase Nmax (log10 CFU/mL)")                                          # Table 4: Nmaxpop = 7.51 log10 CFU/mL (RSE 0.897%)
    lkgrow <- log(0.351); label("Net bacterial growth rate constant kg (1/h)")                                                              # Table 4: kgpop = 0.351 h-1 (RSE 7.65%)
    lrbase <- log(6);     label("Initial bacterial inoculum N0 at MIC = 0 extrapolation (log10 CFU/mL)")                                    # Table 4: N0pop = 6 log10 CFU/mL (RSE 2.02%)
    hill   <- 3.78;       label("Hill sigmoidicity factor gamma (unitless)")                                                                # Table 4: gammapop = 3.78 (RSE 13.2%); Monolix natural-scale pop parameter with log-normal IIV
    lemax  <- log(0.283); label("Maximum bacterial killing rate constant Kmax (1/h)")                                                       # Table 4: Kmaxpop = 0.283 h-1 (RSE 6.74%)
    lec50  <- log(0.165); label("Unbound marbofloxacin concentration for half-maximal kill in CAMHB at MIC = 0 extrapolation (mg/L)")       # Table 4: EC50pop = 0.165 ug/mL (RSE 8.76%)

    # =====================================================================
    # Covariate effects -- Lorenzutti 2021 Table 4
    # =====================================================================
    cov_mic_rbase        <- -0.129; label("Exponential effect of isolate MIC on initial bacterial count N0 (L/mg)")          # Table 4: beta_N0_MIC = -0.129 (RSE 28.7%)
    cov_medium_milk_ec50 <- 0.453;  label("Log-scale shift in EC50 in goat milk relative to CAMHB (unitless)")               # Table 4: beta_EC50_MILK = 0.453 (RSE 11.1%)
    cov_mic_ec50         <- 2.13;   label("Exponential effect of isolate MIC on EC50 (L/mg)")                                # Table 4: beta_EC50_MIC = 2.13 (RSE 8.12%)

    # =====================================================================
    # Inter-individual (between-strain/curve) variability -- Table 4
    # Monolix reports omega as log-scale SD; variances are omega^2.
    # Corr_kg_Kmax = 0.988 -> cov = 0.988 * 0.533 * 0.515 = 0.27120106.
    # =====================================================================
    etalbmax  ~ 0.00088209  # Table 4: IIV Nmaxpop SD = 0.0297 (RSE 38.3%); variance = 0.0297^2
    etalrbase ~ 0.00040401  # Table 4: IIV N0pop SD = 0.0201 (RSE 106%); variance = 0.0201^2
    etahill   ~ 0.511225    # Table 4: IIV gammapop SD = 0.715 (RSE 14.8%); variance = 0.715^2
    etalec50  ~ 0.00708964  # Table 4: IIV EC50pop SD = 0.0842 (RSE 34.8%); variance = 0.0842^2

    etalkgrow + etalemax ~ c(
      0.284089,
      0.27120106, 0.265225
    )  # Table 4: IIV kgpop SD = 0.533, Kmaxpop SD = 0.515, Corr_kg_Kmax = 0.988 (RSE 1.26%)

    # =====================================================================
    # Residual error -- Lorenzutti 2021 Section 2.5 & Table 4
    # =====================================================================
    addSd <- 0.512; label("Additive residual SD on bacterial count (log10 CFU/mL)")  # Table 4: constant error a = 0.512 (RSE 3.37%)
  })

  model({
    # 1. Individual PD parameters
    bmax   <- exp(lbmax + etalbmax)
    kgrow  <- exp(lkgrow + etalkgrow)
    rbase  <- exp(lrbase + cov_mic_rbase * MIC + etalrbase)
    hill_i <- hill * exp(etahill)
    emax   <- exp(lemax + etalemax)
    ec50   <- exp(lec50 + cov_medium_milk_ec50 * MEDIUM_MILK + cov_mic_ec50 * MIC + etalec50)

    # 2. Unbound drug concentration (floored at 0 to protect non-integer power)
    conc_unbound <- max(CONC_MARBOFLOXACIN_MGL, 0)
    kdrug  <- emax * conc_unbound^hill_i / (conc_unbound^hill_i + ec50^hill_i)

    # 3. Semi-mechanistic bacterial count ODE on the log10 CFU/mL scale (Section 2.5)
    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - kdrug * bacteria
    bacteria(0)    <- rbase

    # 4. Observation and additive error (Section 2.5: CFU = N + a * e)
    log_cfu <- bacteria
    log_cfu ~ add(addSd)
  })
}
