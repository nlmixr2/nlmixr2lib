Sahoo_2020_cart_glioma_invitro <- function() {
  description <- paste(
    "QSP. In vitro (human glioma cell line). CARRGO (Chimeric Antigen",
    "Receptor T-cell treatment Response in GliOma) model: a Lotka-Volterra",
    "predator-prey system for IL13Ralpha2-targeted CAR-T cells killing",
    "glioma cells in an xCELLigence real-time cytotoxicity assay (Sahoo 2020,",
    "Equations 3.1 and 3.2). Two states: the cancer-cell population (logistic",
    "growth to a carrying capacity, killed by CAR-T cells through a bilinear",
    "mass-action law) and the CAR-T-cell population (proliferating or becoming",
    "exhausted in proportion to cancer-cell encounters, at a net signed rate,",
    "and dying at a constant per-capita rate). Populations are reported in",
    "xCELLigence cell-index (CI) units, which are linearly related to cell",
    "number. The packaged parameters are the representative PBT138-H 1:20",
    "effector-to-target fit (Figures 3a and 4): a successful-killing case with",
    "dimensionless constants A = theta/rho ~ 0 and B = kappa2*K/rho ~ 0.2,",
    "matching the Figure 1a phase-plane regime. Deterministic simulation",
    "model; nothing has between-subject variability or residual error, and the",
    "sign of the net CAR-T proliferation/exhaustion rate selects the",
    "treatment-success (positive) or treatment-failure (negative) dynamics.",
    sep = " "
  )
  reference <- paste(
    "Sahoo P, Yang X, Abler D, Maestrini D, Adhikarla V, Frankhouser D,",
    "Cho H, Machuca V, Wang D, Barish M, Gutova M, Branciamore S, Brown CE,",
    "Rockne RC. Mathematical deconvolution of CAR T-cell proliferation and",
    "exhaustion from real-time killing assay data. J R Soc Interface.",
    "2020;17(162):20190734. doi:10.1098/rsif.2019.0734. Model Equations 3.1",
    "and 3.2, parameters Table 1, tumour growth rate Figure 3 caption, killing",
    "and proliferation/exhaustion and death rates Figure 4, phase-plane",
    "regimes Figure 1.",
    sep = " "
  )
  vignette <- "Sahoo_2020_cart_glioma"

  units <- list(
    time = "day",
    dosing = "cell index",
    concentration = "cell index (both states are xCELLigence cell-index units)"
  )

  # CAR-T cells are seeded once at the start; both populations are set as
  # initial conditions, so a bolus into the cancer-cell state is the
  # placeholder dose that lets rxode2 solve an observation-only event table.
  dosing <- c("tumor")

  # `tumor` is the registered tumour state; the CAR-T effector-cell count is
  # this paper's own state (cf. Szafranska-Leczycka 2025, Tsai 2022, Salem
  # 2023, which also carry a paper-specific `cart` state).
  paper_specific_compartments <- c("cart")

  # `knet_cart` is Sahoo 2020's kappa2: the net per-encounter rate of CAR-T
  # proliferation and exhaustion. It is the one parameter the paper allows to
  # be negative (exhaustion dominating proliferation), so it is a signed,
  # linear parameter rather than a log-transformed positive rate. `cart0` is
  # the CAR-T-cell count seeded at treatment start.
  paper_specific_parameters <- c("knet_cart", "cart0")

  covariateData <- list()

  compartmentData <- list(
    tumor = list(
      analyte = "glioma (glioblastoma) cancer cells, PBT138-H line",
      units = "cell index (xCELLigence CI, linear in cell number)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cart = list(
      analyte = "IL13Ralpha2-targeted (IL13BBzeta) CAR-T cells",
      units = "cell index (xCELLigence CI, linear in cell number)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (human glioma cell line PBT138-H)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = paste(
      "IL13Ralpha2-expressing glioma cells co-cultured with IL13Ralpha2-",
      "targeted CAR-T cells in an xCELLigence real-time cytotoxicity assay."
    ),
    dose_range = paste(
      "Effector-to-target (CAR-T : cancer-cell) ratios of 1:5, 1:10 and 1:20;",
      "the packaged fit is the representative PBT138-H 1:20 well. CAR-T cells",
      "added about 24 h after seeding 12,500 cancer cells per well",
      "(electronic supplementary material, Table S1)."
    ),
    notes = paste(
      "Not a population analysis: a deterministic mechanistic model. The",
      "cancer-cell net growth rate rho and carrying capacity K were fit to the",
      "untreated logistic growth curve; the killing rate kappa1, net",
      "proliferation/exhaustion rate kappa2 and death rate theta were fit to",
      "the treated curve by minimizing RMSE in Matlab fmincon (R^2 = 0.93 +/-",
      "0.1 across all cell lines). Three glioma lines were studied (PBT030,",
      "PBT138, HT1080) at high/medium/low IL13Ralpha2 expression and with BBz",
      "or 28z CARs; the packaged PBT138-H 1:20 fit is the Figure 3a",
      "successful-killing example. Sahoo 2020 also fit the same model to",
      "MRI-derived tumour volumes from one glioma patient (Brown 2016); those",
      "in vivo lesion parameters are discussed in the validation article."
    )
  )

  ini({
    # Representative PBT138-H, 1:20 effector-to-target fit. The paper fits each
    # well independently and reports nothing fixed to a literature value, but
    # within this library the deterministic simulation holds every value.
    lkgrow_tumor <- log(0.72)
    label("Cancer-cell net growth rate rho (1/day)") # Figure 3a caption: PBT138-H rho = 0.72 day^-1 (untreated logistic fit)
    ltsmax <- log(2.76)
    label("Cancer-cell carrying capacity K in cell-index units (unitless)") # back-solved from the Figure 3a logistic fit (X0 ~ 1.25, plateau ~ 2.55 at +90 h, rho = 0.72) -> K ~ 2.76 CI; text: K fit to untreated curve
    lkkill <- log(5.3)
    label("CAR-T killing rate kappa1 per cell index (1/day)") # Figure 4 top-left (PBT138-H, 1:20): kappa1 ~ 5.3 day^-1 CI^-1 (digitised)
    knet_cart <- 0.05
    label("Net CAR-T proliferation/exhaustion rate kappa2 per cell index (1/day)") # Figure 4 middle-left (PBT138-H, 1:20): kappa2 ~ 0.05 day^-1 CI^-1 (digitised; positive = net proliferation)
    lkdeath <- log(1.8e-4)
    label("CAR-T death rate theta (1/day)") # Figure 4 bottom-left (PBT138-H, 1:20): theta ~ 1.8e-4 day^-1 (digitised; text: theta < 10^-3 for all lines)
    tumor0 <- fixed(1.2)
    label("Cancer-cell index at treatment start (unitless)") # Figure 3a: treated PBT138-H cell index ~ 1.2 at the 1:20 fitting start (24 h after seeding)
    cart0 <- fixed(0.06)
    label("CAR-T-cell index at treatment start (unitless)") # effector:target = 1:20 of the seeded cancer cells -> cart0 = tumor0 / 20 = 0.06 CI (CAR-T contribute little to the measured CI; Figure S1)

    # The CARRGO fit minimised RMSE with no stochastic error model, so the
    # residual magnitude is not estimated; encoded as fixed(0). See the
    # article Errata.
    addSd <- fixed(0)
    label("Additive residual error on the cancer-cell index (unitless)") # not estimated (deterministic RMSE fit)
  })

  model({
    rho <- exp(lkgrow_tumor)
    tsmax <- exp(ltsmax)
    kkill <- exp(lkkill)
    kdeath <- exp(lkdeath)

    # Equations 3.1 and 3.2. X = cancer cells (tumor), Y = CAR-T cells (cart).
    d/dt(tumor) <- rho * tumor * (1 - tumor / tsmax) - kkill * tumor * cart
    d/dt(cart) <- knet_cart * tumor * cart - kdeath * cart

    tumor(0) <- tumor0
    cart(0) <- cart0

    # Cancer-cell index is the only quantity the xCELLigence assay measures;
    # the CAR-T state is inferred by the model (Sahoo 2020, Results).
    Cc <- tumor
    Cc ~ add(addSd)
  })
}
