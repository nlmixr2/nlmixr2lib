Leedale_2018_lisuride <- function() {
  description <- paste0(
    "In vitro (PathHunter CHO-K1 cells over-expressing human histamine H1 receptor; ",
    "tissue receptor abundances from wild-type C57 mouse organs). Static (no-PK, ",
    "no-time) sigmoid Emax concentration-response model for activation of the ",
    "histamine H1 receptor by its off-target partial agonist lisuride, with a ",
    "tissue-specific EC50 scaling derived from relative H1-receptor abundance. The ",
    "response is percent of the maximal (histamine) agonist response: ",
    "receptor_response = e0 + emax * L^hill / (ec50^hill + L^hill), where L is the ",
    "lisuride concentration (covariate CONC_LISURIDE_M, mol/L). Fitted in GraphPad ",
    "Prism from the CHO dose-response (Leedale 2018 Table 2 and supplement Table S4): ",
    "e0 (Min) = 7.98 %, emax (Max - Min) = 28.57 %, EC50 = 1.076e-8 mol/L (logEC50 ",
    "= -7.968), Hill n = 0.8411, and the lisuride equilibrium dissociation constant ",
    "Kd = 8e-9 mol/L. The tissue-specific EC50 (supplement S2.1) scales the CHO ",
    "reference EC50 by the relative receptor abundance receptor_rel (CHO reference = ",
    "1; the 9 murine-tissue values of Table 3 are supplied per tissue): ",
    "ec50_i = kd * ec50_ref / ((kd + ec50_ref) * receptor_rel - ec50_ref), which ",
    "lowers EC50 (raises potency) where the receptor is more abundant. There is no ",
    "PK component and no between-cell variability; the model is deterministic ",
    "typical-value simulation with addSd fixed at 0. This is the only reproducibly ",
    "parameterised layer of Leedale 2018: the paper's histamine H1 signalling Petri ",
    "net / ODE model is explicitly non-identifiable with its fitted parameters ",
    "reported nowhere, and the illustrative lisuride PBPK is built on the off-disk ",
    "Peters (2008) framework with physicochemical inputs taken from external ",
    "databases, so neither is reproducible from the published sources."
  )
  reference <- paste0(
    "Leedale JA, Sharkey KJ, Colley HE, Norton AM, Peeney D, Mason CL, Sathish JG, ",
    "Murdoch C, Sharma P, Webb SD. A Combined In Vitro/In Silico Approach to ",
    "Identifying Off-Target Receptor Toxicity. iScience. 2018;4:84-96. ",
    "doi:10.1016/j.isci.2018.05.012. PMCID: PMC6147237. ",
    "Dose-response equation: main text Equation 1 and supplement Equation S1. ",
    "Parameters: Table 2 and supplement Table S4. Tissue-specific EC50 derivation: ",
    "supplement section 2.1. Relative tissue receptor abundances: Table 3."
  )
  vignette <- "Leedale_2018_lisuride"

  units <- list(
    time = "arbitrary (static concentration-response; the model has no time dynamics)",
    dosing = "none (lisuride concentration is supplied as the covariate CONC_LISURIDE_M, mol/L)",
    concentration = "percent of maximal agonist response (receptor_response)"
  )

  depends <- c("CONC_LISURIDE_M")

  paper_specific_parameters <- c("receptor_rel")

  covariateData <- list(
    CONC_LISURIDE_M = list(
      description = "Applied lisuride (off-target H1 partial agonist) concentration in mol/L, the x-axis of the static CHO-K1 receptor-activation dose-response and the ligand concentration that drives the sigmoid Emax response",
      units = "M",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the sigmoid Emax expression as L; CONC_LISURIDE_M = 0 gives ",
        "receptor_response = e0 (the drug-free minimum). Leedale 2018 Figure 5A ",
        "assayed lisuride over roughly 1e-10 to 1e-5 mol/L (PathHunter CHO-K1 ",
        "beta-arrestin recruitment, DiscoverX), yielding the partial-agonist curve ",
        "with EC50 1.076e-8 mol/L and a plateau near 37 percent of the maximal ",
        "histamine response. In the paper this concentration is produced per tissue ",
        "and over time by the (non-reproducible) lisuride PBPK model; here it is an ",
        "exogenous covariate. Member of the in-vitro applied-drug-concentration ",
        "CONC_<drug>_<units> family; the unit is M (mol/L), matching the molar EC50 ",
        "and Kd of Table 2."
      ),
      source_name = "log [agonist] (molar), lisuride (Leedale 2018 Figure 5A; main text Equation 1 ligand concentration L)"
    )
  )

  population <- list(
    species = "in vitro (PathHunter CHO-K1 cells over-expressing human histamine H1 receptor); relative tissue receptor abundances from wild-type C57 mouse organs",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = paste0(
      "Receptor activation measured by beta-arrestin recruitment (PathHunter CHO-K1 ",
      "cells over-expressing ProLink-tagged human histamine H1 receptor and ",
      "EA-tagged beta-arrestin, DiscoverX), reported as percent of the maximal ",
      "histamine response; EC50 and Hill slope fitted in GraphPad Prism. Relative ",
      "H1-receptor abundance per tissue quantified by immunoblot densitometry of ",
      "wild-type C57 mouse organ lysates, normalised to the CHO reference (Table 3)"
    ),
    tissues = paste0(
      "Relative H1-receptor abundance (CHO reference = 1; Leedale 2018 Table 3): ",
      "heart 5.60, lungs 3.56, kidney 6.64, liver 11.63, skeletal muscle 3.88, ",
      "brain 5.78, spleen 5.83, small intestine 5.56, large intestine 25.90"
    ),
    disease_state = "not applicable (in-vitro off-target receptor-toxicity proof of concept)",
    dose_range = "lisuride concentration-response spanning roughly 1e-10 to 1e-5 mol/L (Figure 5A)",
    regions = "United Kingdom (University of Liverpool; University of Sheffield)",
    notes = paste0(
      "Lisuride is a dopamine/serotonin agonist whose off-target partial agonism of ",
      "the histamine H1 receptor is the toxicity of interest. Histamine is the full ",
      "agonist reference (Figure 5A: Hill slope 0.9060, EC50 1.531e-7 mol/L, plateau ",
      "100 percent); only the lisuride curve carries the full Min/Max/Kd set of ",
      "Table 2 and is packaged here. Table 3 abundances are relative to CHO: ",
      "Figure 5C reports fold-change versus HeLa with HeLa and CHO expression levels ",
      "of about 61 and 91, and multiplying the Figure 5C fold-changes by 61/91 ",
      "recovers the Table 3 values (e.g. large intestine 40 * 61/91 = 26.8 ~ 25.90, ",
      "liver 17 * 61/91 = 11.4 ~ 11.63), consistent with the EC50 being measured in ",
      "CHO cells."
    )
  )

  paper_specific_compartments <- c("receptor_response")

  ini({
    # ================================================================
    # Lisuride H1-receptor sigmoid Emax dose-response (CHO reference)
    # Leedale 2018 Table 2 and supplement Table S4; fitted in GraphPad
    # Prism from the Figure 5A beta-arrestin recruitment assay.
    #   receptor_response = e0 + emax * L^hill / (ec50^hill + L^hill)
    # ================================================================
    e0 <- 7.98
    label("Drug-free minimum H1 response, percent of maximal agonist response (%)") # Leedale 2018 Table 2 / Table S4, 'Min' = 7.98 % (SE 1.066)

    emax <- 28.57
    label("Maximal increment in H1 response above e0, percent of maximal agonist response (%)") # Leedale 2018 Table 2 / Table S4, 'Max' - 'Min' = 36.55 - 7.98 = 28.57 %

    lec50 <- log(1.076e-8)
    label("Log lisuride EC50 in CHO reference cells (mol/L)") # Leedale 2018 Table S4 EC50 = 1.076e-8 mol/L (Table 2 logEC50 = -7.968 -> 10^-7.968 = 1.076e-8)

    hill <- 0.8411
    label("Hill slope of the lisuride dose-response (unitless)") # Leedale 2018 Table 2 / Table S4 / Figure 5A, Hill n = 0.8411 (natural-scale GraphPad Prism fit)

    lkd <- log(8e-9)
    label("Log lisuride equilibrium dissociation constant for the H1 receptor (mol/L)") # Leedale 2018 Table 2, Kd = 8e-9 mol/L (from Bakker et al., 2004)

    # Relative H1-receptor abundance of the simulated tissue, normalised to the
    # CHO reference cells in which EC50 was measured (reference = 1). Held at the
    # reference value here; the 9 murine-tissue values of Table 3 are supplied
    # per tissue in the validation vignette. Paper-specific (Leedale 2018 only).
    receptor_rel <- fixed(1)
    label("Relative H1-receptor abundance of the simulated tissue, CHO reference = 1 (unitless)") # Leedale 2018 Table 3 (CHO reference = 1); supplement S2.1 tissue-EC50 scaling

    # No residual error was reported for the receptor-activation response (Table 2
    # gives only parameter standard errors), so it is held at zero for
    # deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the percent response (%)") # not reported in Leedale 2018 (Table 2 gives parameter SEs only)
  })

  model({
    ec50ref <- exp(lec50)
    kd <- exp(lkd)

    # Tissue-specific EC50 from relative receptor abundance (Leedale 2018
    # supplement S2.1): conserving the absolute number of bound receptors needed
    # for a half-maximal response gives, for relative abundance receptor_rel,
    #   ec50_i = kd * ec50ref / ((kd + ec50ref) * receptor_rel - ec50ref).
    # receptor_rel = 1 recovers the CHO reference EC50; a more abundant receptor
    # (receptor_rel > 1) lowers EC50, raising potency.
    ec50tissue <- kd * ec50ref / ((kd + ec50ref) * receptor_rel - ec50ref)

    # Sigmoid Emax receptor-activation response (Leedale 2018 Equation 1 / S1),
    # as percent of the maximal (histamine) agonist response.
    receptor_response <-
      e0 + emax * CONC_LISURIDE_M^hill / (ec50tissue^hill + CONC_LISURIDE_M^hill)
    receptor_response ~ add(addSd)
  })
}
