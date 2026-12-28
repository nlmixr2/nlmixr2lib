Bednarska_2013_thiamethoxam_rat <- function() {
  description <- paste(
    "Preclinical (rat). Toxicokinetic body-burden model for the",
    "neonicotinoid insecticide thiamethoxam in rats (Bednarska, Edwards,",
    "Sibly and Thorbek 2013, Ecotoxicology), built for higher-tier",
    "mammalian risk assessment. A one-compartment first-order toxicokinetic",
    "model (first-order absorption rate ka, first-order elimination rate",
    "ke, apparent volume V/F) was fitted per individual to 14C-thiamethoxam",
    "blood concentrations after intravenous and oral dosing; blood tracked",
    "all other tissues closely, so blood kinetics represent the whole body.",
    "The packaged model is the authors' body-burden ODE deliverable (Eqs.",
    "b, c): a gut (depot) compartment feeding an internal / bloodstream",
    "compartment, with the state being the body-weight-normalized internal",
    "dose (mg/kg bw) rather than a concentration, since no V/F was reported.",
    "The ingestion rate I of Eq. b is supplied as a dosing input, so",
    "different feeding patterns (a single gavage bolus vs. slower dietary",
    "ingestion) are modelled as bolus vs. zero-order dose records. Shipped",
    "with the authors' worst-case (most protective) rate constants ka = 2.2",
    "/h (high mean, low dose), ke = 0.25 /h (low mean, oral) and complete",
    "absorption F = 1. Deterministic: no IIV and no residual error are",
    "carried, matching the fixed-value simulations the paper ran. Used to",
    "show that the maximum internal dose after an LD50 (1563 mg/kg) is lower",
    "when eaten slowly than when force-fed as a bolus."
  )
  reference <- paste(
    "Bednarska AJ, Edwards P, Sibly R, Thorbek P.",
    "A toxicokinetic model for thiamethoxam in rats: implications for",
    "higher-tier risk assessment.",
    "Ecotoxicology. 2013;22(3):548-557. doi:10.1007/s10646-013-1047-z.",
    "Body-burden ODEs from Eqs. b and c; rate constants from the Results",
    "(body-burden verification) and Table 1; worst-case ka/ke and F = 1",
    "from the Results and Figs. 3-4 captions.",
    sep = " "
  )
  vignette <- "Bednarska_2013_thiamethoxam"
  # The model's "concentration" is a body-weight-normalized internal dose
  # (the paper's Fig. 4 y-axis, "Thiamethoxam concentration in the body
  # [mg/kg bw]"); the dose is likewise given per kg body weight.
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/kg")

  compartmentData <- list(
    # Dgut of Eq. b: thiamethoxam in the gastro-intestinal tract, the
    # extravascular input pool that is not strictly "in" the organism.
    depot = list(
      analyte = "thiamethoxam",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    # Dint of Eq. c: the internal / bloodstream pool. Blood concentration
    # was highly correlated with all measured tissues (r >= 0.9), so this
    # single compartment represents the whole body burden excluding the gut.
    central = list(
      analyte = "thiamethoxam",
      units = "mg/kg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  # Body mass was a statistically significant covariate on ka (p = 0.03)
  # and on V (p = 0.04) in the per-individual analysis, but the body-burden
  # simulation model used fixed worst-case rate constants rather than a
  # weight relationship, so WT is documented here and not referenced in
  # model(). Rat weights were not tabulated numerically.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "g",
      type = "continuous",
      notes = paste(
        "Screened as an ANOVA covariate; significant on ka (p = 0.03) and",
        "V (p = 0.04). Confounded with sex (females larger, p < 0.003).",
        "Not retained in the body-burden simulation model, which used fixed",
        "worst-case ka/ke. No numeric weights are reported in the paper."
      )
    )
  )

  population <- list(
    species = "rat (Rattus norvegicus)",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "7-9 weeks",
    weight_range = "not reported numerically; females larger than males (p < 0.003)",
    sex_female_pct = 50,
    disease_state = "healthy laboratory rats (14C-thiamethoxam ADME / toxicokinetic study)",
    dose_range = paste(
      "0.5 mg/kg intravenous and 0.5 or 100 mg/kg oral 14C-thiamethoxam",
      "(two radiolabel positions, Thiazol-2-14C and Oxadiazin-4-14C);",
      "body-burden simulations at the acute oral LD50 of 1563 mg/kg"
    ),
    regions = NA_character_,
    notes = paste(
      "Toxicokinetic / ADME model of an insecticide, not a therapeutic",
      "drug. Data from unpublished GLP ADME studies (Syngenta). Three male",
      "and three female rats per treatment group; blood sampled at 0.25-48",
      "h. One-compartment first-order models were fitted per individual in",
      "WinNonlin 5.3 (reciprocal-concentration weighting, Marquardt).",
      "Group mean ka ranged 0.71-3.2 /h and ke 0.18-0.50 /h (Table 1);",
      "the body-burden model used ka = 2.2 /h and ke = 0.25 /h as the",
      "worst-case (most protective) combination. Experimental-design text",
      "states a 5 mg/kg low dose, but Table 1, the Results and all figure",
      "captions use 0.5 mg/kg; 0.5 is taken as correct. LD50 1563 mg/kg",
      "from Maienfisch et al. 2001 / EPA 2002."
    )
  )

  ini({
    # Worst-case (most protective) rate constants used for the body-burden
    # simulations (Results, body-burden verification; Figs. 3-4 captions
    # 'ka = 2.2 and ke = 0.25'). ka is the high mean over low-dose rats
    # (2.2 +/- 1.37 /h) and ke the low mean over orally dosed rats
    # (0.25 +/- 0.09 /h). Individual estimates span Table 1.
    lka <- log(2.2)
    label("Absorption rate constant (1/h)")
    lkel <- log(0.25)
    label("Elimination rate constant (1/h)")
    # Complete absorption assumed as the worst-case / most conservative
    # bioavailability (Results, Discussion: 95% of label excreted renally,
    # only 4% in faeces from biliary excretion). The AUC-ratio estimates
    # of F ranged 0.62-0.96 (Table 1) but F was set to 1 for simulations.
    lfdepot <- fixed(log(1))
    label("Bioavailability (fraction)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    fdepot <- exp(lfdepot)
    # Body-burden equations (Bednarska 2013 Eqs. b and c). The ingestion
    # rate I of Eq. b is supplied as a dosing input (a bolus amt, or a
    # zero-order rate for dietary feeding) into depot, so it does not
    # appear explicitly here. F multiplies the gut-to-body flux exactly as
    # printed; with F = 1 this is a standard one-compartment oral model.
    d/dt(depot) <- -ka * fdepot * depot
    d/dt(central) <- ka * fdepot * depot - kel * central
    # "Concentration in the body" = body-weight-normalized internal dose
    # (mg/kg bw); no V/F was reported, so central is already per-kg bw and
    # is not divided by a volume.
    Cc <- central
    # Deterministic body-burden model: the paper reports no IIV and no
    # residual-error model for the simulations, so none is carried.
  })
}
