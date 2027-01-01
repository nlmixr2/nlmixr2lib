Cole_2024_levonorgestrel_norplant <- function() {
  description <- paste(
    "Inhibitory Imax exposure-efficacy model relating timepoint-matched plasma",
    "levonorgestrel (LNG) concentration to contraceptive efficacy (Pearl Index,",
    "pregnancies per 100 woman-years) for the Norplant subdermal levonorgestrel",
    "implant (Cole 2024 Table 1 and Equation 1; PK from Croxatto 1993 and PD",
    "from Sivin 1988, years 1 to 5 post-implantation). Baseline Pearl Index",
    "E0 = 84% (anchored from Lingineni 2022), Imax = 1.01 (101%, RSE 3.1%),",
    "IC50 = 5 pg/mL (RSE 185%), and calculated IC99 = 301 pg/mL from",
    "full-precision estimates (247.5 pg/mL from rounded table values). Because",
    "the unconstrained Imax exceeds 1, the algebraic curve crosses zero at",
    "500 pg/mL. Static concentration-response regression with no PK layer, no",
    "ODE, no IIV, and no reported residual SD: plasma LNG concentration enters",
    "via the CAV covariate column (pg/mL). Companion implant models from the",
    "same paper are modellib('Cole_2024_levonorgestrel_sinoImplant') and",
    "modellib('Cole_2024_levonorgestrel_jadelle')."
  )
  reference <- paste(
    "Cole S, Pertinez H, Butler AS, Kerwash E, Bhat S, El-Khateeb E, Owen A.",
    "Exploring the Feasibility of a Bracketing Approach Utilizing Modeling for",
    "Development of Long-Acting Injectables for Regulatory Approval--A Case",
    "Study Using Levonorgestrel. Pharmaceuticals (Basel). 2024;17(12):1640.",
    "doi:10.3390/ph17121640. Norplant source data in Table 1: PK from Croxatto",
    "HB, Ann Med. 1993;25:55-60; PD from Sivin I, Stud Fam Plann.",
    "1988;19:81-94; baseline Pearl Index (84%) from Lingineni K et al.,",
    "Clin Pharmacol Ther. 2022;111:509-518."
  )
  vignette <- "Cole_2024_levonorgestrel"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; plasma LNG concentration enters via the CAV covariate column)",
    concentration = "pearl_index (Pearl Index contraceptive failure rate, pregnancies per 100 woman-years, reported as %)"
  )

  covariateData <- list(
    CAV = list(
      description = "Timepoint-matched plasma levonorgestrel (LNG) concentration after subdermal Norplant implantation. Supplied as data: this model has no PK layer.",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Timepoint-matched plasma LNG concentrations (pg/mL) over years 1 to 5",
        "post-implantation from Croxatto (1993) as tabulated in Cole 2024 Table 1",
        "(350, 330, 335, 271, and 290 pg/mL at years 1, 2, 3, 4, and 5,",
        "respectively), paired with Pearl Index values from Sivin (1988).",
        "Cole 2024 treats the slow flip-flop release profile of the subdermal",
        "implant as approximately constant over each Pearl Index assessment",
        "window. Set CAV = 0 for the unmedicated baseline (Pearl Index = 84%)."
      ),
      source_name = "conc (Plasma PK Concentration, pg/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    sex_female_pct = 100,
    disease_state = "Healthy women of childbearing potential using subdermal levonorgestrel implants for contraception",
    dose_range = "Norplant subdermal levonorgestrel implant providing low progestogen release (approximately 40-50 ug/day in the first year; Methods 4.1.1)",
    notes = paste(
      "Literature-level timepoint-matched summary data (5 yearly PK-PD pairs",
      "over years 1-5 post-implantation plus the zero-concentration baseline",
      "anchor E0 = 84% from Lingineni 2022). PK source: Croxatto (1993); PD",
      "source: Sivin (1988) (Cole 2024 Table 1). Individual subject counts,",
      "age, weight, and race distributions are not reported in Cole 2024."
    )
  )

  ini({
    # Cole 2024 Methods Equation 1, Results 2.1.1, and Table 1 (Norplant row).
    # E0 is held at the literature baseline Pearl Index at zero LNG
    # concentration (84%, from Lingineni et al. 2022, cited as 2021 in text).
    le0 <- fixed(log(84))
    label("Baseline Pearl Index at zero levonorgestrel concentration, E0, literature value (%)") # Results 2.1.1 & Methods 4.1.1: baseline PI = 84% (Lingineni 2022)
    limax <- log(1.01)
    label("Maximum fractional inhibition of baseline Pearl Index, Imax (fraction)") # Table 1, Norplant row: Imax = 101% (RSE 3.1%), expressed as fraction 1.01 for Eq. 1
    lic50 <- log(5)
    label("Plasma levonorgestrel concentration giving half of maximal inhibition, IC50 (pg/mL)") # Table 1, Norplant row: IC50 = 5 pg/mL (RSE 185%)

    # Residual variability is not reported in Cole 2024; encoded as zero so
    # the model returns the typical-value exposure-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on Pearl Index; not published in the source (%)") # not reported in Cole 2024
  })

  model({
    e0 <- exp(le0)
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # Cole 2024 Methods Equation 1:
    #   Pearl Index (PI) = E0 * (1 - (Imax * conc) / (IC50 + conc))
    pearl_index <- e0 * (1 - (imax * CAV) / (ic50 + CAV))

    pearl_index ~ add(addSd)
  })
}
