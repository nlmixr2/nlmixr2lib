Bazzazi_2017_vegfr2Erk_qsp <- function() {
  description <- paste(
    "In vitro (vascular endothelial cells). QSP. Rule-based (BioNetGen) model of",
    "VEGF165a signalling through VEGFR2 to ERK1/2 in endothelial cells: VEGF",
    "binding to VEGFR1, VEGFR2 and neuropilin-1 (NRP1), ligand-dependent and",
    "ligand-independent receptor coupling, VEGFR2 Y1175 autophosphorylation,",
    "receptor internalization, recycling and degradation; PLCgamma activation, IP3",
    "and DAG generation; a calcium-cycling module (IP3 receptor release, SERCA and",
    "plasma membrane pumps, ER leak, cytosolic and ER buffers, CRAC channel",
    "influx gated by ER calcium); PKC activation by calcium and DAG; the SphK1",
    "positive feedback (pERK2 phosphorylates SphK1, Ca2+/CIB1 translocates it to",
    "the membrane, S1P activates Ras); and the Ras-Raf-MEK1/2-ERK1/2 cascade",
    "with PKC phosphorylation of Raf. 205 ODE states and 931 reactions",
    "translated from the authors' BioNetGen network (SBML export, S1 SBML File),",
    "parameter values from the BioNetGen file (S1 BioNetGen Text). Time in",
    "seconds; the VEGF stimulus is the initial extracellular concentration",
    "VEGF165a_0. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Bazzazi H, Popel AS. Computational investigation of sphingosine kinase 1",
    "(SphK1) and calcium dependent ERK1/2 activation downstream of VEGFR2 in",
    "endothelial cells. PLoS Comput Biol. 2017;13(2):e1005332.",
    "doi:10.1371/journal.pcbi.1005332. PMCID: PMC5298229. Network from the",
    "S1 SBML File; parameter values from the S1 BioNetGen Text (the SBML file",
    "carries the same values rounded to 8 significant digits); descriptions",
    "from S1 Table and S2 Table.",
    sep = " "
  )
  vignette <- "Bazzazi_2017_vegfr2Erk_qsp"

  units <- list(
    time = "s",
    dosing = "none (the VEGF stimulus is the initial condition VEGF165a_0, in uM)",
    concentration = paste(
      "cell-surface and internalized receptor species in molecules/um^2 of cell surface;",
      "free extracellular VEGF and every cytosolic and ER species in uM;",
      "s23 (CRAC channel flux) in uM/s",
      sep = " "
    )
  )

  covariateData <- list()

  # The ODE system is the BioNetGen expansion of the deposited rules (208
  # species, 931 reactions). States s<n> keep the SBML species numbering S<n>;
  # S12 I() (a constant source fixed at 1), S17 RasGDP (no reaction uses it)
  # and S56 Trash() (a degradation sink that feeds nothing) are not states.
  paper_specific_compartment_pattern <- "^s[0-9]+$"

  # BioNetGen pattern of every generated species (S1 SBML File / S1 Species List).
  speciesPattern <- c(
    s1 = "vegf(c~s,nrp1bd,r,r)",
    s2 = "vegfr1(c~s,dimer,l2,nrp1bd)",
    s3 = "vegfr2(Y1175~Y,c~s,dimer,l1)",
    s4 = "NRP1(c~s,vegfabd)",
    s5 = "PI(PIsite~3P)",
    s6 = "PLCgamma(Yplc~Y)",
    s7 = "CaER(bd)",
    s8 = "Calcium_cyto(bd)",
    s9 = "CaF(cabd)",
    s10 = "CaF(cabd!1).Calcium_cyto(bd!1)",
    s11 = "PKC(CalciumBD,DAGBD)",
    s13 = "CIB1(EF1,EF2,location~cytosol,sk1bd)",
    s14 = "SphK(CIB1bd,Serk~S)",
    s15 = "Sph(skbd)",
    s16 = "S1P(bd)",
    s18 = "RasGTP(rafbd)",
    s19 = "Raf(Spkc~S,Y1Y2~Y,mekbd,rasbd)",
    s20 = "MEK12(S1~S,S2~S,bd)",
    s21 = "ERK1(MEK12bd,S1~S)",
    s22 = "ERK2(MEK12bd,S2~S)",
    s23 = "Istim()",
    s24 = "vegfr2(Y1175~Y,c~s,dimer!1,l1).vegfr2(Y1175~Y,c~s,dimer!1,l1)",
    s25 = "vegfr1(c~s,dimer!1,l2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!1,l1)",
    s26 = "vegfr1(c~s,dimer!1,l2,nrp1bd).vegfr1(c~s,dimer!1,l2,nrp1bd)",
    s27 = "NRP1(c~s,vegfabd!1).vegfr1(c~s,dimer,l2,nrp1bd!1)",
    s28 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r,r)",
    s29 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~Y,c~s,dimer,l1!1)",
    s30 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer,l2!1,nrp1bd)",
    s31 = "vegfr2(Y1175~Y,c~i,dimer,l1)",
    s32 = "Calcium_cyto(bd!1).PKC(CalciumBD!1,DAGBD)",
    s33 = "CIB1(EF1!1,EF2,location~cytosol,sk1bd).Calcium_cyto(bd!1)",
    s34 = "CIB1(EF1,EF2!1,location~cytosol,sk1bd).Calcium_cyto(bd!1)",
    s35 = "Raf(Spkc~S,Y1Y2~Y,mekbd,rasbd!1).RasGTP(rafbd!1)",
    s36 = "NRP1(c~s,vegfabd!1).vegfr1(c~s,dimer!2,l2,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer!2,l1)",
    s37 = "NRP1(c~s,vegfabd!1).vegfr1(c~s,dimer!2,l2,nrp1bd!1).vegfr1(c~s,dimer!2,l2,nrp1bd)",
    s38 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegfr1(c~s,dimer!3,l2,nrp1bd!1).vegfr1(c~s,dimer!3,l2,nrp1bd!2)",
    s39 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer,l2!2,nrp1bd!1)",
    s40 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~Y,c~s,dimer,l1!2)",
    s41 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~Y,c~s,dimer!3,l1!2).vegfr2(Y1175~Y,c~s,dimer!3,l1)",
    s42 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer!3,l2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!3,l1!2)",
    s43 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer,l2!2,nrp1bd)",
    s44 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer,l2!3,nrp1bd!2)",
    s45 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr1(c~s,dimer!3,l2,nrp1bd)",
    s46 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!3,l1)",
    s47 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~Y,c~s,dimer!2,l1!1).vegfr2(Y1175~Y,c~s,dimer!2,l1)",
    s48 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer!2,l2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!2,l1!1)",
    s49 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~s,dimer,l1!1).vegfr2(Y1175~Y,c~s,dimer,l1!2)",
    s50 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer,l2!2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer,l1!1)",
    s51 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer,l2!3,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer,l1!2)",
    s52 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer,l2!1,nrp1bd).vegfr1(c~s,dimer,l2!2,nrp1bd)",
    s53 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer,l2!3,nrp1bd!1).vegfr1(c~s,dimer,l2!2,nrp1bd)",
    s54 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer!2,l2!1,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!2,l1)",
    s55 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer!2,l2!1,nrp1bd).vegfr1(c~s,dimer!2,l2,nrp1bd)",
    s57 = "vegfr2(Y1175~Y,c~i,dimer!1,l1).vegfr2(Y1175~Y,c~i,dimer!1,l1)",
    s58 = "CIB1(EF1!1,EF2!2,location~cytosol,sk1bd).Calcium_cyto(bd!2).Calcium_cyto(bd!1)",
    s59 = "Raf(Spkc~S,Y1Y2~pY,mekbd,rasbd!1).RasGTP(rafbd!1)",
    s60 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~s,dimer!3,l1!1).vegfr2(Y1175~Y,c~s,dimer!3,l1!2)",
    s61 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!3,l1!1)",
    s62 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer!4,l2!3,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer!4,l1!2)",
    s63 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer!3,l2!1,nrp1bd).vegfr1(c~s,dimer!3,l2!2,nrp1bd)",
    s64 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer!4,l2!3,nrp1bd!1).vegfr1(c~s,dimer!4,l2!2,nrp1bd)",
    s65 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer!4,l1!3)",
    s66 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd!2).vegfr1(c~s,dimer!4,l2,nrp1bd)",
    s67 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd).vegfr1(c~s,dimer!4,l2,nrp1bd!2)",
    s68 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer!4,l1)",
    s69 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer!3,l1!2)",
    s70 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd,r!3,r!4).vegfr1(c~s,dimer,l2!4,nrp1bd!1).vegfr1(c~s,dimer,l2!3,nrp1bd!2)",
    s71 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer!3,l1)",
    s72 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd!1).vegfr1(c~s,dimer!3,l2,nrp1bd)",
    s73 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr1(c~s,dimer!3,l2,nrp1bd!1)",
    s74 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr1(c~s,dimer!5,l2,nrp1bd!3)",
    s75 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr2(Y1175~Y,c~s,dimer!4,l1!2).vegfr2(Y1175~Y,c~s,dimer!4,l1!3)",
    s76 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!4,l1!3)",
    s77 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr2(Y1175~Y,c~s,dimer!3,l1!1).vegfr2(Y1175~Y,c~s,dimer!3,l1!2)",
    s78 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!1,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!3,l1!2)",
    s79 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~s,dimer,l1!2).vegfr2(Y1175~Y,c~s,dimer,l1!3)",
    s80 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer,l2!3,nrp1bd).vegfr2(Y1175~Y,c~s,dimer,l1!2)",
    s81 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer,l2!4,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer,l1!3)",
    s82 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~s,dimer!4,l1!2).vegfr2(Y1175~Y,c~s,dimer!4,l1!3)",
    s83 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer!4,l2!3,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!4,l1!2)",
    s84 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer,l2!2,nrp1bd).vegfr1(c~s,dimer,l2!3,nrp1bd)",
    s85 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer,l2!4,nrp1bd!2).vegfr1(c~s,dimer,l2!3,nrp1bd)",
    s86 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r!5).vegfr1(c~s,dimer,l2!4,nrp1bd!2).vegfr1(c~s,dimer,l2!5,nrp1bd!3)",
    s87 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer!4,l2!2,nrp1bd).vegfr1(c~s,dimer!4,l2!3,nrp1bd)",
    s88 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd!1).vegfr1(c~s,dimer!4,l2,nrp1bd!2)",
    s89 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!4,l1!2)",
    s90 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd).vegfr1(c~s,dimer!4,l2!3,nrp1bd)",
    s91 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!1,nrp1bd).vegfr1(c~s,dimer!3,l2!2,nrp1bd)",
    s92 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~s,dimer,l1!1).vegfr2(Y1175~pY,c~s,dimer,l1!2)",
    s93 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~i,dimer,l1!1).vegfr2(Y1175~Y,c~i,dimer,l1!2)",
    s94 = "Raf(Spkc~S,Y1Y2~pY,mekbd,rasbd)",
    s95 = "MEK12(S1~pS,S2~S,bd)",
    s96 = "MEK12(S1~S,S2~pS,bd)",
    s97 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~s,dimer!3,l1!1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s98 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer!5,l1!3)",
    s99 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd,r!3,r!4).vegfr1(c~s,dimer!5,l2!4,nrp1bd!1).vegfr1(c~s,dimer!5,l2!3,nrp1bd!2)",
    s100 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr1(c~s,dimer!5,l2!3,nrp1bd)",
    s101 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r!5).vegfr1(c~s,dimer!6,l2!4,nrp1bd!2).vegfr1(c~s,dimer!6,l2!5,nrp1bd!3)",
    s102 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer!5,l1!4)",
    s103 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd!1).vegfr2(Y1175~Y,c~s,dimer!4,l1!3)",
    s104 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr2(Y1175~Y,c~s,dimer!5,l1!3)",
    s105 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd!2).vegfr1(c~s,dimer!5,l2!4,nrp1bd)",
    s106 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr1(c~s,dimer!5,l2!3,nrp1bd)",
    s107 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd!1).vegfr1(c~s,dimer!4,l2!3,nrp1bd)",
    s108 = "vegfr2(Y1175~pY,c~s,dimer,l1)",
    s109 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~pY,c~s,dimer,l1!1)",
    s110 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~s,dimer,l1!2).vegfr2(Y1175~pY,c~s,dimer,l1!3)",
    s111 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr2(Y1175~Y,c~s,dimer!5,l1!3).vegfr2(Y1175~Y,c~s,dimer!5,l1!4)",
    s112 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd).vegfr2(Y1175~Y,c~s,dimer!5,l1!4)",
    s113 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd).vegfr1(c~s,dimer!5,l2!4,nrp1bd)",
    s114 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r).vegf(c~s,nrp1bd,r!5,r).vegfr1(c~s,dimer!6,l2!4,nrp1bd!2).vegfr1(c~s,dimer!6,l2!5,nrp1bd!3)",
    s115 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd!1).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2)",
    s116 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~s,dimer!4,l1!2).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s117 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~pY,c~s,dimer,l1!1).vegfr2(Y1175~pY,c~s,dimer,l1!2)",
    s118 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~i,dimer,l1!1).vegfr2(Y1175~pY,c~i,dimer,l1!2)",
    s119 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~i,dimer!3,l1!1).vegfr2(Y1175~Y,c~i,dimer!3,l1!2)",
    s120 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~i,dimer,l1!2).vegfr2(Y1175~Y,c~i,dimer,l1!3)",
    s121 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~i,dimer!4,l1!2).vegfr2(Y1175~Y,c~i,dimer!4,l1!3)",
    s122 = "PLCgamma(Yplc~pY)",
    s123 = "MEK12(S1~pS,S2~pS,bd)",
    s124 = "vegfr2(Y1175~Y,c~s,dimer!1,l1).vegfr2(Y1175~pY,c~s,dimer!1,l1)",
    s125 = "vegfr2(Y1175~pY,c~s,dimer!1,l1).vegfr2(Y1175~pY,c~s,dimer!1,l1)",
    s126 = "vegfr1(c~s,dimer!1,l2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!1,l1)",
    s127 = "NRP1(c~s,vegfabd!1).vegfr1(c~s,dimer!2,l2,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer!2,l1)",
    s128 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr2(Y1175~pY,c~s,dimer!3,l1!1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s129 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r).vegf(c~s,nrp1bd!2,r!5,r).vegfr1(c~s,dimer!6,l2!4,nrp1bd!3).vegfr2(Y1175~Y,c~s,dimer!6,l1!5)",
    s130 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r).vegf(c~s,nrp1bd!2,r!5,r).vegfr1(c~s,dimer!6,l2!4,nrp1bd!3).vegfr1(c~s,dimer!6,l2!5,nrp1bd)",
    s131 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~pY,c~s,dimer,l1!2)",
    s132 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer,l1!1)",
    s133 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer,l2!3,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer,l1!2)",
    s134 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~Y,c~s,dimer!2,l1!1).vegfr2(Y1175~pY,c~s,dimer!2,l1)",
    s135 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~Y,c~s,dimer!2,l1).vegfr2(Y1175~pY,c~s,dimer!2,l1!1)",
    s136 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~Y,c~s,dimer!3,l1!2).vegfr2(Y1175~pY,c~s,dimer!3,l1)",
    s137 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~Y,c~s,dimer!3,l1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s138 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer,l1!3)",
    s139 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer,l2!3,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer,l1!4)",
    s140 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~pY,c~s,dimer,l1!2).vegfr2(Y1175~pY,c~s,dimer,l1!3)",
    s141 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).NRP1(c~s,vegfabd!4).vegf(c~s,nrp1bd!1,r!5,r).vegf(c~s,nrp1bd!4,r!6,r).vegfr1(c~s,dimer!7,l2!5,nrp1bd!2).vegfr1(c~s,dimer!7,l2!6,nrp1bd!3)",
    s142 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr2(Y1175~pY,c~s,dimer!4,l1!2).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s143 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~pY,c~i,dimer,l1!1).vegfr2(Y1175~pY,c~i,dimer,l1!2)",
    s144 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~Y,c~i,dimer!3,l1!1).vegfr2(Y1175~pY,c~i,dimer!3,l1!2)",
    s145 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~i,dimer,l1!2).vegfr2(Y1175~pY,c~i,dimer,l1!3)",
    s146 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~Y,c~i,dimer!4,l1!2).vegfr2(Y1175~pY,c~i,dimer!4,l1!3)",
    s147 = "vegfr2(Y1175~pY,c~i,dimer,l1)",
    s148 = "IP3_cyto(ip3rbd)",
    s149 = "DAG(pkcbd)",
    s150 = "ERK1(MEK12bd,S1~pS)",
    s151 = "ERK2(MEK12bd,S2~pS)",
    s152 = "vegf(c~s,nrp1bd,r!1,r!2).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!3,l1!1)",
    s153 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r!3).vegfr1(c~s,dimer!4,l2!3,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer!4,l1!2)",
    s154 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r!3).vegfr1(c~s,dimer!4,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s155 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r!4).vegfr1(c~s,dimer!5,l2!3,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!5,l1!4)",
    s156 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr2(Y1175~pY,c~s,dimer!3,l1!2).vegfr2(Y1175~pY,c~s,dimer!3,l1)",
    s157 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer!3,l2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s158 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s159 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!3,l1)",
    s160 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!4,l1)",
    s161 = "vegf(c~s,nrp1bd,r!1,r).vegfr2(Y1175~pY,c~s,dimer!2,l1!1).vegfr2(Y1175~pY,c~s,dimer!2,l1)",
    s162 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer!2,l2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!2,l1!1)",
    s163 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s164 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr2(Y1175~Y,c~s,dimer!3,l1!1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s165 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr2(Y1175~Y,c~s,dimer!4,l1!2).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s166 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr2(Y1175~Y,c~s,dimer!4,l1!3).vegfr2(Y1175~pY,c~s,dimer!4,l1!2)",
    s167 = "vegf(c~s,nrp1bd,r!1,r).vegfr1(c~s,dimer!2,l2!1,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!2,l1)",
    s168 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!2,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer!3,l1)",
    s169 = "vegf(c~i,nrp1bd,r!1,r!2).vegfr2(Y1175~pY,c~i,dimer!3,l1!1).vegfr2(Y1175~pY,c~i,dimer!3,l1!2)",
    s170 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~pY,c~i,dimer,l1!2).vegfr2(Y1175~pY,c~i,dimer,l1!3)",
    s171 = "NRP1(c~i,vegfabd!1).vegf(c~i,nrp1bd!1,r!2,r!3).vegfr2(Y1175~pY,c~i,dimer!4,l1!2).vegfr2(Y1175~pY,c~i,dimer!4,l1!3)",
    s172 = "vegfr2(Y1175~Y,c~i,dimer!1,l1).vegfr2(Y1175~pY,c~i,dimer!1,l1)",
    s173 = "vegfr2(Y1175~pY,c~i,dimer!1,l1).vegfr2(Y1175~pY,c~i,dimer!1,l1)",
    s174 = "DAG(pkcbd!1).PKC(CalciumBD,DAGBD!1)",
    s175 = "Calcium_cyto(bd!1).DAG(pkcbd!2).PKC(CalciumBD!1,DAGBD!2)",
    s176 = "SphK(CIB1bd,Serk~pS)",
    s177 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr2(Y1175~pY,c~s,dimer!4,l1!2).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s178 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s179 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!5,l1!4)",
    s180 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr2(Y1175~pY,c~s,dimer!3,l1!1).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s181 = "vegf(c~s,nrp1bd,r!1,r).vegf(c~s,nrp1bd,r!2,r).vegfr1(c~s,dimer!3,l2!1,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!3,l1!2)",
    s182 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!2,nrp1bd!1).vegfr2(Y1175~pY,c~s,dimer!4,l1!3)",
    s183 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr2(Y1175~Y,c~s,dimer!5,l1!3).vegfr2(Y1175~pY,c~s,dimer!5,l1!4)",
    s184 = "NRP1(c~s,vegfabd!1).vegf(c~s,nrp1bd!1,r!2,r).vegf(c~s,nrp1bd,r!3,r).vegfr1(c~s,dimer!4,l2!3,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!4,l1!2)",
    s185 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd,r!4,r).vegfr1(c~s,dimer!5,l2!4,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!5,l1!3)",
    s186 = "CIB1(EF1!1,EF2!2,location~cytosol,sk1bd!3).Calcium_cyto(bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!3,Serk~pS)",
    s187 = "Raf(Spkc~pS,Y1Y2~Y,mekbd,rasbd)",
    s188 = "Raf(Spkc~pS,Y1Y2~Y,mekbd,rasbd!1).RasGTP(rafbd!1)",
    s189 = "Raf(Spkc~pS,Y1Y2~pY,mekbd,rasbd!1).RasGTP(rafbd!1)",
    s190 = "Raf(Spkc~pS,Y1Y2~pY,mekbd,rasbd)",
    s191 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr2(Y1175~pY,c~s,dimer!5,l1!3).vegfr2(Y1175~pY,c~s,dimer!5,l1!4)",
    s192 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).vegf(c~s,nrp1bd!1,r!3,r).vegf(c~s,nrp1bd!2,r!4,r).vegfr1(c~s,dimer!5,l2!3,nrp1bd).vegfr2(Y1175~pY,c~s,dimer!5,l1!4)",
    s193 = "NRP1(c~s,vegfabd!1).NRP1(c~s,vegfabd!2).NRP1(c~s,vegfabd!3).vegf(c~s,nrp1bd!1,r!4,r).vegf(c~s,nrp1bd!3,r!5,r).vegfr1(c~s,dimer!6,l2!4,nrp1bd!2).vegfr2(Y1175~pY,c~s,dimer!6,l1!5)",
    s194 = "CIB1(EF1,EF2!1,location~cytosol,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~pS)",
    s195 = "CIB1(EF1!1,EF2,location~cytosol,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~pS)",
    s196 = "CIB1(EF1!1,EF2!2,location~membrane,sk1bd!3).Calcium_cyto(bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!3,Serk~pS)",
    s197 = "CIB1(EF1!1,EF2!2,location~cytosol,sk1bd!3).Calcium_cyto(bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!3,Serk~S)",
    s198 = "CIB1(EF1,EF2,location~cytosol,sk1bd!1).SphK(CIB1bd!1,Serk~pS)",
    s199 = "CIB1(EF1,EF2!1,location~membrane,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~pS)",
    s200 = "CIB1(EF1,EF2!1,location~cytosol,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~S)",
    s201 = "CIB1(EF1!1,EF2,location~membrane,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~pS)",
    s202 = "CIB1(EF1!1,EF2,location~cytosol,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~S)",
    s203 = "CIB1(EF1!1,EF2!2,location~membrane,sk1bd!3).Calcium_cyto(bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!3,Serk~S)",
    s204 = "CIB1(EF1,EF2,location~membrane,sk1bd!1).SphK(CIB1bd!1,Serk~pS)",
    s205 = "CIB1(EF1,EF2,location~cytosol,sk1bd!1).SphK(CIB1bd!1,Serk~S)",
    s206 = "CIB1(EF1,EF2!1,location~membrane,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~S)",
    s207 = "CIB1(EF1!1,EF2,location~membrane,sk1bd!2).Calcium_cyto(bd!1).SphK(CIB1bd!2,Serk~S)",
    s208 = "CIB1(EF1,EF2,location~membrane,sk1bd!1).SphK(CIB1bd!1,Serk~S)"
  )

  paper_specific_parameters <- c(
    "CaER_0",
    "CaF_0",
    "CaFbound_0",
    "Calcium_0",
    "cellarea",
    "CIB1_0",
    "CSQN_total",
    "ERK12_0",
    "fextmolar",
    "I_ERCA",
    "I_PMCAbar",
    "ICrac",
    "Iip3Ramp",
    "Istim0",
    "kcatERK",
    "kcatPKC",
    "kcatPLCgammaDAG",
    "kcatSK1Sph",
    "Kcrac",
    "KCSQN",
    "kdegi0",
    "kdegi0noUB",
    "kdegr2NRP1i0",
    "kdegr2NRP1i0noUB",
    "kdeltaRR",
    "kdeltaVR",
    "kdpERK12_1",
    "kdpERK12_2",
    "kdephos_y1175_internalized",
    "kdpMEK12_1",
    "kdpMEK12_2",
    "kdpPKCRaf",
    "kdpPLCgamma",
    "kdpRaf",
    "kdephos_y1175_surface",
    "kdpS1P",
    "kdpSK1",
    "KleakER",
    "KmERCA",
    "kmERKSK1",
    "KmIP3R",
    "KmMEK12Raf",
    "kmMEKERK12",
    "kmPIP2PLCgamma",
    "kmPKCRaf",
    "kmPLCgammaR2",
    "KmPMCA",
    "KmS1PRas",
    "KmSK1Sph",
    "kNRP1VEGFR1off",
    "kNRP1VEGFR1on",
    "kNRP1VEGFR2off",
    "kNRP1VEGFR2on",
    "koff1CaCIB1",
    "koff2CaCIB1",
    "koffCaPKC",
    "koffCIB1SphK1",
    "koffDAGPKC",
    "koffRasRaf",
    "koffSK1",
    "kon1CaCIB1",
    "kon2CaCIB1",
    "konCaPKC",
    "konCIB1SphK1",
    "konDAGPKC",
    "konRasRaf",
    "kPIP2gen",
    "kpMEK12ERK12_1",
    "kpMEK12ERK12_2",
    "kpMEK12Raf1",
    "kpMEK12Raf2",
    "kpPLCgamma",
    "kpRaf",
    "kpY1175",
    "kr2is",
    "kr2NRP1is",
    "kr2NRP1si",
    "kr2si",
    "kRasGAP",
    "kS1PRas",
    "ksingleR2is",
    "ksingleR2si",
    "kSphgen",
    "ktoffSK1",
    "ktSK1",
    "kVEGFNRP1off",
    "kVEGFNRP1on",
    "kVEGFR1NRP1off",
    "kVEGFR1NRP1on",
    "kVEGFR2NRP1off",
    "kVEGFR2NRP1on",
    "kvroff",
    "kvroffvegfr1",
    "kvron",
    "kvronvegfr1",
    "MEK12_0",
    "ncrac",
    "NRP1_0",
    "PIP2_0",
    "PKC_0",
    "PLCgamma_0",
    "Raf_0",
    "Sph_0",
    "SphK_0",
    "VEGF165a_0",
    "VEGFR1_0",
    "VEGFR2_0",
    "Volcyto",
    "VolER"
  )

  compartmentData <- lapply(
    speciesPattern,
    function(p) {
      if (identical(p, "vegf(c~s,nrp1bd,r,r)")) {
        list(analyte = p, units = "uM", specimen = "culture medium", verified = TRUE)
      } else if (identical(p, "Istim()")) {
        list(
          analyte = p,
          units = "uM/s",
          specimen = "not applicable",
          verified = TRUE,
          notes = "CRAC channel calcium flux, relaxing to its ER-calcium-gated steady state."
        )
      } else if (grepl("c~i", p, fixed = TRUE)) {
        list(analyte = p, units = "molecules/um^2", specimen = "endosome", verified = TRUE)
      } else if (grepl("vegf|NRP1", p)) {
        list(analyte = p, units = "molecules/um^2", specimen = "tissue", verified = TRUE)
      } else {
        list(analyte = p, units = "uM", specimen = "tissue", verified = TRUE)
      }
    }
  )

  population <- list(
    species = "in vitro (vascular endothelial cells: HUVEC and porcine aortic endothelial cells)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "Healthy endothelial cells stimulated with VEGF165a (cell-signalling model)",
    dose_range = "VEGF165a 50 ng/mL (1.19 nM) for the time courses; 0 to 1500 pM for the dose-response curves.",
    notes = paste(
      "A single-cell deterministic signalling model with no inter-individual",
      "variability and no residual error, fitted by pattern search in MATLAB to",
      "published western-blot, flow-cytometry and calcium-imaging time courses",
      "from HUVEC and porcine aortic endothelial cells (Figure 2).",
      "Cell area 1400 um^2 with 6000 VEGFR2, 2000 VEGFR1 and 40000 NRP1 per cell.",
      sep = " "
    )
  )

  ini({
    Volcyto <- fixed(9.12E-13); label("Cytoplasmic volume (L)") # S1 Table 'Volcyto' = 9.12e-13 L
    VolER <- fixed(3.35E-13); label("Endoplasmic reticulum volume (L)") # S1 Table 'VolER' = 3.35e-13 L
    fextmolar <- fixed(1.205E+15); label("Molecules per uM in the 2 mL extracellular medium, Avogadro x Volext x 1e-6 (1/uM)") # BioNetGen file 'fextmolar' (6.022e23 x 2e-3 L x 1e-6)
    cellarea <- fixed(1400); label("Cell surface area (um^2)") # S1 Table 'Acell' = 1400 um2
    kvron <- fixed(4.4); label("VEGF-VEGFR2 (and, as coded, VEGF-VEGFR1) association rate (1/(uM*s))") # S1 Table 'kvron' = 4.4
    kvroff <- fixed(2.60E-02); label("VEGF-VEGFR2 dissociation rate (1/s)") # S1 Table 'kvroff' = 2.6e-2
    kon_vegfr_complex_vegfr <- fixed(0.002126712); label("Association of a VEGF-VEGFRx complex with a second VEGFR (um^2/molecule/s)") # S1 Table 'kcVR' = 2.13e-3
    kon_vegfr_vegfr <- fixed(1.109768189); label("Ligand-independent receptor coupling on-rate (um^2/molecule/s)") # S1 Table 'kcRR' = 1.11
    koff_vegfr_vegfr <- fixed(0.784915318); label("Ligand-independent receptor coupling off-rate (1/s)") # S1 Table 'kdRR' = 0.78
    kvronvegfr1 <- fixed(22); label("VEGF-VEGFR1 association rate used in the free-VEGF depletion term (1/(uM*s))") # S1 Table 'kvr1on' = 22
    kvroffvegfr1 <- fixed(0.026); label("VEGF-VEGFR1 dissociation rate (1/s)") # S1 Table 'kvr1off' = 2.6e-2
    kdeltaRR <- fixed(2.503952539); label("Intra-complex coupling rate of receptors in a VEGF-bound dimer (1/s)") # S1 Table 'kRR' = 2.50
    kdeltaVR <- fixed(2.052324738); label("Intra-complex binding rate of a coupled receptor to VEGF (1/s)") # S1 Table 'kVR' = 2.05
    kpY1175 <- fixed(4239); label("VEGFR2 Y1175 autophosphorylation rate in a VEGF-bound VEGFR2 homodimer (1/s)") # BioNetGen file 'kpY1175' = 4239 (S1 Table prints 42.39)
    kdephos_y1175_surface <- fixed(769.0416257); label("Y1175 dephosphorylation rate at the plasma membrane (1/s)") # S1 Table 'kdps' = 7.69e2
    kdephos_y1175_internalized <- fixed(5.438985303); label("Y1175 dephosphorylation rate of internalized receptors (1/s)") # S1 Table 'kdpi' = 5.44
    kr2si <- fixed(0.060670655); label("Internalization rate of ligand-bound VEGFR2 without NRP1 (1/s)") # S1 Table 'kr2si' = 6.1e-2; Results text 6.1e-2
    kr2is <- fixed(0.001242368); label("Endosome-to-membrane recycling rate of ligand-bound VEGFR2 without NRP1 (1/s)") # S1 Table 'kr2is' = 1.24e-3; Results text 1.24e-3
    kr2NRP1si <- fixed(0.404165983); label("Internalization rate of VEGFR2 complexes containing NRP1 (1/s)") # S1 Table 'kr2NRP1si' = 0.404; Results text 0.404
    kr2NRP1is <- fixed(0.755627395); label("Recycling rate of VEGFR2 complexes containing NRP1 (1/s)") # S1 Table 'kr2NRP1is' = 0.756; Results text 0.756
    kVEGFNRP1on <- fixed(3.2); label("VEGF-NRP1 association rate (1/(uM*s))") # S1 Table 'kVEGFNRP1on' = 3.2
    kVEGFNRP1off <- fixed(0.001); label("VEGF-NRP1 dissociation rate (1/s)") # S1 Table 'kVEGFNRP1off' = 0.001
    kNRP1VEGFR2on <- fixed(0.553575486); label("VEGF.NRP1 binding to VEGFR2 on-rate (um^2/molecule/s)") # S1 Table 'kNRP1VEGFR2on' = 0.554
    kNRP1VEGFR2off <- fixed(4.89126933); label("VEGF.NRP1 binding to VEGFR2 off-rate (1/s)") # S1 Table 'kNRP1VEGFR2off' = 4.891
    kNRP1VEGFR1on <- fixed(1.314223544); label("NRP1-VEGFR1 association rate (um^2/molecule/s)") # S1 Table 'kNRP1VEGFR1on' = 1.31
    kNRP1VEGFR1off <- fixed(840.6509211); label("NRP1-VEGFR1 dissociation rate (1/s)") # BioNetGen file 'kNRP1VEGFR1off' = 840.65 (S1 Table prints 0.1)
    kVEGFR2NRP1on <- fixed(0.005707355); label("VEGF.VEGFR2 binding to NRP1 on-rate (um^2/molecule/s)") # S1 Table 'kVEGFR2NRP1on' = 5.7e-3
    kVEGFR2NRP1off <- fixed(5.051782424); label("VEGF.VEGFR2 binding to NRP1 off-rate (1/s)") # S1 Table 'kVEGFR2NRP1off' = 5.05
    kVEGFR1NRP1on <- fixed(0.015561472); label("VEGF.VEGFR1 binding to NRP1 on-rate (um^2/molecule/s)") # S1 Table second 'kVEGFNRP1on' row (VEGF.VEGFR1 to NRP1) = 1.56e-2
    kVEGFR1NRP1off <- fixed(5.355945178); label("VEGF.VEGFR1 binding to NRP1 off-rate (1/s)") # S1 Table second 'kVEGFNRP1off' row (VEGF.VEGFR1 to NRP1) = 5.36
    kPIP2gen <- fixed(0.000048); label("PIP2 generation rate (uM/s)") # S1 Table 'kPIP2gen' = 4.8e-5
    kSphgen <- fixed(0.000048); label("Sphingosine generation rate (uM/s)") # S1 Table 'kSphgen' = 4.8e-5
    kpPLCgamma <- fixed(0.1); label("PLCgamma phosphorylation rate by phospho-VEGFR2 (1/s)") # S1 Table 'kpPLCgamma' = 0.1
    kdpPLCgamma <- fixed(0.1); label("PLCgamma dephosphorylation rate (1/s)") # S1 Table 'kdpPLCgamma' = 0.1
    kmPIP2PLCgamma <- fixed(0.193585826); label("Michaelis-Menten-type constant for PIP2 hydrolysis by pPLCgamma (uM)") # S1 Table 'kmPIP2PLCgamma' = 0.194
    hill_pip2_hydrolysis <- fixed(2.495436003); label("Hill coefficient for IP3 and DAG generation by pPLCgamma (unitless)") # S1 Table 'nDAG' = 2.495
    kcatPLCgammaDAG <- fixed(0.10046696); label("Catalytic rate of IP3/DAG generation by pPLCgamma (1/s)") # S1 Table 'kcatPLCgammaDAG' = 0.1
    kdeg_ip3 <- fixed(0.0921875); label("IP3 degradation rate (1/s)") # S1 Table 'kdeg,IP3' = 9.22e-2
    kdeg_DAG <- fixed(0.108898602); label("DAG degradation rate (1/s)") # S1 Table 'kdeg,DAG' = 0.109
    Iip3Ramp <- fixed(3.62E+04); label("Amplitude of the IP3 receptor calcium flux (1/s)") # S1 Table 'IIP3R' = 3.62e4
    KmIP3R <- fixed(1.6); label("IP3 concentration for half-maximal IP3R activation (uM)") # S1 Table 'Km,IP3R' = 1.6
    I_PMCAbar <- fixed(5.978039695); label("Maximum plasma membrane calcium pump flux (uM/s)") # S1 Table 'IPMCA' = 5.98
    KmPMCA <- fixed(0.26); label("Calcium for half-maximal plasma membrane pump activity (uM)") # S1 Table 'Km,PMCA' = 0.26
    I_ERCA <- fixed(4.76870897); label("Maximum ER calcium pump (SERCA) flux (uM/s)") # S1 Table 'ISERCA' = 4.77
    KleakER <- fixed(7.48E-08); label("ER calcium leak parameter (1/(uM*s))") # S1 Table 'KleakER' = 7.48e-8
    KmERCA <- fixed(0.15); label("Calcium for half-maximal SERCA activity (uM)") # S1 Table 'KmSERCA' = 0.15
    ic50_ca_ip3r <- fixed(1); label("Calcium inhibition constant of the IP3R (uM)") # S1 Table 'Ki,Ca' = 1
    kon_ca_buffer <- fixed(100); label("Calcium binding on-rate to cytoplasmic buffers (1/(uM*s))") # S1 Table 'kB,on' = 100
    koff_ca_buffer <- fixed(300); label("Calcium binding off-rate from cytoplasmic buffers (1/s)") # S1 Table 'kB,off' = 300
    CSQN_total <- fixed(15000); label("Total calsequestrin (ER calcium buffer) concentration (uM)") # S1 Table 'CSQNtotal' = 15000
    KCSQN <- fixed(800); label("Calcium-calsequestrin dissociation constant (uM)") # S1 Table 'KdCSQN' = 800
    konCaPKC <- fixed(0.3); label("Calcium binding on-rate to PKC (1/(uM*s))") # S1 Table 'konCa/PKC' = 0.3
    koffCaPKC <- fixed(0.01); label("Calcium binding off-rate from PKC (1/s)") # S1 Table 'koffCa/PKC' = 0.01
    konDAGPKC <- fixed(0.029957319); label("DAG binding on-rate to PKC (1/(uM*s))") # S1 Table 'konDAG/PKC' = 0.030
    koffDAGPKC <- fixed(0.124096212); label("DAG binding off-rate from PKC (1/s)") # S1 Table 'koffDAG/PKC' = 0.124
    kon1CaCIB1 <- fixed(0.052631579); label("Calcium binding on-rate to the first EF-hand of CIB1 (1/(uM*s))") # S1 Table 'kon1Ca/CIB1' = 0.0526
    koff1CaCIB1 <- fixed(0.1); label("Calcium binding off-rate from the first EF-hand of CIB1 (1/s)") # S1 Table 'koff1Ca/CIB1' = 0.1
    kon2CaCIB1 <- fixed(0.185185185); label("Calcium binding on-rate to the second EF-hand of CIB1 (1/(uM*s))") # S1 Table 'kon2Ca/CIB1' = 0.185
    koff2CaCIB1 <- fixed(0.1); label("Calcium binding off-rate from the second EF-hand of CIB1 (1/s)") # S1 Table 'koff2Ca/CIB1' = 0.1
    konCIB1SphK1 <- fixed(17.6028519); label("Ca2+/CIB1 binding on-rate to phospho-SphK1 (1/(uM*s))") # S1 Table 'konCIB1/SphK1' = 17.603
    koffCIB1SphK1 <- fixed(4.403956392); label("Ca2+/CIB1 binding off-rate from phospho-SphK1 (1/s)") # S1 Table 'koffCIB1/SphK1' = 4.403
    KmSK1Sph <- fixed(0.029430478); label("Michaelis-Menten-type constant for sphingosine phosphorylation by SphK1 (uM)") # S1 Table 'KmSK1/Sph' = 0.0294
    kcatSK1Sph <- fixed(37.23820691); label("Catalytic rate of SphK1 (1/s)") # S1 Table 'kcatSK1' = 37.238; Results text kcatSK1 = 37.24
    ktSK1 <- fixed(1); label("Translocation rate of Ca2+/CIB1/pSphK1 from cytosol to membrane (1/s)") # S1 Table 'ktSK1' = 1
    koffSK1 <- fixed(1.04E-01); label("Membrane-to-cytosol return rate of calcium-free CIB1/SphK1 (1/s)") # S1 Table 'koffSK1' = 0.104
    kdpSK1 <- fixed(0.02182773); label("SphK1 dephosphorylation rate (1/s)") # S1 Table 'kdpSK1' = 0.0218
    kRasGAP <- fixed(2.941097467); label("RasGTP hydrolysis rate by RasGAP (1/s)") # S1 Table 'kRasGAP' = 2.941
    kdegi0 <- fixed(1.41E-03); label("Degradation rate of internalized phosphorylated VEGFR2 without NRP1 (1/s)") # S1 Table 'kdegi0' = 1.41e-3; Results text 1.41e-3
    konRasRaf <- fixed(13.10183719); label("RasGTP-Raf association rate (1/(uM*s))") # S1 Table 'konRas/Raf' = 13.102
    koffRasRaf <- fixed(0.151878139); label("RasGTP-Raf dissociation rate (1/s)") # S1 Table 'koffRas/Raf' = 0.152
    kpRaf <- fixed(1.67558904); label("Raf activating-tyrosine autophosphorylation rate when bound to RasGTP (1/s)") # S1 Table 'kpRaf' = 1.676
    kdpRaf <- fixed(0.894826206); label("Raf tyrosine dephosphorylation rate (1/s)") # S1 Table 'kdpRaf' = 0.895
    kdpPKCRaf <- fixed(0.720296112); label("Dephosphorylation rate of the PKC-phosphorylated Raf serine (1/s)") # S1 Table 'kdpPKC/Raf' = 0.720
    KmMEK12Raf <- fixed(0.807388937); label("Michaelis-Menten-type constant for MEK1/2 phosphorylation by active Raf (uM)") # S1 Table 'KmMEK12/Raf' = 0.807
    kpMEK12Raf1 <- fixed(1.801786102); label("Phosphorylation rate of the first MEK1/2 serine by active Raf (1/s)") # S1 Table 'kpMEK12/Raf1' = 1.802
    kdpMEK12_1 <- fixed(0.111827134); label("Dephosphorylation rate of the first MEK1/2 serine (1/s)") # S1 Table 'kdpMEK12_1' = 0.112
    kdpMEK12_2 <- fixed(0.139705453); label("Dephosphorylation rate of the second MEK1/2 serine (1/s)") # S1 Table 'kdpMEK12_2' = 0.140
    kmMEKERK12 <- fixed(0.25546079); label("Michaelis-Menten-type constant for ERK1/2 phosphorylation by MEK1/2 (uM)") # BioNetGen file 'kmMEKERK12' = 0.255 (no S1 Table row)
    kpMEK12ERK12_1 <- fixed(12.14930177); label("ERK1 phosphorylation rate by doubly phosphorylated MEK1/2 (1/s)") # S1 Table 'kpMEK12/ERK12_1' = 12.149
    kdpERK12_1 <- fixed(6.06E+00); label("ERK1 dephosphorylation rate (1/s)") # S1 Table 'kdpERK12_1' = 6.06
    kdpERK12_2 <- fixed(1.053392443); label("ERK2 dephosphorylation rate (1/s)") # S1 Table 'kdpERK12_2' = 1.053
    kcatERK <- fixed(7.882741692); label("Catalytic rate of SphK1 phosphorylation by pERK2 (1/s)") # S1 Table 'kcatERK' = 7.883
    kmERKSK1 <- fixed(1.198236617); label("Michaelis-Menten-type constant for SphK1 phosphorylation by pERK2 (uM)") # S1 Table 'KmERK/SK1' = 1.198
    kS1PRas <- fixed(1.556423632); label("Maximum rate of Ras activation by S1P (uM/s)") # S1 Table 'kS1P/Ras' = 1.556
    KmS1PRas <- fixed(5.899306591); label("S1P concentration for half-maximal Ras activation (uM)") # S1 Table 'KmS1P/Ras' = 5.899
    kdpS1P <- fixed(1.188017664); label("S1P dephosphorylation rate (1/s)") # S1 Table 'kdpS1P' = 1.188
    kcatPKC <- fixed(10.20798409); label("Catalytic rate of Raf serine phosphorylation by active PKC (1/s)") # S1 Table 'kcatPKC' = 10.208
    kmPKCRaf <- fixed(0.313875333); label("Michaelis-Menten-type constant for Raf phosphorylation by PKC (uM)") # S1 Table 'KmPKC/Raf' = 0.314
    ksingleR2si <- fixed(9.23E-04); label("Internalization rate of unliganded VEGFR2 (1/s)") # S1 Table 'ksingleR2si' = 9.23e-4
    ICrac <- fixed(1.74E+04); label("CRAC channel calcium flux amplitude with the ER fully depleted (uM/s)") # S1 Table 'ICRAC' = 1.74e4; Results text 1.74e4 uM/s
    Kcrac <- fixed(169); label("ER calcium for half-maximal steady-state CRAC current (uM)") # S1 Table 'KCRAC' = 169
    kpMEK12Raf2 <- fixed(1.204676328); label("Phosphorylation rate of the second MEK1/2 serine by active Raf (1/s)") # S1 Table 'kpMEK12/Raf2' = 1.205
    kpMEK12ERK12_2 <- fixed(0.516270813); label("ERK2 phosphorylation rate by doubly phosphorylated MEK1/2 (1/s)") # S1 Table 'kpMEK12/ERK12_2' = 0.516
    kdegr2NRP1i0 <- fixed(1.18E-02); label("Degradation rate of internalized phosphorylated VEGFR2 bound to NRP1 (1/s)") # S1 Table 'kdegr2/NRP1i0' = 1.18e-2; Results text 1.18e-2
    time_constant_crac_activation <- fixed(4); label("Time constant of CRAC current activation (s)") # S1 Table 'tau_stim' = 4 s
    kmPLCgammaR2 <- fixed(8); label("Michaelis-Menten-type constant for PLCgamma activation by phospho-VEGFR2 (uM)") # S1 Table 'KmPLCgamma/R2' = 8
    ncrac <- fixed(4.2); label("Hill coefficient of steady-state CRAC activation (unitless)") # S1 Table 'nCRAC' = 4.2
    ktoffSK1 <- fixed(6.97E-04); label("Membrane-to-cytosol return rate of Ca2+/CIB1/SphK1 (1/s)") # BioNetGen file 'ktoffSK1' = 6.97e-4 (S1 Table 'KtoffSK1' prints 6.67e-4)
    kdegi0noUB <- fixed(9.37E-04); label("Degradation rate of unphosphorylated internalized VEGFR2 without NRP1 (1/s)") # S1 Table 'kdegi0/notPhos' = 9.37e-4
    kdegr2NRP1i0noUB <- fixed(1.00E-02); label("Degradation rate of unphosphorylated internalized VEGFR2 bound to NRP1 (1/s)") # S1 Table 'kdegr2/NRP1i0/notPhos' = 0.01
    ksingleR2is <- fixed(0.267258037); label("Recycling rate of unliganded VEGFR2 (1/s)") # S1 Table 'ksingleR2is' = 0.267
    VEGF165a_0 <- fixed(0.001190476); label("Extracellular VEGF165a concentration applied at time 0; 0.00119 uM = 50 ng/mL (uM)") # S1 Table 'VEGF1650' = 1.19e-3 uM (50 ng/mL)
    VEGFR1_0 <- fixed(1.428571429); label("Total surface VEGFR1 density, 2000 per cell (molecules/um^2)") # S1 Table 'VEGFR10' = 1.43
    VEGFR2_0 <- fixed(4.29E+00); label("Total surface VEGFR2 density, 6000 per cell (molecules/um^2)") # S1 Table 'VEGFR20' = 4.29
    NRP1_0 <- fixed(2.86E+01); label("Total surface NRP1 density, 40000 per cell (molecules/um^2)") # S1 Table 'NRP10' = 28.6
    PIP2_0 <- fixed(10); label("Initial PIP2 concentration (uM)") # BioNetGen file 'PIP2_0' = 10 (no S2 Table row)
    PLCgamma_0 <- fixed(0.2); label("Total PLCgamma concentration (uM)") # S2 Table 'PLCgamma0' = 0.2
    CaER_0 <- fixed(2.00E+03); label("Initial ER free calcium (uM)") # S2 Table 'CaER0' = 2000
    Calcium_0 <- fixed(0.05010232); label("Initial free cytosolic calcium (uM)") # S2 Table 'Calcium0' = 0.050
    CaF_0 <- fixed(118.0327869); label("Initial free cytosolic calcium buffer (uM)") # S2 Table 'CaF0' = 118.03
    CaFbound_0 <- fixed(1.967213115); label("Initial calcium-bound cytosolic buffer (uM)") # S2 Table 'CaFbound0' = 1.97
    PKC_0 <- fixed(0.1); label("Total PKC concentration (uM)") # S2 Table 'PKC0' = 0.1
    CIB1_0 <- fixed(0.5); label("Total CIB1 concentration (uM)") # S2 Table 'CIB10' = 0.5
    SphK_0 <- fixed(0.1); label("Total SphK1 concentration (uM)") # S2 Table 'SphK10' = 0.1
    Sph_0 <- fixed(10); label("Initial sphingosine concentration (uM)") # S2 Table 'Sph0' = 10
    Raf_0 <- fixed(0.355471965); label("Total Raf concentration (uM)") # S2 Table 'Raf0' = 0.355
    MEK12_0 <- fixed(0.288919159); label("Total MEK1/2 concentration (uM)") # S2 Table 'MEK1/20' = 0.289
    ERK12_0 <- fixed(0.382329627); label("Total ERK1 and total ERK2 concentration, each (uM)") # S2 Table 'ERK1/20' = 0.382
    Istim0 <- fixed(0.542138034); label("Initial CRAC channel calcium flux (uM/s)") # S2 Table 'ICRAC0' = 0.542 uM/s
  })
  model({
    # Rate-law observables (BioNetGen Molecules observables; sums over every
    # generated species matching the pattern, with BioNetGen multiplicities).
    vegf_unbound <- 0 + 2 * s1
    nrp1s <- 0 + s4
    vegfnrp1s <- 0 + 2 * s28
    vr2s <- s3 + 2 * s24 + s25 + s36 + s41 + s46 + s47 + s54 + s68 + s71 + s108 + 2 * s124 + 2 * s125 + s126 + s127 + s134 + s135 + s136 + s137 + s156 + s159 + s160 + s161 + s167 + s168
    vegfr2s <- s29 + s109
    vr1s <- s2 + s25 + 2 * s26 + s37 + s42 + s45 + s48 + s55 + s66 + s72 + s126 + s157 + s162
    vegfr1s <- s30 + s39 + s54 + s55 + s71 + s72 + s73 + s78 + s88 + s89 + s90 + 2 * s91 + s103 + s104 + s105 + s106 + 2 * s107 + s114 + 2 * s115 + s167 + s168 + s181 + s182 + s184 + s185
    yplcgamma <- 0 + s6
    pip2_unbound <- 0 + s5
    cytosol_ip3_unbound <- 0 + s148
    Cac <- 0 + s8
    Caer <- 0 + s7
    Iopenstim <- 0 + s23
    sphk1_unbound <- 0 + s14
    raf_mek_unbound <- s19 + s35 + s59 + s94
    sphingosine_unbound <- 0 + s15
    s1p_unbound <- 0 + s16
    rasgtp_unbound <- 0 + s18
    mek12s1 <- s20 + s96
    mek12s2 <- s20 + s95
    erk12s1 <- 0 + s21
    erk12s2 <- 0 + s22
    # Functional rate laws of the BioNetGen file (SBML assignment rules rateLaw1-26).
    rateLaw1 <- -(kVEGFNRP1on * cellarea / fextmolar) * vegf_unbound * nrp1s + (kVEGFNRP1off * cellarea / fextmolar) * vegfnrp1s
    rateLaw2 <- -(kvron * cellarea / fextmolar) * vegf_unbound * vr2s + (kvroff * cellarea / fextmolar) * vegfr2s
    rateLaw3 <- (-kvronvegfr1 * cellarea / fextmolar) * vegf_unbound * vr1s + kvroffvegfr1 * vegfr1s * (cellarea / fextmolar)
    rateLaw4 <- kpPLCgamma / (kmPLCgammaR2 + yplcgamma)
    rateLaw5 <- kpPLCgamma / (kmPLCgammaR2 + yplcgamma)
    rateLaw6 <- kcatPLCgammaDAG * pip2_unbound^(hill_pip2_hydrolysis - 1) / (kmPIP2PLCgamma^hill_pip2_hydrolysis + pip2_unbound^hill_pip2_hydrolysis)
    rateLaw7 <- kcatPLCgammaDAG * pip2_unbound^(hill_pip2_hydrolysis - 1) / (kmPIP2PLCgamma^hill_pip2_hydrolysis + pip2_unbound^hill_pip2_hydrolysis)
    rateLaw8 <- ICrac * (Kcrac^ncrac / (Kcrac^ncrac + Caer^ncrac)) / time_constant_crac_activation - Iopenstim / time_constant_crac_activation
    rateLaw9 <- (VolER / Volcyto) * Iip3Ramp * (Caer - Cac) * (cytosol_ip3_unbound^3.8 / (cytosol_ip3_unbound^3.8 + KmIP3R^3.8)) * (ic50_ca_ip3r^3.8 / (ic50_ca_ip3r^3.8 + Cac^3.8))
    rateLaw10 <- -Iip3Ramp * (Caer - Cac) * (cytosol_ip3_unbound^3.8 / (cytosol_ip3_unbound^3.8 + KmIP3R^3.8)) * (ic50_ca_ip3r^3.8 / (ic50_ca_ip3r^3.8 + Cac^3.8)) * (1 / (1 + CSQN_total / (KCSQN + Caer)^2))
    rateLaw11 <- -I_PMCAbar * Cac^1.4 / (KmPMCA^1.4 + Cac^1.4) + Iopenstim
    rateLaw12 <- -I_ERCA * (Cac / (KmERCA + Cac))^2 + KleakER * (Caer - Cac)^2
    rateLaw13 <- I_ERCA * (Cac / (KmERCA + Cac))^2 * (Volcyto / VolER) * (1 / (1 + CSQN_total / (KCSQN + Caer)^2))
    rateLaw14 <- -KleakER * (Volcyto / VolER) * (Caer - Cac)^2 * (1 / (1 + CSQN_total / (KCSQN + Caer)^2))
    rateLaw15 <- kcatERK / (sphk1_unbound + kmERKSK1)
    rateLaw16 <- kcatPKC / (raf_mek_unbound + kmPKCRaf)
    rateLaw17 <- kcatSK1Sph / (KmSK1Sph + sphingosine_unbound)
    rateLaw18 <- kS1PRas * s1p_unbound / (KmS1PRas + s1p_unbound) - kRasGAP * rasgtp_unbound
    rateLaw19 <- kpMEK12Raf1 / (KmMEK12Raf + mek12s1)
    rateLaw20 <- kpMEK12Raf2 / (KmMEK12Raf + mek12s2)
    rateLaw21 <- kpMEK12Raf1 / (KmMEK12Raf + mek12s2)
    rateLaw22 <- kpMEK12Raf2 / (KmMEK12Raf + mek12s2)
    rateLaw23 <- kpMEK12Raf1 / (KmMEK12Raf + mek12s1)
    rateLaw24 <- kpMEK12Raf2 / (KmMEK12Raf + mek12s2)
    rateLaw25 <- kpMEK12ERK12_1 / (kmMEKERK12 + erk12s1)
    rateLaw26 <- kpMEK12ERK12_2 / (kmMEKERK12 + erk12s2)
    # Initial conditions: seed species of the BioNetGen file (S2 Table); every
    # other generated species starts at 0.
    s1(0) <- VEGF165a_0
    s2(0) <- VEGFR1_0
    s3(0) <- VEGFR2_0
    s4(0) <- NRP1_0
    s5(0) <- PIP2_0
    s6(0) <- PLCgamma_0
    s7(0) <- CaER_0
    s8(0) <- Calcium_0
    s9(0) <- CaF_0
    s10(0) <- CaFbound_0
    s11(0) <- PKC_0
    s13(0) <- CIB1_0
    s14(0) <- SphK_0
    s15(0) <- Sph_0
    s19(0) <- Raf_0
    s20(0) <- MEK12_0
    s21(0) <- ERK12_0
    s22(0) <- ERK12_0
    s23(0) <- Istim0
    # Mass-action network: one ODE per generated species (SBML S1-S208, minus
    # the constant source I(), the unreacting RasGDP and the Trash() sink).
    d/dt(s1) <- rateLaw1 + rateLaw2 + rateLaw3
    d/dt(s2) <- -kon_vegfr_vegfr * s2 * s3 - 2 * (0.5 * kon_vegfr_vegfr * s2 * s2) - kNRP1VEGFR1on * s2 * s4 - kvron * s1 * s2 + koff_vegfr_vegfr * s25 - kon_vegfr_vegfr * s2 * s27 + 2 * (koff_vegfr_vegfr * s26) + kNRP1VEGFR1off * s27 - 2 * kon_vegfr_complex_vegfr * s2 * s28 - kon_vegfr_complex_vegfr * s2 * s29 - 2 * kon_vegfr_complex_vegfr * s2 * s30 + kvroffvegfr1 * s30 + koff_vegfr_vegfr * s37 + kvroffvegfr1 * s43 + kvroffvegfr1 * s50 - 2 * kon_vegfr_complex_vegfr * s2 * s39 + 4 * kvroffvegfr1 * s52 + 2 * kvroffvegfr1 * s53 - kon_vegfr_complex_vegfr * s2 * s40 - 2 * kon_vegfr_complex_vegfr * s2 * s43 - 2 * kon_vegfr_complex_vegfr * s2 * s44 + kvroffvegfr1 * s80 + 4 * kvroffvegfr1 * s84 + 2 * kvroffvegfr1 * s85 - kon_vegfr_vegfr * s2 * s108 - kon_vegfr_complex_vegfr * s2 * s109 + koff_vegfr_vegfr * s126 + kvroffvegfr1 * s132 - kon_vegfr_complex_vegfr * s2 * s131 + kvroffvegfr1 * s138
    d/dt(s3) <- -2 * (0.5 * kon_vegfr_vegfr * s3 * s3) - kon_vegfr_vegfr * s2 * s3 - kvron * s1 * s3 - ksingleR2si * s3 + 2 * (koff_vegfr_vegfr * s24) - kon_vegfr_vegfr * s3 * s27 + koff_vegfr_vegfr * s25 - 2 * kNRP1VEGFR2on * s3 * s28 + kvroff * s29 - kon_vegfr_complex_vegfr * s3 * s29 - 2 * kon_vegfr_complex_vegfr * s3 * s30 + ksingleR2is * s31 + koff_vegfr_vegfr * s36 + kNRP1VEGFR2off * s40 + 2 * kvroff * s49 - 2 * kon_vegfr_complex_vegfr * s3 * s39 + 2 * kvroff * s50 + 2 * kvroff * s51 - kNRP1VEGFR2on * s3 * s40 - kNRP1VEGFR2on * s3 * s43 - kNRP1VEGFR2on * s3 * s44 - kon_vegfr_complex_vegfr * s3 * s43 - kon_vegfr_complex_vegfr * s3 * s44 + kvroff * s92 + 2 * kNRP1VEGFR2off * s79 + kNRP1VEGFR2off * s80 + kNRP1VEGFR2off * s81 + kvroff * s80 + kvroff * s81 - kon_vegfr_vegfr * s3 * s108 - kon_vegfr_complex_vegfr * s3 * s109 + kNRP1VEGFR2off * s110 + kdephos_y1175_surface * s108 + koff_vegfr_vegfr * s124 - kNRP1VEGFR2on * s3 * s131
    d/dt(s4) <- -kNRP1VEGFR1on * s2 * s4 - kVEGFNRP1on * s1 * s4 - kNRP1VEGFR1on * s4 * s25 - 2 * kNRP1VEGFR1on * s4 * s26 - kNRP1VEGFR1on * s4 * s30 + kNRP1VEGFR1off * s27 + kVEGFNRP1off * s28 - kVEGFR2NRP1on * s4 * s29 - kVEGFR1NRP1on * s4 * s30 - kNRP1VEGFR1on * s4 * s37 - kNRP1VEGFR1on * s4 * s42 - kNRP1VEGFR1on * s4 * s43 - kNRP1VEGFR1on * s4 * s45 - kNRP1VEGFR1on * s4 * s45 - kNRP1VEGFR1on * s4 * s46 - kNRP1VEGFR1on * s4 * s48 - kNRP1VEGFR1on * s4 * s50 - 2 * kNRP1VEGFR1on * s4 * s52 - kNRP1VEGFR1on * s4 * s53 - kNRP1VEGFR1on * s4 * s54 - kNRP1VEGFR1on * s4 * s55 - kNRP1VEGFR1on * s4 * s55 + kNRP1VEGFR1off * s36 + kNRP1VEGFR1off * s37 + 2 * kNRP1VEGFR1off * s38 + kNRP1VEGFR1off * s39 + kNRP1VEGFR1off * s44 + kNRP1VEGFR1off * s51 + kNRP1VEGFR1off * s53 - kVEGFR2NRP1on * s4 * s49 - kVEGFR2NRP1on * s4 * s47 - kVEGFR2NRP1on * s4 * s48 + kVEGFR2NRP1off * s40 + kVEGFR2NRP1off * s41 + kVEGFR2NRP1off * s42 - kVEGFR1NRP1on * s4 * s39 - kVEGFR1NRP1on * s4 * s54 - kVEGFR1NRP1on * s4 * s55 + kVEGFR1NRP1off * s43 + kVEGFR1NRP1off * s44 + kVEGFR1NRP1off * s45 + kVEGFR1NRP1off * s46 - kNRP1VEGFR1on * s4 * s61 - 2 * kNRP1VEGFR1on * s4 * s63 - kNRP1VEGFR1on * s4 * s64 - kNRP1VEGFR1on * s4 * s66 - kNRP1VEGFR1on * s4 * s67 - kNRP1VEGFR1on * s4 * s72 - kNRP1VEGFR1on * s4 * s73 - kNRP1VEGFR1on * s4 * s76 - kNRP1VEGFR1on * s4 * s78 - kNRP1VEGFR1on * s4 * s80 - kNRP1VEGFR1on * s4 * s83 - 2 * kNRP1VEGFR1on * s4 * s84 - kNRP1VEGFR1on * s4 * s85 - 2 * kNRP1VEGFR1on * s4 * s87 - kNRP1VEGFR1on * s4 * s89 - kNRP1VEGFR1on * s4 * s90 - kNRP1VEGFR1on * s4 * s90 - 2 * kNRP1VEGFR1on * s4 * s91 + kNRP1VEGFR1off * s62 + kNRP1VEGFR1off * s64 + kNRP1VEGFR1off * s65 + kNRP1VEGFR1off * s66 + kNRP1VEGFR1off * s67 + kNRP1VEGFR1off * s68 + kNRP1VEGFR1off * s69 + 2 * kNRP1VEGFR1off * s70 + kNRP1VEGFR1off * s71 + kNRP1VEGFR1off * s72 + kNRP1VEGFR1off * s73 + kNRP1VEGFR1off * s74 + kNRP1VEGFR1off * s74 + kNRP1VEGFR1off * s81 + kNRP1VEGFR1off * s85 + 2 * kNRP1VEGFR1off * s86 + kNRP1VEGFR1off * s88 + kNRP1VEGFR1off * s88 - kVEGFR2NRP1on * s4 * s60 + kVEGFR2NRP1off * s82 - kVEGFR2NRP1on * s4 * s63 - kVEGFR2NRP1on * s4 * s64 + kVEGFR2NRP1off * s87 - kVEGFR2NRP1on * s4 * s61 - kVEGFR2NRP1on * s4 * s62 + kVEGFR2NRP1off * s83 - kVEGFR2NRP1on * s4 * s92 + kVEGFR2NRP1off * s79 - kVEGFR2NRP1on * s4 * s69 - kVEGFR2NRP1on * s4 * s75 - kVEGFR2NRP1on * s4 * s76 - 2 * kVEGFR2NRP1on * s4 * s77 - kVEGFR2NRP1on * s4 * s78 + kVEGFR2NRP1off * s65 + kVEGFR2NRP1off * s75 + kVEGFR2NRP1off * s89 - kVEGFR1NRP1on * s4 * s71 - kVEGFR1NRP1on * s4 * s72 - kVEGFR1NRP1on * s4 * s73 - kVEGFR1NRP1on * s4 * s78 - kVEGFR1NRP1on * s4 * s88 - kVEGFR1NRP1on * s4 * s89 - kVEGFR1NRP1on * s4 * s90 - 2 * kVEGFR1NRP1on * s4 * s91 + kVEGFR1NRP1off * s66 + kVEGFR1NRP1off * s67 + kVEGFR1NRP1off * s68 + kVEGFR1NRP1off * s74 + kVEGFR1NRP1off * s76 + kVEGFR1NRP1off * s90 - kNRP1VEGFR1on * s4 * s100 - kNRP1VEGFR1on * s4 * s105 - kNRP1VEGFR1on * s4 * s106 - kNRP1VEGFR1on * s4 * s107 - kNRP1VEGFR1on * s4 * s112 - 2 * kNRP1VEGFR1on * s4 * s113 + kNRP1VEGFR1off * s98 + 2 * kNRP1VEGFR1off * s99 + kNRP1VEGFR1off * s100 + 2 * kNRP1VEGFR1off * s101 + kNRP1VEGFR1off * s102 + kNRP1VEGFR1off * s103 + kNRP1VEGFR1off * s104 + kNRP1VEGFR1off * s105 + kNRP1VEGFR1off * s106 + kNRP1VEGFR1off * s107 + kNRP1VEGFR1off * s114 + kNRP1VEGFR1off * s114 + 2 * kNRP1VEGFR1off * s115 - kVEGFR2NRP1on * s4 * s97 + kVEGFR2NRP1off * s116 - kVEGFR2NRP1on * s4 * s99 + kVEGFR2NRP1off * s100 + kVEGFR2NRP1off * s101 + kVEGFR2NRP1off * s98 - kVEGFR2NRP1on * s4 * s117 + kVEGFR2NRP1off * s110 - kVEGFR2NRP1on * s4 * s102 - kVEGFR2NRP1on * s4 * s103 - kVEGFR2NRP1on * s4 * s109 + kVEGFR2NRP1off * s104 + 2 * kVEGFR2NRP1off * s111 + kVEGFR2NRP1off * s112 - kVEGFR1NRP1on * s4 * s103 - kVEGFR1NRP1on * s4 * s104 - kVEGFR1NRP1on * s4 * s105 - kVEGFR1NRP1on * s4 * s106 - kVEGFR1NRP1on * s4 * s107 - kVEGFR1NRP1on * s4 * s107 - kVEGFR1NRP1on * s4 * s114 - 2 * kVEGFR1NRP1on * s4 * s115 + kVEGFR1NRP1off * s102 + kVEGFR1NRP1off * s105 + kVEGFR1NRP1off * s106 + kVEGFR1NRP1off * s112 + 2 * kVEGFR1NRP1off * s113 + kVEGFR1NRP1off * s114 - kNRP1VEGFR1on * s4 * s126 - kNRP1VEGFR1on * s4 * s130 - kNRP1VEGFR1on * s4 * s132 - kNRP1VEGFR1on * s4 * s138 + kNRP1VEGFR1off * s127 + kNRP1VEGFR1off * s129 + kNRP1VEGFR1off * s130 + kNRP1VEGFR1off * s133 + kNRP1VEGFR1off * s139 + 2 * kNRP1VEGFR1off * s141 - kVEGFR2NRP1on * s4 * s128 + kVEGFR2NRP1off * s142 + kVEGFR2NRP1off * s140 - kVEGFR2NRP1on * s4 * s134 - kVEGFR2NRP1on * s4 * s135 + kVEGFR2NRP1off * s129 + kVEGFR2NRP1off * s131 + kVEGFR2NRP1off * s136 + kVEGFR2NRP1off * s137 + kVEGFR1NRP1off * s129 + kVEGFR1NRP1off * s130 + kVEGFR1NRP1off * s130 + 2 * kVEGFR1NRP1off * s141 - kNRP1VEGFR1on * s4 * s152 - kNRP1VEGFR1on * s4 * s154 - kNRP1VEGFR1on * s4 * s157 - kNRP1VEGFR1on * s4 * s159 - kNRP1VEGFR1on * s4 * s162 - kNRP1VEGFR1on * s4 * s167 + kNRP1VEGFR1off * s153 + kNRP1VEGFR1off * s155 + kNRP1VEGFR1off * s158 + kNRP1VEGFR1off * s160 + kNRP1VEGFR1off * s163 + kNRP1VEGFR1off * s168 - kVEGFR2NRP1on * s4 * s152 - kVEGFR2NRP1on * s4 * s153 + kVEGFR2NRP1off * s154 + kVEGFR2NRP1off * s155 - kVEGFR2NRP1on * s4 * s161 - kVEGFR2NRP1on * s4 * s162 - kVEGFR2NRP1on * s4 * s163 - kVEGFR2NRP1on * s4 * s164 - kVEGFR2NRP1on * s4 * s164 - kVEGFR2NRP1on * s4 * s165 - kVEGFR2NRP1on * s4 * s166 + kVEGFR2NRP1off * s156 + kVEGFR2NRP1off * s157 + kVEGFR2NRP1off * s158 + kVEGFR2NRP1off * s165 + kVEGFR2NRP1off * s166 - kVEGFR1NRP1on * s4 * s167 - kVEGFR1NRP1on * s4 * s168 + kVEGFR1NRP1off * s159 + kVEGFR1NRP1off * s160 - kNRP1VEGFR1on * s4 * s178 - kNRP1VEGFR1on * s4 * s181 - kNRP1VEGFR1on * s4 * s184 + kNRP1VEGFR1off * s179 + kNRP1VEGFR1off * s182 + kNRP1VEGFR1off * s185 - kVEGFR2NRP1on * s4 * s177 - kVEGFR2NRP1on * s4 * s178 - kVEGFR2NRP1on * s4 * s179 - 2 * kVEGFR2NRP1on * s4 * s180 - kVEGFR2NRP1on * s4 * s181 - kVEGFR2NRP1on * s4 * s182 + kVEGFR2NRP1off * s177 + kVEGFR2NRP1off * s183 + kVEGFR2NRP1off * s183 + kVEGFR2NRP1off * s184 + kVEGFR2NRP1off * s185 - kVEGFR1NRP1on * s4 * s181 - kVEGFR1NRP1on * s4 * s182 - kVEGFR1NRP1on * s4 * s184 - kVEGFR1NRP1on * s4 * s185 + kVEGFR1NRP1off * s178 + kVEGFR1NRP1off * s179 - kNRP1VEGFR1on * s4 * s192 + kNRP1VEGFR1off * s193 + 2 * kVEGFR2NRP1off * s191 + kVEGFR2NRP1off * s192 + kVEGFR2NRP1off * s193 + kVEGFR1NRP1off * s192 + kVEGFR1NRP1off * s193
    d/dt(s5) <- kPIP2gen - rateLaw6 * s5 * s122 - rateLaw7 * s5 * s122
    d/dt(s6) <- -rateLaw4 * s6 * s92 - rateLaw4 * s6 * s97 - rateLaw4 * s6 * s108 - rateLaw4 * s6 * s109 - rateLaw4 * s6 * s110 - rateLaw4 * s6 * s116 - rateLaw4 * s6 * s117 - rateLaw5 * s6 * s118 + kdpPLCgamma * s122 - rateLaw4 * s6 * s124 - rateLaw4 * s6 * s125 - rateLaw4 * s6 * s126 - rateLaw4 * s6 * s127 - rateLaw4 * s6 * s128 - rateLaw4 * s6 * s131 - rateLaw4 * s6 * s132 - rateLaw4 * s6 * s133 - rateLaw4 * s6 * s134 - rateLaw4 * s6 * s135 - rateLaw4 * s6 * s136 - rateLaw4 * s6 * s137 - rateLaw4 * s6 * s138 - rateLaw4 * s6 * s139 - rateLaw4 * s6 * s140 - rateLaw4 * s6 * s142 - rateLaw5 * s6 * s143 - rateLaw5 * s6 * s144 - rateLaw5 * s6 * s145 - rateLaw5 * s6 * s146 - rateLaw5 * s6 * s147 - rateLaw4 * s6 * s152 - rateLaw4 * s6 * s153 - rateLaw4 * s6 * s154 - rateLaw4 * s6 * s155 - rateLaw4 * s6 * s156 - rateLaw4 * s6 * s157 - rateLaw4 * s6 * s158 - rateLaw4 * s6 * s159 - rateLaw4 * s6 * s160 - rateLaw4 * s6 * s161 - rateLaw4 * s6 * s162 - rateLaw4 * s6 * s163 - rateLaw4 * s6 * s164 - rateLaw4 * s6 * s165 - rateLaw4 * s6 * s166 - rateLaw4 * s6 * s167 - rateLaw4 * s6 * s168 - rateLaw5 * s6 * s169 - rateLaw5 * s6 * s170 - rateLaw5 * s6 * s171 - rateLaw5 * s6 * s172 - rateLaw5 * s6 * s173 - rateLaw4 * s6 * s177 - rateLaw4 * s6 * s178 - rateLaw4 * s6 * s179 - rateLaw4 * s6 * s180 - rateLaw4 * s6 * s181 - rateLaw4 * s6 * s182 - rateLaw4 * s6 * s183 - rateLaw4 * s6 * s184 - rateLaw4 * s6 * s185 - rateLaw4 * s6 * s191 - rateLaw4 * s6 * s192 - rateLaw4 * s6 * s193
    d/dt(s7) <- rateLaw10 + rateLaw13 + rateLaw14
    d/dt(s8) <- -kon_ca_buffer * s8 * s9 + koff_ca_buffer * s10 + rateLaw9 + rateLaw11 + rateLaw12 - konCaPKC * s8 * s11 - kon1CaCIB1 * s8 * s13 - kon2CaCIB1 * s8 * s13 + koffCaPKC * s32 - kon1CaCIB1 * s8 * s34 + koff1CaCIB1 * s33 - kon2CaCIB1 * s8 * s33 + koff2CaCIB1 * s34 + koff1CaCIB1 * s58 + koff2CaCIB1 * s58 - konCaPKC * s8 * s174 + koffCaPKC * s175 + koff1CaCIB1 * s186 + koff2CaCIB1 * s186 - kon1CaCIB1 * s8 * s194 + koff1CaCIB1 * s195 + koff1CaCIB1 * s196 + koff1CaCIB1 * s197 - kon2CaCIB1 * s8 * s195 + koff2CaCIB1 * s194 + koff2CaCIB1 * s196 + koff2CaCIB1 * s197 - kon1CaCIB1 * s8 * s198 - kon1CaCIB1 * s8 * s199 - kon1CaCIB1 * s8 * s200 + koff1CaCIB1 * s201 + koff1CaCIB1 * s202 + koff1CaCIB1 * s203 - kon2CaCIB1 * s8 * s198 - kon2CaCIB1 * s8 * s201 - kon2CaCIB1 * s8 * s202 + koff2CaCIB1 * s199 + koff2CaCIB1 * s200 + koff2CaCIB1 * s203 - kon1CaCIB1 * s8 * s204 - kon1CaCIB1 * s8 * s205 - kon1CaCIB1 * s8 * s206 + koff1CaCIB1 * s207 - kon2CaCIB1 * s8 * s204 - kon2CaCIB1 * s8 * s205 - kon2CaCIB1 * s8 * s207 + koff2CaCIB1 * s206 - kon1CaCIB1 * s8 * s208 - kon2CaCIB1 * s8 * s208
    d/dt(s9) <- -kon_ca_buffer * s8 * s9 + koff_ca_buffer * s10
    d/dt(s10) <- kon_ca_buffer * s8 * s9 - koff_ca_buffer * s10
    d/dt(s11) <- -konCaPKC * s8 * s11 + koffCaPKC * s32 - konDAGPKC * s11 * s149 + koffDAGPKC * s174
    d/dt(s13) <- -kon1CaCIB1 * s8 * s13 - kon2CaCIB1 * s8 * s13 + koff1CaCIB1 * s33 + koff2CaCIB1 * s34
    d/dt(s14) <- -rateLaw15 * s14 * s151 + kdpSK1 * s176
    d/dt(s15) <- kSphgen + kdpS1P * s16 - rateLaw17 * s15 * s196 - rateLaw17 * s15 * s199 - rateLaw17 * s15 * s201 - rateLaw17 * s15 * s204
    d/dt(s16) <- -kdpS1P * s16 + rateLaw17 * s15 * s196 + rateLaw17 * s15 * s199 + rateLaw17 * s15 * s201 + rateLaw17 * s15 * s204
    d/dt(s18) <- rateLaw18 - konRasRaf * s18 * s19 + koffRasRaf * s35 + koffRasRaf * s59 - konRasRaf * s18 * s94 - konRasRaf * s18 * s187 - konRasRaf * s18 * s190 + koffRasRaf * s188 + koffRasRaf * s189
    d/dt(s19) <- -konRasRaf * s18 * s19 + koffRasRaf * s35 + kdpRaf * s94 - rateLaw16 * s19 * s175 + kdpPKCRaf * s187
    d/dt(s20) <- -rateLaw19 * s20 * s59 - rateLaw20 * s20 * s59 - rateLaw19 * s20 * s94 - rateLaw20 * s20 * s94 + kdpMEK12_1 * s95 + kdpMEK12_2 * s96 - rateLaw21 * s20 * s189 - rateLaw21 * s20 * s190 - rateLaw22 * s20 * s189 - rateLaw22 * s20 * s190 - rateLaw23 * s20 * s187 - rateLaw23 * s20 * s188 - rateLaw24 * s20 * s187 - rateLaw24 * s20 * s188
    d/dt(s21) <- -rateLaw25 * s21 * s123 + kdpERK12_1 * s150
    d/dt(s22) <- -rateLaw26 * s22 * s123 + kdpERK12_2 * s151
    d/dt(s23) <- rateLaw8
    d/dt(s24) <- 0.5 * kon_vegfr_vegfr * s3 * s3 - koff_vegfr_vegfr * s24 - 4 * kNRP1VEGFR2on * s24 * s28 - 2 * kvron * s1 * s24 - ksingleR2si * s24 + kNRP1VEGFR2off * s41 + kvroff * s47 + ksingleR2is * s57 + kdephos_y1175_surface * s124
    d/dt(s25) <- kon_vegfr_vegfr * s2 * s3 - koff_vegfr_vegfr * s25 - kNRP1VEGFR1on * s4 * s25 - 2 * kNRP1VEGFR2on * s25 * s28 - 2 * kon_vegfr_complex_vegfr * s25 * s28 - kvron * s1 * s25 - kvron * s1 * s25 + kNRP1VEGFR1off * s36 + kNRP1VEGFR2off * s42 + kvroffvegfr1 * s46 + kvroff * s48 + kvroffvegfr1 * s54 + kdephos_y1175_surface * s126
    d/dt(s26) <- 0.5 * kon_vegfr_vegfr * s2 * s2 - koff_vegfr_vegfr * s26 - 2 * kNRP1VEGFR1on * s4 * s26 - 4 * kon_vegfr_complex_vegfr * s26 * s28 - 2 * kvron * s1 * s26 + kNRP1VEGFR1off * s37 + kvroffvegfr1 * s45 + kvroffvegfr1 * s55
    d/dt(s27) <- kNRP1VEGFR1on * s2 * s4 - kon_vegfr_vegfr * s3 * s27 - kon_vegfr_vegfr * s2 * s27 - 2 * (0.5 * kon_vegfr_vegfr * s27 * s27) - kNRP1VEGFR1off * s27 - 2 * kon_vegfr_complex_vegfr * s27 * s28 - kon_vegfr_complex_vegfr * s27 * s29 - 2 * kon_vegfr_complex_vegfr * s27 * s30 - kvron * s1 * s27 + koff_vegfr_vegfr * s36 + koff_vegfr_vegfr * s37 + 2 * (koff_vegfr_vegfr * s38) + kvroffvegfr1 * s44 + kvroffvegfr1 * s51 - 2 * kon_vegfr_complex_vegfr * s27 * s39 + 2 * kvroffvegfr1 * s53 - kon_vegfr_complex_vegfr * s27 * s40 - 2 * kon_vegfr_complex_vegfr * s27 * s43 - 2 * kon_vegfr_complex_vegfr * s27 * s44 + kvroffvegfr1 * s39 + 4 * kvroffvegfr1 * s70 + kvroffvegfr1 * s81 + 2 * kvroffvegfr1 * s85 + 4 * kvroffvegfr1 * s86 - kon_vegfr_vegfr * s27 * s108 - kon_vegfr_complex_vegfr * s27 * s109 + koff_vegfr_vegfr * s127 + kvroffvegfr1 * s133 - kon_vegfr_complex_vegfr * s27 * s131 + kvroffvegfr1 * s139
    d/dt(s28) <- kVEGFNRP1on * s1 * s4 - kVEGFNRP1off * s28 - 2 * kNRP1VEGFR2on * s3 * s28 - 4 * kNRP1VEGFR2on * s24 * s28 - 2 * kNRP1VEGFR2on * s25 * s28 - 2 * kon_vegfr_complex_vegfr * s2 * s28 - 2 * kon_vegfr_complex_vegfr * s27 * s28 - 4 * kon_vegfr_complex_vegfr * s26 * s28 - 2 * kon_vegfr_complex_vegfr * s25 * s28 + kNRP1VEGFR2off * s40 + kNRP1VEGFR2off * s41 - 2 * kNRP1VEGFR2on * s28 * s36 + kNRP1VEGFR2off * s42 + kvroffvegfr1 * s43 + kvroffvegfr1 * s44 - 2 * kon_vegfr_complex_vegfr * s28 * s37 - 2 * kon_vegfr_complex_vegfr * s28 * s37 - 4 * kon_vegfr_complex_vegfr * s28 * s38 + kvroffvegfr1 * s45 - 2 * kon_vegfr_complex_vegfr * s28 * s36 + kvroffvegfr1 * s46 + kNRP1VEGFR2off * s65 + kvroffvegfr1 * s66 + kvroffvegfr1 * s67 + kvroffvegfr1 * s74 + kvroffvegfr1 * s68 - 2 * kNRP1VEGFR2on * s28 * s108 + kNRP1VEGFR2off * s131 - 2 * kNRP1VEGFR2on * s28 * s124 - 2 * kNRP1VEGFR2on * s28 * s124 - 4 * kNRP1VEGFR2on * s28 * s125 + kNRP1VEGFR2off * s136 + kNRP1VEGFR2off * s137 - 2 * kNRP1VEGFR2on * s28 * s126 - 2 * kNRP1VEGFR2on * s28 * s127 - 2 * kon_vegfr_complex_vegfr * s28 * s126 - 2 * kon_vegfr_complex_vegfr * s28 * s127 + kNRP1VEGFR2off * s156 + kNRP1VEGFR2off * s157 + kNRP1VEGFR2off * s158 + kvroffvegfr1 * s159 + kvroffvegfr1 * s160
    d/dt(s29) <- kvron * s1 * s3 - kvroff * s29 - kon_vegfr_complex_vegfr * s3 * s29 - kon_vegfr_complex_vegfr * s2 * s29 - kon_vegfr_complex_vegfr * s27 * s29 - kVEGFR2NRP1on * s4 * s29 + 2 * kvroff * s49 + kvroffvegfr1 * s50 + kvroffvegfr1 * s51 + kVEGFR2NRP1off * s40 + kvroff * s92 - kon_vegfr_complex_vegfr * s29 * s108 + kdephos_y1175_surface * s109
    d/dt(s30) <- kvron * s1 * s2 - kNRP1VEGFR1on * s4 * s30 - 2 * kon_vegfr_complex_vegfr * s2 * s30 - 2 * kon_vegfr_complex_vegfr * s27 * s30 - 2 * kon_vegfr_complex_vegfr * s3 * s30 - kVEGFR1NRP1on * s4 * s30 - kvroffvegfr1 * s30 + kNRP1VEGFR1off * s39 + 4 * kvroffvegfr1 * s52 + 2 * kvroffvegfr1 * s53 + 2 * kvroff * s50 + kVEGFR1NRP1off * s43 - 2 * kon_vegfr_complex_vegfr * s30 * s108 + 2 * kvroff * s132
    d/dt(s31) <- ksingleR2si * s3 - ksingleR2is * s31 - kdegi0noUB * s31 + kdephos_y1175_internalized * s147
    d/dt(s32) <- konCaPKC * s8 * s11 - koffCaPKC * s32 - konDAGPKC * s32 * s149 + koffDAGPKC * s175
    d/dt(s33) <- kon1CaCIB1 * s8 * s13 - koff1CaCIB1 * s33 - kon2CaCIB1 * s8 * s33 + koff2CaCIB1 * s58
    d/dt(s34) <- kon2CaCIB1 * s8 * s13 - kon1CaCIB1 * s8 * s34 - koff2CaCIB1 * s34 + koff1CaCIB1 * s58
    d/dt(s35) <- konRasRaf * s18 * s19 - koffRasRaf * s35 - kpRaf * s35 + kdpRaf * s59 - rateLaw16 * s35 * s175 + kdpPKCRaf * s188
    d/dt(s36) <- kon_vegfr_vegfr * s3 * s27 + kNRP1VEGFR1on * s4 * s25 - koff_vegfr_vegfr * s36 - kNRP1VEGFR1off * s36 - 2 * kNRP1VEGFR2on * s28 * s36 - 2 * kon_vegfr_complex_vegfr * s28 * s36 - kvron * s1 * s36 - kvron * s1 * s36 + kNRP1VEGFR2off * s65 + kvroffvegfr1 * s68 + kvroff * s69 + kvroffvegfr1 * s71 + kdephos_y1175_surface * s127
    d/dt(s37) <- kon_vegfr_vegfr * s2 * s27 + 2 * kNRP1VEGFR1on * s4 * s26 - koff_vegfr_vegfr * s37 - kNRP1VEGFR1on * s4 * s37 - kNRP1VEGFR1off * s37 + 2 * kNRP1VEGFR1off * s38 - 2 * kon_vegfr_complex_vegfr * s28 * s37 - 2 * kon_vegfr_complex_vegfr * s28 * s37 - kvron * s1 * s37 - kvron * s1 * s37 + kvroffvegfr1 * s66 + kvroffvegfr1 * s67 + kvroffvegfr1 * s72 + kvroffvegfr1 * s73
    d/dt(s38) <- 0.5 * kon_vegfr_vegfr * s27 * s27 - koff_vegfr_vegfr * s38 + kNRP1VEGFR1on * s4 * s37 - 2 * kNRP1VEGFR1off * s38 - 4 * kon_vegfr_complex_vegfr * s28 * s38 - 2 * kvron * s1 * s38 + kvroffvegfr1 * s74 + kvroffvegfr1 * s88
    d/dt(s39) <- kNRP1VEGFR1on * s4 * s30 + kvron * s1 * s27 - kNRP1VEGFR1off * s39 - 2 * kon_vegfr_complex_vegfr * s2 * s39 - 2 * kon_vegfr_complex_vegfr * s27 * s39 + 2 * kvroffvegfr1 * s53 - 2 * kon_vegfr_complex_vegfr * s3 * s39 + 2 * kvroff * s51 - kVEGFR1NRP1on * s4 * s39 + kVEGFR1NRP1off * s44 - kvroffvegfr1 * s39 + 4 * kvroffvegfr1 * s70 - 2 * kon_vegfr_complex_vegfr * s39 * s108 + 2 * kvroff * s133
    d/dt(s40) <- 2 * kNRP1VEGFR2on * s3 * s28 + kVEGFR2NRP1on * s4 * s29 - kNRP1VEGFR2off * s40 - kNRP1VEGFR2on * s3 * s40 - kon_vegfr_complex_vegfr * s2 * s40 - kon_vegfr_complex_vegfr * s27 * s40 - kVEGFR2NRP1off * s40 + 2 * kNRP1VEGFR2off * s79 + kvroffvegfr1 * s80 + kvroffvegfr1 * s81 - kNRP1VEGFR2on * s40 * s108 + kNRP1VEGFR2off * s110 + kdephos_y1175_surface * s131
    d/dt(s41) <- 4 * kNRP1VEGFR2on * s24 * s28 - kNRP1VEGFR2off * s41 - kvron * s1 * s41 - kdeltaVR * s41 + kVEGFR2NRP1on * s4 * s47 - kVEGFR2NRP1off * s41 + kvroff * s75 + 2 * kvroff * s82 + kdephos_y1175_surface * s136 + kdephos_y1175_surface * s137
    d/dt(s42) <- 2 * kNRP1VEGFR2on * s25 * s28 - kNRP1VEGFR1on * s4 * s42 - kNRP1VEGFR2off * s42 - kdeltaVR * s42 + kVEGFR2NRP1on * s4 * s48 - kVEGFR2NRP1off * s42 - kvron * s1 * s42 + kNRP1VEGFR1off * s65 + kvroffvegfr1 * s83 + kvroffvegfr1 * s89 + kdephos_y1175_surface * s157
    d/dt(s43) <- 2 * kon_vegfr_complex_vegfr * s2 * s28 + kVEGFR1NRP1on * s4 * s30 - kNRP1VEGFR1on * s4 * s43 + kNRP1VEGFR1off * s44 - kvroffvegfr1 * s43 - 2 * kon_vegfr_complex_vegfr * s2 * s43 - 2 * kon_vegfr_complex_vegfr * s27 * s43 - kNRP1VEGFR2on * s3 * s43 - kVEGFR1NRP1off * s43 - kon_vegfr_complex_vegfr * s3 * s43 + 4 * kvroffvegfr1 * s84 + 2 * kvroffvegfr1 * s85 + kNRP1VEGFR2off * s80 + kvroff * s80 - kNRP1VEGFR2on * s43 * s108 - kon_vegfr_complex_vegfr * s43 * s108 + kNRP1VEGFR2off * s138 + kvroff * s138
    d/dt(s44) <- 2 * kon_vegfr_complex_vegfr * s27 * s28 + kNRP1VEGFR1on * s4 * s43 - kNRP1VEGFR1off * s44 - kvroffvegfr1 * s44 - 2 * kon_vegfr_complex_vegfr * s2 * s44 - 2 * kon_vegfr_complex_vegfr * s27 * s44 - kNRP1VEGFR2on * s3 * s44 + kVEGFR1NRP1on * s4 * s39 - kVEGFR1NRP1off * s44 - kon_vegfr_complex_vegfr * s3 * s44 + 2 * kvroffvegfr1 * s85 + 4 * kvroffvegfr1 * s86 + kNRP1VEGFR2off * s81 + kvroff * s81 - kNRP1VEGFR2on * s44 * s108 - kon_vegfr_complex_vegfr * s44 * s108 + kNRP1VEGFR2off * s139 + kvroff * s139
    d/dt(s45) <- 4 * kon_vegfr_complex_vegfr * s26 * s28 - kNRP1VEGFR1on * s4 * s45 - kNRP1VEGFR1on * s4 * s45 - kvroffvegfr1 * s45 - 2 * kdeltaVR * s45 + kVEGFR1NRP1on * s4 * s55 - kVEGFR1NRP1off * s45 - kvron * s1 * s45 + kNRP1VEGFR1off * s66 + kNRP1VEGFR1off * s67 + 4 * kvroffvegfr1 * s87 + kvroffvegfr1 * s90
    d/dt(s46) <- 2 * kon_vegfr_complex_vegfr * s25 * s28 - kNRP1VEGFR1on * s4 * s46 - kvroffvegfr1 * s46 - kvron * s1 * s46 - 2 * kdeltaVR * s46 + kVEGFR1NRP1on * s4 * s54 - kVEGFR1NRP1off * s46 + kNRP1VEGFR1off * s68 + kvroff * s76 + 2 * kvroff * s83 + kdephos_y1175_surface * s159
    d/dt(s47) <- 2 * kvron * s1 * s24 - kvron * s1 * s47 - kvroff * s47 - kdeltaVR * s47 - kVEGFR2NRP1on * s4 * s47 + kVEGFR2NRP1off * s41 + 2 * kvroff * s77 + 2 * kvroff * s60 + kdephos_y1175_surface * s134 + kdephos_y1175_surface * s135
    d/dt(s48) <- kvron * s1 * s25 - kNRP1VEGFR1on * s4 * s48 - kvroff * s48 - kdeltaVR * s48 - kVEGFR2NRP1on * s4 * s48 + kVEGFR2NRP1off * s42 - kvron * s1 * s48 + kNRP1VEGFR1off * s69 + kvroffvegfr1 * s61 + kvroffvegfr1 * s78 + kdephos_y1175_surface * s162
    d/dt(s49) <- kon_vegfr_complex_vegfr * s3 * s29 - kdeltaRR * s49 - 2 * kvroff * s49 - kVEGFR2NRP1on * s4 * s49 - 2 * kpY1175 * s49 - kr2si * s49 + koff_vegfr_vegfr * s60 + kVEGFR2NRP1off * s79 + kdephos_y1175_surface * s92 + kr2is * s93
    d/dt(s50) <- kon_vegfr_complex_vegfr * s2 * s29 + 2 * kon_vegfr_complex_vegfr * s3 * s30 - kdeltaRR * s50 - kNRP1VEGFR1on * s4 * s50 + kNRP1VEGFR1off * s51 - kvroffvegfr1 * s50 - 2 * kvroff * s50 + koff_vegfr_vegfr * s61 + kdephos_y1175_surface * s132
    d/dt(s51) <- kon_vegfr_complex_vegfr * s27 * s29 - kdeltaRR * s51 + kNRP1VEGFR1on * s4 * s50 - kNRP1VEGFR1off * s51 - kvroffvegfr1 * s51 + 2 * kon_vegfr_complex_vegfr * s3 * s39 - 2 * kvroff * s51 + koff_vegfr_vegfr * s62 + kdephos_y1175_surface * s133
    d/dt(s52) <- 2 * kon_vegfr_complex_vegfr * s2 * s30 - kdeltaRR * s52 - 2 * kNRP1VEGFR1on * s4 * s52 + kNRP1VEGFR1off * s53 - 4 * kvroffvegfr1 * s52 + koff_vegfr_vegfr * s63
    d/dt(s53) <- 2 * kon_vegfr_complex_vegfr * s27 * s30 - kdeltaRR * s53 + 2 * kNRP1VEGFR1on * s4 * s52 - kNRP1VEGFR1on * s4 * s53 - kNRP1VEGFR1off * s53 + 2 * kon_vegfr_complex_vegfr * s2 * s39 - 2 * kvroffvegfr1 * s53 - 2 * kvroffvegfr1 * s53 + koff_vegfr_vegfr * s64 + 2 * kNRP1VEGFR1off * s70
    d/dt(s54) <- kvron * s1 * s25 - kNRP1VEGFR1on * s4 * s54 - kvron * s1 * s54 - 2 * kdeltaVR * s54 - kVEGFR1NRP1on * s4 * s54 + kVEGFR1NRP1off * s46 - kvroffvegfr1 * s54 + kNRP1VEGFR1off * s71 + kvroff * s78 + 2 * kvroff * s61 + kdephos_y1175_surface * s167
    d/dt(s55) <- 2 * kvron * s1 * s26 - kNRP1VEGFR1on * s4 * s55 - kNRP1VEGFR1on * s4 * s55 - 2 * kdeltaVR * s55 - kVEGFR1NRP1on * s4 * s55 + kVEGFR1NRP1off * s45 - kvron * s1 * s55 - kvroffvegfr1 * s55 + kNRP1VEGFR1off * s72 + kNRP1VEGFR1off * s73 + 4 * kvroffvegfr1 * s63 + 2 * kvroffvegfr1 * s91
    d/dt(s57) <- ksingleR2si * s24 - ksingleR2is * s57 - kdegi0noUB * s57 + kdephos_y1175_internalized * s172
    d/dt(s58) <- kon1CaCIB1 * s8 * s34 + kon2CaCIB1 * s8 * s33 - koff1CaCIB1 * s58 - koff2CaCIB1 * s58 - konCIB1SphK1 * s58 * s176 + koffCIB1SphK1 * s186
    d/dt(s59) <- kpRaf * s35 - koffRasRaf * s59 - kdpRaf * s59 + konRasRaf * s18 * s94 - rateLaw16 * s59 * s175 + kdpPKCRaf * s189
    d/dt(s60) <- kdeltaRR * s49 + kdeltaVR * s47 - koff_vegfr_vegfr * s60 - 2 * kvroff * s60 - kVEGFR2NRP1on * s4 * s60 + kVEGFR2NRP1off * s82 - 2 * kpY1175 * s60 - kr2si * s60 + kdephos_y1175_surface * s97 + kr2is * s119
    d/dt(s61) <- kdeltaRR * s50 + kdeltaVR * s48 + 2 * kdeltaVR * s54 - koff_vegfr_vegfr * s61 - kNRP1VEGFR1on * s4 * s61 + kNRP1VEGFR1off * s62 - kvroffvegfr1 * s61 - 2 * kvroff * s61 - kVEGFR2NRP1on * s4 * s61 + kVEGFR2NRP1off * s83 + kdephos_y1175_surface * s152
    d/dt(s62) <- kdeltaRR * s51 - koff_vegfr_vegfr * s62 + kNRP1VEGFR1on * s4 * s61 - kNRP1VEGFR1off * s62 + kdeltaVR * s69 - kvroffvegfr1 * s62 + 2 * kdeltaVR * s71 - 2 * kvroff * s62 - kVEGFR2NRP1on * s4 * s62 + kVEGFR2NRP1off * s98 + kdephos_y1175_surface * s153
    d/dt(s63) <- kdeltaRR * s52 + 2 * kdeltaVR * s55 - koff_vegfr_vegfr * s63 - 2 * kNRP1VEGFR1on * s4 * s63 + kNRP1VEGFR1off * s64 - 4 * kvroffvegfr1 * s63 - kVEGFR2NRP1on * s4 * s63 + kVEGFR2NRP1off * s87
    d/dt(s64) <- kdeltaRR * s53 - koff_vegfr_vegfr * s64 + 2 * kNRP1VEGFR1on * s4 * s63 - kNRP1VEGFR1on * s4 * s64 - kNRP1VEGFR1off * s64 + 2 * kdeltaVR * s72 + 2 * kdeltaVR * s73 - 2 * kvroffvegfr1 * s64 - 2 * kvroffvegfr1 * s64 - kVEGFR2NRP1on * s4 * s64 + 2 * kNRP1VEGFR1off * s99 + kVEGFR2NRP1off * s100
    d/dt(s65) <- kNRP1VEGFR1on * s4 * s42 + 2 * kNRP1VEGFR2on * s28 * s36 - kNRP1VEGFR1off * s65 - kNRP1VEGFR2off * s65 - kdeltaVR * s65 + kVEGFR2NRP1on * s4 * s69 - kVEGFR2NRP1off * s65 - kvron * s1 * s65 + kvroffvegfr1 * s98 + kvroffvegfr1 * s104 + kdephos_y1175_surface * s158
    d/dt(s66) <- kNRP1VEGFR1on * s4 * s45 + 2 * kon_vegfr_complex_vegfr * s28 * s37 - kNRP1VEGFR1on * s4 * s66 - kNRP1VEGFR1off * s66 + kNRP1VEGFR1off * s74 - kvroffvegfr1 * s66 - 2 * kdeltaVR * s66 + kVEGFR1NRP1on * s4 * s72 - kVEGFR1NRP1off * s66 - kvron * s1 * s66 + 2 * kvroffvegfr1 * s100 + kvroffvegfr1 * s105
    d/dt(s67) <- kNRP1VEGFR1on * s4 * s45 + 2 * kon_vegfr_complex_vegfr * s28 * s37 - kNRP1VEGFR1on * s4 * s67 - kNRP1VEGFR1off * s67 + kNRP1VEGFR1off * s74 - kvroffvegfr1 * s67 - 2 * kdeltaVR * s67 + kVEGFR1NRP1on * s4 * s73 - kVEGFR1NRP1off * s67 - kvron * s1 * s67 + 2 * kvroffvegfr1 * s100 + kvroffvegfr1 * s106
    d/dt(s68) <- kNRP1VEGFR1on * s4 * s46 + 2 * kon_vegfr_complex_vegfr * s28 * s36 - kNRP1VEGFR1off * s68 - kvroffvegfr1 * s68 - kvron * s1 * s68 - 2 * kdeltaVR * s68 + kVEGFR1NRP1on * s4 * s71 - kVEGFR1NRP1off * s68 + kvroff * s102 + 2 * kvroff * s98 + kdephos_y1175_surface * s160
    d/dt(s69) <- kNRP1VEGFR1on * s4 * s48 + kvron * s1 * s36 - kNRP1VEGFR1off * s69 - kvroff * s69 - kdeltaVR * s69 + kvroffvegfr1 * s62 - kVEGFR2NRP1on * s4 * s69 + kVEGFR2NRP1off * s65 - kvron * s1 * s69 + kvroffvegfr1 * s103 + kdephos_y1175_surface * s163
    d/dt(s70) <- kNRP1VEGFR1on * s4 * s53 + 2 * kon_vegfr_complex_vegfr * s27 * s39 - kdeltaRR * s70 - 2 * kNRP1VEGFR1off * s70 - 4 * kvroffvegfr1 * s70 + koff_vegfr_vegfr * s99
    d/dt(s71) <- kNRP1VEGFR1on * s4 * s54 + kvron * s1 * s36 - kNRP1VEGFR1off * s71 - kvron * s1 * s71 - 2 * kdeltaVR * s71 + 2 * kvroff * s62 - kVEGFR1NRP1on * s4 * s71 + kVEGFR1NRP1off * s68 - kvroffvegfr1 * s71 + kvroff * s103 + kdephos_y1175_surface * s168
    d/dt(s72) <- kNRP1VEGFR1on * s4 * s55 + kvron * s1 * s37 - kNRP1VEGFR1on * s4 * s72 - kNRP1VEGFR1off * s72 + kNRP1VEGFR1off * s88 - 2 * kdeltaVR * s72 + 2 * kvroffvegfr1 * s64 - kVEGFR1NRP1on * s4 * s72 + kVEGFR1NRP1off * s66 - kvron * s1 * s72 - kvroffvegfr1 * s72 + kvroffvegfr1 * s107
    d/dt(s73) <- kNRP1VEGFR1on * s4 * s55 + kvron * s1 * s37 - kNRP1VEGFR1on * s4 * s73 - kNRP1VEGFR1off * s73 + kNRP1VEGFR1off * s88 - 2 * kdeltaVR * s73 + 2 * kvroffvegfr1 * s64 - kVEGFR1NRP1on * s4 * s73 + kVEGFR1NRP1off * s67 - kvron * s1 * s73 - kvroffvegfr1 * s73 + kvroffvegfr1 * s107
    d/dt(s74) <- 4 * kon_vegfr_complex_vegfr * s28 * s38 + kNRP1VEGFR1on * s4 * s66 + kNRP1VEGFR1on * s4 * s67 - kNRP1VEGFR1off * s74 - kNRP1VEGFR1off * s74 - kvroffvegfr1 * s74 - 2 * kdeltaVR * s74 + kVEGFR1NRP1on * s4 * s88 - kVEGFR1NRP1off * s74 - kvron * s1 * s74 + 4 * kvroffvegfr1 * s101 + kvroffvegfr1 * s114
    d/dt(s75) <- kvron * s1 * s41 - kvroff * s75 - kVEGFR2NRP1on * s4 * s75 + 2 * kVEGFR2NRP1on * s4 * s77 - kVEGFR2NRP1off * s75 + 2 * kVEGFR2NRP1off * s111 + kdephos_y1175_surface * s165 + kdephos_y1175_surface * s166
    d/dt(s76) <- kvron * s1 * s46 - kNRP1VEGFR1on * s4 * s76 - kvroff * s76 - kVEGFR2NRP1on * s4 * s76 + kVEGFR1NRP1on * s4 * s78 - kVEGFR1NRP1off * s76 + kNRP1VEGFR1off * s102 + kVEGFR2NRP1off * s112 + kdephos_y1175_surface * s178
    d/dt(s77) <- kvron * s1 * s47 - 2 * kvroff * s77 - 2 * kVEGFR2NRP1on * s4 * s77 + kVEGFR2NRP1off * s75 + kdephos_y1175_surface * s164
    d/dt(s78) <- kvron * s1 * s54 + kvron * s1 * s48 - kNRP1VEGFR1on * s4 * s78 - kvroff * s78 - kVEGFR2NRP1on * s4 * s78 + kVEGFR2NRP1off * s89 - kVEGFR1NRP1on * s4 * s78 + kVEGFR1NRP1off * s76 - kvroffvegfr1 * s78 + kNRP1VEGFR1off * s103 + kdephos_y1175_surface * s181
    d/dt(s79) <- kNRP1VEGFR2on * s3 * s40 + kVEGFR2NRP1on * s4 * s49 - kdeltaRR * s79 + koff_vegfr_vegfr * s82 - 2 * kNRP1VEGFR2off * s79 - kVEGFR2NRP1off * s79 - 2 * kpY1175 * s79 - kr2NRP1si * s79 + kdephos_y1175_surface * s110 + kr2NRP1is * s120
    d/dt(s80) <- kon_vegfr_complex_vegfr * s2 * s40 + kNRP1VEGFR2on * s3 * s43 + kon_vegfr_complex_vegfr * s3 * s43 - kdeltaRR * s80 + koff_vegfr_vegfr * s83 - kNRP1VEGFR1on * s4 * s80 + kNRP1VEGFR1off * s81 - kvroffvegfr1 * s80 - kNRP1VEGFR2off * s80 - kvroff * s80 + kdephos_y1175_surface * s138
    d/dt(s81) <- kon_vegfr_complex_vegfr * s27 * s40 + kNRP1VEGFR2on * s3 * s44 + kon_vegfr_complex_vegfr * s3 * s44 - kdeltaRR * s81 + kNRP1VEGFR1on * s4 * s80 - kNRP1VEGFR1off * s81 - kvroffvegfr1 * s81 - kNRP1VEGFR2off * s81 - kvroff * s81 + koff_vegfr_vegfr * s98 + kdephos_y1175_surface * s139
    d/dt(s82) <- kdeltaVR * s41 + kdeltaRR * s79 - koff_vegfr_vegfr * s82 - 2 * kvroff * s82 + kVEGFR2NRP1on * s4 * s60 - kVEGFR2NRP1off * s82 - 2 * kpY1175 * s82 - kr2NRP1si * s82 + kdephos_y1175_surface * s116 + kr2NRP1is * s121
    d/dt(s83) <- kdeltaVR * s42 + 2 * kdeltaVR * s46 + kdeltaRR * s80 - koff_vegfr_vegfr * s83 - kNRP1VEGFR1on * s4 * s83 - kvroffvegfr1 * s83 - 2 * kvroff * s83 + kVEGFR2NRP1on * s4 * s61 - kVEGFR2NRP1off * s83 + kNRP1VEGFR1off * s98 + kdephos_y1175_surface * s154
    d/dt(s84) <- 2 * kon_vegfr_complex_vegfr * s2 * s43 - kdeltaRR * s84 + koff_vegfr_vegfr * s87 - 2 * kNRP1VEGFR1on * s4 * s84 + kNRP1VEGFR1off * s85 - 4 * kvroffvegfr1 * s84
    d/dt(s85) <- 2 * kon_vegfr_complex_vegfr * s27 * s43 + 2 * kon_vegfr_complex_vegfr * s2 * s44 - kdeltaRR * s85 + 2 * kNRP1VEGFR1on * s4 * s84 - kNRP1VEGFR1on * s4 * s85 - kNRP1VEGFR1off * s85 + 2 * kNRP1VEGFR1off * s86 - 2 * kvroffvegfr1 * s85 - 2 * kvroffvegfr1 * s85 + koff_vegfr_vegfr * s100
    d/dt(s86) <- 2 * kon_vegfr_complex_vegfr * s27 * s44 - kdeltaRR * s86 + kNRP1VEGFR1on * s4 * s85 - 2 * kNRP1VEGFR1off * s86 - 4 * kvroffvegfr1 * s86 + koff_vegfr_vegfr * s101
    d/dt(s87) <- 2 * kdeltaVR * s45 + kdeltaRR * s84 - koff_vegfr_vegfr * s87 - 2 * kNRP1VEGFR1on * s4 * s87 - 4 * kvroffvegfr1 * s87 + kVEGFR2NRP1on * s4 * s63 - kVEGFR2NRP1off * s87 + kNRP1VEGFR1off * s100
    d/dt(s88) <- 2 * kvron * s1 * s38 + kNRP1VEGFR1on * s4 * s72 + kNRP1VEGFR1on * s4 * s73 - kNRP1VEGFR1off * s88 - kNRP1VEGFR1off * s88 - 2 * kdeltaVR * s88 - kVEGFR1NRP1on * s4 * s88 + kVEGFR1NRP1off * s74 - kvron * s1 * s88 - kvroffvegfr1 * s88 + 4 * kvroffvegfr1 * s99 + 2 * kvroffvegfr1 * s115
    d/dt(s89) <- kvron * s1 * s42 - kNRP1VEGFR1on * s4 * s89 + kVEGFR2NRP1on * s4 * s78 - kVEGFR2NRP1off * s89 - kVEGFR1NRP1on * s4 * s89 - kvroffvegfr1 * s89 + kNRP1VEGFR1off * s104 + kVEGFR1NRP1off * s112 + kdephos_y1175_surface * s184
    d/dt(s90) <- kvron * s1 * s45 - kNRP1VEGFR1on * s4 * s90 - kNRP1VEGFR1on * s4 * s90 - kVEGFR1NRP1on * s4 * s90 + 2 * kVEGFR1NRP1on * s4 * s91 - kVEGFR1NRP1off * s90 - kvroffvegfr1 * s90 + kNRP1VEGFR1off * s105 + kNRP1VEGFR1off * s106 + 2 * kVEGFR1NRP1off * s113
    d/dt(s91) <- kvron * s1 * s55 - 2 * kNRP1VEGFR1on * s4 * s91 - 2 * kVEGFR1NRP1on * s4 * s91 + kVEGFR1NRP1off * s90 - 2 * kvroffvegfr1 * s91 + kNRP1VEGFR1off * s107
    d/dt(s92) <- 2 * kpY1175 * s49 - kdeltaRR * s92 - kvroff * s92 - kvroff * s92 - kVEGFR2NRP1on * s4 * s92 - kpY1175 * s92 - kdephos_y1175_surface * s92 - kr2si * s92 + koff_vegfr_vegfr * s97 + kon_vegfr_complex_vegfr * s29 * s108 + kon_vegfr_complex_vegfr * s3 * s109 + kVEGFR2NRP1off * s110 + 2 * kdephos_y1175_surface * s117 + kr2is * s118
    d/dt(s93) <- kr2si * s49 - 2 * kpY1175 * s93 - kr2is * s93 - kdegi0noUB * s93 + kdephos_y1175_internalized * s118
    d/dt(s94) <- koffRasRaf * s59 - konRasRaf * s18 * s94 - kdpRaf * s94 - rateLaw16 * s94 * s175 + kdpPKCRaf * s190
    d/dt(s95) <- rateLaw19 * s20 * s59 + rateLaw19 * s20 * s94 - rateLaw20 * s59 * s95 - rateLaw20 * s94 * s95 - kdpMEK12_1 * s95 + kdpMEK12_2 * s123 + rateLaw21 * s20 * s189 + rateLaw21 * s20 * s190 - rateLaw22 * s95 * s189 - rateLaw22 * s95 * s190 + rateLaw23 * s20 * s187 + rateLaw23 * s20 * s188 - rateLaw24 * s95 * s187 - rateLaw24 * s95 * s188
    d/dt(s96) <- rateLaw20 * s20 * s59 - rateLaw19 * s59 * s96 - rateLaw19 * s94 * s96 + rateLaw20 * s20 * s94 - kdpMEK12_2 * s96 + kdpMEK12_1 * s123 - rateLaw21 * s96 * s189 - rateLaw21 * s96 * s190 + rateLaw22 * s20 * s189 + rateLaw22 * s20 * s190 - rateLaw23 * s96 * s187 - rateLaw23 * s96 * s188 + rateLaw24 * s20 * s187 + rateLaw24 * s20 * s188
    d/dt(s97) <- kdeltaRR * s92 + 2 * kpY1175 * s60 - koff_vegfr_vegfr * s97 - kvroff * s97 - kvroff * s97 - kVEGFR2NRP1on * s4 * s97 + kVEGFR2NRP1off * s116 - kpY1175 * s97 - kdephos_y1175_surface * s97 - kr2si * s97 + kdeltaVR * s134 + kdeltaVR * s135 + 2 * kdephos_y1175_surface * s128 + kr2is * s144
    d/dt(s98) <- kdeltaRR * s81 + kNRP1VEGFR1on * s4 * s83 + kdeltaVR * s65 + 2 * kdeltaVR * s68 + kVEGFR2NRP1on * s4 * s62 - koff_vegfr_vegfr * s98 - kNRP1VEGFR1off * s98 - kvroffvegfr1 * s98 - 2 * kvroff * s98 - kVEGFR2NRP1off * s98 + kdephos_y1175_surface * s155
    d/dt(s99) <- kdeltaRR * s70 + kNRP1VEGFR1on * s4 * s64 + 2 * kdeltaVR * s88 - koff_vegfr_vegfr * s99 - 2 * kNRP1VEGFR1off * s99 - 4 * kvroffvegfr1 * s99 - kVEGFR2NRP1on * s4 * s99 + kVEGFR2NRP1off * s101
    d/dt(s100) <- kdeltaRR * s85 + 2 * kNRP1VEGFR1on * s4 * s87 + 2 * kdeltaVR * s66 + 2 * kdeltaVR * s67 + kVEGFR2NRP1on * s4 * s64 - koff_vegfr_vegfr * s100 - kNRP1VEGFR1on * s4 * s100 - kNRP1VEGFR1off * s100 + 2 * kNRP1VEGFR1off * s101 - 2 * kvroffvegfr1 * s100 - 2 * kvroffvegfr1 * s100 - kVEGFR2NRP1off * s100
    d/dt(s101) <- kdeltaRR * s86 + 2 * kdeltaVR * s74 - koff_vegfr_vegfr * s101 + kNRP1VEGFR1on * s4 * s100 - 2 * kNRP1VEGFR1off * s101 - 4 * kvroffvegfr1 * s101 + kVEGFR2NRP1on * s4 * s99 - kVEGFR2NRP1off * s101
    d/dt(s102) <- kNRP1VEGFR1on * s4 * s76 + kvron * s1 * s68 - kNRP1VEGFR1off * s102 - kvroff * s102 - kVEGFR2NRP1on * s4 * s102 + kVEGFR1NRP1on * s4 * s103 - kVEGFR1NRP1off * s102 + kVEGFR2NRP1off * s129 + kdephos_y1175_surface * s179
    d/dt(s103) <- kNRP1VEGFR1on * s4 * s78 + kvron * s1 * s71 + kvron * s1 * s69 - kNRP1VEGFR1off * s103 - kvroff * s103 - kVEGFR2NRP1on * s4 * s103 + kVEGFR2NRP1off * s104 - kVEGFR1NRP1on * s4 * s103 + kVEGFR1NRP1off * s102 - kvroffvegfr1 * s103 + kdephos_y1175_surface * s182
    d/dt(s104) <- kNRP1VEGFR1on * s4 * s89 + kvron * s1 * s65 - kNRP1VEGFR1off * s104 + kVEGFR2NRP1on * s4 * s103 - kVEGFR2NRP1off * s104 - kVEGFR1NRP1on * s4 * s104 - kvroffvegfr1 * s104 + kVEGFR1NRP1off * s129 + kdephos_y1175_surface * s185
    d/dt(s105) <- kNRP1VEGFR1on * s4 * s90 + kvron * s1 * s66 - kNRP1VEGFR1on * s4 * s105 - kNRP1VEGFR1off * s105 + kNRP1VEGFR1off * s114 - kVEGFR1NRP1on * s4 * s105 + kVEGFR1NRP1on * s4 * s107 - kVEGFR1NRP1off * s105 - kvroffvegfr1 * s105 + kVEGFR1NRP1off * s130
    d/dt(s106) <- kNRP1VEGFR1on * s4 * s90 + kvron * s1 * s67 - kNRP1VEGFR1on * s4 * s106 - kNRP1VEGFR1off * s106 + kNRP1VEGFR1off * s114 - kVEGFR1NRP1on * s4 * s106 + kVEGFR1NRP1on * s4 * s107 - kVEGFR1NRP1off * s106 - kvroffvegfr1 * s106 + kVEGFR1NRP1off * s130
    d/dt(s107) <- 2 * kNRP1VEGFR1on * s4 * s91 + kvron * s1 * s72 + kvron * s1 * s73 - kNRP1VEGFR1on * s4 * s107 - kNRP1VEGFR1off * s107 + 2 * kNRP1VEGFR1off * s115 - kVEGFR1NRP1on * s4 * s107 - kVEGFR1NRP1on * s4 * s107 + kVEGFR1NRP1off * s105 + kVEGFR1NRP1off * s106 - kvroffvegfr1 * s107 - kvroffvegfr1 * s107
    d/dt(s108) <- kvroff * s92 - kon_vegfr_vegfr * s3 * s108 - 2 * (0.5 * kon_vegfr_vegfr * s108 * s108) - kon_vegfr_vegfr * s2 * s108 - kon_vegfr_vegfr * s27 * s108 - 2 * kNRP1VEGFR2on * s28 * s108 - kvron * s1 * s108 + kvroff * s109 - kon_vegfr_complex_vegfr * s29 * s108 - kon_vegfr_complex_vegfr * s108 * s109 + 2 * kvroff * s117 - 2 * kon_vegfr_complex_vegfr * s30 * s108 - 2 * kon_vegfr_complex_vegfr * s39 * s108 - kNRP1VEGFR2on * s40 * s108 + kNRP1VEGFR2off * s110 - kNRP1VEGFR2on * s43 * s108 - kNRP1VEGFR2on * s44 * s108 - kon_vegfr_complex_vegfr * s43 * s108 - kon_vegfr_complex_vegfr * s44 * s108 - kdephos_y1175_surface * s108 - ksingleR2si * s108 + koff_vegfr_vegfr * s124 + 2 * (koff_vegfr_vegfr * s125) + koff_vegfr_vegfr * s126 + koff_vegfr_vegfr * s127 + kNRP1VEGFR2off * s131 + 2 * kvroff * s132 + 2 * kvroff * s133 - kNRP1VEGFR2on * s108 * s131 + 2 * kNRP1VEGFR2off * s140 + kNRP1VEGFR2off * s138 + kNRP1VEGFR2off * s139 + kvroff * s138 + kvroff * s139 + ksingleR2is * s147
    d/dt(s109) <- kvroff * s92 + kvron * s1 * s108 - kvroff * s109 - kon_vegfr_complex_vegfr * s3 * s109 - kon_vegfr_complex_vegfr * s108 * s109 + 2 * kvroff * s117 - kon_vegfr_complex_vegfr * s2 * s109 - kon_vegfr_complex_vegfr * s27 * s109 - kVEGFR2NRP1on * s4 * s109 - kdephos_y1175_surface * s109 + kvroffvegfr1 * s132 + kvroffvegfr1 * s133 + kVEGFR2NRP1off * s131
    d/dt(s110) <- kVEGFR2NRP1on * s4 * s92 + 2 * kpY1175 * s79 - kdeltaRR * s110 + koff_vegfr_vegfr * s116 + kNRP1VEGFR2on * s40 * s108 - kNRP1VEGFR2off * s110 - kNRP1VEGFR2off * s110 - kVEGFR2NRP1off * s110 - kpY1175 * s110 - kdephos_y1175_surface * s110 - kr2NRP1si * s110 + kNRP1VEGFR2on * s3 * s131 + 2 * kdephos_y1175_surface * s140 + kr2NRP1is * s145
    d/dt(s111) <- kVEGFR2NRP1on * s4 * s75 - 2 * kVEGFR2NRP1off * s111 + kdephos_y1175_surface * s183
    d/dt(s112) <- kVEGFR2NRP1on * s4 * s76 + kVEGFR1NRP1on * s4 * s89 - kNRP1VEGFR1on * s4 * s112 - kVEGFR2NRP1off * s112 - kVEGFR1NRP1off * s112 + kNRP1VEGFR1off * s129 + kdephos_y1175_surface * s192
    d/dt(s113) <- kVEGFR1NRP1on * s4 * s90 - 2 * kNRP1VEGFR1on * s4 * s113 - 2 * kVEGFR1NRP1off * s113 + kNRP1VEGFR1off * s130
    d/dt(s114) <- kvron * s1 * s74 + kNRP1VEGFR1on * s4 * s105 + kNRP1VEGFR1on * s4 * s106 - kNRP1VEGFR1off * s114 - kNRP1VEGFR1off * s114 - kVEGFR1NRP1on * s4 * s114 + 2 * kVEGFR1NRP1on * s4 * s115 - kVEGFR1NRP1off * s114 - kvroffvegfr1 * s114 + 2 * kVEGFR1NRP1off * s141
    d/dt(s115) <- kvron * s1 * s88 + kNRP1VEGFR1on * s4 * s107 - 2 * kNRP1VEGFR1off * s115 - 2 * kVEGFR1NRP1on * s4 * s115 + kVEGFR1NRP1off * s114 - 2 * kvroffvegfr1 * s115
    d/dt(s116) <- 2 * kpY1175 * s82 + kdeltaRR * s110 - koff_vegfr_vegfr * s116 - kvroff * s116 - kvroff * s116 + kVEGFR2NRP1on * s4 * s97 - kVEGFR2NRP1off * s116 - kpY1175 * s116 - kdephos_y1175_surface * s116 - kr2NRP1si * s116 + kdeltaVR * s136 + kdeltaVR * s137 + 2 * kdephos_y1175_surface * s142 + kr2NRP1is * s146
    d/dt(s117) <- kpY1175 * s92 - kdeltaRR * s117 + kon_vegfr_complex_vegfr * s108 * s109 - 2 * kvroff * s117 - kVEGFR2NRP1on * s4 * s117 - 2 * kdephos_y1175_surface * s117 - kr2si * s117 + koff_vegfr_vegfr * s128 + kVEGFR2NRP1off * s140 + kr2is * s143
    d/dt(s118) <- 2 * kpY1175 * s93 + kr2si * s92 - kpY1175 * s118 - kdephos_y1175_internalized * s118 - kr2is * s118 - kdegi0 * s118 + 2 * kdephos_y1175_internalized * s143
    d/dt(s119) <- kr2si * s60 - 2 * kpY1175 * s119 - kr2is * s119 - kdegi0noUB * s119 + kdephos_y1175_internalized * s144
    d/dt(s120) <- kr2NRP1si * s79 - 2 * kpY1175 * s120 - kr2NRP1is * s120 - kdegr2NRP1i0noUB * s120 + kdephos_y1175_internalized * s145
    d/dt(s121) <- kr2NRP1si * s82 - 2 * kpY1175 * s121 - kr2NRP1is * s121 - kdegr2NRP1i0noUB * s121 + kdephos_y1175_internalized * s146
    d/dt(s122) <- rateLaw4 * s6 * s92 + rateLaw4 * s6 * s97 + rateLaw4 * s6 * s108 + rateLaw4 * s6 * s109 + rateLaw4 * s6 * s110 + rateLaw4 * s6 * s116 + rateLaw4 * s6 * s117 + rateLaw5 * s6 * s118 - kdpPLCgamma * s122 + rateLaw4 * s6 * s124 + rateLaw4 * s6 * s125 + rateLaw4 * s6 * s126 + rateLaw4 * s6 * s127 + rateLaw4 * s6 * s128 + rateLaw4 * s6 * s131 + rateLaw4 * s6 * s132 + rateLaw4 * s6 * s133 + rateLaw4 * s6 * s134 + rateLaw4 * s6 * s135 + rateLaw4 * s6 * s136 + rateLaw4 * s6 * s137 + rateLaw4 * s6 * s138 + rateLaw4 * s6 * s139 + rateLaw4 * s6 * s140 + rateLaw4 * s6 * s142 + rateLaw5 * s6 * s143 + rateLaw5 * s6 * s144 + rateLaw5 * s6 * s145 + rateLaw5 * s6 * s146 + rateLaw5 * s6 * s147 + rateLaw4 * s6 * s152 + rateLaw4 * s6 * s153 + rateLaw4 * s6 * s154 + rateLaw4 * s6 * s155 + rateLaw4 * s6 * s156 + rateLaw4 * s6 * s157 + rateLaw4 * s6 * s158 + rateLaw4 * s6 * s159 + rateLaw4 * s6 * s160 + rateLaw4 * s6 * s161 + rateLaw4 * s6 * s162 + rateLaw4 * s6 * s163 + rateLaw4 * s6 * s164 + rateLaw4 * s6 * s165 + rateLaw4 * s6 * s166 + rateLaw4 * s6 * s167 + rateLaw4 * s6 * s168 + rateLaw5 * s6 * s169 + rateLaw5 * s6 * s170 + rateLaw5 * s6 * s171 + rateLaw5 * s6 * s172 + rateLaw5 * s6 * s173 + rateLaw4 * s6 * s177 + rateLaw4 * s6 * s178 + rateLaw4 * s6 * s179 + rateLaw4 * s6 * s180 + rateLaw4 * s6 * s181 + rateLaw4 * s6 * s182 + rateLaw4 * s6 * s183 + rateLaw4 * s6 * s184 + rateLaw4 * s6 * s185 + rateLaw4 * s6 * s191 + rateLaw4 * s6 * s192 + rateLaw4 * s6 * s193
    d/dt(s123) <- rateLaw19 * s59 * s96 + rateLaw19 * s94 * s96 + rateLaw20 * s59 * s95 + rateLaw20 * s94 * s95 - kdpMEK12_1 * s123 - kdpMEK12_2 * s123 + rateLaw21 * s96 * s189 + rateLaw21 * s96 * s190 + rateLaw22 * s95 * s189 + rateLaw22 * s95 * s190 + rateLaw23 * s96 * s187 + rateLaw23 * s96 * s188 + rateLaw24 * s95 * s187 + rateLaw24 * s95 * s188
    d/dt(s124) <- kon_vegfr_vegfr * s3 * s108 - koff_vegfr_vegfr * s124 - 2 * kNRP1VEGFR2on * s28 * s124 - 2 * kNRP1VEGFR2on * s28 * s124 + kNRP1VEGFR2off * s136 + kNRP1VEGFR2off * s137 - kvron * s1 * s124 - kvron * s1 * s124 + kvroff * s134 + kvroff * s135 - kdephos_y1175_surface * s124 + 2 * kdephos_y1175_surface * s125 - ksingleR2si * s124 + ksingleR2is * s172
    d/dt(s125) <- 0.5 * kon_vegfr_vegfr * s108 * s108 - koff_vegfr_vegfr * s125 - 4 * kNRP1VEGFR2on * s28 * s125 - 2 * kvron * s1 * s125 - 2 * kdephos_y1175_surface * s125 - ksingleR2si * s125 + kNRP1VEGFR2off * s156 + kvroff * s161 + ksingleR2is * s173
    d/dt(s126) <- kon_vegfr_vegfr * s2 * s108 - koff_vegfr_vegfr * s126 - kNRP1VEGFR1on * s4 * s126 + kNRP1VEGFR1off * s127 - 2 * kNRP1VEGFR2on * s28 * s126 - 2 * kon_vegfr_complex_vegfr * s28 * s126 - kvron * s1 * s126 - kvron * s1 * s126 - kdephos_y1175_surface * s126 + kNRP1VEGFR2off * s157 + kvroffvegfr1 * s159 + kvroff * s162 + kvroffvegfr1 * s167
    d/dt(s127) <- kon_vegfr_vegfr * s27 * s108 - koff_vegfr_vegfr * s127 + kNRP1VEGFR1on * s4 * s126 - kNRP1VEGFR1off * s127 - 2 * kNRP1VEGFR2on * s28 * s127 - 2 * kon_vegfr_complex_vegfr * s28 * s127 - kvron * s1 * s127 - kvron * s1 * s127 - kdephos_y1175_surface * s127 + kNRP1VEGFR2off * s158 + kvroffvegfr1 * s160 + kvroff * s163 + kvroffvegfr1 * s168
    d/dt(s128) <- kdeltaRR * s117 + kpY1175 * s97 - koff_vegfr_vegfr * s128 - 2 * kvroff * s128 - kVEGFR2NRP1on * s4 * s128 + kVEGFR2NRP1off * s142 - 2 * kdephos_y1175_surface * s128 - kr2si * s128 + kdeltaVR * s161 + kr2is * s169
    d/dt(s129) <- kNRP1VEGFR1on * s4 * s112 + kVEGFR2NRP1on * s4 * s102 + kVEGFR1NRP1on * s4 * s104 - kNRP1VEGFR1off * s129 - kVEGFR2NRP1off * s129 - kVEGFR1NRP1off * s129 + kdephos_y1175_surface * s193
    d/dt(s130) <- 2 * kNRP1VEGFR1on * s4 * s113 + kVEGFR1NRP1on * s4 * s105 + kVEGFR1NRP1on * s4 * s106 - kNRP1VEGFR1on * s4 * s130 - kNRP1VEGFR1off * s130 + 2 * kNRP1VEGFR1off * s141 - kVEGFR1NRP1off * s130 - kVEGFR1NRP1off * s130
    d/dt(s131) <- 2 * kNRP1VEGFR2on * s28 * s108 + kNRP1VEGFR2off * s110 + kVEGFR2NRP1on * s4 * s109 - kNRP1VEGFR2off * s131 - kNRP1VEGFR2on * s3 * s131 - kNRP1VEGFR2on * s108 * s131 + 2 * kNRP1VEGFR2off * s140 - kon_vegfr_complex_vegfr * s2 * s131 - kon_vegfr_complex_vegfr * s27 * s131 + kvroffvegfr1 * s138 + kvroffvegfr1 * s139 - kVEGFR2NRP1off * s131 - kdephos_y1175_surface * s131
    d/dt(s132) <- kon_vegfr_complex_vegfr * s2 * s109 + 2 * kon_vegfr_complex_vegfr * s30 * s108 - kdeltaRR * s132 - kNRP1VEGFR1on * s4 * s132 + kNRP1VEGFR1off * s133 - kvroffvegfr1 * s132 - 2 * kvroff * s132 - kdephos_y1175_surface * s132 + koff_vegfr_vegfr * s152
    d/dt(s133) <- kon_vegfr_complex_vegfr * s27 * s109 + 2 * kon_vegfr_complex_vegfr * s39 * s108 - kdeltaRR * s133 + kNRP1VEGFR1on * s4 * s132 - kNRP1VEGFR1off * s133 - kvroffvegfr1 * s133 - 2 * kvroff * s133 - kdephos_y1175_surface * s133 + koff_vegfr_vegfr * s153
    d/dt(s134) <- kvroff * s97 + kvron * s1 * s124 - kvron * s1 * s134 - kvroff * s134 - kdeltaVR * s134 - kVEGFR2NRP1on * s4 * s134 + kVEGFR2NRP1off * s136 - kdephos_y1175_surface * s134 + kvroff * s164 + kdephos_y1175_surface * s161
    d/dt(s135) <- kvroff * s97 + kvron * s1 * s124 - kvron * s1 * s135 - kvroff * s135 - kdeltaVR * s135 - kVEGFR2NRP1on * s4 * s135 + kVEGFR2NRP1off * s137 - kdephos_y1175_surface * s135 + kvroff * s164 + kdephos_y1175_surface * s161
    d/dt(s136) <- kvroff * s116 + 2 * kNRP1VEGFR2on * s28 * s124 - kNRP1VEGFR2off * s136 - kvron * s1 * s136 - kdeltaVR * s136 + kVEGFR2NRP1on * s4 * s134 - kVEGFR2NRP1off * s136 - kdephos_y1175_surface * s136 + kvroff * s165 + kdephos_y1175_surface * s156
    d/dt(s137) <- kvroff * s116 + 2 * kNRP1VEGFR2on * s28 * s124 - kNRP1VEGFR2off * s137 - kvron * s1 * s137 - kdeltaVR * s137 + kVEGFR2NRP1on * s4 * s135 - kVEGFR2NRP1off * s137 - kdephos_y1175_surface * s137 + kvroff * s166 + kdephos_y1175_surface * s156
    d/dt(s138) <- kNRP1VEGFR2on * s43 * s108 + kon_vegfr_complex_vegfr * s43 * s108 - kdeltaRR * s138 - kNRP1VEGFR1on * s4 * s138 + kNRP1VEGFR1off * s139 + kon_vegfr_complex_vegfr * s2 * s131 - kvroffvegfr1 * s138 - kNRP1VEGFR2off * s138 - kvroff * s138 - kdephos_y1175_surface * s138 + koff_vegfr_vegfr * s154
    d/dt(s139) <- kNRP1VEGFR2on * s44 * s108 + kon_vegfr_complex_vegfr * s44 * s108 - kdeltaRR * s139 + kNRP1VEGFR1on * s4 * s138 - kNRP1VEGFR1off * s139 + kon_vegfr_complex_vegfr * s27 * s131 - kvroffvegfr1 * s139 - kNRP1VEGFR2off * s139 - kvroff * s139 - kdephos_y1175_surface * s139 + koff_vegfr_vegfr * s155
    d/dt(s140) <- kVEGFR2NRP1on * s4 * s117 + kpY1175 * s110 - kdeltaRR * s140 + koff_vegfr_vegfr * s142 + kNRP1VEGFR2on * s108 * s131 - 2 * kNRP1VEGFR2off * s140 - kVEGFR2NRP1off * s140 - 2 * kdephos_y1175_surface * s140 - kr2NRP1si * s140 + kr2NRP1is * s170
    d/dt(s141) <- kVEGFR1NRP1on * s4 * s114 + kNRP1VEGFR1on * s4 * s130 - 2 * kNRP1VEGFR1off * s141 - 2 * kVEGFR1NRP1off * s141
    d/dt(s142) <- kpY1175 * s116 + kdeltaRR * s140 - koff_vegfr_vegfr * s142 - 2 * kvroff * s142 + kVEGFR2NRP1on * s4 * s128 - kVEGFR2NRP1off * s142 - 2 * kdephos_y1175_surface * s142 - kr2NRP1si * s142 + kdeltaVR * s156 + kr2NRP1is * s171
    d/dt(s143) <- kpY1175 * s118 + kr2si * s117 - 2 * kdephos_y1175_internalized * s143 - kr2is * s143 - kdegi0 * s143
    d/dt(s144) <- 2 * kpY1175 * s119 + kr2si * s97 - kpY1175 * s144 - kdephos_y1175_internalized * s144 - kr2is * s144 - kdegi0 * s144 + 2 * kdephos_y1175_internalized * s169
    d/dt(s145) <- 2 * kpY1175 * s120 + kr2NRP1si * s110 - kpY1175 * s145 - kdephos_y1175_internalized * s145 - kr2NRP1is * s145 - kdegr2NRP1i0 * s145 + 2 * kdephos_y1175_internalized * s170
    d/dt(s146) <- 2 * kpY1175 * s121 + kr2NRP1si * s116 - kpY1175 * s146 - kdephos_y1175_internalized * s146 - kr2NRP1is * s146 - kdegr2NRP1i0 * s146 + 2 * kdephos_y1175_internalized * s171
    d/dt(s147) <- ksingleR2si * s108 - kdephos_y1175_internalized * s147 - ksingleR2is * s147 - kdegi0noUB * s147
    d/dt(s148) <- rateLaw6 * s5 * s122 - kdeg_ip3 * s148
    d/dt(s149) <- rateLaw7 * s5 * s122 - kdeg_DAG * s149 - konDAGPKC * s11 * s149 - konDAGPKC * s32 * s149 + koffDAGPKC * s174 + koffDAGPKC * s175
    d/dt(s150) <- rateLaw25 * s21 * s123 - kdpERK12_1 * s150
    d/dt(s151) <- rateLaw26 * s22 * s123 - kdpERK12_2 * s151
    d/dt(s152) <- kdeltaRR * s132 - koff_vegfr_vegfr * s152 - kNRP1VEGFR1on * s4 * s152 + kNRP1VEGFR1off * s153 + kdeltaVR * s162 - kvroffvegfr1 * s152 + 2 * kdeltaVR * s167 - 2 * kvroff * s152 - kVEGFR2NRP1on * s4 * s152 + kVEGFR2NRP1off * s154 - kdephos_y1175_surface * s152
    d/dt(s153) <- kdeltaRR * s133 - koff_vegfr_vegfr * s153 + kNRP1VEGFR1on * s4 * s152 - kNRP1VEGFR1off * s153 + kdeltaVR * s163 - kvroffvegfr1 * s153 + 2 * kdeltaVR * s168 - 2 * kvroff * s153 - kVEGFR2NRP1on * s4 * s153 + kVEGFR2NRP1off * s155 - kdephos_y1175_surface * s153
    d/dt(s154) <- kdeltaRR * s138 - koff_vegfr_vegfr * s154 - kNRP1VEGFR1on * s4 * s154 + kNRP1VEGFR1off * s155 + kdeltaVR * s157 - kvroffvegfr1 * s154 + 2 * kdeltaVR * s159 - 2 * kvroff * s154 + kVEGFR2NRP1on * s4 * s152 - kVEGFR2NRP1off * s154 - kdephos_y1175_surface * s154
    d/dt(s155) <- kdeltaRR * s139 - koff_vegfr_vegfr * s155 + kNRP1VEGFR1on * s4 * s154 - kNRP1VEGFR1off * s155 + kdeltaVR * s158 - kvroffvegfr1 * s155 + 2 * kdeltaVR * s160 - 2 * kvroff * s155 + kVEGFR2NRP1on * s4 * s153 - kVEGFR2NRP1off * s155 - kdephos_y1175_surface * s155
    d/dt(s156) <- 4 * kNRP1VEGFR2on * s28 * s125 + 2 * kvroff * s142 - kNRP1VEGFR2off * s156 - kvron * s1 * s156 - kdeltaVR * s156 + kVEGFR2NRP1on * s4 * s161 - kVEGFR2NRP1off * s156 - kdephos_y1175_surface * s156 - kdephos_y1175_surface * s156 + kvroff * s177
    d/dt(s157) <- 2 * kNRP1VEGFR2on * s28 * s126 - kNRP1VEGFR1on * s4 * s157 + kNRP1VEGFR1off * s158 - kNRP1VEGFR2off * s157 - kdeltaVR * s157 + kvroffvegfr1 * s154 + kVEGFR2NRP1on * s4 * s162 - kVEGFR2NRP1off * s157 - kvron * s1 * s157 - kdephos_y1175_surface * s157 + kvroffvegfr1 * s184
    d/dt(s158) <- 2 * kNRP1VEGFR2on * s28 * s127 + kNRP1VEGFR1on * s4 * s157 - kNRP1VEGFR1off * s158 - kNRP1VEGFR2off * s158 - kdeltaVR * s158 + kvroffvegfr1 * s155 + kVEGFR2NRP1on * s4 * s163 - kVEGFR2NRP1off * s158 - kvron * s1 * s158 - kdephos_y1175_surface * s158 + kvroffvegfr1 * s185
    d/dt(s159) <- 2 * kon_vegfr_complex_vegfr * s28 * s126 - kNRP1VEGFR1on * s4 * s159 + kNRP1VEGFR1off * s160 - kvroffvegfr1 * s159 - kvron * s1 * s159 - 2 * kdeltaVR * s159 + 2 * kvroff * s154 + kVEGFR1NRP1on * s4 * s167 - kVEGFR1NRP1off * s159 - kdephos_y1175_surface * s159 + kvroff * s178
    d/dt(s160) <- 2 * kon_vegfr_complex_vegfr * s28 * s127 + kNRP1VEGFR1on * s4 * s159 - kNRP1VEGFR1off * s160 - kvroffvegfr1 * s160 - kvron * s1 * s160 - 2 * kdeltaVR * s160 + 2 * kvroff * s155 + kVEGFR1NRP1on * s4 * s168 - kVEGFR1NRP1off * s160 - kdephos_y1175_surface * s160 + kvroff * s179
    d/dt(s161) <- 2 * kvron * s1 * s125 + 2 * kvroff * s128 - kvron * s1 * s161 - kvroff * s161 - kdeltaVR * s161 - kVEGFR2NRP1on * s4 * s161 + kVEGFR2NRP1off * s156 - kdephos_y1175_surface * s161 - kdephos_y1175_surface * s161 + 2 * kvroff * s180
    d/dt(s162) <- kvron * s1 * s126 - kNRP1VEGFR1on * s4 * s162 + kNRP1VEGFR1off * s163 - kvroff * s162 - kdeltaVR * s162 + kvroffvegfr1 * s152 - kVEGFR2NRP1on * s4 * s162 + kVEGFR2NRP1off * s157 - kvron * s1 * s162 - kdephos_y1175_surface * s162 + kvroffvegfr1 * s181
    d/dt(s163) <- kvron * s1 * s127 + kNRP1VEGFR1on * s4 * s162 - kNRP1VEGFR1off * s163 - kvroff * s163 - kdeltaVR * s163 + kvroffvegfr1 * s153 - kVEGFR2NRP1on * s4 * s163 + kVEGFR2NRP1off * s158 - kvron * s1 * s163 - kdephos_y1175_surface * s163 + kvroffvegfr1 * s182
    d/dt(s164) <- kvron * s1 * s134 + kvron * s1 * s135 - kvroff * s164 - kvroff * s164 - kVEGFR2NRP1on * s4 * s164 - kVEGFR2NRP1on * s4 * s164 + kVEGFR2NRP1off * s165 + kVEGFR2NRP1off * s166 - kdephos_y1175_surface * s164 + 2 * kdephos_y1175_surface * s180
    d/dt(s165) <- kvron * s1 * s136 - kvroff * s165 + kVEGFR2NRP1on * s4 * s164 - kVEGFR2NRP1on * s4 * s165 - kVEGFR2NRP1off * s165 - kdephos_y1175_surface * s165 + kVEGFR2NRP1off * s183 + kdephos_y1175_surface * s177
    d/dt(s166) <- kvron * s1 * s137 - kvroff * s166 + kVEGFR2NRP1on * s4 * s164 - kVEGFR2NRP1on * s4 * s166 - kVEGFR2NRP1off * s166 - kdephos_y1175_surface * s166 + kVEGFR2NRP1off * s183 + kdephos_y1175_surface * s177
    d/dt(s167) <- kvron * s1 * s126 - kNRP1VEGFR1on * s4 * s167 + kNRP1VEGFR1off * s168 - kvron * s1 * s167 - 2 * kdeltaVR * s167 + 2 * kvroff * s152 - kVEGFR1NRP1on * s4 * s167 + kVEGFR1NRP1off * s159 - kvroffvegfr1 * s167 - kdephos_y1175_surface * s167 + kvroff * s181
    d/dt(s168) <- kvron * s1 * s127 + kNRP1VEGFR1on * s4 * s167 - kNRP1VEGFR1off * s168 - kvron * s1 * s168 - 2 * kdeltaVR * s168 + 2 * kvroff * s153 - kVEGFR1NRP1on * s4 * s168 + kVEGFR1NRP1off * s160 - kvroffvegfr1 * s168 - kdephos_y1175_surface * s168 + kvroff * s182
    d/dt(s169) <- kpY1175 * s144 + kr2si * s128 - 2 * kdephos_y1175_internalized * s169 - kr2is * s169 - kdegi0 * s169
    d/dt(s170) <- kpY1175 * s145 + kr2NRP1si * s140 - 2 * kdephos_y1175_internalized * s170 - kr2NRP1is * s170 - kdegr2NRP1i0 * s170
    d/dt(s171) <- kpY1175 * s146 + kr2NRP1si * s142 - 2 * kdephos_y1175_internalized * s171 - kr2NRP1is * s171 - kdegr2NRP1i0 * s171
    d/dt(s172) <- ksingleR2si * s124 - kdephos_y1175_internalized * s172 + 2 * kdephos_y1175_internalized * s173 - ksingleR2is * s172 - kdegi0noUB * s172
    d/dt(s173) <- ksingleR2si * s125 - 2 * kdephos_y1175_internalized * s173 - ksingleR2is * s173 - kdegi0noUB * s173
    d/dt(s174) <- konDAGPKC * s11 * s149 - konCaPKC * s8 * s174 + koffCaPKC * s175 - koffDAGPKC * s174
    d/dt(s175) <- konDAGPKC * s32 * s149 + konCaPKC * s8 * s174 - koffCaPKC * s175 - koffDAGPKC * s175
    d/dt(s176) <- rateLaw15 * s14 * s151 - konCIB1SphK1 * s58 * s176 - kdpSK1 * s176 + koffCIB1SphK1 * s186
    d/dt(s177) <- kvron * s1 * s156 - kvroff * s177 - kVEGFR2NRP1on * s4 * s177 + 2 * kVEGFR2NRP1on * s4 * s180 - kVEGFR2NRP1off * s177 - kdephos_y1175_surface * s177 - kdephos_y1175_surface * s177 + 2 * kVEGFR2NRP1off * s191
    d/dt(s178) <- kvron * s1 * s159 - kNRP1VEGFR1on * s4 * s178 + kNRP1VEGFR1off * s179 - kvroff * s178 - kVEGFR2NRP1on * s4 * s178 + kVEGFR1NRP1on * s4 * s181 - kVEGFR1NRP1off * s178 - kdephos_y1175_surface * s178 + kVEGFR2NRP1off * s192
    d/dt(s179) <- kvron * s1 * s160 + kNRP1VEGFR1on * s4 * s178 - kNRP1VEGFR1off * s179 - kvroff * s179 - kVEGFR2NRP1on * s4 * s179 + kVEGFR1NRP1on * s4 * s182 - kVEGFR1NRP1off * s179 - kdephos_y1175_surface * s179 + kVEGFR2NRP1off * s193
    d/dt(s180) <- kvron * s1 * s161 - 2 * kvroff * s180 - 2 * kVEGFR2NRP1on * s4 * s180 + kVEGFR2NRP1off * s177 - 2 * kdephos_y1175_surface * s180
    d/dt(s181) <- kvron * s1 * s167 + kvron * s1 * s162 - kNRP1VEGFR1on * s4 * s181 + kNRP1VEGFR1off * s182 - kvroff * s181 - kVEGFR2NRP1on * s4 * s181 + kVEGFR2NRP1off * s184 - kVEGFR1NRP1on * s4 * s181 + kVEGFR1NRP1off * s178 - kvroffvegfr1 * s181 - kdephos_y1175_surface * s181
    d/dt(s182) <- kvron * s1 * s168 + kvron * s1 * s163 + kNRP1VEGFR1on * s4 * s181 - kNRP1VEGFR1off * s182 - kvroff * s182 - kVEGFR2NRP1on * s4 * s182 + kVEGFR2NRP1off * s185 - kVEGFR1NRP1on * s4 * s182 + kVEGFR1NRP1off * s179 - kvroffvegfr1 * s182 - kdephos_y1175_surface * s182
    d/dt(s183) <- kVEGFR2NRP1on * s4 * s165 + kVEGFR2NRP1on * s4 * s166 - kVEGFR2NRP1off * s183 - kVEGFR2NRP1off * s183 - kdephos_y1175_surface * s183 + 2 * kdephos_y1175_surface * s191
    d/dt(s184) <- kvron * s1 * s157 - kNRP1VEGFR1on * s4 * s184 + kNRP1VEGFR1off * s185 + kVEGFR2NRP1on * s4 * s181 - kVEGFR2NRP1off * s184 - kVEGFR1NRP1on * s4 * s184 - kvroffvegfr1 * s184 - kdephos_y1175_surface * s184 + kVEGFR1NRP1off * s192
    d/dt(s185) <- kvron * s1 * s158 + kNRP1VEGFR1on * s4 * s184 - kNRP1VEGFR1off * s185 + kVEGFR2NRP1on * s4 * s182 - kVEGFR2NRP1off * s185 - kVEGFR1NRP1on * s4 * s185 - kvroffvegfr1 * s185 - kdephos_y1175_surface * s185 + kVEGFR1NRP1off * s193
    d/dt(s186) <- konCIB1SphK1 * s58 * s176 - koff1CaCIB1 * s186 - koff2CaCIB1 * s186 - koffCIB1SphK1 * s186 - ktSK1 * s186 - kdpSK1 * s186 + kon1CaCIB1 * s8 * s194 + kon2CaCIB1 * s8 * s195 + rateLaw15 * s151 * s197 + ktoffSK1 * s196
    d/dt(s187) <- rateLaw16 * s19 * s175 - kdpPKCRaf * s187 - konRasRaf * s18 * s187 + koffRasRaf * s188 + kdpRaf * s190
    d/dt(s188) <- rateLaw16 * s35 * s175 - kdpPKCRaf * s188 + konRasRaf * s18 * s187 - koffRasRaf * s188 - kpRaf * s188 + kdpRaf * s189
    d/dt(s189) <- rateLaw16 * s59 * s175 - kdpPKCRaf * s189 + konRasRaf * s18 * s190 - koffRasRaf * s189 + kpRaf * s188 - kdpRaf * s189
    d/dt(s190) <- rateLaw16 * s94 * s175 - kdpPKCRaf * s190 - konRasRaf * s18 * s190 + koffRasRaf * s189 - kdpRaf * s190
    d/dt(s191) <- kVEGFR2NRP1on * s4 * s177 - 2 * kVEGFR2NRP1off * s191 - 2 * kdephos_y1175_surface * s191
    d/dt(s192) <- kVEGFR2NRP1on * s4 * s178 + kVEGFR1NRP1on * s4 * s184 - kNRP1VEGFR1on * s4 * s192 + kNRP1VEGFR1off * s193 - kVEGFR2NRP1off * s192 - kVEGFR1NRP1off * s192 - kdephos_y1175_surface * s192
    d/dt(s193) <- kVEGFR2NRP1on * s4 * s179 + kVEGFR1NRP1on * s4 * s185 + kNRP1VEGFR1on * s4 * s192 - kNRP1VEGFR1off * s193 - kVEGFR2NRP1off * s193 - kVEGFR1NRP1off * s193 - kdephos_y1175_surface * s193
    d/dt(s194) <- koff1CaCIB1 * s186 - kon1CaCIB1 * s8 * s194 - koff2CaCIB1 * s194 - kdpSK1 * s194 + kon2CaCIB1 * s8 * s198 + rateLaw15 * s151 * s200
    d/dt(s195) <- koff2CaCIB1 * s186 - koff1CaCIB1 * s195 - kon2CaCIB1 * s8 * s195 - kdpSK1 * s195 + kon1CaCIB1 * s8 * s198 + rateLaw15 * s151 * s202
    d/dt(s196) <- ktSK1 * s186 - koff1CaCIB1 * s196 - koff2CaCIB1 * s196 - ktoffSK1 * s196 - kdpSK1 * s196 + kon1CaCIB1 * s8 * s199 + kon2CaCIB1 * s8 * s201 + rateLaw15 * s151 * s203
    d/dt(s197) <- kdpSK1 * s186 - koff1CaCIB1 * s197 - koff2CaCIB1 * s197 - rateLaw15 * s151 * s197 - ktSK1 * s197 + kon1CaCIB1 * s8 * s200 + kon2CaCIB1 * s8 * s202 + ktoffSK1 * s203
    d/dt(s198) <- koff1CaCIB1 * s195 + koff2CaCIB1 * s194 - kon1CaCIB1 * s8 * s198 - kon2CaCIB1 * s8 * s198 - kdpSK1 * s198 + rateLaw15 * s151 * s205 + koffSK1 * s204
    d/dt(s199) <- koff1CaCIB1 * s196 - kon1CaCIB1 * s8 * s199 - koff2CaCIB1 * s199 - kdpSK1 * s199 + kon2CaCIB1 * s8 * s204 + rateLaw15 * s151 * s206
    d/dt(s200) <- koff1CaCIB1 * s197 + kdpSK1 * s194 - kon1CaCIB1 * s8 * s200 - koff2CaCIB1 * s200 - rateLaw15 * s151 * s200 + kon2CaCIB1 * s8 * s205
    d/dt(s201) <- koff2CaCIB1 * s196 - koff1CaCIB1 * s201 - kon2CaCIB1 * s8 * s201 - kdpSK1 * s201 + kon1CaCIB1 * s8 * s204 + rateLaw15 * s151 * s207
    d/dt(s202) <- koff2CaCIB1 * s197 + kdpSK1 * s195 - koff1CaCIB1 * s202 - kon2CaCIB1 * s8 * s202 - rateLaw15 * s151 * s202 + kon1CaCIB1 * s8 * s205
    d/dt(s203) <- ktSK1 * s197 + kdpSK1 * s196 - koff1CaCIB1 * s203 - koff2CaCIB1 * s203 - rateLaw15 * s151 * s203 - ktoffSK1 * s203 + kon1CaCIB1 * s8 * s206 + kon2CaCIB1 * s8 * s207
    d/dt(s204) <- koff1CaCIB1 * s201 + koff2CaCIB1 * s199 - kon1CaCIB1 * s8 * s204 - kon2CaCIB1 * s8 * s204 - koffSK1 * s204 - kdpSK1 * s204 + rateLaw15 * s151 * s208
    d/dt(s205) <- koff1CaCIB1 * s202 + koff2CaCIB1 * s200 + kdpSK1 * s198 - kon1CaCIB1 * s8 * s205 - kon2CaCIB1 * s8 * s205 - rateLaw15 * s151 * s205 + koffSK1 * s208
    d/dt(s206) <- koff1CaCIB1 * s203 + kdpSK1 * s199 - kon1CaCIB1 * s8 * s206 - koff2CaCIB1 * s206 - rateLaw15 * s151 * s206 + kon2CaCIB1 * s8 * s208
    d/dt(s207) <- koff2CaCIB1 * s203 + kdpSK1 * s201 - koff1CaCIB1 * s207 - kon2CaCIB1 * s8 * s207 - rateLaw15 * s151 * s207 + kon1CaCIB1 * s8 * s208
    d/dt(s208) <- koff1CaCIB1 * s207 + koff2CaCIB1 * s206 + kdpSK1 * s204 - kon1CaCIB1 * s8 * s208 - kon2CaCIB1 * s8 * s208 - rateLaw15 * s151 * s208 - koffSK1 * s208
    # Model outputs
    vegfr2_total <- s3 + 2 * s24 + s25 + s29 + s31 + s36 + s40 + 2 * s41 + s42 + s46 + 2 * s47 + s48 + 2 * s49 + s50 + s51 + s54 + 2 * s57 + 2 * s60 + s61 + s62 + s65 + s68 + s69 + s71 + 2 * s75 + s76 + 2 * s77 + s78 + 2 * s79 + s80 + s81 + 2 * s82 + s83 + s89 + 2 * s92 + 2 * s93 + 2 * s97 + s98 + s102 + s103 + s104 + s108 + s109 + 2 * s110 + 2 * s111 + s112 + 2 * s116 + 2 * s117 + 2 * s118 + 2 * s119 + 2 * s120 + 2 * s121 + 2 * s124 + 2 * s125 + s126 + s127 + 2 * s128 + s129 + s131 + s132 + s133 + 2 * s134 + 2 * s135 + 2 * s136 + 2 * s137 + s138 + s139 + 2 * s140 + 2 * s142 + 2 * s143 + 2 * s144 + 2 * s145 + 2 * s146 + s147 + s152 + s153 + s154 + s155 + 2 * s156 + s157 + s158 + s159 + s160 + 2 * s161 + s162 + s163 + 2 * s164 + 2 * s165 + 2 * s166 + s167 + s168 + 2 * s169 + 2 * s170 + 2 * s171 + 2 * s172 + 2 * s173 + 2 * s177 + s178 + s179 + 2 * s180 + s181 + s182 + 2 * s183 + s184 + s185 + 2 * s191 + s192 + s193
    vegfr2_surface <- s3 + 2 * s24 + s25 + s29 + s36 + s40 + 2 * s41 + s42 + s46 + 2 * s47 + s48 + 2 * s49 + s50 + s51 + s54 + 2 * s60 + s61 + s62 + s65 + s68 + s69 + s71 + 2 * s75 + s76 + 2 * s77 + s78 + 2 * s79 + s80 + s81 + 2 * s82 + s83 + s89 + 2 * s92 + 2 * s97 + s98 + s102 + s103 + s104 + s108 + s109 + 2 * s110 + 2 * s111 + s112 + 2 * s116 + 2 * s117 + 2 * s124 + 2 * s125 + s126 + s127 + 2 * s128 + s129 + s131 + s132 + s133 + 2 * s134 + 2 * s135 + 2 * s136 + 2 * s137 + s138 + s139 + 2 * s140 + 2 * s142 + s152 + s153 + s154 + s155 + 2 * s156 + s157 + s158 + s159 + s160 + 2 * s161 + s162 + s163 + 2 * s164 + 2 * s165 + 2 * s166 + s167 + s168 + 2 * s177 + s178 + s179 + 2 * s180 + s181 + s182 + 2 * s183 + s184 + s185 + 2 * s191 + s192 + s193
    pvegfr2 <- s92 + s97 + s108 + s109 + s110 + s116 + 2 * s117 + s118 + s124 + 2 * s125 + s126 + s127 + 2 * s128 + s131 + s132 + s133 + s134 + s135 + s136 + s137 + s138 + s139 + 2 * s140 + 2 * s142 + 2 * s143 + s144 + s145 + s146 + s147 + s152 + s153 + s154 + s155 + 2 * s156 + s157 + s158 + s159 + s160 + 2 * s161 + s162 + s163 + s164 + s165 + s166 + s167 + s168 + 2 * s169 + 2 * s170 + 2 * s171 + s172 + 2 * s173 + 2 * s177 + s178 + s179 + 2 * s180 + s181 + s182 + s183 + s184 + s185 + 2 * s191 + s192 + s193
    pvegfr2_surface <- s92 + s97 + s108 + s109 + s110 + s116 + 2 * s117 + s124 + 2 * s125 + s126 + s127 + 2 * s128 + s131 + s132 + s133 + s134 + s135 + s136 + s137 + s138 + s139 + 2 * s140 + 2 * s142 + s152 + s153 + s154 + s155 + 2 * s156 + s157 + s158 + s159 + s160 + 2 * s161 + s162 + s163 + s164 + s165 + s166 + s167 + s168 + 2 * s177 + s178 + s179 + 2 * s180 + s181 + s182 + s183 + s184 + s185 + 2 * s191 + s192 + s193
    pvegfr2_endosome <- s118 + 2 * s143 + s144 + s145 + s146 + s147 + 2 * s169 + 2 * s170 + 2 * s171 + s172 + 2 * s173
    pplcg <- 0 + s122
    pkc_active <- 0 + s175
    rasgtp <- s18 + s35 + s59 + s188 + s189
    raf_active <- s59 + s94 + s189 + s190
    perk1 <- 0 + s150
    perk2 <- 0 + s151
    sphk1_active <- s176 + s186 + s194 + s195 + s196 + s198 + s199 + s201 + s204
    perk12 <- perk1 + perk2
    perk12_frac <- perk12 / (2 * ERK12_0)
    s1p <- s1p_unbound
    ca_cyto <- Cac
    ca_er <- Caer
    ip3 <- cytosol_ip3_unbound
  })
}
