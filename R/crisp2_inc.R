#' CRISP2's Default Colorectal Cancer Incidences
#'
#' A data frame containing age-, sex- and country-specific
#' annual colorectal cancer incidences
#' for the general population and for carriers of pathogenic variants
#' in the genes \emph{MLH1}, \emph{MSH2}, \emph{MSH6}, \emph{PMS2} and \emph{MUTYH}.
#' This dataset contains the default incidences for [crisp2].  Note that the
#' `Age` variable and the order of the columns in this dataset are ignored by
#' [crisp2].
#'
#' @format A data frame with 80 rows (corresponding to ages `0` to `79` years)
#' and 37 columns.  All variables except `Age` contain age-specific colorectal
#' cancer annual incidences for the group of people
#' corresponding to the name of the variable.  These names are all of the form
#' `<gene>.<country>.<sex>`, where:  `gene` ranges over `Pop`, `MLH1`, `MSH2`,
#' `MSH6`, `PMS2` and `MUTYH`, corresponding to the
#' general population and to carriers of pathogenic variants in the named
#' cancer-susceptibility gene (here, \emph{MUTYH} carriers are biallelic carriers);
#' `country` ranges over `Aus`, `Can` and `USA` for Australia, Canada and
#' the United States, respectively; and `sex` ranges over `M` and `F`,
#' for male or female, respectively.  In summary, the columns are:
#'
#' \describe{
#' \item{Age}{Ages ranging from `0` to `79` years.  Note that row `i`
#' corresponds to age `i-1`.  This variable is ignored by [crisp2].}
#' \item{Pop.Aus.M}{Incidences for male Australian residents from the general population.}
#' \item{Pop.Aus.F}{Incidences for female Australian residents from the general population.}
#' \item{Pop.Can.M}{Incidences for male Canadian residents from the general population.}
#' \item{Pop.Can.F}{Incidences for female Canadian residents from the general population.}
#' \item{Pop.USA.M}{Incidences for male US residents from the general population.}
#' \item{Pop.USA.F}{Incidences for female US residents from the general population.}
#' \item{MLH1.Aus.M}{Incidences for male Australian residents with pathogenic variants in MLH1.}
#' \item{MLH1.Aus.F}{Incidences for female Australian residents with pathogenic variants in MLH1.}
#' \item{MLH1.Can.M}{Incidences for male Canadian residents with pathogenic variants in MLH1.}
#' \item{MLH1.Can.F}{Incidences for female Canadian residents with pathogenic variants in MLH1.}
#' \item{MLH1.USA.M}{Incidences for male US residents with pathogenic variants in MLH1.}
#' \item{MLH1.USA.F}{Incidences for female US residents with pathogenic variants in MLH1.}
#' \item{MSH2.Aus.M}{Incidences for male Australian residents with pathogenic variants in MSH2.}
#' \item{MSH2.Aus.F}{Incidences for female Australian residents with pathogenic variants in MSH2.}
#' \item{MSH2.Can.M}{Incidences for male Canadian residents with pathogenic variants in MSH2.}
#' \item{MSH2.Can.F}{Incidences for female Canadian residents with pathogenic variants in MSH2.}
#' \item{MSH2.USA.M}{Incidences for male US residents with pathogenic variants in MSH2.}
#' \item{MSH2.USA.F}{Incidences for female US residents with pathogenic variants in MSH2.}
#' \item{MSH6.Aus.M}{Incidences for male Australian residents with pathogenic variants in MSH6.}
#' \item{MSH6.Aus.F}{Incidences for female Australian residents with pathogenic variants in MSH6.}
#' \item{MSH6.Can.M}{Incidences for male Canadian residents with pathogenic variants in MSH6.}
#' \item{MSH6.Can.F}{Incidences for female Canadian residents with pathogenic variants in MSH6.}
#' \item{MSH6.USA.M}{Incidences for male US residents with pathogenic variants in MSH6.}
#' \item{MSH6.USA.F}{Incidences for female US residents with pathogenic variants in MSH6.}
#' \item{PMS2.Aus.M}{Incidences for male Australian residents with pathogenic variants in PMS2.}
#' \item{PMS2.Aus.F}{Incidences for female Australian residents with pathogenic variants in PMS2.}
#' \item{PMS2.Can.M}{Incidences for male Canadian residents with pathogenic variants in PMS2.}
#' \item{PMS2.Can.F}{Incidences for female Canadian residents with pathogenic variants in PMS2.}
#' \item{PMS2.USA.M}{Incidences for male US residents with pathogenic variants in PMS2.}
#' \item{PMS2.USA.F}{Incidences for female US residents with pathogenic variants in PMS2.}
#' \item{MUTYH.Aus.M}{Incidences for male Australian residents with biallelic pathogenic variants in MUTYH.}
#' \item{MUTYH.Aus.F}{Incidences for female Australian residents with biallelic pathogenic variants in MUTYH.}
#' \item{MUTYH.Can.M}{Incidences for male Canadian residents with biallelic pathogenic variants in MUTYH.}
#' \item{MUTYH.Can.F}{Incidences for female Canadian residents with biallelic pathogenic variants in MUTYH.}
#' \item{MUTYH.USA.M}{Incidences for male US residents with biallelic pathogenic variants in MUTYH.}
#' \item{MUTYH.USA.F}{Incidences for female US residents with biallelic pathogenic variants in MUTYH.}
#'}
#'
#' @source
#' Population incidences are from (Curado \emph{et al.}, 2007) and incidences
#' for pathogenic variant carriers are as in (Win \emph{et al.}, 2017),
#' based on (Baglietto \emph{et al.}, 2010; Dowty \emph{et al.}, 2013;
#' Senter \emph{et al.}, 2008; Win \emph{et al.}, 2014).
#'
#'  Curado MP, Edwards B, Shin HR, Storm H, Ferlay J, Heanue M, Boyle P (editors).
#'  \emph{Cancer Incidence in Five Continents, Vol. IX}.
#'  IARC Scientific Publications, No. \strong{160}. 2007.
#'
#'  Win AK, Jenkins MA, Dowty JG, Antoniou AC, Lee A, Giles GG, Buchanan DD,
#'  Clendenning M, Rosty C, Ahnen DJ, Thibodeau SN, Casey G, Gallinger S,
#'  Le Marchand L, Haile RW, Potter JD, Zheng Y, Lindor NM, Newcomb PA,
#'  Hopper JL, MacInnis RJ. Prevalence and Penetrance of Major Genes and
#'  for Colorectal Cancer. \emph{Cancer Epidemiol Biomarkers Prev}.
#'  2017;\strong{26}(3):404-412.
#'
#'  Baglietto L, Lindor NM, Dowty JG, et al. \emph{Risks of Lynch syndrome cancers
#'  for MSH6 mutation carriers.} J Natl Cancer Inst 2010;\strong{102}:193-201.
#'
#'  Dowty JG, Win AK, Buchanan DD, et al. \emph{Cancer risks for MLH1 and MSH2
#'  mutation carriers.} Hum Mutat 2013;\strong{34}:490-7.
#'
#'  Senter L, Clendenning M, Sotamaa K, et al. \emph{The clinical phenotype of Lynch
#'  syndrome due to germ-line PMS2 mutations.} Gastroenterology 2008;\strong{135}:419-28.
#'
#'  Win AK, Dowty JG, Cleary SP, et al. \emph{Risk of colorectal cancer for
#'  carriers of mutations in MUTYH, with and without a family history of cancer.}
#'  Gastroenterology 2014;\strong{146}:1208-11.
#'
"crisp2_inc"
