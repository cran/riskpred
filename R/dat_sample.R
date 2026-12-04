#' Sample Pedigree Data for CRISP2
#'
#' A data frame containing data on three families, suitable to be used as the
#' `dat` argument of [crisp2] when using `crisp2`'s default incidences,
#' odds ratios and prevalences.
#'
#' @format A data frame with 26 rows and 17 columns, with one row per person.
#' The columns are described in detail in the `dat` argument of [crisp2], though the
#' optional column `test.sens` is omitted here, and four lifestyle risk factors
#' are included (namely the last four variables below; see [crisp2_OR] for the
#' allowed values of these risk factors).  In summary, the columns are:
#'
#' \describe{
#' \item{family}{An identifier for each person's family.}
#' \item{indiv}{An individual identifier for each person.}
#' \item{mother}{The individual identifier of each person's mother.}
#' \item{father}{The individual identifier of each person's father.}
#' \item{sex}{The person's biological sex.}
#' \item{crc}{The person's colorectal cancer affected status, equal to `1` for
#'    colorectal cancer cases and `0` for non-cases.}
#' \item{age}{The person's age at diagnosis (for colorectal cancer cases)
#' or last known age (for non-cases).}
#' \item{country}{The person's country of residence.}
#' \item{counselee}{A flag equal to `1` for all people for whom
#'    future risks will calculated, and `0` for all others.}
#' \item{future.age}{The age (in years) to which future risks will be calculated.}
#' \item{prs}{The z-score of the person’s polygenic risk score (PRS).}
#' \item{alpha}{The alpha value for the particular PRS used to calculate the
#'    person's `prs` variable.}
#' \item{geno}{An integer specifying the person's genetic
#'    information for major colorectal cancer-susceptibility genes.
#'    See `Details` at [crisp2] for the meanings of the genotype codes.}
#' \item{height}{Height in centimeters.}
#' \item{bmi}{Body mass index in kilograms per meters squared.}
#' \item{smoking}{Smoking status.}
#' \item{alcohol}{Alcohol consumption in grams of ethanol per day.}
#'}
#'
#' @source
#' Simulated.
#'
"dat_sample"
