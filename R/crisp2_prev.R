#' CRISP2's Default Prevalences for the Lifestyle Risk Factors
#'
#' A data frame specifying the joint prevalences for each possible
#' combination of CRISP2's default lifestyle risk factors, separately for
#' each sex and country.
#'
#' @format A data frame with 2160 rows and 7 columns:
#'
#' \describe{
#'   \item{country}{The country of residence, taking the values
#'   `Aus`, `Can` and `USA` for Australia, Canada and the United States, respectively. }
#'   \item{sex}{Biological sex, taking the values `M` and `F` for male and female,
#'   respectively.}
#'   \item{height}{Adult height in centimeters. }
#'   \item{bmi}{Body mass index in kilograms per meters squared. }
#'   \item{smoking}{Smoking status.  }
#'   \item{alcohol}{Alcohol consumption in grams of ethanol per day.}
#'   \item{p}{The joint prevalence for each combination of the lifestyle risk
#'   factors, conditional on the given country and sex.}
#'}
#'
#' @source
#' Australia 2022: Australian Bureau of Statistics. Microdata: National Health Survey, 2022.
#'
#' Canada 2017-18: Canadian Community Health Survey (CCHS) - Annual Component.
#' User Guide. 2017 microdata file. Ottawa: Statistics Canada, 2018.
#'
#' USA 2017-20: www.cdc.gov/nchs/nhanes.
#'
"crisp2_prev"
