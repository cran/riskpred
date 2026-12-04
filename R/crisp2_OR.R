#' CRISP2's Default Odds Ratios for the Lifestyle Risk Factors
#'
#' A data frame specifying the default colorectal cancer odds ratios for
#' CRISP2's default lifestyle risk factors, separately for each sex and country.
#'
#' @format A data frame with 114 rows and 5 columns:
#'
#' \describe{
#'   \item{country}{The country of residence, taking the values
#'   `Aus`, `Can` and `USA` for Australia, Canada and the United States, respectively. }
#'   \item{sex}{Biological sex, taking the values `M` and `F` for male and female,
#'   respectively.}
#'   \item{risk.factor}{The names of the default lifestyle risk factors, namely
#'   `bmi`, `smoking`, `alcohol` and `height`.  }
#'   \item{val}{The allowed values of the lifestyle risk factors, where adult
#'   height (`height`) is in centimeters, body mass index (`bmi`) is in
#'   kilograms per meters squared, the values of smoking status (`smoking`)
#'   are self-explanatory, and alcohol consumption (`alcohol`) is in grams of
#'   ethanol per day. }
#'   \item{OR}{The odds ratio for the given `risk.factor` and `val`.}
#'}
#'
#' @source
#' Meta-analyses of colorectal cancer risks for smoking (Liang \emph{et al.}, 2009),
#' body mass index, alcohol and height (WCRF/AICR 2018).
#'
#' World Cancer Research Fund/American Institute for Cancer Research.
#' Continuous Update Project Expert Report 2018.
#' \emph{Diet, nutrition, physical activity and colorectal cancer.}
#' Available at dietandcancerreport.org., 2018.
#'
#' Liang PS, Chen TY, Giovannucci E. \emph{Cigarette smoking and colorectal
#' cancer incidence and mortality: systematic review and meta-analysis.}
#' Int J Cancer 2009;\strong{124}:2406-15.
#'
"crisp2_OR"
