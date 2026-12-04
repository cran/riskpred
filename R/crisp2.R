#' The CRISP2 Colorectal Cancer Risk Prediction Model
#'
#' @description
#' This function implements the CRISP2 risk prediction model,
#' which predicts a person's future risk of colorectal cancer based on his or her
#' family's full history of colorectal cancer and (optionally) any lifestyle
#' risk factors, polygenic risk scores or genetic testing in major
#' colorectal cancer-susceptibility genes.
#'
#' @param dat A data frame with rows corresponding to people and columns
#' corresponding to the following variables (other variables can be included
#' but will be ignored):
#'  * `family`:  an identifier for each person's family, constant
#'    within families. This variable will be coerced to `character` type.
#'  * `indiv`:  an individual identifier for each person, which should be unique
#'    across `dat`.  Coerced to `character` type.
#' * `mother`:  the individual identifier of each person's mother, or missing
#'    (`NA`) for founders. Coerced to `character` type.
#' * `father`:  the individual identifier of each person's father, or missing
#'    (`NA`) for founders. Coerced to `character` type.
#' * `sex`:  the person's biological sex, used to determine which
#'    colorectal cancer incidences to use.  If using the default
#'    incidences (see parameter `inc`, below) then the possible values for `sex`
#'    are `"M"` and `"F"`, standing for male and female, respectively.
#' * `crc`:  the person's colorectal cancer affected status, equal to `1` for
#'    colorectal cancer cases and `0` for non-cases.
#' * `age`:  a non-negative integer giving the person's age
#'    at diagnosis (for colorectal cancer cases) or last known age (for non-cases).
#'    All ages are in years and must be non-missing, so approximate ages should
#'    be used where ages are not known exactly.  Ages at diagnosis for cases
#'    usually have more influence on the returned future risks than the ages of non-cases.
#'    People older than the maximum age in `inc` will be censored at the maximum age,
#'    e.g. if using the default incidences, the maximum age is 79, so a colorectal
#'    cancer case diagnosed at age 80 will be treated as a control aged 79.
#' * `country`:  the person's country of residence, used to determine which
#'    colorectal cancer incidences to use for the person.  If using the default
#'    incidences (see parameter `inc`, below) then the possible countries are
#'    `"Aus"` for Australia, `"Can"` for Canada or `"USA"` for the United States.
#'    If using custom incidences, the user is free to specify any values for
#'    the `country` variable (including specifying sub-populations of countries
#'    such as`"Singapore_Malay"`) for which cancer incidences are available
#'    in `inc` (see below).
#' * `counselee`:  a flag equal to `1` for all people for whom you would like
#'    future risks calculated, and `0` for all others.
#' * `future.age`:  a non-negative integer giving the age (in years) to which
#'    you would like risks calculated.  For example, if a man is aged `62`
#'    and you would like to know his probability of colorectal cancer within
#'    the next 10 years then set his `future.age` to `72`.  This
#'    variable is ignored except for counselees (people with `counselee = 1`).
#'    The function will return `NA` if `future.age` is outside certain bounds
#'    (see `Value`, below).
#'
#' The following columns can also be included in `dat`, or omitted:
#' * `prs` (optional):  the z-score of the person’s polygenic risk score (PRS),
#'    or `NA` if this is not known for the person.
#' * `alpha` (optional):  the alpha value for the particular PRS used to calculate the
#'    person's `prs` variable.  This variable is required for anyone with non-missing
#'    `prs`, and is ignored for persons whose `prs` variable is missing (`NA`).
#'    Estimates of `alpha` for common PRSs are `0.2809` for the 204-SNP PRS
#'    (PMID 37783704) and `0.2357` for the 140-SNP PRS (PMID 32758450).
#' * `geno` (optional):  an integer specifying the person's genetic
#'    information for major colorectal cancer-susceptibility genes, or
#'    missing (`NA`) if there is no such information.  See `Details` below
#'    for the allowed genotype codes.
#' * `test.sens` (optional):  a number between `0` and `1` (inclusive), specifying
#'    the sensitivity of the genetic tests used to determine the person's `geno`
#'    variable (ignored if the person's `geno` is missing).
#'    For example, when analysing genetic data generated in the year 2000,
#'    it might be appropriate to specify a test sensitivity of `0.8`
#'    (80% sensitivity) for the first person within the family tested (the proband),
#'    and a test sensitivity of `1` (perfect sensitivity) for all other family
#'    members tested for the proband's variant.  If this variable is omitted
#'    entirely then a test sensitivity of `1` will be assumed for all genetic tests.
#' * `...` (optional):  columns specifying one or more categorical lifestyle
#'    risk factors.  If using the default `OR` and `prev`, these columns can be
#'    any subset of `height`, `bmi`, `smoking` and `alcohol`, and the allowed
#'    values of these variables are listed in `crisp2_OR`.
#'
#' @param ncores The number of cores to be used, with `ncores = 1` (the
#' default) corresponding to non-parallel computing.  When `ncores > 1`,
#' the `parallel` package is used to parallelize the calculation by dividing
#' the counselees among the different cores.  Parallel computing is usually
#' faster unless there are very few counselees.  The command `parallel::detectCores()`
#' displays the number of cores available on your machine.
#'
#' @param monozyg  An optional list that can be used to specify genetically
#' identical persons, such as monozygotic twins or monozygotic triplets.
#' Each element of the list should be a vector containing the individual
#' identifiers of a group of genetically identical persons, see Examples below.
#' The order of the list and
#' the orders within its elements do not affect the output of the function.
#'
#' @param inc A data frame specifying the age-, sex- and country-specific annual
#' colorectal cancer
#' incidences for the general population and for carriers of pathogenic variants
#' in the genes \emph{MLH1}, \emph{MSH2}, \emph{MSH6}, \emph{PMS2} and \emph{MUTYH}
#' (here, a carrier for \emph{MUTYH} means a biallelic carrier).
#' If `inc` is `NULL` (the default), the in-built incidences `crisp2_inc`
#' for Australia, Canada and the United States will be used.  If the user
#' specifies a non-null `inc` then its rows `1, 2, 3, ...` must correspond to ages
#' `0, 1, 2, ...` respectively, and its columns must include all possible combinations of
#' gene, country and sex.  Column names must be of the form
#' `<gene>.<country>.<sex>`, where:  `gene` ranges over
#' `Pop`, `MLH1`, `MSH2`, `MSH6`, `PMS2` and `MUTYH`; `country` ranges over all
#' possible values of `country` in `dat`; and `sex` ranges over all possible
#' values of `sex` in `dat`.  See [crisp2_inc] for an example of `inc`.
#'
#' @param OR A data frame specifying the colorectal cancer odds ratios for
#' the lifestyle risk factors.  If `OR` is `NULL` (the default), the in-built
#' odds ratios `crisp2_OR` for Australia, Canada and the United States will be
#' used (these are identical for the three countries).  If the user specifies a non-null
#' `OR` then this should be a data frame with the following columns:
#'  * `country`: ranges over all possible values of `country` in `dat`.
#'  * `sex`:  ranges over all possible values of `sex` in `dat`.
#'  * `risk.factor`:  ranges over all names of the columns of `dat` containing the
#'   lifestyle risk factors.
#'  * `val`:  ranges over all possible values of each given `risk.factor`.
#'  * `OR`:  the odds ratio for the given `risk.factor` and `val`.
#'
#' A person's overall odds ratio is the product of the relevant odds ratios for
#' each (non-missing) risk factor, multiplied by a sex- and country-specific factor
#' that ensures the average odds ratio is `1`, given the joint prevalences
#' `prev` (below).  See [crisp2_OR] for an example of `OR`.
#'
#' @param prev A data frame specifying the joint prevalences for each possible
#' combination of the lifestyle risk factors (separately for each country and sex).
#' If `prev` is `NULL` (the default), the in-built prevalences `crisp2_prev` for
#' Australia, Canada and the United States will be used.  If the user specifies
#' a non-null `prev` then this should be a data frame with the following columns:
#' * `country`: ranges over all possible values of `country` in `dat`.
#' * `sex`:  ranges over all possible values of `sex` in `dat`.
#' * `...`:  columns named after the lifestyle risk factors, whose
#' values cover every possible combination of the risk factors.
#' * `p`:  the joint prevalence for each combination of the lifestyle risk factors.
#' These should sum to `1` for each combination of country and sex.
#'
#' See [crisp2_prev] for an example of `prev`, and see Examples below for
#' code that generates `prev` from univariate (i.e. marginal) prevalences for
#' each risk factor.
#'
#' @details The allowed values for the `geno` variable in `dat` are the integers
#' between `1` and `9` (inclusive) or missing (`NA`).
#' If more than one of these codes applies to a given person
#' then select the first applicable code.  These codes are interpreted as follows:
#' * `1` = \emph{MLH1} pathogenic variant (PV) carrier.
#' * `2` = \emph{MSH2} PV carrier.
#' * `3` = \emph{MSH6} PV carrier.
#' * `4` = \emph{PMS2} PV carrier.
#' * `5` = biallelic \emph{MUTYH} PV carrier.
#' * `6` = monoallelic \emph{MUTYH} PV carrier.
#' * `7` = mismatch repair gene PV non-carrier and \emph{MUTYH} PV non-carrier.
#' * `8` = mismatch repair gene PV non-carrier and \emph{MUTYH} PV carrier status unknown.
#' * `9` = mismatch repair gene PV carrier status unknown and \emph{MUTYH} PV non-carrier.
#' * `NA` = mismatch repair gene and \emph{MUTYH} PV carrier statuses both unknown.
#'
#' @returns  A data frame with rows corresponding to all counselees in `dat`
#' (those with `counselee = 1`) and the following columns:
#' * `family`:  the counselee's family.
#' * `indiv`:  the counselee's individual identifier.
#' * `age`:  the counselee's age.
#' * `future.age`:  the age to which future risks were calculated.
#' * `crc.prob.noscreen`:  the probability that the counselee will develop
#' colorectal cancer by `future.age`, given that he or she is
#' unaffected at the given age and is not undergoing screening for colorectal cancer.
#' This probability will be `NA` for
#' counselees who either:  already have colorectal cancer (`crc = 1`);
#' have `future.age` smaller than `age`; or have `future.age` larger than
#' one plus the maximum age in `inc`, since these incidences are needed to calculate
#' the future risk.  For example, if using the default incidences, whose maximum age is `79`,
#' a woman who is aged `75` will have `crc.prob.noscreen = NA` unless
#' her `future.age` is one of `75, ..., 80`.  Here, `80` is allowed because the
#' annual incidence for a woman aged `79` is her probability of developing colorectal
#' cancer within the next year, given that she is currently unaffected.
#' * `crc.prob.fit`:  the probability the counselee will develop
#' colorectal cancer given that he or she adheres to screening guidelines recommending a
#' fecal immunochemical test (FIT or iFOBT) every 2 years, corresponding to a
#' 51% reduction in the odds of colorectal cancer compared with no screening (PMID 29441568).
#' * `crc.prob.colonosc`: the probability the counselee will develop
#' colorectal cancer given that he or she adheres to screening guidelines recommending
#' a colonoscopy every 10 years, corresponding to a 67% reduction in the odds of
#' colorectal cancer compared with no screening (PMID 29441568).
#'
#' @export
#'
#' @examples
#' # Run CRISP2 on the sample data using the default options
#' data("dat_sample")
#' head(dat_sample)
#' dat_toy <- dat_sample[dat_sample$family == "toy", ]
#' out <- crisp2(dat_toy)  # toy example that runs quickly
#' #out <- crisp2(dat_sample)  # full example
#' out
#'
#' # Add identical twins and use parallel computing
#' # Parallel computing is usually faster unless there are very few families
#' # fot005 and fot007 are a pair of identical twins, and so are fzg005 and fzg006
#' mzyg <- c(list(c("fot005", "fot007")), list(c("fzg005", "fzg006")))
#' parallel::detectCores()  # The number of cores available, but we use only 2 below
#' out <- crisp2(dat_toy, monozyg=mzyg, ncores=2)  # toy example
#' #out <- crisp2(dat_sample, monozyg=mzyg, ncores=2)  # full example
#' out
#'
#' # Now suppose that all of the sample families are from the United Kingdom (UK)
#' dat_UK <- dat_sample
#' dat_UK$country <- "UK"
#'
#' # For the UK families, you could simply use the default incidences,
#' # ORs and prevalences for one of the default countries, e.g. Australia.
#' dat <- dat_UK
#' dat$country <- "Aus"
#' dat_toy <- dat[dat$family == "toy", ]
#' out <- crisp2(dat_toy, ncores=1, monozyg=mzyg)  # toy example
#' #out <- crisp2(dat, ncores=2, monozyg=mzyg)  # full example
#' out
#'
#' # Alternatively, you can create incidences, etc. for the UK as follows
#'
#' # Create incidences for the UK based on the default Australian rates
#' # Use Australian incidences for major gene variant carriers and UK population rates
#' data("crisp2_inc")
#' head(crisp2_inc)
#' keep <- grep("Aus", names(crisp2_inc), fixed=TRUE)
#' inc_UK <- crisp2_inc[, keep]
#' nm <- strsplit(names(inc_UK), ".", fixed=TRUE)
#' newnm <- sapply(nm, function(x)  paste0(x[1], ".UK.", x[3]))
#' names(inc_UK) <- newnm  # Country names now match the values of dat_UK$country
#' head(inc_UK)  # Note: row i corresponds to age i-1
#' # English incidences for colon and rectum combined from
#' # https://www.the-iacr.net/en/ci5-2.0/dataviz/12/age_specific
#' rawm <- c(0.01, 0.08, 0.62, 1.4, 1.9, 3.3, 6.9, 9.9, 13.3,
#'           23, 45.4, 84.1, 148.9, 194.5, 282.7, 357.6)
#' rawf <- c(0.01, 0.09, 1, 2.3, 2.9, 3.5, 7.2, 9.9, 12.7,
#'           20.8, 36.1, 60.3, 89.9, 115.6, 171.9, 233)
#' inc_UK$Pop.UK.M <- rep(rawm, each=5) / 10^5
#' inc_UK$Pop.UK.F <- rep(rawf, each=5) / 10^5
#' # No UK ORs or prevalences yet, so remove lifestyle risk factors before running
#' dat <- dat_UK
#' dat <- dat[, !names(dat) %in% c("height", "bmi", "smoking", "alcohol")]
#' dat_toy <- dat[dat$family == "toy", ]
#' out <- crisp2(dat_toy, ncores=1, monozyg=mzyg, inc=inc_UK)  # toy example
#' #out <- crisp2(dat, ncores=2, monozyg=mzyg, inc=inc_UK)  # full example
#' out
#'
#' # Create UK ORs for the lifestyle risk factors based on the default ORs,
#' # which are the same for Australia, Canada and USA
#' data("crisp2_OR")
#' head(crisp2_OR)
#' all(crisp2_OR$OR[crisp2_OR$country=="Aus"] == crisp2_OR$OR[crisp2_OR$country=="Can"])
#' all(crisp2_OR$OR[crisp2_OR$country=="Aus"] == crisp2_OR$OR[crisp2_OR$country=="USA"])
#' OR_UK <- crisp2_OR[crisp2_OR$country == "Aus", ]
#' OR_UK$country <- "UK"    # Must match the values in dat_UK$country
#' head(OR_UK)
#'
#' # Create UK prevalences for the lifestyle risk factors assuming uncorrelated risk factors
#' # and given univariate prevalences for each risk factor
#' data("crisp2_prev")
#' head(crisp2_prev)
#' values <- list(height = c("0-154", "155-159", "160-164", "165-169", "170-174",
#'                           "175-179", "180-184", "185+"),
#'                bmi = c("0-24.9", "25-29.9", "30+"),
#'                smoking = c("Never", "Former", "Current"),
#'                alcohol = c("0", "0.1-4.9", "5.0-14.9", "15.0-29.9", "30+"))
#' # Male univariate (i.e. marginal) prevalences
#' pm <- list(height = c(0.001, 0.023, 0.056, 0.133, 0.235, 0.261, 0.187, 0.104),
#'            bmi = c(0.282, 0.390, 0.328),
#'            smoking = c(0.514, 0.341, 0.145),
#'            alcohol = c(0.409, 0.143, 0.195, 0.129, 0.124))
#' # Female univariate (i.e. marginal) prevalences
#' pf <- list(height = c(0.166, 0.215, 0.286, 0.209, 0.09, 0.029, 0.004, 0.001),
#'            bmi = c(0.388, 0.299, 0.313),
#'            smoking = c(0.649, 0.252, 0.099),
#'            alcohol = c(0.542, 0.169, 0.171, 0.075, 0.043))
#' # A function to calculate the corresponding joint probabilities
#' calc_prev <- function(sex, p.univar) {
#'   nval <- lapply(values, function(x) 1:length(x))
#'   prev <- expand.grid(nval)
#'   p <- rep(1, nrow(prev))
#'   for (i in 1:length(values))  p <- p * p.univar[[i]][prev[, i]]
#'   prev$p <- p
#'   prev$sex <- sex
#'   prev$country <- "UK"
#'   for (i in 1:length(values))  prev[, i] <- values[[i]][prev[, i]]
#'   prev
#' }
#' # Calculate the joint prevalences
#' prev_UK <- rbind(calc_prev("M", pm), calc_prev("F", pf))
#' head(prev_UK)  # The order of the columns and rows has no effect
#'
#' # Run CRISP2 with the custom incidences and prevalences
#' dat_toy <- dat_UK[dat_UK$family == "toy", ]
#' out <- crisp2(dat_toy, ncores=1, monozyg=mzyg, inc=inc_UK, OR=OR_UK, prev=prev_UK)  # toy example
#' #out <- crisp2(dat_UK, ncores=2, monozyg=mzyg, inc=inc_UK, OR=OR_UK, prev=prev_UK)  # full example
#' out
#'
crisp2 <- function(dat, ncores=1, monozyg=NULL, inc=NULL,  OR=NULL, prev=NULL) {





  # If need be, read in CRC incidences for the population and major gene carriers
  if (is.null(inc)) {
    inc <- riskpred::crisp2_inc
    dim(inc)
  }





  # If need be, read in the ORs and prevalences for the lifestyle risk factors
  if (is.null(OR)) {
    OR <- riskpred::crisp2_OR
  }
  if (is.null(prev)) {
    prev <- riskpred::crisp2_prev
  }
  dim(OR)
  dim(prev)
  lifestyle.vars <- setdiff(names(prev), c("country", "sex", "p"))





  # If need be, add optional columns
  if (!"prs" %in% names(dat))  dat$prs <- NA
  if (!"alpha" %in% names(dat))  dat$alpha <- NA
  if (!"geno" %in% names(dat))  dat$geno <- NA
  if (!"test.sens" %in% names(dat))  dat$test.sens <- 1
  for (i in 1:length(lifestyle.vars)) {
    if (!lifestyle.vars[i] %in% names(dat)) {
      dat[, ncol(dat)+1] <- NA
      names(dat)[ncol(dat)] <- lifestyle.vars[i]
    }
  }





  # Censor at the maximum age
  max.age <- nrow(inc) - 1  # ages in inc start at 0
  # Cases
  too.old <- (dat$age > max.age & dat$crc==1)
  dat$age[too.old] <- max.age
  dat$crc[too.old] <- 0  # A case diagnosed at max.age+1 becomes a control at max.age
  # Controls can be max.age+1 in Rob's code, because surv goes up to age 80, haz only to age 79
  too.old <- (dat$age > max.age+1 & dat$crc==0)
  dat$age[too.old] <- max.age+1





  # Read in the genetic model -- geno_freq, trans, decoder
  n_loci <- 3  # The number of loci in the hypergeometric polygenic model
  dim(trans)
  dim(decoder)
  length(geno_freq)




  # The polygenic standard deviation at different ages
  polyvar.a <- 2.579    # PNAME(9)='polyvar a'  # GRID(1,9)=2.579
  polyvar.b <- -0.02813 # PNAME(10)='polyvar b'  # GRID(1,10)=-0.02813
  polySD <- sqrt(polyvar.a + polyvar.b*(0:79))




  # Calculate the hazards and survival functions (haz and surv)

  # Genotype probabilities -- dominant model
  pa.major <- c(0.0002567, 0.0001758, 0.0006604, 0.0007007, 0.01113, 0.0009920)
  #pa.major <- c(pa.major, 1-sum(pa.major))
  p <- pa.major
  Q <- c()   # Q corr to T in Rob's code
  for (i in 1:4)  Q <- c(Q, p[i]^2 + 2*p[i]*(1 - sum(p[1:i])))
  Q <- c(Q, p[5]^2)
  Q <- c(Q, 2*p[5]*(1 - sum(p[1:5])))
  Q <- c(Q, 2*p[6]*(1-p[6])*(1 - sum(p[1:5]))^2)
  Q <- c(Q, p[6]^2)
  Q <- c(1 - sum(Q), Q)
  Q

  # A function to calculate haz and surv (incidences and survival functions) for a given country and sex
  calc_haz_surv <- function(sex, country, inc_all) {
    #sex <- "M"; country <- "Aus"

    # Select the relevant incidences
    ind <- grep(paste0(country, ".", sex), names(inc_all))
    inc <- inc_all[, ind]
    names(inc)
    names(inc) <- sapply(strsplit(names(inc), ".", fixed=TRUE), function(x)  x[1])

    # Set MUTYH_mono incidences to the population rates
    inc$MUTYH_mono <- inc$Pop

    # HRs for the hypothetical fifth MMR gene
    par7 <- 3.436
    HR5_het <- c(rep(1, 30), rep(exp(par7), 50))
    HR5_hom <- c(rep(1, 30), rep(exp(par7), 50))

    # Polygene HRs and genotype frequencies
    f1 <- function(polygenotype)  exp(polySD * polygenotype / sqrt(n_loci/2))       # xp
    HRpoly <- sapply((-n_loci):n_loci, f1)
    dim(HRpoly)
    pg <- clipp::geno_freq_polygenic(n_loci, FALSE)

    # Find the baseline incidences lambda that the polygenic HR will multiply
    cumhaz <- matrix(0, 2*n_loci+1, 9)
    ff <- matrix(1, 2*n_loci+1, 9)
    lambda <- matrix(0, nrow(inc), 9)  # In f, g, ff, cumhaz and lambda:  column j is Rob's major gene j-1
    gene.list <- c("NonCarr", "MLH1", "MSH2", "MSH6", "PMS2", "MUTYH", "MUTYH_mono", "MMR5_het", "MMR5_hom")
    for (i in 1:nrow(lambda)) {
      f <- as.numeric(t(ff) %*% pg)
      g <- as.numeric(t(ff) %*% (pg*HRpoly[i,]))
      for (j in 2:7)  lambda[i, j] <- inc[i, gene.list[j]] * (f[j]/g[j])
      z1 <- Q[8]*g[8]*HR5_het[i] + Q[9]*g[9]*HR5_hom[i] + Q[1]*g[1]
      z2 <- sum(Q[2:7] * lambda[i, 2:7] * g[2:7])
      D <- sum(Q * f)
      lambda[i, 1] <- (D * inc$Pop[i] - z2) / z1
      lambda[i, 8] <- lambda[i, 1] * HR5_het[i]
      lambda[i, 9] <- lambda[i, 1] * HR5_hom[i]
      for (j in 1:9)  cumhaz[,j] <- cumhaz[,j] + HRpoly[i,] * lambda[i,j]
      ff <- exp(-cumhaz)
    }

    # Convert to a more usual format
    f2 <- function(k)  HRpoly[, decoder$gpoly[k]+1] * lambda[, decoder$gmajor[k]+1]
    haz <- sapply(1:nrow(decoder), f2)
    haz <- unname(haz)
    dim(haz)

    # Calculate corresponding survival functions
    f3 <- function(x)  c(1, exp(-cumsum(x)))
    surv <- apply(haz, 2, f3)

    # Output
    list(haz=haz, surv=surv)

  }
  #calc_haz_surv("M", "Aus")

  # Perform the calculation
  (t0 <- Sys.time())
  haz.all <- c()
  surv.all <- c()
  for (country in unique(dat$country)) {  ######################################################
    for (sex in unique(dat$sex)) {  #########################################################
      vname <- paste(country, sex, sep=".")
      #cat(vname, "\n")
      hs <- calc_haz_surv(sex, country, inc)
      haz.all <- c(haz.all, list(hs$haz))
      names(haz.all)[length(haz.all)] <- vname
      surv.all <- c(surv.all, list(hs$surv))
      names(surv.all)[length(surv.all)] <- vname
    }
  }
  (t1 <- Sys.time())
  difftime(t1, t0)





  # A function to calculate the penetrance matrix
  calc_penet <- function(i, dat) {
    # Given a row number i of dat, return the corresponding row in the penetrance matrix
    #i <- 12

    # Identify the person's country and sex, then select the corresponding surv and haz
    cntry <- dat$country[i]
    sex <- dat$sex[i]
    age <- dat$age[i]
    vname <- paste0(cntry, ".", sex)
    surv <- surv.all[[vname]][age+1, ]   # surv.all[[vname]][1,] is for age 0
    if (dat$crc[i] == 1) {
      haz <- haz.all[[vname]][age+1, ]     # haz is not defined if a person is aged 80
    }
    nrow(surv.all[[vname]])
    nrow(haz.all[[vname]])
    sort(unique(surv))
    #sort(unique(haz))
    vname

    # Identify the family's genotype
    mut <- dat$geno[i]
    sens <- dat$test.sens[i]

    # Define factors that match known major genotypes to the underlying possible genotypes,
    # taking into account the sensitivity of the test (lines 1232 - 1523 in Rob's code)
    # Note:  decoder$gmajor corresponds to k in Rob's code
    factor  <- rep(1, nrow(decoder))
    if (!is.na(mut)) {
      if (mut %in% 1:6) {
        factor[decoder$gmajor %in% 1:6] <- 0
        factor[decoder$gmajor == mut] <- sens
        factor[!(decoder$gmajor %in% 1:6)] <- 0
      }
      if (mut == 7) {
        factor[decoder$gmajor %in% 1:6] <- 1 - sens
      }
      if (mut == 8) {
        factor[decoder$gmajor %in% 1:4] <- 1 - sens
      }
      if (mut == 9) {
        factor[decoder$gmajor %in% 5:6] <- 1 - sens
      }
    }

    # Calculate the penetrance and output
    peni <- factor * surv
    if (dat$crc[i] == 1)  peni <- peni * haz
    peni

  }
  #penet <- t(sapply(1:nrow(dat), calc_penet, dat=dat))





  # A function to calculate pyp -- a modification from Rob's code to account
  # for the fact that the PRS contributes to the polygenic variance
  calc_pyp <- function(i) {
    if (is.na(dat$prs[i]))  return(rep(1, 2*n_loci + 1))
    mu <- dat$prs[i]
    pSD <- polySD[dat$age[i] + 1]
    alpha <- dat$alpha[i]
    sigmasq <- (pSD^2) * alpha * (1-alpha)
    lhr <- ((-n_loci):n_loci) * alpha * pSD / sqrt(n_loci/2)
    1/(sqrt(2*pi*sigmasq)) * exp(-(lhr - mu)^2/(2*sigmasq))
  }
  #pyp <- t(sapply(1:nrow(dat), calc_pyp))





  # A function to perform the future risk calculation
  calc_FRs <- function(i) {
    #i <- which(dat$counselee==1)[2]

    # Return NA if the counselee is affected or too old
    max.age <- nrow(inc) - 1  # ages in inc start at 0
    if (dat$crc[i]==1 | dat$future.age[i] < dat$age[i] | dat$future.age[i] > max.age+1)  return(NA)

    # Calculate the counselee's polygenotype probabilities
    target <- dat$indiv[i]
    fam_rows <- which(dat$family == dat$family[i])
    fam <- dat[fam_rows, ]
    penet <- t(sapply(fam_rows, calc_penet, dat=dat))
    dim(penet)
    # Reduce monozyg to the relevant family?  ##############################################
    system.time(
      p_full <- clipp::genotype_probabilities(target, fam, geno_freq, trans, penet, monozyg)
    )
    #p_full <- runif(196); p_full <- p_full/sum(p_full)
    #decoder[1:20, ]
    f <- function(i)  sum(p_full[decoder$genotype2 == i])
    p <- sapply(sort(unique(decoder$genotype2)), f)

    # Calculate a likelihood that will transform the polygenotype probabilities into likelihoods
    system.time(
      ll <- clipp::pedigree_loglikelihood(fam, geno_freq, trans, penet, monozyg)
    )

    # Repeat the calculation for the counsellee with age at the end of the future-risk period
    j <- which(fam$indiv == target)[1]
    fam$age[j] <- fam$future.age[j]
    dat2 <- dat
    dat$age[i] <- dat$future.age[i]
    #penet <- t(sapply(1:nrow(fam), calc_penet))
    penet <- t(sapply(fam_rows, calc_penet, dat=dat))  # inefficient -- passing dat not fam ################################################
    dim(penet)
    dat <- dat2
    # Reduce monozyg to the relevant family?  ##############################################
    system.time(
      p_full.fr <- clipp::genotype_probabilities(target, fam, geno_freq, trans, penet, monozyg)
    )
    f <- function(i)  sum(p_full.fr[decoder$genotype2 == i])
    p.fr <- sapply(sort(unique(decoder$genotype2)), f)

    # Calculate a likelihood that will transform the polygenotype probabilities into likelihoods
    system.time(
      ll.fr <- clipp::pedigree_loglikelihood(fam, geno_freq, trans, penet, monozyg)
    )

    # Combine and output
    pyp <- calc_pyp(i)
    1 - exp(ll.fr - ll)*sum(pyp*p.fr)/sum(pyp*p)

  }





  # Perform the calculation
  sum(dat$counselee==1)
  (t0 <- Sys.time())
  if (ncores == 1) {
    fr <- sapply(which(dat$counselee==1), calc_FRs)
  } else {
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("dat", "calc_penet", "geno_freq", "trans",
                                  "monozyg", "decoder", "calc_pyp", "inc",
                                  "polySD", "surv.all", "haz.all", "n_loci"),
                            envir = environment())
    fr <- parallel::parSapplyLB(cl = cl, X = which(dat$counselee==1), FUN = calc_FRs)
    #parallel::stopCluster(cl)
  }
  (t1 <- Sys.time())
  difftime(t1, t0)





  # Apply lifestyle risk factor adjustments
  calc_lifestyle_OR <- function(i) {
    #i <- which(dat$counselee==1)[1]
    ORcs <- OR[OR$country==dat$country[i] & OR$sex==dat$sex[i], ]
    prevcs <- prev[prev$country==dat$country[i] & prev$sex==dat$sex[i], ]
    p <- prevcs$p
    f1 <- function(var) {
      #var <- lifestyle.vars[1]
      f2 <- function(v)  ORcs$OR[ORcs$risk.factor==var & ORcs$val==v]
      unname(sapply(prevcs[, var], f2))
    }
    lvarsi <- lifestyle.vars[!is.na(dat[i, lifestyle.vars])]
    if (length(lvarsi) == 0)  return(1)  # All lifestyle factors missing
    oddsratio <- rep(1, nrow(prevcs))
    for (var in lvarsi)  oddsratio <- oddsratio * f1(var)
    oddsratio <- oddsratio / sum(p * oddsratio)   # Centering the OR
    # Essentially, we're  multiplying oddsratio by a constant for each missing factor,
    # which implies (1) this constant has no effect on oddsratio after centring,
    # (2) sum(p * oddsratio) equals the sum of the product of the ORs of non-missing
    # risk factors times the joint prevalences of the non-missing risk factors, and
    # (3) all elements of oddsratio corresponding to the person's given
    # non-missing risk factors are the same (we'll use this fact immediately below).

    # Choose the correct centred OR for the person in row i of dat and output
    keep <- rep(TRUE, nrow(prevcs))
    for (var in lvarsi)  keep <- keep & (prevcs[, var] == dat[i, var])
    j <- which(keep)[1]  # All which(keep) give the same oddsratio
    #oddsratio[which(keep)]
    oddsratio[j]

  }
  oddsratio <- sapply(which(dat$counselee==1), calc_lifestyle_OR)

  # Now convert fr to odds, multiply by oddsratio, then convert back to a probability
  map.prob <- function(p, OR)  p / (p + (1-p)/OR)
  fr <- map.prob(fr, oddsratio)
  fr.fobt <- map.prob(fr, 0.49)    # 0.49 comes from Rob's code, which comes from Jie-Bin's paper
  fr.colsc <- map.prob(fr, 0.33)   # 0.33 comes from Rob's code, which comes from Jie-Bin's paper






  # Output
  out <- data.frame(dat[dat$counselee==1, c("family", "indiv", "age", "future.age")],
                    crc.prob.noscreen = fr, crc.prob.fit = fr.fobt, crc.prob.colonosc = fr.colsc)
  out




}
