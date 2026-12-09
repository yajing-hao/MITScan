#' Example OTU abundances (IBDMDB rectum)
#'
#' Rounded normalized abundances (edgeR TMMwsp, counts per 10,000) of 181 operational taxonomic units (OTUs)
#' in rectal biopsies from 64 participants of the Inflammatory Bowel Disease Multi'omics Database (IBDMDB).
#'
#' @format A numeric matrix with 181 rows (OTUs) and 64 columns (samples).
#' @source \url{https://ibdmdb.org}
"IBD_OTU"

#' Example host gene expression (IBDMDB rectum)
#'
#' Normalized expression (DESeq2 size factors, log(count + 1)) of 500 host genes in the same 64 rectal biopsies
#' as \code{IBD_OTU}, in the same sample order.
#'
#' @format A numeric matrix with 500 rows (genes) and 64 columns (samples).
#' @source \url{https://ibdmdb.org}
"IBD_hostgene"

#' Example covariates (IBDMDB rectum)
#'
#' Covariates of the 64 participants in \code{IBD_OTU}, in the same order.
#'
#' @format A data frame with 64 rows and 3 variables:
#' \describe{
#'   \item{consent_age}{Age at consent (years).}
#'   \item{sex}{Female or Male.}
#'   \item{diagnosis}{CD (Crohn's disease), UC (ulcerative colitis) or nonIBD.}
#' }
#' @source \url{https://ibdmdb.org}
"IBD_cvrt"
