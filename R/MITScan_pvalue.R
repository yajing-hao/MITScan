#' Compute p-values from MITScan score test statistics
#'
#' MITScan_pvalue() takes the matrix returned by MITScan_ZINB() or MITScan_ZIP()
#' into p-values.
#' The score test statistics are divided by the genomic control factor
#' lambda = max(GC, 1), where GC is the mean of permuted score test statistics.
#' P-values are obtained from the chi-squared distribution with 1 df,
#' and adjusted p-values are computed by \code{\link[stats]{p.adjust}} over all
#' non-missing pairs jointly; pairs with missing score test statistics
#' are excluded from the number of tests and remain NA.
#'
#' @param res A matrix returned by MITScan_ZINB() or MITScan_ZIP().
#' Rows and columns represent X (Eg. host gene names) and Y (Eg. OTU names).
#' The last row contains the mean of permuted score test statistics.
#' @param padj_method Character string specifying the multiple-testing
#'   adjustment method passed to \code{\link[stats]{p.adjust}}.
#'   Default is `"BH"`.
#' 
#' @return A data frame with one row per host gene and OTU pair and the
#' following columns:
#' \describe{
#'   \item{X}{Name of the feature in A (e.g. host gene).}
#'   \item{Y}{Name of the count outcome in Ymat (e.g. OTU).}
#'   \item{score}{Score test statistic.}
#'   \item{pvalue}{P-value based on the genomic-control-corrected score statistic.}
#'   \item{padj}{Adjusted p-value across all non-missing OTU-gene pairs.}
#'   \item{GC}{Mean permuted score test statistic for the OTU.}
#' }
#'
#' @examples
#' OTU = IBD_OTU
#' hostgene = IBD_hostgene
#' cvrt = IBD_cvrt
#' zinb1 = MITScan_ZINB(Ymat=OTU, X=cvrt, Z=NULL, A=hostgene, perm=2, no_cores=8, seed=1)
#' zinb1_pvalue = MITScan_pvalue(zinb1, padj_method="BH")
#'
#' @importFrom stats pchisq p.adjust p.adjust.methods
#'
#' @export
MITScan_pvalue = function(res, padj_method="BH") {
    padj_method = match.arg(padj_method, p.adjust.methods)
    res = as.matrix(res)
    if (rownames(res)[nrow(res)] != "GC") {
    stop("the last row of res must be the GC row returned by MITScan_ZINB() or MITScan_ZIP()")
    }
    score = res[-nrow(res), , drop=FALSE]
    GC = res[nrow(res), ]
    lambda = pmax(GC, 1)
    pvalue = pchisq(sweep(score, 2, lambda, "/"), df=1, lower.tail=FALSE)

    result <- data.frame( 
        X = rep(rownames(score), times = ncol(score)),
        Y = rep(colnames(score), each = nrow(score)),
        score = as.vector(score),
        pvalue = as.vector(pvalue),
        padj = NA_real_,
        GC = rep(GC, each = nrow(score)),
        stringsAsFactors = FALSE
    )
    nonmissing <- !is.na(result$pvalue)

    result$padj[nonmissing] <- p.adjust(
    result$pvalue[nonmissing],
    method = padj_method
    )

  return(result)

}
