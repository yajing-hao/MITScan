#' Perform score-based genome-wide association analysis using zero-inflated negative binomial models
#'
#' MITScan_ZINB() performs score-based genome-wide association analysis
#' across all OTU abundances and host genes using zero-inflated negative binomial models,
#' and returns a matrix where the (i,j) element of the matrix represents
#' the score test statistic for the i-th host gene and the j-th OTU abundance.
#'
#' @param Ymat A matrix of OTU abundances from 16S rRNA sequencing.
#' Rows and columns represent OTU names and samples, respectively.
#' @param X A matrix of covariates related to the count component.
#' @param Z A matrix of covariates related to the zero component.
#' @param A A matrix of host gene expression from RNA-Seq.
#' Rows and columns represent host gene names and samples, respectively.
#' @param perm An integer indicating the number of permutations for genomic control.
#' @param no_cores An integer indicating the number of cores for parallel calculations.
#' @param seed An integer specifying the seed for random number generation.
#' @param r0 A number in (0, 1]. Host gene--OTU pairs with r >= r0 are excluded (set to NA),
#' where r = 1 - I/I0 is the proportion of the information for the host gene effect
#' attributable to the estimation of the null-model parameters (I is the adjusted
#' information and I0 the unadjusted one). Values of r close to 1 indicate numerically
#' unstable score statistics. The default 0.95 follows the paper; r0 = 1 keeps all pairs
#' with positive information. The same rule is applied to the permuted statistics.
#'
#' @return A matrix of score test statistics across all OTU abundances and host genes.
#' Rows and columns represent host gene names and OTU names, respectively.
#' The last row ("GC") contains the mean of permuted score test statistics for each OTU.
#'
#' @examples
#' OTU = IBD_OTU
#' hostgene = IBD_hostgene
#' cvrt = IBD_cvrt
#' zinb1 = MITScan_ZINB(Ymat=OTU, X=cvrt, Z=NULL, A=hostgene, perm=2, no_cores=8, seed=1)
#'
#' @import pscl
#' @import parallel
#' @importFrom stats coef model.matrix
#'
#' @export
MITScan_ZINB = function(Ymat, X=NULL, Z=NULL, A, perm, no_cores=64, seed=1, r0=0.95) {
  Ymat = as.matrix(round(Ymat))
  if (is.null(X)) {
    X = matrix(1, nrow=ncol(Ymat), ncol=1)
  } else {
    X = model.matrix(~., data.frame(X))
  }
  if (is.null(Z)) {
    Z = matrix(1, nrow=ncol(Ymat), ncol=1)
  } else {
    Z = model.matrix(~., data.frame(Z))
  }
  A = as.matrix(A)
  A = scale(t(A), center=TRUE, scale=FALSE)
  set.seed(seed)
  permA = function(A) {A[sample(1:nrow(A), replace=FALSE),]}
  Ap = do.call(cbind, replicate(perm, permA(A), simplify=FALSE))

  clust = makeCluster(no_cores)
  clusterEvalQ(clust, library(pscl))
  res = parApply(clust, Ymat, 1, scorep.zinb, X, Z, A, Ap, r0)
  stopCluster(clust)
  rownames(res) = c(unlist(colnames(A)), "GC")
  return(res)
}



#' Compute score test statistics for a given OTU across host genes using zero-inflated negative binomial models
#'
#' scorep.zinb() computes score test statistics for a given OTU
#' across all host genes using zero-inflated negative binomial models,
#' and return a vector where the i-th element of the vector represents
#' the score test statistic for the i-th host gene and the given OTU.
#'
#' @param Y A vector of abundances for a given OTU.
#' @param X A matrix of covariates related to the count component.
#' @param Z A matrix of covariates related to the zero component.
#' @param A A matrix of host gene expression from RNA-Seq.
#' Rows and columns represent host gene names and samples, respectively.
#' @param Ap A matrix of permuted host gene expression.
#' @param r0 A number in (0, 1]. Host gene--OTU pairs with r >= r0 are excluded (set to NA),
#' where r = 1 - I/I0 is the proportion of the information for the host gene effect
#' attributable to the estimation of the null-model parameters (I is the adjusted
#' information and I0 the unadjusted one). Values of r close to 1 indicate numerically
#' unstable score statistics. The default 0.95 follows the paper; r0 = 1 keeps all pairs
#' with positive information. The same rule is applied to the permuted statistics.
#'
#' @return A vector of score test statistics for a given OTU across all host genes
#' and the mean of permuted score test statistics.
#' All values are NA if fitting the null model, or computing the statistics,
#' gives an error or a warning.
#'
#' @import pscl
#'
#' @export
scorep.zinb = function(Y, X, Z, A, Ap, r0=0.95) {
  # The null model is treated as failed (all statistics NA for this OTU) if the fit
  # or the score computation gives an error or a warning, e.g. non-convergence of
  # zeroinfl() or a singular Hessian.
  we = tryCatch({
    zinb1 = zeroinfl(Y ~ 0 + X | 0 + Z, dist="negbin", link="logit")
    xp = ncol(X)
    zp = ncol(Z)
    mui = as.numeric(exp(X %*% coef(zinb1)[1:xp]))
    lambdai = as.numeric(exp(Z %*% coef(zinb1)[(xp+1):(xp+zp)]))
    theta1 = zinb1[["theta"]]
    t1 = theta1 / (theta1 + mui)
    t2 = t1^theta1

    Sbeta = (Y==0) * (-mui*t1*t2/(lambdai+t2)) +  (Y>0) * (Y-mui)*t1
    S = colSums(Sbeta*A)

    Dbeta = ifelse(Y==0, -((mui-1)*lambdai*t1^2*t2-t1^2*t2^2)*mui/(lambdai+t2)^2,
                   theta1*(theta1+Y)*mui/(theta1+mui)^2)
    Dbg = ifelse(Y==0, -t1*t2*mui*lambdai/(lambdai+t2)^2, 0)
    Dbt = ifelse(Y==0, -(lambdai*t1*t2*log(1/t1) - mui/theta1*t1*t2*(lambdai*(theta1+1)/(theta1+mui) + t1*t2/theta1))*mui/(lambdai+t2)^2,
                 -(Y-mui)*mui/(theta1+mui)^2)
    Dbeta = ifelse(is.na(Dbeta), 0, Dbeta)
    Dbg = ifelse(is.na(Dbg), 0, Dbg)
    Dbt = ifelse(is.na(Dbt), 0, Dbt)

    i1 = -solve(zinb1[["optim"]][["hessian"]])
    i2 = colSums(Dbeta*A^2)
    i3 = t(X) %*% diag(Dbeta) %*% A
    i4 = t(Z) %*% diag(Dbg) %*% A
    i5 = colSums(theta1*Dbt*A)
    i6 = rbind(i3,i4,i5)
    i7 = apply(i6, 2, function(x) {t(x) %*% i1 %*% x})
    I = i2 - i7
    r = i7 / i2
    I = ifelse(I>0 & r<r0, I, NA)

    Sp = colSums(Sbeta*Ap)
    i2p = colSums(Dbeta*Ap^2)
    i3p = t(X) %*% diag(Dbeta) %*% Ap
    i4p = t(Z) %*% diag(Dbg) %*% Ap
    i5p = colSums(theta1*Dbt*Ap)
    i6p = rbind(i3p,i4p,i5p)
    i7p = apply(i6p, 2, function(x) {t(x) %*% i1 %*% x})
    Ip = i2p - i7p
    rp = i7p / i2p
    Ip = ifelse(Ip>0 & rp<r0, Ip, NA)
  }, error = function(e) {e}, warning = function(w) {w})

  if (inherits(we, "error") || inherits(we, "warning")) {
    return(rep(NA, ncol(A)+1))
  } else {
    m1 = S^2/I
    m2 = Sp^2/Ip
    m2 = m2[!is.na(m2)]
    return(c(round(m1, 2), mean(m2)))
  }
}
