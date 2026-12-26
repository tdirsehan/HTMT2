#' Internal: Distribution-free asymptotic variance-covariance matrix of correlations
#'
#' Large-sample variance-covariance matrix of the unique sample correlations of
#' the columns of `.X`, using the estimator of \insertCite{Steiger1982;textual}{cSEM}.
#'
#' The correlations are taken in lower-triangular order of the
#' correlation matrix of `.X`, the same order used by the HTMT gradient, 
#' so that a gradient vector and this matrix align by position for a
#' delta-method confidence interval, i.e.
#' `Var(f) = t(g) %*% calculateCorVCV(.X) %*% g`.
#'
#' @inheritParams csem_arguments
#'
#' @return The `(L x L)` asymptotic variance-covariance matrix of the correlations,
#'   `L = P(P - 1)/2`, in lower-triangular order.
#'
#' @references
#'   \insertAllCited{}
#'
#' @keywords internal
calculateCorVCV <- function(.X) {
  
  # .X must be standardized
  n <- nrow(.X)
  p <- ncol(.X)
  
  # (i<j) pairs in vech order: (1,2), (1,3), ..., (1,p), (2,3), ...
  indices <- which(lower.tri(diag(p)), arr.ind = TRUE)[, c(2, 1)]
  n_cor <- nrow(indices)
  
  R <- cor(.X)
  
  products <- array(0, dim = c(n, p, p))
  for (i in 1:p) {
    for (j in i:p) {
      products[, i, j] <- .X[, i] * .X[, j]
      products[, j, i] <- products[, i, j]
    }
  }
  
  mu4 <- function(i, j, k, l) mean(products[, i, j] * products[, k, l])
  
  vc_r <- matrix(0, nrow = n_cor, ncol = n_cor)
  
  for (idx1 in 1:n_cor) {
    x <- indices[idx1, 1]
    y <- indices[idx1, 2]
    
    for (idx2 in idx1:n_cor) {
      z <- indices[idx2, 1]
      t <- indices[idx2, 2]
      
      rxy <- R[x, y]
      rzt <- R[z, t]
      
      # Steiger & Hakstian (1982), Eq. 3.4, i dont divide through sd, because the 
      # standardization
      cov_val <- mu4(x, y, z, t) -
        0.5 * rxy * (mu4(x, x, z, t) + mu4(y, y, z, t)) -
        0.5 * rzt * (mu4(x, y, z, z) + mu4(x, y, t, t)) +
        0.25 * rxy * rzt * (mu4(x, x, z, z) + mu4(x, x, t, t) +
                              mu4(y, y, z, z) + mu4(y, y, t, t))
      
      vc_r[idx1, idx2] <- cov_val
      vc_r[idx2, idx1] <- cov_val
    }
  }
  
  vc_r / n
}

#' Internal: Delta-method standard errors of the HTMT
#'
#' Combines the per-construct-pair HTMT gradients with the asymptotic 
#' variance-covariance matrix of the indicator correlations ([calculateCorVCV()]) 
#' into the delta-method standard error of each HTMT, `sqrt(t(g) %*% Sigma %*% g)`. 
#' The variance-covariance matrix is formed once and reused for every pair. 
#' Gradient vectors and variance-covariance matrix share the lower-triangular 
#' ordering of the indicator correlation matrix, so they align by position.
#'
#' No lower bound is imposed on the variance: since `Sigma` is positive
#' semi-definite, `t(g) %*% Sigma %*% g` is non-negative by construction, so a
#' negative value would signal a genuine problem and is deliberately allowed to
#' surface as `NaN` (with a warning) rather than being silently clamped to zero.
#'
#' @inheritParams csem_arguments 
#'
#' @param .gradients A named list of gradient vectors, one per construct pair,
#'   each aligned with the lower triangular of the indicator correlation matrix.
#'
#' @return A named numeric vector of standard errors, one per construct pair.
#'
#' @keywords internal
calculateHTMTasymptoticSE <- function(.gradients, .X) {
  # in forman() the data is standardized so the input argument in the 
  # helper_assess() is always standardized
  Sigma <- calculateCorVCV(.X = .X)          
  vapply(
    .gradients,
    function(g) sqrt(drop(t(g) %*% Sigma %*% g)), # sqrt( t(g) %*% Sigma %*% g )
    numeric(1)
  )
}
#' Internal: Calculate the nth root
#' @noRd
#' 
calculateNthRoot <- function(.x, .n){
  if(.x < 0 && .n %% 2 == 1){
    sign(.x) * abs(.x)^(1/.n)
  } else {
    .x^(1/.n)
  }
}

calculateHTMTcore <- function(
    .object               = NULL,
    .type_htmt            = NULL,
    .absolute             = NULL,
    .gradient           = FALSE,
    .only_common_factors  = NULL
){
  
  if(inherits(.object, "cSEMResults_default")) {
    ## Get relevant quantities
    m <- .object$Information$Model
  } else if(inherits(.object, "cSEMResults_2ndorder")) {
    ## Get relevant quantities
    m <- .object$Second_stage$Information$Arguments_original$.model
  } else {
    stop2(
      "The following error occured in the calculateHTMT() function:\n",
      "`.object` must be of class `cSEMResults`."
    )
  }
  
  if(.only_common_factors) {
    cf_names <- names(m$construct_type[m$construct_type == "Common factor"])
    
    ## Return NA if there are not at least 2 common factors
    if(length(cf_names) < 2) {
      return(NULL)
    }
  } else {
    cf_names <- names(m$construct_type)
  }
  
  cf_measurement <- m$measurement[cf_names, colSums(m$measurement[cf_names, ]) != 0, drop = FALSE]
  
  if(inherits(.object, "cSEMResults_default")) {
    
    i_names <- colnames(cf_measurement)
    S       <- .object$Estimates$Indicator_VCV[i_names, i_names]
    
  } else if(inherits(.object, "cSEMResults_2ndorder")) {
    stop2(
      "The following error occured in the calculateHTMT() function:\n",
      "The HTMT is not (yet) implemented for models containing second-order constructs."
    )
  }
  
  ## Warning if S contains negative and positive correlations within a block
  S_signs    <- cf_measurement %*% (sign(S) - diag(nrow(S))) %*% t(cf_measurement)
  S_elements <- cf_measurement %*% (1 - diag(nrow(S))) %*% t(cf_measurement)
  
  if(any(abs(S_signs) != S_elements)) {
    warning(
      "The following warning occured in the calculateHTMT() function:\n",
      "Intra-block and inter-block correlations between indicators", 
      " must be either all-positive or all-negative.", call. = FALSE)
  }
  
  # Extract names of the indicators belnging to one block
  ind_blocks<-lapply(rownames(cf_measurement),function(x){
    colnames(cf_measurement)[cf_measurement[x,]==1]
  })
  names(ind_blocks)<-rownames(cf_measurement)
  
  # Create pairs of indicator blocks 
  block_pairs <- utils::combn(ind_blocks, 2, simplify = FALSE)
  
  # extract monotrait and heterotrait correlations
  correlations <- lapply(block_pairs, function(x){
    monocortemp<-S[x[[1]],x[[1]],drop=FALSE]
    # Set monotrait-heteromethod cor to one for single-indicator constructs 
    if(nrow(monocortemp)==1){
      monocor1=1 
    }else{
      monocor1<-monocortemp[lower.tri(monocortemp)]
    }
    monocortemp<-S[x[[2]],x[[2]],drop=FALSE]
    # Set monotrait-heteromethod cor to one for single-indicator constructs 
    if(nrow(monocortemp)==1){
      monocor2=1
    }else{
      monocor2<-monocortemp[lower.tri(monocortemp)]
    }
    
    hetcor<-c(S[x[[1]],x[[2]]])
    
    # return correlations as list of vectors containing correlations
    list(monocor1,monocor2,hetcor)
  })
  
  
  
  if(.type_htmt=='htmt2'){
    # calculate geometric mean of the correlations
    avg_cor<-lapply(correlations, function(x){
      sign_identification =1
      # monotrait 1
      if(abs(sum(sign(x[[1]]))) != length(x[[1]])){
        warning2("The monotrait-heteromethod correlations show different signs.\n",
                 "Hence the HTMT2 cannot be calculated.")
      }
      temp1 <- calculateNthRoot(prod(x[[1]]), length(x[[1]]))
      # monotrait 2
      if(abs(sum(sign(x[[2]]))) != length(x[[2]])){
        warning2("The monotrait-heteromethod correlations show different signs.\n",
                 "Hence the HTMT2 cannot be calculated.")
      }
      temp2 <- calculateNthRoot(prod(x[[2]]), length(x[[2]]))
      # heterotrait
      # If all hetertrait correlations are negative take the absolute value
      # and return later the negative htmt value
      if(sum(sign(x[[3]]))==-length(x[[3]])){
        x[[3]] = abs(x[[3]])
        sign_identification = -1
      }
      if(prod(x[[3]]) < 0 && length(x[[3]]) %% 2 == 0){
        warning2("The heterotrait-heteromethod block could not be computed.\n",
                 "Hence the HTMT2 cannot be calculated.")
      }
      temp3 <- calculateNthRoot(prod(x[[3]]), length(x[[3]]))
      
      # return the geometric means
      c(temp1,temp2,temp3,sign_identification)
    })
  }
  
  
  if(.type_htmt=='htmt'){
    # calculate the arithmetic mean of the correlations
    avg_cor<-lapply(correlations, function(x){
      sign_identification =1
      # monotrait 1
      if(abs(sum(sign(x[[1]]))) != length(x[[1]])){
        warning2("The monotrait-heteromethod correlations show different signs.\n",
                 "This may render the HTMT not trustworthy.")
      }
      temp1 <- mean(x[[1]])
      # monotrait 2
      if(abs(sum(sign(x[[2]]))) != length(x[[2]])){
        warning2("The monotrait-heteromethod correlations show different signs.\n",
                 "This may render the HTMT not trustworthy.")
      }
      temp2 <- mean(x[[2]])
      # heterotrait
      # If all hetertrait correlations are negative take the absolute value
      # and return later the negative htmt value
      if(sum(sign(x[[3]]))==-length(x[[3]])){
        x[[3]] = abs(x[[3]])
        sign_identification = -1
      }
      temp3 <- mean(x[[3]])
      
      n1 <- length(x[[1]])
      n2 <- length(x[[2]])
      n3 <- length(x[[3]])
      # return the geometric means
      c(temp1,temp2,temp3,sign_identification, n1, n2, n3)
    })
  }
  
  # Compute HTMT
  htmts <- sapply(avg_cor,function(x){
    x[3]/sqrt(x[1]*x[2]) * x[4]
  })
  
  if(.gradient == TRUE){
    if(.type_htmt == "htmt2"){
      warning2("Asymptotic confidence intervals are not available for the htmt2 yet.")
    }
    if(.type_htmt == "htmt"){
      # Build each gradient over the FULL indicator correlation matrix 
      Sfull <- .object$Estimates$Indicator_VCV
      lt   <- lower.tri(Sfull)
      ind  <- rownames(Sfull)
      rows <- ind[row(Sfull)[lt]]
      cols <- ind[col(Sfull)[lt]]
      
      gradients <- lapply(seq_along(block_pairs), function(p){
        A    <- block_pairs[[p]][[1]]   # indicators of construct 1
        B    <- block_pairs[[p]][[2]]   # indicators of construct 2
        x    <- avg_cor[[p]]            # c(a, b, c, sign, n1, n2, n3)
        htmt <- htmts[p]
        if(!is.finite(htmt)){
          warning2("The asymptotic confidence interval cannot be calculated ", 
                   "as the HTMT is undefined.")
        }
        # A block-average is the mean of its correlations, so its scalar
        # derivative is shared by each correlation it averages over.
        g <- numeric(length(rows))
        g[(rows %in% A) & (cols %in% A)]   <- -htmt / (2 * x[1] * x[5])  # intra 1
        g[(rows %in% B) & (cols %in% B)]   <- -htmt / (2 * x[2] * x[6])  # intra 2
        g[((rows %in% A) & (cols %in% B)) |
            ((rows %in% B) & (cols %in% A))] <-  1 / (x[7] * sqrt(x[1] * x[2]))  # inter
        g
      })
      names(gradients) <- utils::combn(names(ind_blocks), 2,
                                       FUN = function(z) paste(z, collapse = "__"))
    }
  }
  
  # Sort HTMT values in matrix
  out<-matrix(0,
              nrow=length(names(ind_blocks)),
              ncol=length(names(ind_blocks)),
              dimnames=list(names(ind_blocks),names(ind_blocks)))
  out[lower.tri(out)]<-htmts
  
  if(.absolute) {
    out <- abs(out)
  }
  diag(out) <- 1
  # Expose the delta-method gradients (named vectors, keyed by correlation) so
  # downstream code can form Var(HTMT) = t(g) %*% Sigma %*% g. Attached as an
  # attribute so `out` still behaves as the plain HTMT matrix required by the
  # bootstrap `.user_funs` path; only set when asymptotic inference is requested.
  if(.gradient == TRUE && .type_htmt == "htmt"){
    attr(out, "gradients") <- gradients
  }
  out
} 
