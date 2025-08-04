# ---------------------------------------------------------------------------- #
# function to generate MNLFA data with multidimensional noninvariance
# ---------------------------------------------------------------------------- #
library("MASS")

genData <- function(
    sample_size = c(8000),        # n = sample size 
    q = c(3),                     # number of grouping variables
    r = c(1),                     # number of factors (r)
    factor_means = c(0),          # means of latent factors 
    factor_variances = c(1),      # variances of latent factors 
    factor_correlations = c(0.2), # correlations among latent factors
    items_per_factor = c(12),     # number of items per [r] factor
    p = items_per_factor * r,     # total number of items [p]
    int = c(0.2),                 # intercepts of observed indicators 
    b = c(0.95),                  # factor loadings 
    resid_means = c(0),           # residual variance means 
    resid_variances = c(0.1),     # residual variance variances 
    resid_correlations = c(0),    # correlations among residual variance
    prop_mod_item_ints = c(0),    # proportion of item intercepts moderated
    b_mod_item_ints = c(0.0),     # moderation size of item intercepts 
    prop_mod_fload = c(0),        # proportion of factor loadings moderated
    b_mod_fload = c(0.0),         # moderation size of factor loadings
    b_mod_fmean = c(0.0),         # moderation size of factor mean
    b_mod_fvar = c(0.0),          # moderation size of factor variance
    ...
)
{
  
  p <- items_per_factor * r     # total number of items [p]
  n_items_moderated <- prop_mod_item_ints * items_per_factor # total number of items moderated
  
  for(i in 1:q) {
    assign(
      paste0("g",i), 
      rbinom(n=sample_size, size=i, prob=0.5)
    )
  }
  
  d <- data.frame(id = 1:sample_size, mget(ls(pattern = "^g")))
  d$g123 <- d$g1 * d$g2 * d$g3
  q <- length(d[,grep("^g", colnames(d))])
  q
  
  # which item intercepts are moderated by which covariates by what effect size?
  mod_item_ints <- data.frame(
    item = rep(c(1,2), each=q),
    mod = c("g1","g2","g3","g123"),
    effect = c(.2,-.2,.2,-.1)
  )
  mod_item_ints
  
  
  # which factor loadings are moderated by which covariates? 
  mod_fload <- data.frame(
    item = rep(c(3,4), each=q),
    mod = c("g1","g2","g3","g123"),
    effect = c(-.15,.15,-.15,.1)
  )
  mod_fload
  
  
  # factor mean is moderated by which covariates? 
  mod_fmean <- data.frame(
    mod = c("g1","g2","g3","g123"),
    effect = c(-.3,.3,-.3,.2)
  )
  mod_fmean
  
  
  # factor variance is moderated by which covariates?
  mod_fvar <- data.frame(
    mod = c("g1","g2","g3","g123"),
    effect = c(0,0,0,0)
  )
  mod_fvar
  
  
  ### define matrices 
  ### factor mean: alpha = r*1 vector of latent factor means
  alpha <- matrix(c(factor_means), nrow=r, ncol=1)
  
  ### factor variance: psi = r*r matrix of latent factor variances/covariances 
  psi <- diag(x = factor_variances, nrow = r, ncol = r)
  psi[psi == 0] <- factor_correlations
  
  ### item intercepts: nu = p-dimensional vector of item intercepts
  nu <- matrix(seq(from=1.5, to=-1.5, length.out=p), nrow=p, ncol=1)
  
  ### factor loadings: lambda = p*r matrix of factor loadings (no crossloading)
  lambda <- matrix(1, nrow = items_per_factor, ncol = r)
  lambda <- diag(r) %x% lambda
  lambda[lambda == 1] <- b
  
  ### item residual means: e = p*1 vector of residual means 
  e_means <- rep(resid_means, times = p)
  
  ### item residual variance: theta = p*p matrix of residual variances/covariances 
  theta <- diag(x = resid_variances, nrow=p, ncol=p)
  
  ### (model-implied) variance-covariance matrix: sigma [p*p]
  sigma <- lambda %*% psi %*% t(lambda) + theta 
  
  
  # allow for covariate moderation of parameters via matrix algebra 
  x <- as.matrix(d[,grep("^g", colnames(d))])
  xnames <- colnames(x)
  q <- ncol(x)
  
  
  ### covariate moderation of item intercepts 
  nu_0 <- matrix(c(nu), nrow=p, ncol=1)
  
  kappa <- matrix(rep(0, times=p*q), nrow=p, ncol=q)
  colnames(kappa) <- xnames
  
  for(i in 1:length(mod_item_ints$item)) {
    kappa[mod_item_ints$item[i], mod_item_ints$mod[i]] <- mod_item_ints$effect[i]
  }
  
  # item intercepts (moderated)
  nu_i <- as.vector(nu_0) + x %*% t(kappa)
  
  # for item intercepts that are moderated, leave as is
  # for item intercepts that are not moderated, give some random variability
  for(i in 1:p) {
    if(i %in% mod_item_ints$item) {
      nu_i[,i] <- nu_i[,i]
    } else {
      nu_i[,i] <- rnorm(n=1, mean = int + rnorm(n=1, mean=0, sd=1), sd=0)
    }
  }
  
  ### covariate moderation of factor mean
  # baseline factor mean
  alpha_0 <- matrix(c(alpha), nrow=r, ncol=1)
  
  gamma <- matrix(rep(0, times=r), nrow=r, ncol=q)
  colnames(gamma) <- xnames
  
  for(i in 1:length(mod_fmean$mod)) {
    gamma[, mod_fmean$mod[i]] <- mod_fmean$effect[i]
  }
  
  # factor means (moderated)
  alpha_i <- as.vector(alpha_0) + x %*% t(gamma)
  
  
  ### covariate moderation of factor variance
  # baseline factor variance
  psi_0 <- matrix(c(psi), nrow=r, ncol=r)
  
  beta <- matrix(rep(0, times=q), nrow=q, ncol=1)
  row.names(beta) <- xnames
  
  for(i in 1:length(mod_fvar$mod)) {
    beta[mod_fvar$mod[i],] <- mod_fvar$effect[i]
  }
  
  # factor variance (moderated)
  psi_i <- as.vector(psi_0) * exp(x %*% beta)
  
  
  ### covariate moderation of factor loadings 
  lambda_0 <- matrix(c(lambda), nrow=p, ncol=1)
  
  # omega = p*q matrix of regression coefficients 
  omega <- matrix(rep(0, times=p), nrow=p, ncol=q)
  colnames(omega) <- xnames
  
  for(i in 1:length(mod_fload$item)) {
    omega[mod_fload$item[i], mod_fload$mod[i]] <- mod_fload$effect[i]
  }
  
  # factor loadings (moderated)
  lambda_i <- as.vector(lambda_0) + x %*% t(omega)
  
  # for factor loadings that are moderated, leave as is
  # for factor loadings that are not moderated, give some random variability
  for(i in 1:p) {
    if(i %in% mod_fload$item) {
      lambda_i[,i] <- lambda_i[,i]
    } else {
      lambda_i[,i] <- rnorm(n=1, mean = b + rnorm(n=1, mean=0, sd=0.3), sd=0)
    }
  }
  
  ### convert CFA parameters into IRT parameters
  ### factor means: eta ~  N(alpha, psi) [n*r]
  eta <- rnorm(n=sample_size, mean=alpha_i, sd=sqrt(psi_i))
  
  ### residuals: e ~ N(0, theta) [n*p]
  e <- mvrnorm(n=sample_size, mu=e_means, Sigma=theta)
  
  ### observed scores:  y = [n*p] of observed item values
  y <- matrix(NA, nrow=sample_size, ncol=p)
  logit_y <- matrix(NA, nrow=sample_size, ncol=p)
  
  for(i in 1:sample_size) {
    for(j in 1:p) {
      
      # use Equations 8a-8c from kush (2022)
      logit_y[i,j] <- lambda_i[i,j] * (eta[i] - (-nu_i[i,j] / lambda_i[i,j]))
      y[i,j] <- exp(logit_y[i,j]) / (1 + exp(logit_y[i,j]))
      y[i,j] <- rbinom(n=1, size=1, prob=y[i,j])
      
    }
  }
  
  colnames(y) <- paste("x",1:p, sep = "")
  d <- data.frame(d, y, eta)
  write.table(d, "mydata.csv", sep=",", row.names=F, col.names=F)
  return(d)
}
# ---------------------------------------------------------------------------- #