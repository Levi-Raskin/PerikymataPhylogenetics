withSeed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv())
  if (had) old <- get(".Random.seed", envir = globalenv())
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else suppressWarnings(rm(".Random.seed", envir = globalenv())))
  set.seed(seed)
  expr
}

simulateTree <- function(n) {
  age <- rep(0, n)
  parent <- rep(NA_integer_, n)
  members <- as.list(seq_len(n))
  active <- seq_len(n)
  mrca <- matrix(0, n, n)
  t <- 0
  while (length(active) > 1L) {
    k <- length(active)
    t <- t + rexp(1L, choose(k, 2))
    pick <- sample.int(k, 2L)
    a <- active[pick[1L]]
    b <- active[pick[2L]]
    id <- length(age) + 1L
    age[id] <- t
    parent[id] <- NA_integer_
    parent[c(a, b)] <- id
    members[[id]] <- c(members[[a]], members[[b]])
    mrca[members[[a]], members[[b]]] <- t
    mrca[members[[b]], members[[a]]] <- t
    active <- c(active[-pick], id)
  }
  age <- age / t
  mrca <- mrca / t
  names <- sprintf("T%02d", seq_len(n))
  kids <- split(seq_along(parent), parent)
  newick <- function(node) {
    if (node <= n) return(paste0(names[node], ":", format(age[parent[node]] - age[node], digits = 10, scientific = FALSE)))
    inner <- paste(vapply(kids[[as.character(node)]], newick, ""), collapse = ",")
    if (is.na(parent[node])) paste0("(", inner, ");") else paste0("(", inner, "):", format(age[parent[node]] - age[node], digits = 10, scientific = FALSE))
  }
  list(newick = newick(length(age)), names = names, covariance = 1 - mrca)
}

compoundSymmetry <- function(d, rho) (1 - rho) * diag(d) + rho

truthSigmaEvo <- function(kind, d) {
  switch(kind,
    iso = diag(d),
    corr = compoundSymmetry(d, 0.7),
    decay = {
      Q <- withSeed(1000L + d, qr.Q(qr(matrix(rnorm(d * d), d, d))))
      lambda <- 2 * 100^(-(seq_len(d) - 1) / max(d - 1, 1))
      S <- Q %*% (lambda * t(Q))
      (S + t(S)) / 2
    },
    stop("unknown Sigma_evo truth: ", kind))
}

truthIntra <- function(kind, n, d) {
  switch(kind,
    shared = rep(list(0.5 * compoundSymmetry(d, 0.3)), n),
    tip = lapply(seq_len(n), function(i) exp(rnorm(1L, log(0.5), 0.5)) * compoundSymmetry(d, runif(1L, 0, 0.8))),
    stop("unknown intraspecific truth: ", kind))
}

modelIntra <- function(kind, n, d, a, s = 0.5) {
  nu <- d + 2
  lambda0 <- rWishart(1L, nu, (s / nu) * diag(d))[, , 1L]
  draw <- function() rInvWishart(rgamma(1L, a, a) * lambda0, nu)
  list(lambda0 = lambda0, sigma = if (kind == "shared") rep(list(draw()), n) else lapply(seq_len(n), function(i) draw()))
}

simulateDataset <- function(sigmaEvo, intra, n, m) {
  d <- nrow(sigmaEvo)
  tree <- simulateTree(n)
  means <- t(chol(tree$covariance)) %*% matrix(rnorm(n * d), n, d) %*% chol(sigmaEvo)
  traits <- paste0("V", seq_len(d))
  raw <- do.call(rbind, lapply(seq_len(n), function(i) {
    y <- matrix(rnorm(m * d), m, d) %*% chol(intra[[i]]) + matrix(means[i, ], m, d, byrow = TRUE)
    data.frame(species = tree$names[i], y)
  }))
  names(raw) <- c("species", traits)
  sampleMeans <- aggregate(raw[, traits, drop = FALSE], list(species = raw$species), mean)
  sampleMeans <- sampleMeans[match(tree$names, sampleMeans$species), ]
  list(newick = tree$newick, raw = raw, means = sampleMeans, traits = traits, tipMeans = means)
}
