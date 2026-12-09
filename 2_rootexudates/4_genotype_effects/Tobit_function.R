tobit_logistic <- function(
  metabolites,
  meta_data,
  formula,
  ref = "WT",
  test = "two-sided",
  presence_absence = TRUE
) {
  X <- model.matrix(as.formula(formula), data = meta_data)
  p <- nrow(metabolites)
  k <- ncol(X)
  n <- nrow(X)
  meta_data <- data.frame(sample_id = rownames(meta_data), meta_data)

  # Setting detection limits an initial values for sigma
  d <- apply(metabolites, 1, function(x) min(log(x)[x != 0]) - 0.1)

  empty_matrix <- function(metabolites, X) {
    k <- ncol(X)
    empty_mat <- matrix(NA, nrow(metabolites), k)
    colnames(empty_mat) <- colnames(X)
    rownames(empty_mat) <- rownames(metabolites)
    return(empty_mat)
  }

  beta_est_pa <- NULL
  p_vals_pa <- NULL

  if (presence_absence) {
    beta_est_pa <- empty_matrix(metabolites, X)
    p_vals_pa <- empty_matrix(metabolites, X)
  }

  # Estimating beta and sigma
  sigma_est <- rep(NA, nrow(metabolites))
  beta_est <- empty_matrix(metabolites, X)
  p_vals <- empty_matrix(metabolites, X)
  resid_list <- list()
  resid_no_cens <- list()

  for (i in 1:p) {
    cat(i, "\r")
    y <- t(log(metabolites[i, ]))
    y <- data.frame(sample_id = rownames(y), y)
    df <- base::merge(meta_data, y, by = "sample_id")
    colnames(df)[ncol(df)] <- "intensity"

    dt <- data.table(df)
    dt <- dt[order(Genotype)]
    dt[, pres := ifelse(intensity == -Inf, 0, 1)]
    check <- dt[, .(all_zero = mean(intensity == -Inf) == 1), Genotype]

    if (presence_absence) {
      pres_abs <- logistf::logistf(pres ~ Genotype, data = dt)
      beta_est_pa[i, ] <- pres_abs$coefficients
      p_vals_pa[i, ] <- pres_abs$prob
    }

    if (check$all_zero[1] == FALSE & all(check$all_zero[-1]) == FALSE) {
      pres_gt <- check$Genotype[!check$all_zero]
      dt <- dt[Genotype %in% pres_gt]

      v <- vglm(
        intensity ~ Genotype,
        data = dt,
        family = tobit(Lower = d[i], imethod = 2)
      )
      res <- coef(summary(v))
      rownames(res) <- gsub(":1", "", rownames(res))
      idx <- rownames(res)[-2]

      if (test == "one-sided") {
        p_vals_tobit <- pt(-res[idx, 3], df = nrow(dt) - ncol(X))
      } else if(test == "two-sided"){
        p_vals_tobit <- 2*pt(-abs(res[idx, 3]), df = nrow(dt) - ncol(X))
      }

      sigma_est[i] <- exp(res[2, 1])
      beta_est[i, idx] <- res[idx, 1]
      p_vals[i, idx] <- p_vals_tobit

      eta <- predict(v)
      mu <- eta[, 1]
      sigma <- exp(eta[, 2])
      y_obs <- dt$intensity
      cens_idx <- y_obs == -Inf
      z <- (d[i] - mu)/sigma

      gen_resid <- (y_obs - mu)/sigma
      gen_resid[cens_idx] <- -dnorm(z[cens_idx]) / (1 - pnorm(z[cens_idx]))

      dt[, ":="(
        Feature = rownames(metabolites)[i],
        Residuals = gen_resid,
        intensity = exp(intensity)
      )]
      resid_list[[i]] <- dt
    }
  }

  result <- data.frame(beta_est, sigma = sigma_est, d = d)

  out <- list(
    res = result,
    p_vals = p_vals,
    beta_est_pa = beta_est_pa,
    p_vals_pa = p_vals_pa,
    resid = resid_list,
    resid_no_cens = resid_no_cens
  )

  return(out)
}