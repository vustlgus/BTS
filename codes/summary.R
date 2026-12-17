# Settings
n_set <- c(5000)
type_set <- c("ex")
noise_set <- c("high")

max_rplc <- 25

# Summarize each setting
for (n in n_set) {
  for (type in type_set) {
    for (noise in noise_set) {

      summary_df <- data.frame(
        Rep_ID = integer(),
        elapsed_time = numeric(),
        lmse = numeric(),
        mean_tau = numeric(),
        mean_lambda = numeric(),
        mean_sigma2 = numeric(),
        mean_k = numeric()
      )

      time_log_path <- sprintf("time/n%d/timelog_PS_%s%s.RDS", n, type, noise)
      time_matrix <- NULL
      if (file.exists(time_log_path)) {
        time_matrix <- readRDS(time_log_path)
      }

      for (rplc in 1:max_rplc) {
        fit_file <- sprintf("RDS/n%d/PS_%s%s_rplc%d.RDS", n, type, noise, rplc)
        data_file <- sprintf("data/n%d/dat_%s%s_rplc%d.RData", n, type, noise, rplc)

        if (file.exists(fit_file) && file.exists(data_file)) {

          print(rplc)
          MCMC.res <- readRDS(fit_file)
          load(data_file)

          total_iter <- length(MCMC.res$tausamples)
          post_samples <- ncol(MCMC.res$testpredictions)
          burnin <- total_iter - post_samples
          idx <- (burnin + 1):total_iter

          mean_tau    <- mean(MCMC.res$tausamples[idx])
          mean_lambda <- mean(MCMC.res$gsamples[idx])
          mean_sigma2 <- mean(MCMC.res$sigma_2samples[idx])
          mean_k      <- mean(MCMC.res$ksamples[idx])

          avg_predictions <- rowMeans(MCMC.res$testpredictions)
          z_true <- Simulation$testdata$z
          lmse <- log(mean((z_true - avg_predictions)^2))

          elapsed_time <- NA
          if (!is.null(time_matrix)) {
            time_row <- which(time_matrix[, 1] == rplc)
            if (length(time_row) > 0) {
              elapsed_time <- time_matrix[time_row, 2]
            }
          }

          summary_df <- rbind(summary_df, data.frame(
            Rep_ID       = rplc,
            elapsed_time = elapsed_time,
            lmse         = lmse,
            mean_tau     = mean_tau,
            mean_lambda  = mean_lambda,
            mean_sigma2  = mean_sigma2,
            mean_k       = mean_k
          ))

          rm(MCMC.res, Simulation, avg_predictions)
        }
      }

      if (nrow(summary_df) > 0) {
        save_rds_path <- sprintf("RDS/n%d/Summary_PS_%s%s.RDS", n, type, noise)
        save_csv_path <- sprintf("RDS/n%d/Summary_PS_%s%s.csv", n, type, noise)

        saveRDS(summary_df, save_rds_path)
        write.csv(summary_df, save_csv_path, row.names = FALSE)

        cat(sprintf("[성공] %s 생성 완료 (총 %d개의 replication 취합)\n",
                    save_rds_path, nrow(summary_df)))
      } else {
        cat(sprintf("[알림] n=%d, type=%s, noise=%s 에 해당하는 파일이 없습니다.\n",
                    n, type, noise))
      }

    }
  }
}
