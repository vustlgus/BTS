# Setup
library(ggplot2)
library(viridisLite)

print("Loading packages completed")

source("codes/R_functions/BirthDeathMCMC_new.R")

print("Source codes are loaded")

# Arguments: type, noise, data size
args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 3) {
  type <- args[1]
  noise <- args[2]
  datsize <- as.numeric(args[3])
  cat(sprintf(">>> Running with arguments: type = %s, noise = %s, data size = %d\n", type, noise, datsize))
} else {
  cat(">>> No arguments provided. Check command line.\n")
}

model <- "PS"
TARGET_SUCCESS <- 25
MAX_DATA_INDEX <- 25
success_count <- 0
failed_replications <- c()

# Output paths
for (dir in c("RDS", "time", "plt")) {
  dir.create(sprintf("%s/n%d", dir, datsize), recursive = TRUE, showWarnings = FALSE)
}

time_log_path <- sprintf("time/n%d/timelog_%s_%s.RDS", datsize, model, paste0(type, noise))
time_matrix <- matrix(0, nrow = 0, ncol = 2)
colnames(time_matrix) <- c("Rep_ID", "Duration_Sec")

summary_log_path <- sprintf("RDS/n%d/%s_%s.RDS", datsize, model, paste0(type, noise))
summary_out <- matrix(0, nrow = 0, ncol = 7)
colnames(summary_out) <- c("Rep_ID", "elapsed_time", "lmse", "mean_tau", "mean_lambda", "mean_sigma2", "mean_k")

cat(sprintf("=== Start Replication Fitting (Target: %d successes) ===\n", TARGET_SUCCESS))
cat(sprintf("=== Configured: Function Type = %s, Error Noise = %s , Data Size = %d ===\n", type, noise, datsize))
cat(sprintf("=== Logs will be saved to: %s / %s ===\n", time_log_path, summary_log_path))

# Initial values and hyperparameters
inits = list("n_b_init" = 3, "n_i_init" = 3, "sigma2_init" = 0.5, "g_init" = 10, "tau_init" = 0.5, "eta_init" = 0)
prior = list("c_g" = 1, "a_sigma" = 0.001, "b_sigma" = 0.001, "delta" = 1000, "c_B" = 1, "c_I" = 1)

# Fit each replication
set.seed(123)

for(rplc in 1:MAX_DATA_INDEX){

  if(success_count >= TARGET_SUCCESS){
    cat(sprintf("\n>>> Target reached! (%d successes). Stopping loop.\n", success_count))
    break
  }

  tryCatch({
    file_path <- sprintf("data/n%d/dat_%s%s_rplc%d.RData", datsize, type, noise, rplc)
    if(!file.exists(file_path)) {
      stop("Data file not found")
    }

    load(file = file_path)
    traindata = Simulation[['traindata']] ; testdata = Simulation[['testdata']]
    if(nrow(traindata) != datsize) stop("Incorrect Data Dimension")
    Polygon = Simulation[['domain']] ;segments = Simulation[['segments']]

    # Rescale coordinates to the unit square
    x.min = min(Polygon[,1]) ; x.max = max(Polygon[,1])
    y.min = min(Polygon[,2]) ; y.max = max(Polygon[,2])

    Polygon[,1] = (Polygon[,1] - x.min) / (x.max - x.min)
    Polygon[,2] = (Polygon[,2] - y.min) / (y.max - y.min)

    traindata[,1] = (traindata[,1] - x.min) / (x.max - x.min)
    traindata[,2] = (traindata[,2] - y.min) / (y.max - y.min)

    testdata[,1] = (testdata[,1] - x.min) / (x.max - x.min)
    testdata[,2] = (testdata[,2] - y.min) / (y.max - y.min)

    y = traindata[,ncol(traindata)]; Z = as.matrix(traindata[,c(1,2)]); Z_pred = as.matrix(testdata[,c(1,2)])

    cat(sprintf("\n[Data %d | type=%s, noise=%s | Progress: %d/%d] Starting model fitting... \n",
                rplc, type, noise, success_count + 1, TARGET_SUCCESS))

    info <- list("type" =type, "noise" = noise, "datsize" = datsize)

    start_time <- Sys.time()

    n_mcmc_sample <- ifelse(type == "ft", 6000, 9000)
    nburnin <- ifelse(type == "ft", 3000, 6000)

    MCMC.res <- fitABT(y = y, Z = Z, Z_pred = Z_pred,
                       Polygon = Polygon, segments = segments,
                       inits = inits, prior = prior,
                       n_mcmc_sample = n_mcmc_sample, nburnin = nburnin,
                       d = 5, r = 1, h_B = 0.01, r_I = 0.01, info = info, verbose = T, seed = 111)

    end_time <- Sys.time()
    duration <- as.numeric(difftime(end_time, start_time, units = "secs"))

    savedir <- sprintf("RDS/n%d/%s_%s%s_rplc%d.RDS", datsize, model, type, noise, rplc)
    saveRDS(MCMC.res, savedir)

    tausamples = MCMC.res[['tausamples']]
    gsamples = MCMC.res[['gsamples']]
    sigma_2samples = MCMC.res[['sigma_2samples']]
    ksamples = MCMC.res[['ksamples']]
    etasamples = MCMC.res[['etasamples']]
    testpredictions = MCMC.res[['testpredictions']]
    logevitracker = MCMC.res[['logevitracker']]
    logpost = MCMC.res[['logpost']]
    Triangles = MCMC.res[['lastTri']]

    n_mcmc_sample = length(tausamples)
    nburnin = length(tausamples) - ncol(testpredictions)

    avg.predictions = rowMeans(testpredictions[,1:(n_mcmc_sample - nburnin)])
    lmse_result = log(mean( (testdata[,3] - avg.predictions)^2 ))
    print(paste("LMSE:", round(mean(lmse_result), 2)))

    current_summary <- c(rplc, duration, round(mean(lmse_result),2),
                         mean(tausamples[(nburnin+1):n_mcmc_sample]),
                         mean(gsamples[(nburnin+1):n_mcmc_sample]),
                         mean(sigma_2samples[(nburnin+1):n_mcmc_sample]),
                         mean(ksamples[(nburnin+1):n_mcmc_sample]))

    summary_out <- rbind(summary_out, current_summary)
    saveRDS(summary_out, summary_log_path)

    time_matrix <- rbind(time_matrix, c(rplc, duration))
    saveRDS(time_matrix, time_log_path)

    # Plotting
    par(mar = c(2,2,2,2), oma = c(2,2,2,2))

    # plt1: log-likelihood and log-posterior traces
    png(sprintf("plt/n%d/%s_%s%s_rplc%d_plt1.png", datsize, model, type, noise, rplc),width = 800, height = 600)
    par(mfrow=c(2,3))
    ts.plot(logevitracker,main="log-likelihood",ylab="")
    ts.plot(logpost, main="log-posterior",ylab="")
    ts.plot(logpost[ (nburnin+1) : n_mcmc_sample] - logevitracker[(nburnin+1): n_mcmc_sample], main="logpost-logevi", ylab="")
    ts.plot(logevitracker[(nburnin+1): n_mcmc_sample],main="logevi after burn-in",ylab="")
    ts.plot(logpost[ (nburnin+1) : n_mcmc_sample],main="logpost after burn-in",ylab="")
    ts.plot(lmse_result, main="lmse", ylab="")
    dev.off()

    # plt2: parameter traces
    png(sprintf("plt/n%d/%s_%s%s_rplc%d_plt2.png", datsize, model, type, noise, rplc),width = 800, height = 600)
    par(mfrow=c(2,4))
    ts.plot(ksamples)
    hist(ksamples[(nburnin+1):n_mcmc_sample],main="# of selected nodes after burnin")
    ts.plot(sigma_2samples)
    hist(sigma_2samples[(nburnin+1):n_mcmc_sample],main="sigma^2 samples after burnin")
    ts.plot(tausamples)
    hist(tausamples[(nburnin+1):n_mcmc_sample],nclass=20,main="tau samples after burnin")
    ts.plot(gsamples)
    hist(gsamples[(nburnin+1):n_mcmc_sample],main="lambda samples after burnin")
    dev.off()

    # plt3: posterior mean prediction
    png(sprintf("plt/n%d/%s_%s%s_rplc%d_plt3.png", datsize, model, type, noise, rplc),width = 600, height = 450)
    predfunction = cbind(testdata$s1, testdata$s2, avg.predictions)
    colnames(predfunction) = c("s1", "s2", "z")
    predplt <- ggplot(as.data.frame(predfunction), aes(x = s1, y = s2)) + geom_point(aes(col = z)) +
      scale_colour_gradientn(colours=c(viridis(20))) +
      labs(title=paste("Proposed model, ", "lmse = ",round(mean(lmse_result),3))) +
      theme_bw()
    print(predplt)
    dev.off()

    # plt4: absolute bias
    png(sprintf("plt/n%d/%s_%s%s_rplc%d_plt4.png", datsize, model, type, noise, rplc),width = 600, height = 450)
    biasfunction = cbind(testdata[,1], testdata[,2], abs(avg.predictions-testdata$z))
    colnames(biasfunction) = c("s1","s2","bias")
    biasplt <- ggplot(as.data.frame(biasfunction), aes(x = s1, y = s2)) + geom_point(aes(col = bias)) +
      scale_colour_gradientn(colours=c(viridis(20))) +
      labs(title=paste("Proposed, ","Ntriangle = ",nrow(Triangles$T), ", lmse = ", round(mean(lmse_result),2))) +
      theme_bw()
    print(biasplt)
    dev.off()

    # plt5: last triangulation
    par(mfrow=c(1,1))
    png(sprintf("plt/n%d/%s_%s%s_rplc%d_plt5.png", datsize, model, type, noise, rplc),width = 600, height = 450)
    plot_triangulation(Triangles, Triangles$P, Triangles$T,
                       main = paste("lmse = ", round(mean(lmse_result),3),
                                    ", ntriangle = ",dim(Triangles$T)[1],"\n",
                                    "logpost = ", round(mean(logpost[(nburnin+1):n_mcmc_sample]),2),
                                    ", levi = ",round(mean(logevitracker[(nburnin+1):n_mcmc_sample]),2)))
    test_col = viridis(20,alpha=.22)[as.numeric(cut(testdata$z,breaks = 20))]
    points(testdata$s1,testdata$s2,col=test_col)
    dev.off()

    success_count <- success_count + 1
    cat(sprintf(" -> Success! (%.2f sec) (Total: %d)\n", duration, success_count))

  }, error = function(e) {
    if(grepl("Data file not found", e$message)) {
    } else {
      message(paste0("\n!!! Error in replication ", rplc, ": ", e$message))
      message("!!! Skipping this replication...")
      failed_replications <<- c(failed_replications, rplc)
    }
  })
}

# Final status
cat("\n========================================\n")
cat(sprintf("Final Status: %d successes out of %d target.\n", success_count, TARGET_SUCCESS))
cat(sprintf("Config used: type = %s, noise = %s\n", type, noise))
cat(sprintf("Time log saved to: %s\n", time_log_path))
cat(sprintf("Summary log saved to: %s\n", summary_log_path))

if(length(failed_replications) > 0){
  cat("Warning: The following replications failed due to model errors:\n")
  cat(paste(failed_replications, collapse = ", "), "\n")
}
cat("========================================\n")
