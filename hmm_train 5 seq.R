# hmm_train 5 seq.R - Implementasi Baum-Welch
# Melatih parameter A dan E secara iteratif, dengan perbaikan bug NaN dan monitoring waktu.

# Panggil fungsi-fungsi HMM (Viterbi, Forward, Backward, log_sum_exp)
source("/Users/mac/Documents/Tugas Akhir/Ivan Furac/hmm_align 5 seq.r")

# --- KONFIGURASI DAN INISIALISASI ---
training_dir <- "/Users/mac/Documents/Tugas Akhir/Ivan Furac/training_data"
training_files <- list.files(training_dir, full.names = TRUE)
ITERATIONS <- 10 # Jumlah iterasi Baum-Welch
EPSILON <- 1e-8 # Smoothing (Laplace smoothing) untuk menghindari nol
STATES <- c("M","Ix","Iy")
BASES <- c("A","C","G","T")

if (length(training_files) == 0) stop("No training files found.")

cat("Training files detected:", length(training_files), "\n")

# Inisialisasi parameter awal 
A <- matrix(c(0.9, 0.05, 0.05, 0.8, 0.2, 0.0, 0.8, 0.0, 0.2), nrow=3, byrow=TRUE, dimnames=list(STATES, STATES))
E_M <- matrix(0.033, nrow=4, ncol=4, dimnames=list(BASES, BASES)); diag(E_M) <- 0.9
E_Ix <- rep(0.25, 4); names(E_Ix) <- BASES
E_Iy <- rep(0.25, 4); names(E_Iy) <- BASES

# --- LOOP BAUM-WELCH ITERATIF ---

N_FILES <- length(training_files)
t_start_total <- Sys.time() # Start timer for total process

for (iter in 1:ITERATIONS) {
  t_start_iter <- Sys.time() # Start timer for this iteration
  cat(sprintf("\n==================================================\n"))
  cat(sprintf("--- ITERATION %d/%d ---\n", iter, ITERATIONS))
  cat(sprintf("==================================================\n"))
  
  # 1. M-STEP (INISIALISASI EXPECTED COUNTS)
  exp_trans_counts <- matrix(EPSILON, 3, 3, dimnames = list(STATES, STATES))
  exp_emis_M_counts <- matrix(EPSILON, 4, 4, dimnames = list(BASES, BASES))
  exp_emis_Ix_counts <- setNames(rep(EPSILON, 4), BASES)
  exp_emis_Iy_counts <- setNames(rep(EPSILON, 4), BASES)
  
  total_log_likelihood <- 0
  
  # 2. E-STEP (EXPECTATION - Hitung Expected Counts dari semua data)
  for (idx in seq_along(training_files)) {
    f <- training_files[idx]
    
    t0 <- Sys.time() # Start timer for this sequence pair
    
    lines <- readLines(f)
    seq1 <- lines[1]; seq2 <- lines[2]
    
    # a. Run Forward-Backward
    res_fb <- hmm_forward_backward(seq1, seq2, A, E_M, E_Ix, E_Iy)
    
    logAlpha_M <- res_fb$logAlpha_M; logBeta_M <- res_fb$logBeta_M
    logAlpha_Ix <- res_fb$logAlpha_Ix; logBeta_Ix <- res_fb$logBeta_Ix
    logAlpha_Iy <- res_fb$logAlpha_Iy; logBeta_Iy <- res_fb$logBeta_Iy
    
    log_likelihood <- res_fb$log_likelihood
    
    # Pencegahan Propagasi NaN (Bug Fix)
    if (is.infinite(log_likelihood) || is.nan(log_likelihood)) {
      message(sprintf("  -> File %d/%d processed. LIKELIHOOD WARNING: Inf/NaN. Skipping pair.", idx, N_FILES))
      next 
    }
    
    total_log_likelihood <- total_log_likelihood + log_likelihood
    
    x <- res_fb$x; y <- res_fb$y
    n <- length(x); m <- length(y)
    logA <- log(A); logE_M <- log(E_M); logE_Ix <- log(E_Ix); logE_Iy <- log(E_Iy)
    
    # b. Hitung Expected Counts (Xi)
    for (i in 1:n) {
      bi <- x[i]
      for (j in 1:m) {
        bj <- y[j]
        
        # 1. Transisi dari M[i, j]
        
        # M -> M (Hanya jika i < n DAN j < m)
        if (i < n && j < m) {
          log_xi_MM <- logAlpha_M[i,j] + logA["M","M"] + logE_M[bi, bj] + logBeta_M[i+1, j+1] - log_likelihood
          exp_trans_counts["M", "M"] <- exp_trans_counts["M", "M"] + exp(log_xi_MM)
          exp_emis_M_counts[bi, bj] <- exp_emis_M_counts[bi, bj] + exp(log_xi_MM) 
        }
        
        # M -> Ix (Hanya jika i < n)
        if (i < n) {
          log_xi_MIx <- logAlpha_M[i,j] + logA["M","Ix"] + logE_Ix[bi] + logBeta_Ix[i+1, j] - log_likelihood
          exp_trans_counts["M", "Ix"] <- exp_trans_counts["M", "Ix"] + exp(log_xi_MIx)
          exp_emis_Ix_counts[bi] <- exp_emis_Ix_counts[bi] + exp(log_xi_MIx)
        }
        
        # M -> Iy (Hanya jika j < m)
        if (j < m) {
          log_xi_MIy <- logAlpha_M[i,j] + logA["M","Iy"] + logE_Iy[bj] + logBeta_Iy[i, j+1] - log_likelihood
          exp_trans_counts["M", "Iy"] <- exp_trans_counts["M", "Iy"] + exp(log_xi_MIy)
          exp_emis_Iy_counts[bj] <- exp_emis_Iy_counts[bj] + exp(log_xi_MIy)
        }
        
        # 2. Transisi dari Ix[i, j] (Hanya jika i < n)
        if (i < n) {
          # Ix -> M (Hanya jika j < m)
          if (j < m) {
            log_xi_IxM <- logAlpha_Ix[i,j] + logA["Ix","M"] + logE_M[bi, bj] + logBeta_M[i+1, j+1] - log_likelihood
            exp_trans_counts["Ix", "M"] <- exp_trans_counts["Ix", "M"] + exp(log_xi_IxM)
            exp_emis_M_counts[bi, bj] <- exp_emis_M_counts[bi, bj] + exp(log_xi_IxM)
          }
          
          # Ix -> Ix
          log_xi_IxIx <- logAlpha_Ix[i,j] + logA["Ix","Ix"] + logE_Ix[bi] + logBeta_Ix[i+1, j] - log_likelihood
          exp_trans_counts["Ix", "Ix"] <- exp_trans_counts["Ix", "Ix"] + exp(log_xi_IxIx)
          exp_emis_Ix_counts[bi] <- exp_emis_Ix_counts[bi] + exp(log_xi_IxIx)
        }
        
        # 3. Transisi dari Iy[i, j] (Hanya jika j < m)
        if (j < m) {
          # Iy -> M (Hanya jika i < n)
          if (i < n) {
            log_xi_IyM <- logAlpha_Iy[i,j] + logA["Iy","M"] + logE_M[bi, bj] + logBeta_M[i+1, j+1] - log_likelihood
            exp_trans_counts["Iy", "M"] <- exp_trans_counts["Iy", "M"] + exp(log_xi_IyM)
            exp_emis_M_counts[bi, bj] <- exp_emis_M_counts[bi, bj] + exp(log_xi_IyM)
          }
          
          # Iy -> Iy
          log_xi_IyIy <- logAlpha_Iy[i,j] + logA["Iy","Iy"] + logE_Iy[bj] + logBeta_Iy[i, j+1] - log_likelihood
          exp_trans_counts["Iy", "Iy"] <- exp_trans_counts["Iy", "Iy"] + exp(log_xi_IyIy)
          exp_emis_Iy_counts[bj] <- exp_emis_Iy_counts[bj] + exp(log_xi_IyIy)
        }
      }
    }
    
    t1 <- Sys.time() # End timer for this sequence pair
    
    # TRACKING PROGRESS
    message(sprintf("  -> File %d/%d processed. Time: %.4f seconds", 
                    idx, N_FILES, as.numeric(t1 - t0, units = "secs")))
  }
  
  t_end_iter <- Sys.time() # End timer for this iteration
  
  # 3. M-STEP (MAXIMIZATION - Re-estimasi Parameter)
  
  # Normalisasi: Expected Counts / Total Expected Counts Keluar dari State
  A <- exp_trans_counts / rowSums(exp_trans_counts)
  E_M <- exp_emis_M_counts / rowSums(exp_emis_M_counts)
  E_Ix <- exp_emis_Ix_counts / sum(exp_emis_Ix_counts)
  E_Iy <- exp_emis_Iy_counts / sum(exp_emis_Iy_counts)
  
  # Laporan Akhir Iterasi
  cat(sprintf("\nLog Likelihood Total Iterasi %d: %f\n", iter, total_log_likelihood))
  cat(sprintf("Waktu Iterasi %d: %.2f menit\n", iter, as.numeric(t_end_iter - t_start_iter, units = "mins")))
  cat("Parameter A yang Diestimasi:\n"); print(A)
}

t_end_total <- Sys.time()

# --- SIMPAN PARAMETER AKHIR ---
saveRDS(
  list(
    A = A,
    E_M = E_M,
    E_Ix = E_Ix,
    E_Iy = E_Iy
  ),
  file = "/Users/mac/Documents/Tugas Akhir/Ivan Furac/hmm_params_BW_final.rds"
)

cat("\nSaved final estimated parameters (Baum-Welch) to hmm_params_BW_final.rds\n")
cat(sprintf("Waktu Total Baum-Welch Training: %.2f menit\n", as.numeric(t_end_total - t_start_total, units = "mins")))
