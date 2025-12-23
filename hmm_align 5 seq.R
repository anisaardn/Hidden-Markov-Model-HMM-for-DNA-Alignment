# hmm_align 5 seq.R
# Berisi fungsi-fungsi inti HMM: log_sum_exp, Viterbi (hmm_align), dan Forward/Backward (hmm_forward_backward).

# ---------------------------------------------------
# 0. Helper Function (KRITIS untuk stabilitas log-space)
# ---------------------------------------------------
log_sum_exp <- function(x) { 
  max_x <- max(x)
  if (is.infinite(max_x)) return(-Inf) # Handle case where all are -Inf
  return(max_x + log(sum(exp(x - max_x)))) 
}

# Fungsi pembantu untuk memilih indeks (digunakan di Traceback)
argmax <- function(x) {
  which.max(x)
}


# ---------------------------------------------------
# 1. Algoritma VITERBI (Digunakan untuk Alignment/Decoding)
# ---------------------------------------------------
hmm_align <- function(seq1, seq2, A, E_M, E_Ix, E_Iy) {
  
  x <- strsplit(toupper(seq1), "")[[1]]
  y <- strsplit(toupper(seq2), "")[[1]]
  n <- length(x)
  m <- length(y)
  
  logA <- log(A)
  logE_M <- log(E_M)
  logE_Ix <- log(E_Ix)
  logE_Iy <- log(E_Iy)
  
  V_M  <- matrix(-Inf, n + 1, m + 1); V_Ix <- matrix(-Inf, n + 1, m + 1); V_Iy <- matrix(-Inf, n + 1, m + 1)
  TB_M <- matrix(0, n + 1, m + 1); TB_Ix <- matrix(0, n + 1, m + 1); TB_Iy <- matrix(0, n + 1, m + 1)
  
  V_M[1, 1] <- 0
  
  states <- c("M", "Ix", "Iy")
  
  for (i in 1:n) {
    bi <- x[i]
    for (j in 1:m) {
      bj <- y[j]
      
      # Match
      scores_M <- c(
        V_M[i, j] + logA["M", "M"], 
        V_Ix[i, j] + logA["Ix", "M"], 
        V_Iy[i, j] + logA["Iy", "M"]
      )
      V_M[i+1, j+1] <- logE_M[bi, bj] + max(scores_M)
      TB_M[i+1, j+1] <- argmax(scores_M)
      
      # Insert seq1 (Ix)
      scores_Ix <- c(
        V_M[i, j] + logA["M", "Ix"], 
        V_Ix[i, j] + logA["Ix", "Ix"]
      )
      V_Ix[i+1, j] <- logE_Ix[bi] + max(scores_Ix)
      TB_Ix[i+1, j] <- argmax(scores_Ix)
      
      # Insert seq2 (Iy)
      scores_Iy <- c(
        V_M[i, j] + logA["M", "Iy"], 
        V_Iy[i, j] + logA["Iy", "Iy"]
      )
      V_Iy[i, j+1] <- logE_Iy[bj] + max(scores_Iy)
      TB_Iy[i, j+1] <- argmax(scores_Iy)
    }
  }
  
  end_scores <- c(V_M[n+1, m+1], V_Ix[n+1, m+1], V_Iy[n+1, m+1])
  state_idx <- argmax(end_scores)
  state <- states[state_idx]
  
  align1 <- character(0); align2 <- character(0)
  i <- n + 1; j <- m + 1
  
  while (i > 1 || j > 1) {
    if (state == "M") {
      prev_idx <- TB_M[i, j]
      align1 <- c(x[i-1], align1); align2 <- c(y[j-1], align2)
      i <- i - 1; j <- j - 1
      state <- states[prev_idx]
    } else if (state == "Ix") {
      prev_idx <- TB_Ix[i, j]
      align1 <- c(x[i-1], align1); align2 <- c("-", align2)
      i <- i - 1
      state <- states[c(1, 2)][prev_idx] 
    } else if (state == "Iy") {
      prev_idx <- TB_Iy[i, j]
      align1 <- c("-", align1); align2 <- c(y[j-1], align2)
      j <- j - 1
      state <- states[c(1, 3)][prev_idx] 
    }
    if (i <= 0 && j <= 0) break 
  }
  
  return(list(score = max(end_scores), alignment1 = paste(align1, collapse = ""), alignment2 = paste(align2, collapse = "")))
}


# ---------------------------------------------------
# 2. Algoritma FORWARD & BACKWARD (FIXED)
# ---------------------------------------------------
hmm_forward_backward <- function(seq1, seq2, A, E_M, E_Ix, E_Iy) {
  
  x <- strsplit(toupper(seq1), "")[[1]]
  y <- strsplit(toupper(seq2), "")[[1]]
  n <- length(x)
  m <- length(y)
  
  logA <- log(A)
  logE_M <- log(E_M)
  logE_Ix <- log(E_Ix)
  logE_Iy <- log(E_Iy)
  
  # --- FORWARD (ALPHA) ---
  logAlpha_M  <- matrix(-Inf, n + 1, m + 1)
  logAlpha_Ix <- matrix(-Inf, n + 1, m + 1)
  logAlpha_Iy <- matrix(-Inf, n + 1, m + 1)
  logAlpha_M[1, 1] <- 0
  
  # Note: Standard loops skip boundary initialization (row 1/col 1 purely), 
  # but with sufficient matrix size and -Inf init, it works for M-centric paths.
  for (i in 1:n) {
    bi <- x[i]
    for (j in 1:m) {
      bj <- y[j]
      
      # Match (M) -> fills [i+1, j+1]
      logAlpha_M[i+1, j+1] <- logE_M[bi, bj] + log_sum_exp(c(
        logAlpha_M[i, j] + logA["M", "M"], 
        logAlpha_Ix[i, j] + logA["Ix", "M"], 
        logAlpha_Iy[i, j] + logA["Iy", "M"]
      ))
      
      # Ix (Insert seq1) -> fills [i+1, j]
      logAlpha_Ix[i+1, j] <- logE_Ix[bi] + log_sum_exp(c(
        logAlpha_M[i, j] + logA["M", "Ix"], 
        logAlpha_Ix[i, j] + logA["Ix", "Ix"]
      ))
      
      # Iy (Insert seq2) -> fills [i, j+1]
      logAlpha_Iy[i, j+1] <- logE_Iy[bj] + log_sum_exp(c(
        logAlpha_M[i, j] + logA["M", "Iy"], 
        logAlpha_Iy[i, j] + logA["Iy", "Iy"]
      ))
    }
  }
  
  # --- BACKWARD (BETA) ---
  # FIX: Adjusted indices and logic to prevent NaN/Inf propagation
  
  logBeta_M  <- matrix(-Inf, n + 1, m + 1)
  logBeta_Ix <- matrix(-Inf, n + 1, m + 1)
  logBeta_Iy <- matrix(-Inf, n + 1, m + 1)
  
  # Initialization: Probability of being at End is 1 (log 0)
  logBeta_M[n + 1, m + 1] <- 0
  logBeta_Ix[n + 1, m + 1] <- 0 # Allow ending in gap
  logBeta_Iy[n + 1, m + 1] <- 0 # Allow ending in gap
  
  for (i in n:1) { 
    for (j in m:1) {
      
      log_scores_M <- c(); log_scores_Ix <- c(); log_scores_Iy <- c()
      
      # 1. Look ahead to M[i+1, j+1] (Consumes x[i], y[j])
      # Current state index [i, j] corresponds to having processed i-1, j-1.
      # Moving to i+1, j+1 implies processing the i-th and j-th char.
      if (i <= n && j <= m) { 
        # FIX: Use x[i] instead of x[i+1]
        bi <- x[i] 
        bj <- y[j]
        
        emission <- logE_M[bi, bj]
        
        # Transitions FROM current state TO M (next state)
        log_scores_M  <- c(log_scores_M,  logA["M", "M"]  + emission + logBeta_M[i+1, j+1])
        log_scores_Ix <- c(log_scores_Ix, logA["Ix", "M"] + emission + logBeta_M[i+1, j+1])
        log_scores_Iy <- c(log_scores_Iy, logA["Iy", "M"] + emission + logBeta_M[i+1, j+1])
      }
      
      # 2. Look ahead to Ix[i+1, j] (Consumes x[i])
      if (i <= n) { 
        bi <- x[i] # FIX: Use x[i]
        
        emission <- logE_Ix[bi]
        
        log_scores_M  <- c(log_scores_M,  logA["M", "Ix"]  + emission + logBeta_Ix[i+1, j])
        log_scores_Ix <- c(log_scores_Ix, logA["Ix", "Ix"] + emission + logBeta_Ix[i+1, j])
      }
      
      # 3. Look ahead to Iy[i, j+1] (Consumes y[j])
      if (j <= m) {
        bj <- y[j] # FIX: Use y[j]
        
        emission <- logE_Iy[bj]
        
        log_scores_M  <- c(log_scores_M,  logA["M", "Iy"]  + emission + logBeta_Iy[i, j+1])
        log_scores_Iy <- c(log_scores_Iy, logA["Iy", "Iy"] + emission + logBeta_Iy[i, j+1])
      }
      
      # Aggregate
      logBeta_M[i, j]  <- if (length(log_scores_M) > 0)  log_sum_exp(log_scores_M)  else -Inf
      logBeta_Ix[i, j] <- if (length(log_scores_Ix) > 0) log_sum_exp(log_scores_Ix) else -Inf
      logBeta_Iy[i, j] <- if (length(log_scores_Iy) > 0) log_sum_exp(log_scores_Iy) else -Inf
    }
  }
  
  # Log Likelihood: Sum of probabilities of all states at the END
  # To avoid -Inf if M is impossible at the exact corner
  log_likelihood <- log_sum_exp(c(
    logAlpha_M[n + 1, m + 1],
    logAlpha_Ix[n + 1, m + 1], 
    logAlpha_Iy[n + 1, m + 1]
  ))
  
  return(list(
    logAlpha_M = logAlpha_M, logAlpha_Ix = logAlpha_Ix, logAlpha_Iy = logAlpha_Iy,
    logBeta_M = logBeta_M, logBeta_Ix = logBeta_Ix, logBeta_Iy = logBeta_Iy,
    log_likelihood = log_likelihood, x=x, y=y
  ))
}
