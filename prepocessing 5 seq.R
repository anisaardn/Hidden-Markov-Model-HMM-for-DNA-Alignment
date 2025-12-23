# preprocessing_small.R
# Ambil sedikit sequence saja (misal 5) agar komputasi cepat

library(Biostrings)
library(stringr)
library(utils) # Untuk fungsi combn

# ---------------------------------------------------
# 1. Baca FASTA
# ---------------------------------------------------
fasta_path <- "/Users/mac/Documents/Tugas Akhir/Ivan Furac/hiv_alignment2.fasta"
dna <- readDNAStringSet(fasta_path)
cat("Total sequences in FASTA:", length(dna), "\n")

# ---------------------------------------------------
# 2. Filter karakter valid
# ---------------------------------------------------
valid_chars <- c("A","C","G","T","-")

is_valid <- function(s) {
  s2 <- toupper(as.character(s))
  chars <- strsplit(s2, "")[[1]]
  all(chars %in% valid_chars)
}

keep <- vapply(dna, is_valid, logical(1))
dna <- dna[keep]
cat("After filtering invalid chars:", length(dna), "\n")

# ---------------------------------------------------
# 3. Ambil sedikit saja (misal 5 sekuens)
# ---------------------------------------------------
set.seed(42)
NSEQ <- 5   # <<< UBAH DI SINI
if (length(dna) < NSEQ) stop("Not enough sequences.")
dna_small <- dna[sample(length(dna), NSEQ)]

cat("Using", NSEQ, "sequences for training/testing\n")

# ---------------------------------------------------
# 4. Helper functions untuk cleaning
# ---------------------------------------------------
remove_dash_dash <- function(s1, s2) {
  x1 <- strsplit(as.character(s1), "")[[1]]
  x2 <- strsplit(as.character(s2), "")[[1]]
  keep <- !(x1 == "-" & x2 == "-")
  c(paste0(x1[keep], collapse = ""),
    paste0(x2[keep], collapse = ""))
}

# FUNGSI DIPERBAIKI: Mengubah aligned sequence menjadi RAW/UNALIGNED sequence
remove_gapx_gapy <- function(s1, s2) {
  # Cukup hapus semua karakter '-' dari kedua sekuens
  c(stringr::str_remove_all(s1, "-"), 
    stringr::str_remove_all(s2, "-"))
}

# ---------------------------------------------------
# 5. Siapkan pairwise training/testing
# ---------------------------------------------------
pairs <- combn(1:NSEQ, 2)
n_pairs <- ncol(pairs)
set.seed(123)
idx_perm <- sample(n_pairs)

train_n <- floor(2 * n_pairs / 3)
train_idx <- idx_perm[1:train_n]
test_idx  <- idx_perm[(train_n+1):n_pairs]

# ---------------------------------------------------
# 6. Buat folder output
# ---------------------------------------------------
outdir <- "/Users/mac/Documents/Tugas Akhir/Ivan Furac"

train_dir <- file.path(outdir, "training_data")
test_dir  <- file.path(outdir, "testing_data")

dir.create(train_dir, showWarnings = FALSE)
dir.create(test_dir,  showWarnings = FALSE)

# ---------------------------------------------------
# 7. Generate training files
# ---------------------------------------------------
counter <- 1
for (k in train_idx) {
  ids <- pairs[, k]
  s1 <- as.character(dna_small[ids[1]])
  s2 <- as.character(dna_small[ids[2]])
  
  tmp   <- remove_dash_dash(s1, s2)
  clean <- remove_gapx_gapy(tmp[1], tmp[2]) # Output: Seq Mentah
  
  fname <- sprintf("%s/training_no_%03d.txt", train_dir, counter)
  writeLines(clean, fname)
  counter <- counter + 1
}

cat("Training files written:", counter - 1, "\n")

# ---------------------------------------------------
# 8. Generate testing files
# ---------------------------------------------------
counter <- 1
for (k in test_idx) {
  ids <- pairs[, k]
  s1 <- as.character(dna_small[ids[1]])
  s2 <- as.character(dna_small[ids[2]])
  
  tmp   <- remove_dash_dash(s1, s2)
  clean <- remove_gapx_gapy(tmp[1], tmp[2]) # Output: Seq Mentah
  
  fname <- sprintf("%s/testing_no_%03d.txt", test_dir, counter)
  writeLines(clean, fname)
  counter <- counter + 1
}

cat("Testing files written:", counter - 1, "\n")

