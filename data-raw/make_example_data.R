# Generates the small simulated example files in inst/extdata.
# Each file imitates the header of one public format. Values are random.
set.seed(2026)
out <- "inst/extdata"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

pool <- data.frame(
  SNP = paste0("rs", 1000000 + seq_len(600)),
  CHR = rep(1:22, length.out = 600),
  BP  = sort(sample(1e5:9e7, 600)),
  stringsAsFactors = FALSE
)
alle <- t(replicate(600, sample(c("A", "C", "G", "T"), 2)))
pool$EA <- alle[, 1]; pool$OA <- alle[, 2]
pool$FRQ <- round(runif(600, 0.02, 0.98), 4)

sim <- function(n = 400) {
  d <- pool[sort(sample(nrow(pool), n)), ]
  d$BETA <- rnorm(n, 0, 0.02)
  d$SE <- runif(n, 0.008, 0.03)
  d$P <- 2 * pnorm(-abs(d$BETA / d$SE))
  d
}
w <- function(x, f, sep = "\t") {
  write.table(x, file.path(out, f), sep = sep, quote = FALSE, row.names = FALSE)
}

# 1. PLINK 2 --glm logistic
d <- sim()
x <- data.frame(`#CHROM` = d$CHR, POS = d$BP, ID = d$SNP, REF = d$OA,
                ALT = d$EA, A1 = d$EA, TEST = "ADD", OBS_CT = 12000,
                OR = round(exp(d$BETA), 5), `LOG(OR)_SE` = round(d$SE, 5),
                Z_STAT = round(d$BETA / d$SE, 4), P = signif(d$P, 4),
                check.names = FALSE)
w(x, "trait1_plink2.glm.logistic")

# 2. METAL meta-analysis (lower-case alleles, heterogeneity columns)
d <- sim()
x <- data.frame(MarkerName = d$SNP, Allele1 = tolower(d$EA),
                Allele2 = tolower(d$OA), Freq1 = d$FRQ,
                Effect = round(d$BETA, 5), StdErr = round(d$SE, 5),
                `P-value` = signif(d$P, 4), Direction = "++-+",
                HetISq = round(runif(nrow(d), 0, 60), 1),
                HetPVal = round(runif(nrow(d)), 3),
                TotalSampleSize = 85000, check.names = FALSE)
w(x, "trait2_metal.tsv")

# 3. GWAS Catalog summary-statistics format, with rows that QC must remove
d <- sim()
x <- data.frame(variant_id = d$SNP, chromosome = d$CHR,
                base_pair_location = d$BP, effect_allele = d$EA,
                other_allele = d$OA, beta = round(d$BETA, 5),
                standard_error = round(d$SE, 5), p_value = signif(d$P, 4),
                effect_allele_frequency = d$FRQ, n = 40000)
x$effect_allele[1:3] <- c("AT", "D", "I")   # indels / non-ACGT
x$beta[4] <- NA                             # missing effect
x$p_value[5] <- 0                           # P of zero
x <- rbind(x, x[6:7, ])                     # duplicated SNPs
w(x, "trait3_gwascatalog.tsv")

# 4. PGC-style case/control file (Nca/Nco -> effective N, FRQ_U preferred)
d <- sim()
x <- data.frame(CHR = d$CHR, SNP = d$SNP, BP = d$BP, A1 = d$EA, A2 = d$OA,
                FRQ_A_30000 = d$FRQ, FRQ_U_50000 = pmin(0.99, d$FRQ + 0.005),
                INFO = round(runif(nrow(d), 0.85, 1), 3),
                OR = round(exp(d$BETA), 5), SE = round(d$SE, 5),
                P = signif(d$P, 4), ngt = 0, Nca = 30000, Nco = 50000)
w(x, "trait4_pgc.txt")

# 5. SAIGE (Biobank Japan binary-trait style): BETA refers to Allele2,
#    N is the total sample size, and a ## meta-data preamble precedes the header
d <- sim()
x <- data.frame(CHR = d$CHR, POS = d$BP, SNPID = d$SNP, Allele1 = d$OA,
                Allele2 = d$EA, AC_Allele2 = round(d$FRQ * 2e5),
                AF_Allele2 = d$FRQ, imputationInfo = round(runif(nrow(d), 0.8, 1), 3),
                N = 100000L, BETA = round(d$BETA, 5), SE = round(d$SE, 5),
                Tstat = round(d$BETA / d$SE^2, 2), var = round(1 / d$SE^2, 1),
                p.value = signif(d$P, 4), AF.Cases = d$FRQ,
                AF.Controls = d$FRQ, check.names = FALSE)
f <- file.path(out, "trait5_saige.txt")
writeLines(c("##source=simulated SAIGE output for autoGSEM examples",
             "##BETA refers to Allele2"), f)
suppressWarnings(write.table(x, f, sep = "\t", quote = FALSE,
                             row.names = FALSE, append = TRUE))
