library(dada2)
library(phyloseq)


#External University of Sydney Melanoma Cohort: rebuild the 16S profiles of Simpson et al. Nat Med 2022
#(ENA PRJEB54666, 103 MiSeq 2x251 V4 runs) as their methods describe, so that each patient's inverse Simpson
#diversity, Ruminococcaceae % and Bacteroidaceae % can be matched to the points plotted in their figures
#(see sydney_fiber_recovery.py)
#  - DADA2 amplicon sequence variants (primers are already removed from the deposited reads)
#  - taxonomy: naive Bayes classifier on Greengenes v13_8 (dada2's classifier on the gg_13_8 97% training set;
#    the paper used the 99% 515F-806R QIIME classifier)
#  - drop ASVs present in < 5% of samples, or < 100 reads in total, or < 0.01% of all reads
#  - relative abundance from the filtered counts
#
#run from the repo root: Rscript data_processing/sydney_fiber_recovery/sydney_16s_dada2.R

set.seed(100)
fastq_folder <- "<replace me>"        #the 103 runs from ENA PRJEB54666, with manifest.tsv (sample, R1 path, R2 path)
gg_train_set <- "<replace me>/gg_13_8_train_set_97.fa.gz"
out <- "data/sydney_16s/"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
threads <- 24

man <- read.delim(file.path(fastq_folder, "manifest.tsv"), header = FALSE, col.names = c("sample", "r1", "r2"))
man <- man[order(as.integer(sub("fDNA", "", man$sample))), ]
stopifnot(nrow(man) == 103, all(file.exists(man$r1)), all(file.exists(man$r2)))

#filter and trim
f1 <- file.path(out, "filt", paste0(man$sample, "_R1.fq.gz"))
f2 <- file.path(out, "filt", paste0(man$sample, "_R2.fq.gz"))
ft <- filterAndTrim(man$r1, f1, man$r2, f2, truncLen = c(240, 200), maxN = 0,
                    maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE, compress = TRUE, multithread = threads)
names(f1) <- names(f2) <- man$sample

#denoise, merge, remove chimeras
e1 <- learnErrors(f1, multithread = threads)
e2 <- learnErrors(f2, multithread = threads)
d1 <- dada(f1, err = e1, multithread = threads)
d2 <- dada(f2, err = e2, multithread = threads)
mg <- mergePairs(d1, f1, d2, f2)
st <- makeSequenceTable(mg)
st <- st[, nchar(colnames(st)) %in% 250:256]                  #V4 amplicon length
st <- removeBimeraDenovo(st, method = "consensus", multithread = threads)
track <- data.frame(sample = man$sample, input = ft[, 1], filtered = ft[, 2], nonchim = rowSums(st))
write.table(track, file.path(out, "read_tracking.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

#taxonomy
tx <- assignTaxonomy(st, gg_train_set, multithread = threads)
saveRDS(list(seqtab = st, tax = tx), file.path(out, "seqtab_tax.rds"))

#the paper's ASV filters
keep <- colSums(st > 0) >= 0.05 * nrow(st) &
        colSums(st) >= 100 &
        colSums(st) >= 1e-4 * sum(st)
stf <- st[, keep]
cat(sprintf("ASVs: %d before filtering, %d after; %.1f%% of reads kept\n",
            ncol(st), ncol(stf), 100 * sum(stf) / sum(st)))

ps <- phyloseq(otu_table(stf, taxa_are_rows = FALSE), tax_table(tx[colnames(stf), ]))

#per-sample metrics
fam <- sub("^f__", "", tax_table(ps)[, "Family"])
fam[is.na(fam)] <- ""
rel <- stf / rowSums(stf)
rum <- 100 * rowSums(rel[, fam == "Ruminococcaceae", drop = FALSE])
bac <- 100 * rowSums(rel[, fam == "Bacteroidaceae",  drop = FALSE])
depth <- min(rowSums(stf))
ps_r <- rarefy_even_depth(ps, sample.size = depth, rngseed = 1, replace = FALSE, verbose = FALSE)
inv_r <- estimate_richness(ps_r, measures = "InvSimpson")$InvSimpson
inv_u <- estimate_richness(ps,   measures = "InvSimpson")$InvSimpson
res <- data.frame(sample_id = rownames(stf), reads = rowSums(stf), rarefied_to = depth,
                  inv_simpson_rarefied = inv_r, inv_simpson_unrarefied = inv_u,
                  ruminococcaceae_pct = rum, bacteroidaceae_pct = bac)



write.table(res, "data/sydney_16s_per_sample.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
