# =============================================================================
# 05_candidate_genes.R - Gènes candidats autour du locus principal (bonus)
# =============================================================================
# Entrées : results/<trait>/pvalues.csv            (script 03)
#           output/mvp.geno.desc, output/mvp.geno.map (script 03)
#           annotation du génome Wm82.a2.v1, téléchargée depuis le Legume
#           Information System (LIS) dans output/annotation/ (~4 Mo)
# Sortie  : results/<trait>/candidate_genes.csv
#
# Démarche :
#   1. SNP principal = SNP le plus significatif avec FarmCPU
#   2. Région du locus = SNP en déséquilibre de liaison (r² > 0.7) avec lui
#   3. Gènes de cette région, avec leur fonction prédite
#
# À lancer depuis la racine du dépôt.

library(rMVP)

r2_min <- 0.7   # seuil de déséquilibre de liaison qui définit la région

# --- 1. Annotation du génome de référence (Williams 82, Wm82.a2.v1) ---------
# Même version du génome que celle utilisée pour positionner les SNP.
url <- "https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/"
fichiers <- c(
  genes    = "glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.bed.gz",  # positions
  fonction = "glyma.Wm82.gnm2.ann1.RVB6.info_annot.txt.gz"         # fonctions
)
dir.create("output/annotation", showWarnings = FALSE, recursive = TRUE)
for (f in fichiers) {
  destination <- file.path("output/annotation", f)
  if (!file.exists(destination)) {
    download.file(paste0(url, f), destination, mode = "wb")
  }
}

# Positions : une ligne par transcrit -> on regroupe par gène
bed <- read.delim(gzfile(file.path("output/annotation", fichiers["genes"])),
                  header = FALSE)
bed$gene  <- sub("\\.[0-9]+$", "", sub(".*ann1\\.", "", bed$V4))  # Glyma.19G138000
bed$chrom <- suppressWarnings(as.integer(sub(".*Gm", "", bed$V1)))  # Gm19 -> 19
genes <- data.frame(gene  = unique(bed$gene))
genes$chrom <- bed$chrom[match(genes$gene, bed$gene)]
genes$brin  <- bed$V6[match(genes$gene, bed$gene)]
genes$start <- as.numeric(tapply(bed$V2, bed$gene, min)[genes$gene])
genes$end   <- as.numeric(tapply(bed$V3, bed$gene, max)[genes$gene])

# Fonctions : on garde la description du premier transcrit de chaque gène
annot <- read.delim(gzfile(file.path("output/annotation", fichiers["fonction"])),
                    quote = "", comment.char = "")
annot <- annot[!duplicated(annot$locusName), ]
genes$fonction <- annot$arabi.defline[match(genes$gene, annot$locusName)]

# --- 2. Génotypes, pour calculer le déséquilibre de liaison -----------------
geno <- attach.big.matrix("output/mvp.geno.desc")[, ]  # lignées x SNP (0/1/2)
map  <- read.table("output/mvp.geno.map", header = TRUE)

# --- 3. Pour chaque trait ------------------------------------------------------
traits <- setdiff(list.dirs("results", full.names = FALSE, recursive = FALSE), "qc")

for (trait in traits) {
  cat("\n===== Trait :", trait, "=====\n")
  pvalues <- read.csv(file.path("results", trait, "pvalues.csv"))

  # SNP principal : le plus significatif avec FarmCPU
  pic <- which.min(pvalues$FarmCPU)
  if (pvalues$FarmCPU[pic] >= 0.05 / nrow(pvalues)) {
    cat("Aucun SNP significatif (Bonferroni) avec FarmCPU : étape sautée.\n")
    next
  }
  snp_pic <- match(pvalues$SNP[pic], map$SNP)

  # Région : SNP du même chromosome en LD (r² > 0.7) avec le SNP principal
  meme_chrom <- which(map$CHROM == map$CHROM[snp_pic])
  r2 <- cor(geno[, meme_chrom], geno[, snp_pic])^2
  dans_region <- meme_chrom[r2 >= r2_min]
  chrom <- map$CHROM[snp_pic]
  debut <- min(map$POS[dans_region])
  fin   <- max(map$POS[dans_region])
  cat("SNP principal :", map$POS[snp_pic], "- région : chromosome", chrom,
      debut, "-", fin, "pb (", round((fin - debut) / 1000), "kb )\n")

  # Gènes qui chevauchent la région
  candidats <- genes[genes$chrom == chrom & genes$end >= debut &
                       genes$start <= fin, ]

  # Distance au SNP principal (0 si le SNP est dans le gène)
  pos <- map$POS[snp_pic]
  candidats$distance_snp_pb <- ifelse(
    pos >= candidats$start & pos <= candidats$end, 0,
    pmin(abs(candidats$start - pos), abs(candidats$end - pos)))
  candidats <- candidats[order(candidats$start),
                         c("gene", "chrom", "start", "end", "brin",
                           "distance_snp_pb", "fonction")]

  cat(nrow(candidats), "gènes dans la région\n")
  print(candidats, row.names = FALSE)
  write.csv(candidats, file.path("results", trait, "candidate_genes.csv"),
            row.names = FALSE)
}
