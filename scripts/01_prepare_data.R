# =============================================================================
# 01_prepare_data.R - Formatage des données et création des données de test
# =============================================================================
# Entrées (téléchargées depuis Figshare, voir README) :
#   data/African_SNPs.hmp.txt     génotypes, format HapMap
#   data/Phenotype_African.txt    phénotypes
# Sorties (versionnées dans le dépôt) :
#   data/test/test_genotype.hmp.txt
#   data/test/test_phenotype.txt
#
# À lancer depuis la racine du dépôt.

library(data.table)

# --- Paramètres du sous-ensemble de test ------------------------------------
trait      <- "SDW" # phénotype gardé (poids sec des parties aériennes)
chromosome <- 19    # chromosome gardé

# --- 1. Lecture des fichiers -------------------------------------------------
# fread() gère automatiquement les fins de ligne Windows (CRLF) du fichier.
geno <- fread("data/African_SNPs.hmp.txt")
pheno <- fread("data/Phenotype_African.txt")

cat("Génotypes :", nrow(geno), "SNP x", ncol(geno) - 11, "individus\n")
cat("Phénotypes :", nrow(pheno), "individus x", ncol(pheno) - 1, "traits\n")

# --- 2. Formatage du fichier de phénotypes ----------------------------------
# Les noms ne correspondent pas entre les deux fichiers :
#   phénotype : "TGx 1951-9F"   génotype : "1951-9F"
# On retire donc le préfixe "TGx ".
pheno$Sample <- sub("^TGx ", "", pheno$Sample)

# Noms de colonnes sans espaces ni "/" (plus simples à utiliser dans R)
names(pheno) <- gsub("[ /]", "_", names(pheno))
names(pheno)[1] <- "Taxa"

# --- 3. Garder les individus présents dans les deux fichiers ----------------
communs <- intersect(pheno$Taxa, names(geno)[-(1:11)])
cat("Individus communs :", length(communs), "\n")

pheno <- pheno[Taxa %in% communs]
geno  <- geno[, c(names(geno)[1:11], communs), with = FALSE]

# --- 4. Sous-ensemble de test : un trait, un chromosome ---------------------
test_pheno <- pheno[, c("Taxa", trait), with = FALSE]
test_geno  <- geno[geno$chrom == chromosome]

cat("Données de test :", nrow(test_geno), "SNP (chromosome", chromosome,
    ") et le trait", trait, "\n")

# --- 5. Écriture -------------------------------------------------------------
dir.create("data/test", showWarnings = FALSE, recursive = TRUE)
fwrite(test_geno,  "data/test/test_genotype.hmp.txt", sep = "\t", na = "NA", quote = FALSE)
fwrite(test_pheno, "data/test/test_phenotype.txt",    sep = "\t", na = "NA", quote = FALSE)
