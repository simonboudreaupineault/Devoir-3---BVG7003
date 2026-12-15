# =============================================================================
# run_all.R - Exécute tout le pipeline GWAS dans l'ordre
# =============================================================================
# À lancer depuis la racine du dépôt (le répertoire de travail doit être la
# racine pour que les chemins relatifs data/, output/ et results/ fonctionnent).
#
# Chaque étape peut aussi être lancée séparément, par ex. :
#   source("scripts/04_interpretation.R")

etapes <- c(
  "scripts/00_install.R",
  "scripts/01_prepare_data.R",
  "scripts/02_qc.R",
  "scripts/03_gwas_rMVP.R",
  "scripts/04_interpretation.R",
  "scripts/05_candidate_genes.R"
)

# Sans les données brutes de Figshare, on saute l'étape 01 et on part
# directement des données de test incluses dans data/test/.
if (!file.exists("data/African_SNPs.hmp.txt")) {
  message("Données brutes absentes : étape 01 sautée, utilisation de data/test/")
  etapes <- setdiff(etapes, "scripts/01_prepare_data.R")
}

for (s in etapes) {
  message("\n========== ", s, " ==========")
  source(s, echo = FALSE)
}
message("\nPipeline terminé. Voir le dossier results/.")
