# =============================================================================
# 01_prepare_data.R - Formatage des données et création des données de test
# =============================================================================
# Entrées  : data/African_SNPs.hmp.txt, data/Phenotype_African.txt
# Sorties  : data/test/ (sous-ensemble versionné)
#
# TODO :
#  - nettoyer les fins de ligne Windows (CRLF)
#  - harmoniser les IDs (retirer le préfixe "TGx " du fichier phénotype)
#  - renommer les colonnes de phénotype (espaces, "/")
#  - garder les individus communs génotype/phénotype
#  - extraire le sous-ensemble de test (1 trait, quelques chromosomes)
