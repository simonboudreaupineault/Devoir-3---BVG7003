# Devoir 3 – GWAS de la fixation symbiotique de l'azote chez le soya africain

Guide étape par étape pour réaliser une analyse d'association pangénomique (GWAS) avec le paquet R **rMVP**, à partir des données de l'article [*« Genome-Wide Association Analyses Reveal the Genetic Basis of Symbiotic Nitrogen Fixation in African Soybean »*](https://link.springer.com/article/10.1007/s00122-019-03499-7) (*Theoretical and Applied Genetics*, 2020).

## Table des matières

- [Prérequis](#prérequis)
- [1. Données](#1-données)
- [2. Installation](#2-installation)
- [3. Prétraitement](#3-prétraitement)
- [4. Analyse GWAS](#4-analyse-gwas)
- [5. Résultats](#5-résultats)
- [6. Interprétation](#6-interprétation)

## Prérequis

- [R](https://cran.r-project.org/) (version 4.0 ou plus récente recommandée) : obligatoire.
- [RStudio](https://posit.co/download/rstudio-desktop/) : facultatif, pour travailler dans une interface graphique.

**Installation :**

1. **R** : sur [CRAN](https://cran.r-project.org/), choisir son système
   (Windows, macOS ou Linux), télécharger l'installateur de la dernière version,
   puis l'exécuter avec les options par défaut.
2. **RStudio** (facultatif) : installer R d'abord, puis télécharger et installer
   RStudio Desktop depuis [Posit](https://posit.co/download/rstudio-desktop/).
3. **Vérification** : dans un terminal, la commande suivante doit afficher la
   version de R installée.

   ```bash
   R --version
   ```

> Tous les scripts utilisent des chemins relatifs et doivent donc toujours être lancés depuis la **racine du dépôt**.

## 1. Données

Le dépôt contient un **jeu de données de test** dans `data/test/` : le trait
**SDW** (poids sec des parties aériennes) et les SNP du **chromosome 19**.
Il suffit pour exécuter toute l'analyse, sans rien télécharger.

Les données complètes sont disponibles sur
[Figshare](https://figshare.com/projects/Genome-Wide_Association_Analyses_Reveal_the_Genetic_Basis_of_Symbiotic_Nitrogen_Fixation_in_African_Soybean/65885).
Elles ne sont nécessaires que pour recréer le jeu de test ou en créer un autre
(autre trait ou autre chromosome, voir section 3.1). Il faut alors placer ces
deux fichiers dans `data/` :

| Fichier | Contenu |
|---|---|
| `African_SNPs.hmp.txt` | génotypes des lignées de soya |
| `Phenotype_African.txt` | phénotypes des lignées de soya |

## 2. Installation

### 2.1 Télécharger le dépôt

```bash
git clone https://github.com/simonboudreaupineault/Devoir-3---BVG7003.git
cd Devoir-3---BVG7003
```

### 2.2 Installer les paquets

Le script `scripts/00_install.R` installe les deux paquets utilisés par
l'analyse, s'ils ne sont pas déjà installés :

- [rMVP](https://github.com/xiaolei-lab/rMVP) : analyse GWAS ;
- [data.table](https://cran.r-project.org/package=data.table) : lecture rapide
  des gros fichiers de génotypes.

**Dans un terminal**, depuis la racine du dépôt :

```bash
Rscript scripts/00_install.R
```

**Dans RStudio** :

1. Définir la racine du dépôt comme répertoire de travail :
   **Session → Set Working Directory → Choose Directory…**
2. Exécuter le script dans la console :
   ```r
   source("scripts/00_install.R")
   ```

### 2.3 Exécuter toute l'analyse

Une fois le dépôt téléchargé, toute l'analyse du jeu de test peut être lancée
d'un coup, installation des paquets comprise :

```bash
Rscript run_all.R
```

Dans RStudio : `source("run_all.R")`, après avoir défini la racine du dépôt
comme répertoire de travail.

`run_all.R` exécute les scripts `00` à `05` dans l'ordre. Si les données
complètes de Figshare ne sont pas dans `data/`, l'étape `01` est sautée et
l'analyse part du jeu de test inclus dans `data/test/`. Une connexion internet
est nécessaire pour installer les paquets et télécharger l'annotation du génome
(section 6.4).

Les sections 3 à 6 détaillent chaque étape, qui peut aussi être lancée
séparément.

## 3. Prétraitement

Le prétraitement prépare les données pour rMVP, en deux scripts :

1. `01_prepare_data.R` met en forme les fichiers bruts et crée le jeu de données
   de test (section 3.1).
2. `02_qc.R` retire les SNP de mauvaise qualité ou trop rares (section 3.2).

Les covariables (ACP pour la structure de population et matrice de parenté)
sont générées par rMVP au chargement des données (section 4.1).

### 3.1 Formatage des fichiers et création du jeu de test

> Cette étape est **facultative** : le jeu de test qu'elle produit est déjà
> inclus dans `data/test/`. Elle nécessite les données complètes de Figshare
> (section 1).

```bash
Rscript scripts/01_prepare_data.R
```

Le script :

1. **Harmonise les noms des lignées.** Le fichier de phénotypes écrit
   `TGx 1951-9F` et celui de génotypes `1951-9F` : le préfixe `TGx ` est retiré.
2. **Renomme les colonnes de phénotypes** sans espaces ni `/`
   (ex. `NDW/SDW ratio` → `NDW_SDW_ratio`).
3. **Garde les lignées présentes dans les deux fichiers** (281 sur 298) : une
   lignée sans phénotype ne peut pas être utilisée.
4. **Extrait le jeu de test** : un trait et un chromosome.

Fichiers produits dans `data/test/` :

| Fichier | Contenu |
|---|---|
| `test_genotype.hmp.txt` | génotypes du chromosome 19 (3 760 SNP × 281 lignées) |
| `test_phenotype.txt` | nom de la lignée (`Taxa`) et valeur de SDW |

Les paramètres `trait` et `chromosome`, en haut du script, définissent le jeu
de test. Par exemple :

```r
trait      <- "RDW"  # poids sec des racines
chromosome <- 17
```

### 3.2 Contrôle de qualité

```bash
Rscript scripts/02_qc.R
```

Le script retire les SNP qui donneraient des résultats peu fiables :

1. **Génotypes hétérozygotes transformés en données manquantes.**
2. **SNP avec plus de 20 % de données manquantes retirés.**
3. **SNP avec une fréquence de l'allèle mineur (MAF) < 0,05 retirés.**

Résultat sur le jeu de test (`results/qc/qc_summary.txt`) :

| Étape | SNP |
|---|---|
| Départ | 3 760 |
| Manquants > 20 % | −0 |
| MAF < 0,05 | −2 438 |
| **Conservés** | **1 322** |

Le filtre MAF retire beaucoup de SNP : la collection contient de nombreux
variants rares. Le fichier filtré est écrit dans `output/` (non versionné).

## 4. Analyse GWAS

```bash
Rscript scripts/03_gwas_rMVP.R
```

Le script `03_gwas_rMVP.R` charge les données dans rMVP, calcule les
covariables, puis teste l'association entre chaque SNP et le phénotype avec
trois modèles.

**Documentation de rMVP :** [guide d'utilisation (GitHub)](https://github.com/xiaolei-lab/rMVP) et
[wiki](https://github.com/xiaolei-lab/rMVP/wiki). Article de référence :
[Yin *et al.*, 2021](https://doi.org/10.1016/j.gpb.2020.10.007).

### 4.1 Chargement des données et calcul des covariables

La fonction `MVP.Data()` convertit les fichiers texte au format de rMVP :

```r
MVP.Data(
  fileHMP    = "output/test_genotype_qc.hmp.txt",  # génotypes filtrés (section 3.2)
  filePhe    = "data/test/test_phenotype.txt",     # phénotype
  sep.phe    = "\t",
  fileKin    = TRUE,       # calcule la matrice de parenté
  filePC     = TRUE,       # calcule l'ACP
  pcs.keep   = 3,          # nombre de composantes principales gardées
  SNP.impute = "Major",    # données manquantes -> allèle majoritaire
  out        = "output/mvp"
)
```

Elle fait quatre choses :

1. **Recode les génotypes en 0, 1 ou 2**, le nombre de copies d'un des deux
   allèles.
2. **Impute les données manquantes** par l'allèle majoritaire.
3. **Calcule la matrice de parenté** (méthode de VanRaden).
4. **Calcule les composantes principales** de la matrice de génotypes (ACP).

Les fichiers produits sont écrits dans `output/` (non versionné) :

| Fichier | Contenu |
|---|---|
| `mvp.geno.bin`, `mvp.geno.desc` | matrice de génotypes (0/1/2), stockée sur disque |
| `mvp.geno.map` | position de chaque SNP (`SNP`, `CHROM`, `POS`, allèles) |
| `mvp.geno.ind` | liste des lignées |
| `mvp.phe` | phénotype, dans le même ordre que les génotypes |
| `mvp.kin.bin`, `mvp.kin.desc` | matrice de parenté |
| `mvp.pc.bin`, `mvp.pc.desc` | composantes principales |

Le script les relit ensuite pour les donner aux modèles :

```r
phe     <- read.table("output/mvp.phe", header = TRUE)
geno    <- attach.big.matrix("output/mvp.geno.desc")
map     <- read.table("output/mvp.geno.map", header = TRUE)
kinship <- attach.big.matrix("output/mvp.kin.desc")
pcs     <- bigmemory::as.matrix(attach.big.matrix("output/mvp.pc.desc"))
```

### 4.2 Exécution des modèles

La fonction `MVP()` teste chaque SNP avec trois modèles :

```r
resultats <- MVP(
  phe         = phe[, c("Taxa", trait)],
  geno        = geno,
  map         = map,
  K           = kinship,                    # matrice de parenté
  CV.GLM      = pcs,                        # ACP comme covariables
  CV.MLM      = pcs,
  CV.FarmCPU  = pcs,
  method      = c("GLM", "MLM", "FarmCPU"),
  file.output = FALSE                       # fichiers écrits par le script
)
```

| Modèle | Covariables | Référence |
|---|---|---|
| **GLM** (modèle linéaire général) | ACP | [Price *et al.*, 2006](https://doi.org/10.1038/ng1847) |
| **MLM** (modèle linéaire mixte) | ACP + parenté | [Yu *et al.*, 2006](https://doi.org/10.1038/ng1702) |
| **FarmCPU** | ACP + SNP principaux | [Liu *et al.*, 2016](https://doi.org/10.1371/journal.pgen.1005767) |

Le script analyse chaque trait du fichier de phénotypes à tour de rôle.

### 4.3 Fichiers de sortie

Pour chaque trait, le script crée un dossier `results/<trait>/` :

| Fichier | Contenu |
|---|---|
| `pvalues.csv` | p-value de chaque SNP pour chaque modèle |
| `manhattan.jpg` | graphique de Manhattan, un panneau par modèle |
| `qqplot.jpg` | graphique QQ, les trois modèles superposés |

Les graphiques sont produits avec `MVP.Report()`. La ligne
pointillée rouge des graphiques de Manhattan correspond au seuil de Bonferroni
(0,05 / nombre de SNP).

## 5. Résultats

```bash
Rscript scripts/04_interpretation.R
```

Le script `04_interpretation.R` lit les p-values produites à la section 4 et,
pour chaque trait, calcule le facteur d'inflation (λ) de chaque modèle et
extrait les SNP significatifs selon deux seuils :

- **Bonferroni** : p < 0,05 / 1 322 SNP = 3,78 × 10⁻⁵ (−log10 = 4,42) ;
- **FDR** (*false discovery rate*, seuil utilisé dans l'article) : q-value < 0,05.

Les résultats ci-dessous sont ceux du jeu de test (trait SDW, chromosome 19,
278 lignées avec une valeur de SDW). Ils sont fournis dans `results/` à titre
de référence.

### 5.1 Graphique de Manhattan

Un panneau par modèle. La ligne pointillée rouge correspond au seuil de
Bonferroni.

![Graphique de Manhattan](results/SDW/manhattan.jpg)

### 5.2 Graphique QQ

![Graphique QQ](results/SDW/qqplot.jpg)

Facteur d'inflation génomique (`results/SDW/lambda.csv`) :

| Modèle | λ |
|---|---|
| GLM | 2,78 |
| MLM | 1,23 |
| FarmCPU | 0,80 |

### 5.3 SNP significatifs

Nombre de SNP significatifs par modèle (`results/SDW/significant_snps.csv`) :

| Modèle | FDR < 0,05 | Bonferroni |
|---|---|---|
| GLM | 140 | 8 |
| MLM | 0 | 0 |
| FarmCPU | 4 | 1 |

SNP significatifs au seuil de Bonferroni, tous sur le chromosome 19 :

| Modèle | Position (pb) | MAF | p-value |
|---|---|---|---|
| GLM | 39 775 473 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 775 479 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 775 491 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 776 065 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 937 632 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 937 682 | 0,31 | 5,1 × 10⁻⁶ |
| GLM | 39 939 106 | 0,36 | 2,7 × 10⁻⁶ |
| GLM | 39 939 291 | 0,31 | 5,1 × 10⁻⁶ |
| **FarmCPU** | **39 939 106** | **0,36** | **1,3 × 10⁻⁶** |

Avec le seuil FDR, FarmCPU retient aussi trois SNP proches du seuil
(q = 0,042) : 35 821 149, 41 089 392 et 41 738 823 pb.

## 6. Interprétation

### 6.1 Identifier les SNP significatifs sur le graphique de Manhattan

Chaque point correspond à un SNP : l'axe horizontal donne la position chromosomique,
l'axe vertical donne −log10 de la valeur p. Plus un point est haut, plus son association
avec le phénotype est forte.

- Les SNP **au-dessus de la ligne pointillée** (seuil de Bonferroni) sont
  significatifs.
- Un vrai signal forme généralement une **« tour »** de points : les SNP
  voisins sont hérités ensemble (déséquilibre de liaison, ou LD) et montrent
  donc tous une association.
- Un SNP significatif n'est pas forcément la mutation responsable : il marque une région du génome qui contient probablement le gène en cause.

Sur le jeu de test, deux modèles détectent un signal dans la même région, vers
**39,9 Mb sur le chromosome 19** :

- **GLM** : 8 SNP entre 39 775 473 et 39 939 291 pb. Ce n'est qu'un seul locus :
  les 7 autres SNP sont en LD avec le SNP 39 939 106 (r² = 0,79).
- **FarmCPU** : un seul SNP, **39 939 106**, le plus significatif de l'analyse
  (p = 1,3 × 10⁻⁶). FarmCPU garde un seul SNP par locus, car il utilise les SNP
  les plus associés comme covariables.
- **MLM** : aucun SNP au-dessus du seuil, mais le point le plus haut est au même
  endroit.

### 6.2 Graphique QQ

Le graphique QQ compare les p-values observées à celles qu'on obtiendrait si
aucun SNP n'avait d'effet (la diagonale rouge). Le facteur d'inflation λ résume
cet écart : λ ≈ 1 indique un modèle bien calibré.

| Modèle | λ | Lecture |
|---|---|---|
| **GLM** | 2,78 | La courbe s'écarte de la diagonale **dès le début** : les p-values sont trop petites pour presque tous les SNP. La plupart des 140 SNP retenus au seuil FDR sont donc probablement des **faux positifs**. |
| **MLM** | 1,23 | La courbe suit la diagonale, mais aucun point ne s'en détache en fin de courbe. Le modèle est probablement **trop prudent** pour détecter le signal. |
| **FarmCPU** | 0,80 | La courbe suit la diagonale, puis **quelques points s'en détachent à la fin**. C'est le profil attendu : la plupart des SNP n'ont pas d'effet, sauf quelques-uns. |

**FarmCPU est le meilleur modèle** : il contrôle l'inflation
tout en gardant assez de puissance pour détecter le locus.

Avec le seuil FDR, FarmCPU retient aussi trois SNP à 35,8, 41,1 et 41,7 Mb.
Ils ne sont pas en LD avec le locus principal (r² ≤ 0,25) et passent tout juste
le seuil (q = 0,042) : ce sont des signaux faibles, à confirmer.

### 6.3 Conclusion et limites

L'analyse identifie un **locus associé au poids sec des parties aériennes (SDW)
vers 39,9 Mb sur le chromosome 19**, d'environ 164 kb (39 775 473 à
39 939 291 pb, SNP en LD r² > 0,7 avec le SNP principal).

Le jeu de test ne contient qu'un chromosome, ce qui limite l'analyse :

- le seuil de Bonferroni est **moins strict** que sur tout le génome
  (0,05 / 1 322 SNP au lieu de 0,05 / ~36 000) ;
- l'ACP et la matrice de parenté, calculées sur un seul chromosome,
  représentent **moins bien la structure de population**. Cela explique en
  partie pourquoi le MLM ne détecte rien.

### 6.4 Relier le locus à des gènes candidats

```bash
Rscript scripts/05_candidate_genes.R
```

Le script `05_candidate_genes.R` :

1. **Choisit le SNP principal** : le plus significatif avec FarmCPU
   (39 939 106 pb).
2. **Délimite la région du locus** : les SNP en fort déséquilibre de liaison
   (r² > 0,7) avec le SNP principal. Ici :
   **chromosome 19, 39 775 473 à 39 939 291 pb** (164 kb).
3. **Liste les gènes de cette région** avec leur fonction prédite, à partir de
   l'annotation du génome de référence **Williams 82 (Wm82.a2.v1)**, la même
   version que celle de l'article.

Les fichiers d'annotation sont téléchargés depuis le [Legume Information System](https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/) (environ 4 Mo, dans `output/annotation/`).

La région contient **16 gènes** (`results/SDW/candidate_genes.csv`) :

| Gène | Distance au SNP (pb) | Fonction prédite |
|---|---|---|
| Glyma.19G136500 | 153 184 | protéine mitochondriale |
| Glyma.19G136600 | 149 066 | inconnue |
| Glyma.19G136700 | 132 178 | UDP-glycosyltransférase |
| Glyma.19G136800 | 112 584 | cycline |
| Glyma.19G136900 | 102 622 | gène de résistance (NB-LRR) |
| Glyma.19G137000 | 97 577 | gène de résistance (NB-ARC) |
| Glyma.19G137100 | 91 243 | anhydrase carbonique α |
| Glyma.19G137200 | 86 677 | gène de résistance (NB-LRR) |
| Glyma.19G137300 | 80 183 | inconnue |
| Glyma.19G137400 | 60 932 | glycosyltransférase |
| Glyma.19G137500 | 46 477 | NTPase (P-loop) |
| Glyma.19G137600 | 38 473 | NTPase (P-loop) |
| Glyma.19G137700 | 22 219 | transporteur ABC |
| Glyma.19G137800 | 14 510 | facteur de transcription HSF |
| Glyma.19G137900 | 9 950 | gène de résistance (NB-LRR) |
| **Glyma.19G138000** | **693** | **facteur de transcription AP2/ERF** |

**Pistes de gènes candidats** :

Ces gènes sont candidats en raison de leur position par rapport au SNP. Pour
fonder une hypothèse plus solide sur leur rôle dans la fixation symbiotique de
l'azote, on peut chercher ce que la littérature dit de leur famille de gènes, et
vérifier dans un atlas d'expression qu'ils sont exprimés dans les racines et les
nodules.

Par exemple, pour le gène le plus proche du SNP principal, **Glyma.19G138000**
(facteur de transcription AP2/ERF) :

- **Position** : le gène est sur le brin −, donc le SNP se trouve environ 700 pb
  en amont de son début, probablement dans son promoteur, où une variation peut
  modifier l'expression du gène.
- **Littérature** : les facteurs AP2/ERF jouent un rôle connu dans la nodulation.
  [Kirolinko *et al.* (2026)](https://doi.org/10.3389/fpls.2026.1811506)
  écrivent :

  > [...] individual members of the AP2/ERF superfamily have been shown to act
  > either as positive or negative modulators of the different steps that lead
  > to the formation of functional nitrogen fixing nodules in distinct legume
  > species.

- **Expression** : selon le
  [Soybean eFP Browser](https://bar.utoronto.ca/efpsoybean/cgi-bin/efpWeb.cgi?dataSource=soybean&mode=Absolute&primaryGene=Glyma.19G138000&searchSubmit=GO),
  le gène est exprimé dans les racines, les poils racinaires et les **nodules**,
  ce qui est compatible avec un rôle dans la symbiose.

![Expression de Glyma.19G138000 (Soybean eFP Browser)](results/SDW/Glyma.19G138000_expression.png)

Ces éléments restent des **hypothèses** : confirmer le rôle du gène demanderait
des validations expérimentales.
