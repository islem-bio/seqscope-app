# SeqScope

> Analyse de séquences ADN en R/Shiny : GC, ORFs, restriction, motifs et exports interactifs.

**SeqScope** est une application web R/Shiny, entièrement en français, dédiée à l’exploration interactive de séquences ADN. Elle charge un fichier FASTA (y compris aligné ou compressé `.gz`), une séquence collée ou l’un des cinq génomes d’exemple embarqués (SARS-CoV-2, *E. coli*, φX174, phage λ, pUC19) ; les fichiers déposés sont conservés localement et ajoutés automatiquement à la liste de sélection.

Huit onglets couvrent l’essentiel de l’analyse : composition en bases, GC % en fenêtres glissantes et GC skew ; transcription et traduction sur les six cadres avec choix du code génétique ; recherche d’ORFs et usage des codons (RSCU, GC1‑3, masse, pI) ; digestion par 40 enzymes de restriction avec gel virtuel et carte des sites en topologie linéaire ou circulaire ; recherche de motifs IUPAC ou regex avec jusqu’à 3 mésappariements ; export CSV, FASTA, PNG et rapport HTML. Les graphiques Plotly sont interactifs et les analyses se recalculent automatiquement à chaque chargement ou changement de réglage.

Construite sur `Biostrings` et `seqinr`, avec `renv` pour la reproductibilité et une suite de tests `testthat` (12 fichiers) validée sur des génomes réels, l’application fonctionne hors ligne, sans compte ni accès réseau : `shiny::runApp()` depuis la racine du dépôt.

> **À noter** : SeqScope est une **application Shiny**, pas un paquet R. Il n’y a donc pas de `install.packages("SeqScope")` : on installe ses dépendances, puis on lance l’application.

## Prérequis

- **R ≥ 4.3** (version verrouillée dans `renv.lock` : R 4.5.3, Bioconductor 3.23)
- Un navigateur web récent (Chrome, Firefox…)
- Sur Ubuntu/Debian, pour compiler certaines dépendances :

  ```bash
  sudo apt-get update
  sudo apt-get install -y r-base r-base-dev libcurl4-openssl-dev libssl-dev libxml2-dev pandoc
  ```

## Installation rapide (depuis le terminal)

```bash
git clone git@github.com:islem-bio/seqscope-app.git
cd seqscope-app
Rscript -e 'install.packages("renv")'
Rscript -e 'renv::restore()'
```

`renv::restore()` installe les **145 paquets** figés dans `renv.lock` (dont `Biostrings` via Bioconductor) dans `renv/library/`, ignoré par Git ; Internet est nécessaire une seule fois.

> **Terminal ou console R ?** Les lignes ci-dessus se collent dans le **terminal** (`bash`). Pour utiliser la console R, tapez `R`, puis au prompt `>` : `install.packages("renv")` et `renv::restore()`. Ne tapez jamais `install.packages(...)` directement dans bash.

### Installation manuelle (sans `renv`)

```bash
Rscript -e 'install.packages(c("shiny", "bslib", "ggplot2", "plotly", "DT", "dplyr", "seqinr", "testthat", "rentrez", "rmarkdown", "shinycssloaders", "scales"))'
Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install("Biostrings")'
```

## Lancement

Depuis la racine du dépôt :

```bash
Rscript -e 'shiny::runApp()'
```

Le terminal affiche `Listening on http://127.0.0.1:<port>` : ouvrez cette adresse dans votre navigateur. `Ctrl+C` arrête l’application.

Pour l’ouverture automatique du navigateur, indiquez-le d’abord :

```bash
Rscript -e 'options(browser = "google-chrome"); shiny::runApp(launch.browser = TRUE)'
```

(ou `xdg-settings set default-web-browser google-chrome.desktop` une fois pour toutes). Sans navigateur par défaut, `launch.browser = TRUE` échoue avec `'browser' must be a non-empty character string`.

Les fichiers de `R/` sont chargés automatiquement par Shiny (≥ 1.5) : aucun `source()` manuel. Les cinq génomes d’exemple sont **déjà présents** dans `data/examples/` ; `data-raw/download_examples.R` sert uniquement à les re-télécharger depuis NCBI.

**Mode démo** : le bouton « Démo SARS-CoV-2 » de la barre latérale charge l'exemple et
lance les analyses par défaut (ORFs, restriction, motifs) ; composition et traduction
sont recalculées automatiquement.

## Structure du projet

```text
├── .gitignore
├── app.R                 # point d'entrée (attache uniquement Biostrings)
├── R/
│   ├── app_ui.R, app_server.R
│   ├── fct_*.R           # logique métier pure (aucun Shiny)
│   ├── mod_*.R           # modules Shiny mod_xxx_ui / mod_xxx_server
│   └── utils_constants.R # constantes partagées
├── data/
│   ├── examples/         # 5 génomes FASTA de référence
│   └── enzymes.csv       # catalogue de 40 enzymes de restriction
├── data-raw/             # téléchargement des exemples, validation des ORFs
├── report/report.Rmd     # modèle du rapport HTML
├── tests/testthat/       # tests unitaires, propriétés, génomes réels
├── www/custom.css
└── renv.lock
```

## Fonctionnalités

| Onglet | Contenu |
|---|---|
| **Données** | Import fichier FASTA / texte collé / exemple, sélecteur d'enregistrement, topologie (linéaire ou circulaire), code génétique ; tableau de bord (longueur, GC %, ORFs, sites), mini-graphiques et résumé |
| **Composition** | Composition A/C/G/T/autres, GC % global, GC en fenêtre glissante, GC skew local et cumulé |
| **Transcription/Traduction** | ARN messager, six cadres de lecture colorés (M en vert, stops en orange), composition en acides aminés |
| **ORFs** | Longueur minimale, brins, codons d'initiation, ORFs imbriqués ou partiels, carte interactive liée au tableau, protéine sélectionnée ; sous-onglet **Usage des codons** (RSCU, GC1-3, masse et pI) |
| **Restriction** | 40 enzymes, digestion simple ou multiple, gel virtuel, carte des sites, tableaux sites / fragments / résumé |
| **Motifs** | Motif IUPAC ou regex, mésappariements 0-3, deux brins, préréglages (boîtes TATA/-10/-35, Kozak…), observé vs attendu |
| **Export** | CSV (option Excel FR), FASTA, PNG 300 dpi, rapport HTML |
| **À propos** | Version, méthodes, limites, références, `sessionInfo()` |

## Algorithmes

**ORFs (10 lignes).** Pour chaque brin (`dna` ou son complément inverse) et chaque cadre
1-3, les codons sont lus par `Biostrings::Views` (aucune boucle R sur les codons). Les
positions des codons stop et des codons start sont repérées vectoriellement, puis
`findInterval()` associe à chaque start le premier stop qui le suit. Par défaut, un seul
ORF est conservé par stop (le plus long, départ le plus précoce) ; le mode imbriqué garde
tous les départs, et le mode partiel garde les ORFs sans stop jusqu'à la fin. Les ORFs
sont filtrés par longueur en acides aminés, traduits par `Biostrings::translate`, puis
leurs coordonnées du brin - sont ramenées sur le brin direct (`start = L - end + 1`).
La table est triée par longueur décroissante et identifiée `ORF0001`…

**Restriction (10 lignes).** Chaque site IUPAC du catalogue est recherché par
`matchPattern(fixed = "subject")` : les codes ambigus (R, Y, N…) du site sont interprétés,
ceux de la séquence aussi. Un site non palindromique est également cherché sur le brin -
via son complément inverse ; les coordonnées des hits sont toujours celles du brin
direct. Pour une séquence circulaire, la séquence est étendue de `max(nchar(site)) - 1`
bases pour détecter les sites à cheval sur l'origine, et les positions sont ramenées par
modulo. La coupure `cut_after` est calculée à partir de `cut_top` (brin +) ou `cut_bottom`
(brin -), puis filtrée aux bornes [1, L-1] en linéaire. Les fragments sont déduits des
coupures uniques triées (`diff` des bornes, ou tour du cercle en circulaire).

## Performance (mesurée sur *E. coli*, 4,6 Mpb)

| Opération | Objectif | Mesuré |
|---|---|---|
| Chargement du FASTA | < 5 s | 1,2 s |
| GC en fenêtres + skew | < 3 s | 0,1 s |
| ORFs, 6 cadres (ATG, 100 aa) | < 20 s | 3,3 s |
| 10 enzymes de restriction | < 10 s | 1,1 s |
| Motif de 6 pb | < 5 s | 2,2 s |
| Pic de mémoire | < 2 Go | ≈ 0,17 Go |

Après cinq chargements successifs d'*E. coli*, la mémoire utilisée après `gc()` reste
stable (163 Mo, aucune croissance).

## Vérification et tests

```bash
Rscript -e 'testthat::test_dir("tests/testthat")'
```

Ou depuis la console R :

```r
testthat::test_dir("tests/testthat")
```

Les tests lents (*E. coli*) peuvent être ignorés :

```sh
SEQSCOPE_FAST=1 Rscript -e 'testthat::test_dir("tests/testthat")'
```

## Validation

Comparaison des résultats avec les valeurs de référence attendues
et avec les outils externes. Les écarts sont expliqués dans la dernière colonne.

| Outil / référence | Jeu de données | Paramètres | Attendu | Obtenu | Commentaire |
|---|---|---|---|---|---|
| Valeurs de référence | SARS-CoV-2 (NC_045512.2) | longueur, A/C/G/T | 29 903 ; 8 954 / 5 492 / 5 863 / 9 594 | identique | `test-io.R` |
| Valeurs de référence | SARS-CoV-2 | GC % | 37,97 | 37,973 | `test-real-genomes.R` |
| Valeurs de référence | *E. coli* (NC_000913.3) | longueur, GC % | 4 641 652 ; ≈ 50,8 | 4 641 652 ; 50,79 | `test-real-genomes.R` |
| Valeurs de référence | phiX174, λ, pUC19 | GC % | ≈ 45, ≈ 50, ≈ 52 | 44,76, 49,86, 50,63 | La valeur « ≈ 52 » pour pUC19 est approximative : L09137.2 donne 50,63 % (GC recoupé avec seqinr) |
| seqinr (`GC`, `GC1/2/3`, `translate`) | séquences aléatoires et 3 CDS | mêmes définitions | identique | identique | `test-composition.R`, `test-codons.R` |
| NCBI ORFfinder / CDS annotés | SARS-CoV-2 | code 1, ATG seul, ≥ 50 aa, `nested = FALSE` | CDS retrouvés | sensibilité 0,83 ; précision 0,21 | `data-raw/validate_orfs.R` : les ORFs courts sont majoritairement fortuits (précision 0,05 pour 50-99 aa, 1,00 au-delà de 200 aa) ; 2 CDS de moins de 100 aa manquent (initiation non-ATG). ORFfinder n'a pas pu être lancé depuis cet environnement sans navigateur |
| NEBcutter (référence λ) | Phage λ (NC_001416.1) | EcoRI, linéaire | 5 sites ; 21226, 7421, 5804, 5643, 4878, 3530 | identique | `test-restriction.R` |
| NEBcutter (référence λ) | Phage λ (NC_001416.1) | HindIII, linéaire | 7 sites ; 23130, 9416, 6557, 4361, 2322, 2027, 564, 125 | 6 sites ; 23130, 9416, 6682, 4361, 2322, 2027, 564 | NC_001416.1 ne contient que 6 occurrences de AAGCTT : les fragments classiques 6557 et 125 fusionnent en 6682 pb ; la somme reste 48 502 pb |
| NEBcutter (référence pUC19) | pUC19 (L09137.2), circulaire | 10 enzymes | 1 site chacune ; 1 fragment de 2 686 pb | identique | `test-restriction.R` |

Reproduire la validation des ORFs :

```sh
Rscript data-raw/validate_orfs.R data/examples/sars2.fasta data-raw/cds_sars2.fasta 50
```

## Limites connues

- Les ORFs qui franchissent l'origine d'une séquence circulaire ne sont pas détectés.
- La recherche d'ORFs ne modélise ni le décalage ribosomique ni l'épissage.
- La digestion ignore méthylation, concentration et température.
- La traduction tronque le codon incomplet final ; les codons ambigus deviennent X.
- Le rapport HTML nécessite Pandoc.
- Les statistiques ORFs/RSCU sont plus pertinentes avec `nested = FALSE` (un ORF par stop).

## Déploiement public (Posit Connect Cloud)

SeqScope peut être publié gratuitement en ligne depuis le dépôt public GitHub, sans serveur à installer :

1. Se connecter à https://connect.posit.cloud/ avec GitHub.
2. Cliquer **Publish**, autoriser l'application GitHub **Posit Connect Cloud** sur `islem-bio/seqscope-app`.
3. Choisir **Shiny** → dépôt `islem-bio/seqscope-app` → branche `main` → fichier principal `app.R`.
4. Activer **Automatically publish on push** (recommandé), puis **Publish**.

Les dépendances sont installées automatiquement depuis `renv.lock` (R 4.5.3, Bioconductor 3.23) ; les cinq génomes d'exemple sont embarqués, donc l'application fonctionne sans accès externe. L'URL publique obtenue est partageable par simple lien.

Notes pour l'offre gratuite :
- Partage public uniquement depuis un dépôt public, avec badge « Powered by Connect Cloud » ; crédits d'usage mensuels calculés sur CPU + RAM.
- Configurer **1 CPU / 1 à 2 Go de RAM** (pic mesuré ≈ 0,17 Go sur *E. coli*, 4,6 Mpb).
- `data/uploads/` peut être en lecture seule sur l'hébergeur : l'analyse reste fonctionnelle, seul l'ajout à la liste « Local : ... » est ignoré (aucun fichier de visiteur n'est conservé ni partagé).

### Alternatives

**shinyapps.io** (gratuit : 5 applications, 25 heures actives/mois) : installer `rsconnect`, configurer le compte puis `rsconnect::deployApp()` (avec `options(repos = BiocManager::repositories())`).

**Docker** : image `rocker/shiny` + `renv::restore()` + `shiny::runApp()`.

## Références

- NCBI GenBank / RefSeq : NC_045512.2, NC_000913.3, NC_001422.1, NC_001416.1, L09137.2.
- Biostrings : Pages, H. et al. (2014), Bioconductor.
- seqinr : Charif, D. & Lobry, J. R. (2007), *Structural Approaches to Sequence Evolution*.
- shiny : Chang, W. et al. (2021) ; plotly : Sievert, C. (2020) ; DT : Xie, Y. et al. (2018).
- NEBcutter : Vincze, T., Posfai, J., Roberts, R. J. (2003), *Nucleic Acids Research*.

## Licence

MIT — voir `LICENSE`.
