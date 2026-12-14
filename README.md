# Projet personnel : Annotation de variants

**Important :** C'est un projet à but pédagogique. Les pipelines ne sont pas validés pour un usage clinique.

L'objectif du projet est de créer un pipeline afin d'attribuer des classes à des variants selon sept critères *in silico* de la classification ACMG puis de comparer les résultats à ClinVar.

Les sept critères *in silico* sont : PVS1, PM2, PP3, BA1, BS1, BP4 et BP7.

Le gène BRCA1 a été utilisé pour développer le tirage aléatoire des deux pipelines.
Pour la conception des règles de validation des critères, les gènes MYH7 et YARS1 ont été utilisés.
Le gène SCN5A a servi avec MYH7 et YARS1 à comparer l'approche décrite par Richards et al. (2015) et le système de points de Tavtigian et al. (2020). La seconde approche a été retenue en suivant la recommandation SVI (ClinGen's General Recommendations for ACMG/AMP Criteria).

Les gènes MYH7, YARS1 et SCN5A sont les gènes d'intérêt dans ce projet.

Le rapport complet est disponible dans le dossier `report/` et contient toutes les informations sur les étapes du pipeline, les données utilisées et les résultats sur un échantillon de 295 variants (100 pour MYH7, 96 pour YARS1 et 99 pour SCN5A).
Cet échantillon a été enrichi en variants de classe autre que "VUS" avec un tirage aléatoire stratifié.

## Structure

Vous trouverez : 

- `data/` : Ce dossier contient les fichiers ClinVar des gènes pour les deux pipelines.
- `scripts/` : Ce dossier contient les scripts et les fichiers pour les paramètres du pipeline Python. 
- `results/` : Ce dossier contient les résultats obtenus.
- `report/` : Ce dossier contient le rapport du projet.

Le fichier `environment.yml` est disponible et permet de recréer l'environnement.

## Reproductibilité

Le fichier `environment.yml`, les scripts, le fichier des paramètres `parameter_fixed.tsv` et les fichiers ClinVar de MYH7, YARS1 et SCN5A sont fournis dans ce dépôt.

Le tirage des variants n'utilise pas de graine fixe. Cela signifie que l'échantillon change à chaque exécution.

Le fichier final créé par le pipeline et les figures de l'échantillon présenté dans le rapport sont aussi fournis. Il est possible d'exécuter `comparison.py` à partir du premier fichier avec la commande suivante :

```bash
python comparison.py ../results ../data
```

## Recréer l'environnement

Utilisez les commandes suivantes pour recréer l'environnement puis pour accéder à l'environnement nommé "annotvar" :

```bash
mamba env create -f environment.yml

mamba activate annotvar
```

## Utilisation d'API

De plus, les deux pipelines utilisent des API. Ils utilisent les API REST de VEP et de CADD. En plus, le pipeline Python utilise l'API GraphQL de Broad Institute pour gnomAD. 

Pour le pipeline Python, le temps d'exécution pour 295 variants est d'environ 9 minutes. Ce temps est lié au fait que des temps de pause sont utilisés pour éviter la surcharge des API. 
Un temps de pause plus long est présent en cas de surcharge.

Il est alors important d'avoir une bonne connexion.

## Dépendances

Pour la version Bash, il faut avoir les commandes curl et jq.

Pour la version Python, il faut installer les modules pandas, matplotlib, requests et tqdm.

## Versions 

- Python : 3.14.11
- Pip : 26.3
- Module pandas : 3.1.2
- Module matplotlib : 3.11.2
- Module requests : 2.34.2
- Module tqdm : 4.70.1

## Références 

- Richards, S., Aziz, N., Bale, S., Bick, D., Das, S., Gastier-Foster, J., Grody, W. W., Hegde, M.,
Lyon, E., Spector, E., Voelkerding, K., Rehm, H. L., & ACMG Laboratory Quality Assurance
Committee (2015). Standards and guidelines for the interpretation of sequence variants: a joint
consensus recommendation of the American College of Medical Genetics and Genomics and the
Association for Molecular Pathology. Genetics in medicine : official journal of the American
College of Medical Genetics, 17(5), 405–424. <https://doi.org/10.1038/gim.2015.30>
- Tavtigian, S. V., Harrison, S. M., Boucher, K. M., & Biesecker, L. G. (2020). Fitting a naturally
scaled point system to the ACMG/AMP variant classification guidelines. Human mutation, 41(10),
1734-1737.
- <https://www.clinicalgenome.org/tools/clingen-variant-classification-guidance/>
