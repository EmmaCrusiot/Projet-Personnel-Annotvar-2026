# Résultats 

Ce dossier contient tous les résultats obtenus par les deux pipelines. 

Les résultats du pipeline Bash sont : 

- results_*.tsv : Les fichiers contenant les données obtenues par le pipeline. Le tableau a en colonnes : 
    - HGVS : La notation standard utilisée pour identifier un variant.
    - Gene : Le symbole du gène concerné par le variant.
    - Debut : La position génomique de la mutation.
    - Chromosome : Le numéro du chromosome où se situe le variant.
    - Sens : Le sens de la séquence. -1 si le sens est inverse. 
    - Consequence : La conséquence prédite du variant. 
    - Allele_variant : L'allèle (ou les allèles) de la mutation.
    - Impact : Le niveau d'impact  que l'outil VEP attribue au variant.
    - Frequence : La fréquence allélique obtenue à partir de l'API REST de VEP.
    - Score_PHRED : Il correspond au score CADD pour les SNV.

Les résultats du pipeline Python sont :

- df_variants.tsv : Le fichier contenant le DataFrame avec toutes les données, ainsi que les critères et la classe de chaque variant. Le tableau a en colonnes :
    - HGVS : La notation standard utilisée pour identifier un variant.
    - VCF_string : Le format de type VCF utilisé pour interroger l'API REST de CADD.
    - Gene : Le symbole du gène concerné par le variant.
    - Chromosome : Le numéro du chromosome où se situe le variant.
    - Debut : La position génomique de la mutation.
    - Sens : Le sens de la séquence : 1 pour le brin sens et -1 pour le brin inverse. 
    - Allele_reference : L'allèle (ou les allèles) dans la séquence de référence du gène.
    - Allele_variant : L'allèle (ou les allèles) de la mutation.
    - Consequence : La conséquence prédite du variant.
    - LoF : Il prédit la perte de fonction (plugin LOFTEE) : "HC" correspond à une perte de fonction de haute confiance et "LC" correspond à une perte de fonction de faible confiance.
    - Score_LOEUF : Le score mesurant la contrainte contre la perte de fonction en cas d'haplo-insuffisance. Un score inférieur à 0,45 indique que le gène est sensible à une perte de fonction. 
    - Impact : Le niveau d'impact que l'outil VEP attribue au variant.
    - Frequence : La fréquence allélique obtenue à partir du calcul AC/AN.
    - AC : Le nombre d'occurrences de l'allèle variant observées obtenu avec l'API GraphQL de Broad Institute.
    - AN : Le nombre total d'allèles obtenu avec l'API GraphQL de Broad Institute. 
    - Homozygote : Le nombre d'individus homozygotes observés.
    - Score_CADD : Le score CADD pour les SNV. La valeur par défaut est de 0.
    - Criteres : Le(s) critère(s) attribué(s) par le pipeline.
    - Classe : La classe que le pipeline a attribuée.

Les résultats du script `comparison.py` sont :

- figures_results.png : Le fichier contenant les diagrammes en barres créés. Il y a un diagramme pour l'ensemble des gènes et un par gène.

## Références 

- Pejaver, V., Byrne, A. B., Feng, B. J., Pagel, K. A., Mooney, S. D., Karchin, R., ... & Topper, S. (2022). Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. The American Journal of Human Genetics, 109(12), 2163-2177. 
- Karczewski, K. J., Francioli, L. C., Tiao, G., Cummings, B. B., Alföldi, J., Wang, Q., ... & MacArthur, D. G. (2020). The mutational constraint spectrum quantified from variation in 141,456 humans. Nature, 581(7809), 434-443. 
- <https://gnomad.broadinstitute.org/news/2026-03-gnomad-v4-1-1/>
- <https://varsome.com/about/resources/germline-implementation/>

