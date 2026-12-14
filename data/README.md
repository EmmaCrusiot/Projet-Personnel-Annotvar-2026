# Données 

Les données correspondent à des fichiers téléchargés depuis ClinVar et contiennent des variants pour un gène.

Vous trouverez ceux des gènes MYH7, YARS1 et SCN5A.

Pour chacun de ces gènes, une pathologie a été choisie :

- La cardiomyopathie hypertrophique pour le gène MYH7 (numéro MIM : 192600).
- La maladie de Charcot-Marie-Tooth pour le gène YARS1 (numéro MIM : 608323).
- Le dysfonctionnement du noeud sinusal pour le gène SCN5A (numéro MIM : 608567). 

Les fichiers ont été téléchargés en octobre 2026. 

## Obtention des fichiers

Il est conseillé de choisir une pathologie par gène. Cela permet d'avoir des variants liés à ce phénotype. 

Pour ce faire, il faut rechercher le numéro MIM du phénotype, trouvable dans la fiche du gène (section Gene-Phenotype Relationship) dans la base OMIM : <https://omim.org/>

Ensuite, dans ClinVar (<https://www.ncbi.nlm.nih.gov/clinvar/>), il faut indiquer le gène et le numéro MIM dans la section Other.


![Image 1: Exemple de recherche dans ClinVar avec le gène MYH7.](example_clinvar.png)  
Image 1: Exemple de recherche dans ClinVar avec le gène MYH7.
  
Enfin, il faut cocher "At least one star" dans les filtres pour ne garder que les variants ayant au moins une étoile. Cela permet de garder que les variants avec au moins une soumission de classification faite par un laboratoire.

## Nomenclature

Si vous souhaitez utiliser le pipeline Bash, les fichiers ClinVar doivent suivre la nomenclature suivante : variants_{gene}.tsv. 

Sinon, le pipeline ne lira pas le fichier.

Pour le pipeline Python, le nom des fichiers n'a pas d'importance.

## Obtention des paramètres 

Pour le mode de transmission, il est trouvable dans la fiche du gène dans la base OMIM. 

Pour le nombre de variants par classe et par gène, si le tirage aléatoire stratifié est souhaité, il faut vérifier le nombre de variants par classe et ainsi choisir en fonction du pourcentage souhaité de chaque classe.

Les variants avec la classe "Pathogenic/Likely pathogenic" sont comptés comme des variants de la classe "Pathogène". C'est la même chose pour les variants de classe "Benign/Likely benign".
