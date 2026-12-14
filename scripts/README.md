# Scripts

Vous trouverez tout d'abord le fichier suivant : `parameter_fixed.tsv`. 

Ce fichier contient les paramètres utilisés dans l'échantillon de 295 variants pour tester le pipeline Python.

Ce dernier montre les colonnes à remplir qui sont les suivantes :

- Gene : Le symbole du gène.
- Mode_transmission : Le mode de transmission de la pathologie : AD, X-linked ou AR.
- Nombre_variants : Le nombre de variants à tirer au hasard pour le gène.
- Nombre_pathogene : Le nombre de variants de classe "Pathogène" à tirer.
- Nombre_probablement_pathogene : Le nombre de variants de classe "Probablement pathogène" à tirer.
- Nombre_VUS : Le nombre de variants de classe "VUS" à tirer.
- Nombre_probablement_benin : Le nombre de variants de classe "Probablement bénin" à tirer.
- Nombre_benin : Le nombre de variants de classe "Bénin" à tirer.

Les colonnes doivent avoir le même nom donc il ne faut pas ajouter d'accent ou autre symbole. Changer les majuscules ne pose pas de problème.
Si le tirage aléatoire simple est choisi, il faut simplement mettre 0 dans les colonnes concernant les variants par classe.

Ce dossier contient aussi 5 scripts : 

- `annotvar.sh` : Un pipeline fait en Bash qui permet de lire un fichier ClinVar et de tirer aléatoirement 5 variants pour chaque gène. Puis utilise les API REST de VEP et CADD pour créer un tableau avec toutes les informations nécessaires.
- `annotvar_module.py` : Un script contenant toutes les fonctions pour le pipeline Python. Chaque fonction a une courte description.
- `parameter.py` : Un script permettant de remplir automatiquement un fichier des paramètres nommé `parameter.tsv`. Il pose plusieurs questions pour savoir si l'utilisateur souhaite faire l'analyse (si c'est le cas, il exécute le pipeline), sauvegarder le fichier, faire une comparaison et obtenir les informations suivantes : 
    - le nom des gènes.
    - le mode de transmission de la pathologie. 
    - le nombre de variants pour chaque gène.
    - le choix du tirage aléatoire : simple ou stratifié. Dans le second, il va récupérer aussi le nombre de variants pour chaque classe et pour chaque gène.
- `annotvar.py` : Un pipeline fait en Python qui permet de lire les fichiers ClinVar et des paramètres, de tirer un nombre de variants pour chaque gène pour récupérer plusieurs données à partir des API REST de VEP et CADD et de l'API GraphQL de Broad Institute pour gnomAD. Puis vérifie les critères que chaque variant peut valider pour lui attribuer une classe. Le DataFrame obtenu est sauvegardé au format TSV. 
- `comparison.py` : Un script qui lit les fichiers contenant le DataFrame des variants et celui de tous les variants (lu à partir des fichiers ClinVar directement) pour comparer les classes attribuées par le pipeline et par ClinVar. Il donne le pourcentage de chaque groupe (cf. Matériels et méthodes du rapport) et génère des diagrammes en barres sauvegardés dans un fichier au format PNG.

Les deux pipelines créent un dossier nommé `results`.

## Utilisation des scripts 

Pipeline Bash : ./annotvar.sh \<directory>

- \<directory> : Le chemin d'accès vers le dossier contenant les fichiers ClinVar.

parameter.py : python parameter.py 

Pipeline Python : python annotvar.py [-h] \<directory> <file_parameter> <choice_compare> <choice_draw>

- \<directory> : Le chemin d'accès vers le dossier contenant les fichiers ClinVar.
- <file_parameter> : Le chemin d'accès vers le fichier des paramètres. 
- <choice_compare> : Indiqué "yes"/"y" ou "no"/"n" en fonction de si vous souhaitez ou non faire la comparaison.
- <choice_draw> : Indiqué "simple" ou "stratifie" en fonction du tirage aléatoire souhaité.

comparison.py : python comparison.py [-h] <directory_results> <directory_data>

- <directory_results> : Le chemin d'accès vers le dossier `results`.
- <directory_data> : Le chemin d'accès vers le dossier contenant les fichiers ClinVar.

## Ordre d'exécution pour les scripts Python

Si c'est pour une nouvelle utilisation, il est important de respecter l'ordre suivant pour le bon fonctionnement : `parameter.py` -> `annotvar.py` -> `comparison.py`

Si vous avez déjà certains fichiers dans le dossier `results`, il est possible de les exécuter séparément à partir d'un terminal.

Avec l'utilisation du module subprocess, il est possible que les scripts s'exécutent à la suite :

- En répondant "yes" ou "y" pour faire l'analyse et/ou la comparaison dans le script `parameter.py`, le pipeline Python et/ou `comparison.py` seront exécutés dans l'ordre.
- En indiquant "yes" ou "y" dans l'argument <choice_compare> du pipeline Python, le script `comparison.py` sera exécuté après.
