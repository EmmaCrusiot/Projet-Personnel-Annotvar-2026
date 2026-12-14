#!/bin/env python

import os
import sys
import random
import subprocess
import pandas as pd
from pathlib import Path 
from time import perf_counter
import module_annotvar as anv

time_start = perf_counter()
if len(sys.argv) > 1:
    if sys.argv[1] == "-h":
        print("Usage : annotvar.py [-h] <directory> <file_parameter> <choice_compare> <choice_draw>\n")
        print("Arguments : \n\ndirectory :\n\tThe path of the directory that contains ClinVar files of the genes.\n\nfile_parameter :\n\tThe path of the file named 'parameter.tsv' (the writing convention is available in the github : )" +
              "\n\nchoice_compare : Either 'yes|y' or 'no|n'. \n\tDepending on the answer, the classes determined by this script will be compare whith those of ClinVar.\n\nchoice_draw : Either 'simple' or 'stratifie'.\n\tIf 'simple', the script will do a simple random sample on the variants available in the files. \n\tIf 'stratifie', the script will do a stratified sampl on the variants available in the files.")
        sys.exit(0)
        
    elif len(sys.argv) != 5: 
        print("Usage : annotvar.py [-h] <directory> <file_parameter> <choice_compare> <choice_draw>")
        sys.exit(1)
        
    print("ETAPE 0 : Vérification de la provenance des arguments et de leurs présences.\n")
    path = Path(sys.argv[1]).resolve()
    path_parameter = Path(sys.argv[2]).resolve()
    choice_compare = sys.argv[3]
    choice_draw = sys.argv[4]
    path_parameter = Path(path_parameter)
    choice_save = "yes"
    way = 0

else: 
    choice_compare = os.environ.get("choice_compare")
    choice_save = os.environ.get("choice_save")
    choice_draw = os.environ.get("choice_draw")
    path = Path(os.environ.get("path"))
    path_parameter = Path("parameter.tsv")
    way = 1
    print()
    

print("ETAPE 1 : Vérification du dossier et des fichiers.\n")
if not path.is_dir():
    print("Erreur : Le chemin saisi ne correspond pas à un dossier.")
    sys.exit(1)

else: 
    directory = path
     
files = list(directory.glob("*.tsv"))

if len(files) == 0:
    print("Erreur : Le dossier ne contient pas de fichiers au format '.tsv'.")
    sys.exit(1)
    

valid_files = []

for i in range(len(files)): 
    if not anv.valid_file(files[i]):
        print(f"Attention : {files[i]} n'est pas un fichier ClinVar valide et ne sera pas inclus pour la suite.\n")
    
    else: 
        valid_files.append(files[i])
 
if way == 0: 
    if not anv.valid_parameter(path_parameter):
        print("Erreur : Le fichier pour les parametres n'est pas valide.")
        sys.exit(1)
        
    elif not anv.check_missing(path_parameter):
        print("Erreur : Le fichier pour les parametres manque de données ou des colonnes.")
        sys.exit(1)

parameter, nb_per_class = anv.data_parameter(path_parameter, choice_draw)

genes = sorted(list(parameter.keys()))

hgvs, df_clinvar = anv.variants_file(valid_files, genes)

if not hgvs:
    print("Les fichiers ClinVar ne contiennent pas les gènes d'intérêt.\nVérifier les fichiers et/ou les gènes dans 'parameter.tsv'.\n")
    sys.exit(1)

df_all_clinvar = pd.concat(df_clinvar)


print("ETAPE 2 : Tirage aléatoire des variants.\n")
select_hgvs = {}

if choice_draw == "simple":
    for c, v in hgvs.items() : 
        nb = int(parameter[c]["Nb_variants"])
        variant = random.sample(v, k = nb)
        
        for i in range(len(variant)):
            variant[i] = variant[i].replace(" ", "")
            
        select_hgvs[c] = variant  

else:   
    nb_p = [nb_per_class[g]["Pathogenic"] for g in genes]
    nb_lp = [nb_per_class[g]["Likely Pathogenic"] for g in genes]
    nb_vus = [nb_per_class[g]["Uncertain significance"] for g in genes]
    nb_lb = [nb_per_class[g]["Likely benign"] for g in genes]
    nb_b = [nb_per_class[g]["Benign"] for g in genes]
    
    for i in range(len(genes)):
        variant = []
        df_class = df_all_clinvar[df_all_clinvar["Name"].str.contains(genes[i])]
        
        variants_p = list(df_class[df_class["Molecular consequence"] == "Pathogenic"].index)
        variants_lp = list(df_class[df_class["Molecular consequence"] == "Likely pathogenic"].index)
        variants_vus = list(df_class[df_class["Molecular consequence"] == "Uncertain significance"].index)
        variants_lb = list(df_class[df_class["Molecular consequence"] == "Likely benign"].index)
        variants_b = list(df_class[df_class["Molecular consequence"] == "Benign"].index)
        
        if len(variants_p) == 0 or len(variants_p) < int(nb_p[i]):
            variants_p = variants_p + list(df_class[df_class["Molecular consequence"] == "Pathogenic/Likely pathogenic"].index)

        if len(variants_b) == 0 or len(variants_b) < int(nb_b[i]):
            variants_b = variants_b + list(df_class[df_class["Molecular consequence"] == "Benign/Likely benign"].index)
        
        variant.extend(random.sample(variants_p, k = int(nb_p[i])))
        variant.extend(random.sample(variants_lp, k = int(nb_lp[i])))
        variant.extend(random.sample(variants_vus, k = int(nb_vus[i])))
        variant.extend(random.sample(variants_lb, k = int(nb_lb[i])))
        variant.extend(random.sample(variants_b, k = int(nb_b[i])))
        
        for j in range(len(variant)):
            variant[j] = variant[j].replace(" ", "")
            
        select_hgvs[genes[i]] = variant


print("ETAPE 3 : Récupération des données VEP des variants et création du DataFrame. Cette étape peut prendre du temps.\n")    
vep = anv.vep_apirest(select_hgvs)

data_v = anv.data_vep(vep, genes)   

df = pd.DataFrame(data_v)

not_included = []

for i in select_hgvs.values():
    for j in i:
        if j not in list(df["HGVS"]):
            not_included.append(j)

if not_included:
    if len(not_included) == 1 :
        print(f"\nLe variant {''.join(not_included)} n'a pas été inclus.")
    
    else: 
        print(f"\nLes variants {', '.join(not_included)} n'ont pas été inclus.")
        

print("\nETAPE 4 : Récupération des données gnomAD. Cette étape va prendre du temps.\n")
gnomad = anv.gnomad_apigraph(df)   

data_g = anv.data_gnomad(gnomad)

df_freq = pd.DataFrame(data_g)      
                    
df = pd.concat([df, df_freq], axis = 1).reindex(df.index) 
   
 
print("\nETAPE 5 : Récupération des scores CADD pour les SNV. Cette étape va prendre du temps.\n")
cadd = anv.cadd_score(df)
 
df["Score_CADD"] = cadd

for columns in ["Frequence", "Score_LOEUF","Score_CADD", "AC", "AN", "Homozygote"]:
    df[columns] = pd.to_numeric(df[columns], errors = "coerce")

 
print("\nETAPE 6 : Classification de chaque variant.\n")    
criteria, classification = anv.acmg_classification(df, parameter)

df["Criteres"] = criteria 
df["Classe"] = classification

print("ETAPE 7 : Calcul des pourcentages pour chaque classe de variant dans l'échantillon et pour chaque gène.\n")
print("Proportion de chaque classe déterminée par le pipeline dans l'échantillon : ")

print(f"%Bénin : {classification.count('Benign') / len(classification):.2%}")
print(f"%Probablement bénin : {classification.count('Likely benign') / len(classification):.2%}")
print(f"%VUS : {classification.count('Uncertain significance') / len(classification):.2%}")
print(f"%Probablement pathogène : {classification.count('Likely pathogenic') / len(classification):.2%}")
print(f"%Pathogène : {classification.count('Pathogenic') / len(classification):.2%}\n")

for i in range(len(genes)):
    classes_gene = df[df["Gene"] == genes[i]]
    
    nb_b = len(classes_gene[classes_gene["Classe"] == "Benign"])
    nb_lb = len(classes_gene[classes_gene["Classe"] == "Likely benign"])
    nb_vus = len(classes_gene[classes_gene["Classe"] == "Uncertain significance"])
    nb_lp = len(classes_gene[classes_gene["Classe"] == "Likely pathogenic"])
    nb_p = len(classes_gene[classes_gene["Classe"] == "Pathogenic"])
   
    print(f"Proportion de chaque classe déterminée par le pipeline pour le gène {genes[i]} : ")
    
    print(f"%Bénin : {nb_b / len(classes_gene):.2%}")
    print(f"%Probablement bénin : {nb_lb / len(classes_gene):.2%}")
    print(f"%VUS : {nb_vus / len(classes_gene):.2%}")
    print(f"%Probablement pathogène : {nb_lp / len(classes_gene):.2%}")
    print(f"%Pathogène : {nb_p / len(classes_gene):.2%}\n")

path_parent = Path(path).parent
path_result = Path(path_parent / "results")
Path(path_result).mkdir(exist_ok = True)    
df.to_csv(path_result / "df_variants.tsv", index = False, sep = "\t")

time_end = perf_counter()

time_duration = time_end - time_start

print(f"L'analyse des variants est terminée. Le processus a duré {(time_duration/60):.2f} minutes.\nVous trouverez le fichier final dans un dossier nommé results.\n")

if choice_save in ["no","n"]:
    print("Le fichier parametre.tsv a été retiré.\n")
    os.remove(path_parameter)
    
if choice_compare in ["yes", "y"]:
    os.environ["path_data"] = str(path)
    os.environ["path_dir"] = str(path_result)
    print("La comparaison va commencer.")
    subprocess.run(["python", "-u", "comparison.py"])