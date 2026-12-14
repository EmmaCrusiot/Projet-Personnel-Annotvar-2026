#!/bin/env python

import re
import os
import sys
import pandas as pd
from pathlib import Path 
import module_annotvar as anv
import matplotlib.pyplot as plt

if len(sys.argv) > 1:
    if sys.argv[1] == "-h":
        print("Usage : comparison.py [-h] <directory_results> <directory_data>\n")
        print("Arguments : \n\ndirectory_results :\n\tThe path of the directory that contains the files of the DataFrame, obtained after using annotvar.py." + 
              "\n\ndirectory_data :\n\tThe path of the directory that contains ClinVar files of the genes.")
        sys.exit(0)
        
    elif len(sys.argv) != 3: 
        print("Usage : comparison.py [-h] <directory_results> <directory_data>")
        sys.exit(1)
    
    print("ETAPE 0 : Vérification de la provenance des arguments et de leurs présences.\n")
    path = Path(sys.argv[1])
    path_data = Path(sys.argv[2])

else:
    path = Path(os.environ.get("path_dir"))
    path_data = Path(os.environ.get("path_data"))


print("ETAPE 1 : Vérification du dossier et des fichiers.\n")

if not path_data.is_dir() or not path.is_dir():
    print("Erreur : L'un des chemins saisis ne correspond pas à un dossier ou n'existe pas.")
    sys.exit(1)

directory = path_data

files = list(directory.glob("*.tsv"))

if len(files) == 0:
    print("Erreur : Le dossier ne contient pas de fichiers au format '.tsv'.")
    sys.exit(1)

if not Path(path / "df_variants.tsv").is_file():
    print("Erreur : Le dossier censé contenir les résultats n'a pas le fichier souhaité.")
    sys.exit(1)

valid_files = []

for i in range(len(files)): 
    if not anv.valid_file(files[i]):
        print(f"Attention : {files[i]} n'est pas un fichier ClinVar valide et ne sera pas inclus pour la suite.\n")
    
    else: 
        valid_files.append(files[i])
        

print("ETAPE 2 : Récupération des DataFrames.\n") 
path_df = Path(path / "df_variants.tsv")

df = pd.read_csv(path_df, sep = "\t")

genes = list(sorted(set(list(df["Gene"]))))

df_clinvar = anv.variants_file(valid_files, genes)[1]

df_all_clinvar = pd.concat(df_clinvar)

compare = {
    "Concordance_VUS" : {},
    "Concordance_Autres" : {},
    "VUS_path" : {},
    "VUS_ben" : {},
    "Tranché" : {},
    "Contre-sens" : {},
    "Proche" : {}
    }
    
same_vus = 0
same_other = 0
vus_path = 0
vus_ben = 0    
dis = 0
tranc = 0
inv =  0   
close = 0
gene = genes[0]

list_hgvs_clinvar = [h.replace(" ","") for h in df_all_clinvar.index]

print("ETAPE 3 : Comparaison entre les classes trouvées et prévues.\n")
for i in range(len(df)): 
    hgvs = df.loc[i, "HGVS"]
    class_found = df.loc[i, "Classe"]
    
    if hgvs in list_hgvs_clinvar:
        
        if re.search(r'\(p\.',hgvs):
            indice = hgvs.find("(", 12)
            real_class = df_all_clinvar.loc[hgvs[0:indice] + " " + hgvs[indice:len(hgvs)], "Molecular consequence"]
        
        else:
            real_class = df_all_clinvar.loc[hgvs, "Molecular consequence"]
    
    if df.loc[i, "Gene"] != gene:
        compare["Concordance_VUS"][gene] = same_vus
        compare["Concordance_Autres"][gene] = same_other
        compare["VUS_path"][gene] = vus_path
        compare["VUS_ben"][gene] = vus_ben
        compare["Tranché"][gene] = tranc
        compare["Contre-sens"][gene] = inv
        compare["Proche"][gene] = close 
        
        gene = df.loc[i, "Gene"]
        
        same_vus = 0
        same_other = 0
        vus_path = 0
        vus_ben = 0    
        dis = 0
        tranc = 0
        inv =  0 
        close = 0
    
    
    if class_found == real_class or class_found in ["Likely benign", "Benign"] and real_class == "Benign/Likely benign" or class_found in ["Likely pathogenic", "Pathogenic"] and real_class == "Pathogenic/Likely pathogenic": 
        if real_class == "Uncertain significance":
            same_vus += 1 
        
        else:
            same_other += 1
            
    else: 
        if class_found == "Uncertain significance" and real_class in ["Likely benign", "Benign", "Benign/Likely benign"]:
            vus_ben += 1 
        
        elif class_found == "Uncertain significance" and real_class in ["Likely pathogenic","Pathogenic", "Pathogenic/Likely pathogenic"]:
            vus_path += 1 
            
        elif real_class == "Uncertain significance" and class_found in ["Benign", "Likely benign", "Likely pathogenic", "Pathogenic"]:
            tranc += 1 
        
        elif class_found == "Likely benign" and real_class in ["Benign","Benign/Likely benign"] or class_found == "Likely pathogenic" and real_class in ["Pathogenic", "Pathogenic/Likely pathogenic"]:
            close += 1
        
        else: 
            inv += 1
            
compare["Concordance_VUS"][genes[-1]] = same_vus
compare["Concordance_Autres"][genes[-1]] = same_other
compare["VUS_path"][genes[-1]] = vus_path
compare["VUS_ben"][genes[-1]] = vus_ben
compare["Tranché"][genes[-1]] = tranc
compare["Contre-sens"][genes[-1]] = inv
compare["Proche"][genes[-1]] = close            
groups = ["Concordance   \n_VUS", "Concordance\n_Autres", "Proche", "VUS\n_Pathogene", "VUS_Benin", "Tranché","Contre-sens"]   

print("ETAPE 4 : Création du graphique général et affichage des pourcentages.\n")

valeurs = [sum(compare["Concordance_VUS"].values()), sum(compare["Concordance_Autres"].values()), sum(compare["Proche"].values()), sum(compare["VUS_path"].values()), sum(compare["VUS_ben"].values()), sum(compare["Tranché"].values()), sum(compare["Contre-sens"].values())]

subplot = ["A", "B", "C", "D"]
okabe_ito = ["#56B4E9", "#0072B2", "#009E73", "#D55E00", "#E69F00", "#CC79A7", "#000000"]

figure, axes = plt.subplot_mosaic(
    [["A", "B"], ["C", "D"]], 
    figsize = (37,20),
    layout = "constrained"
    )

figure.get_layout_engine().set(h_pad=0.7, w_pad=0.5)

for label, ax in axes.items():
    ax.text(
        -0.01, 1.02,
        label,
        transform = ax.transAxes,
        va = "bottom",
        ha = "right",
        fontsize = 40,          
        fontweight = "bold",
    )

axes[subplot[0]].bar(groups, valeurs, color = okabe_ito)
axes[subplot[0]].set_title("Répartition des groupes pour tous les gènes.", fontsize = 40)
axes[subplot[0]].tick_params(axis = "x", labelsize = 25)
axes[subplot[0]].tick_params(axis = "y", labelsize = 24)

print(f"%Concordance Global : {(valeurs[0] + valeurs[1]) / len(df):.2%}")
print(f"%Non-Concordance Global : {(valeurs[2] + valeurs[3] + valeurs[4] + valeurs[5] + valeurs[6]) / len(df):.2%}\n")
print(f"%Concordance_VUS Global : {valeurs[0] / len(df):.2%}")
print(f"%Concordance_Autres Global : {valeurs[1] / len(df):.2%}")
print(f"%Proche Global : {valeurs[2] / len(df):.2%}")
print(f"%VUS_Pathogène Global : {valeurs[3] / len(df):.2%}")
print(f"%VUS_Bénin Global : {valeurs[4] / len(df):.2%}")
print(f"%Tranché Global : {valeurs[5] / len(df):.2%}")
print(f"%Contre-sens Global : {valeurs[6] / len(df):.2%}\n")

print("ETAPE 5 : Création des graphiques pour chaque gène et affichage des pourcentages.\n")
for i in range(len(genes)):
    gene = genes[i]
    
    valeurs = [compare["Concordance_VUS"][gene], compare["Concordance_Autres"][gene], compare["Proche"][gene], compare["VUS_path"][gene], compare["VUS_ben"][gene], compare["Tranché"][gene], compare["Contre-sens"][gene]]
    axes[subplot[i+1]].bar(groups, valeurs, color = okabe_ito)
    axes[subplot[i+1]].set_title(f"Répartition des groupes pour le gène {gene}.", fontsize = 40)
    axes[subplot[i+1]].tick_params(axis = "x", labelsize = 25)
    axes[subplot[i+1]].tick_params(axis = "y", labelsize = 24)

    print(f"%Concordance Global : {(valeurs[0] + valeurs[1]) / len(df):.2%}")
    print(f"%Non-Concordance Global : {(valeurs[2] + valeurs[3] + valeurs[4] + valeurs[5] + valeurs[6]) / len(df):.2%}\n")
    print(f"%Concordance_VUS {gene} : {valeurs[0] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%Concordance_Autres {gene} : {valeurs[1] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%Proche {gene} : {valeurs[2] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%VUS_Pathogène {gene} : {valeurs[3] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%VUS_Bénin {gene} : {valeurs[4] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%Tranché {gene} : {valeurs[5] / len(df[df['Gene'] == gene]):.2%}")
    print(f"%Contre-sens {gene} : {valeurs[6] / len(df[df['Gene'] == gene]):.2%}\n")

figure.savefig(path / "figures_results.png")

print("Les figures ont été sauvegardées dans un fichier, trouvable dans le dossier results.")
