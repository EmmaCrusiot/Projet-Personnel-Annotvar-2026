#!/bin/env python

import os
import sys
import subprocess
from pathlib import Path

with open("parameter.tsv", "w") as file:
    file.write("Gene\tMode_transmission\tNombre_variants\tNombre_pathogene\tNombre_probablement_pathogene\tNombre_VUS\tNombre_probablement_benin\tNombre_benin\n")
    
    classes = ["Pathogene", "Probablement pathogene", "VUS", "Probablement benin", "Benin"]
    nb_gene = int(input("Saisissez le nombre de gènes que vous voulez étudier : \n"))
    
    while True:
        draw = input("Est-ce que vous souhaitez un tirage aléatoire simple ou stratifié ? [simple/stratifie]\n").strip().lower()
            
        if draw in ["simple", "stratifie"]:
            break
        
        print("Ressaisissez le type de tirage aléatoire souhaité.")
        
    for i in range(nb_gene): 
        
        while True:
            gene = input(f"Saisisez le gène numéro {i+1} : \n").strip().upper()
            
            if gene:
                break
            
            print("Ressaisissez le gène.\n")
            
        while True:
            transmission = input(f"Saisisez le mode de transmission du gène {gene} [AD/X/AR] : \n").strip().upper()
            
            if transmission in ["AD", "AR", "X"]:
                break
            
            print("Ressaisissez le mode de transmission.\n")
            
        while True:
            nb_variants = input(f"Saisissez le nombre de variants voulus pour le gène {gene} : \n").strip()
            
            if nb_variants.isdigit() and int(nb_variants) > 0:
                break
            
            print("Saisissez un nombre positif pour le nombre de variants.\n")
            
       
        if draw == "stratifie":
            sum_variants = 0
            nb_per_class = []
            for i in range(5):
                while True:
                    nb_class = input(f"Saisisser le nombre de variants pour la classe {classes[i]} : ")
                    
                    if nb_class.isdigit() and int(nb_class) > 0:
                        sum_variants += int(nb_class)
                        nb_per_class.append(nb_class)
                        break
                        
                    print("Ressaisissez un nombre de variants positif pour la classe {classes[i]}.")
            
            if sum_variants != int(nb_variants):
                print(f"Erreur : La somme du nombre de variants de chaque classe ({sum_variants}) est différente du nombre de variants choisis.\n")
                print("Recommencez le programme.")
                sys.exit(0)
        
        else:
            nb_per_class = [0, 0, 0, 0, 0]
            
                
        file.write(f"{gene}\t{transmission}\t{nb_variants}\t{nb_per_class[0]}\t{nb_per_class[1]}\t{nb_per_class[2]}\t{nb_per_class[3]}\t{nb_per_class[4]}\n")  
            

with open("parameter.tsv", "r") as file:
    print(file.read())

while True:
    accord = input("Est-ce que le fichier est correct ? [y/n]\n").lower()
    
    if accord in ["yes","no","y","n"]:
        break
    
    print("Ressaisissez votre réponse.\n")

if accord in ["no","n"]:
    print("Veuillez recommencer le programme.")
    sys.exit(0)
    
elif accord in ["yes","y"]:
    print("Parfait.\n")
    
    while True:
        start = input("Est-ce que vous voulez directement démarrer le pipeline annotvar.py ? [y/n]\n").lower()
        save = input("Est-ce que vous voulez garder le fichier ? [y/n]\n").lower()
    
        if start in ["yes","no","y","n"] and save in ["yes","no","y","n"]:
            break
        
        print("Ressaisissez vos réponses.")
        
    if start in ["no","n"] and save in ["no","n"]:
        print("Le pipeline ne sera pas démarré et le fichier est effacé.")
        os.remove("parametre.tsv")
        sys.exit(0)
        
    elif start in ["yes","y"] and save in ["no","n"]:
        
        while True: 
            compare = input("Est-ce que vous souhaitez effectuer une comparaison ? [y/n]\n").lower()
            
            if compare in ["yes","no","y","n"]:
                break
        
        path = input("Pour finir, veuillez saisir le chemin d'accès vers le dossier : \n").strip()
        path = str(Path(path).resolve())
        
        print("Le pipeline va être démarré et le fichier sera effacé après analyse.")
        os.environ["choice_compare"] = compare
        os.environ["choice_save"] = save
        os.environ["choice_draw"] = draw
        os.environ["path"] = path
        subprocess.run(["python", "-u", "annotvar.py"])
    
    elif start in ["no","n"] and save in ["yes","y"]:
        print("Le pipeline ne sera pas démarré et le fichier est sauvegardé.")
    
    elif start in ["yes","y"] and save in ["yes","y"]: 
        
        while True: 
            compare = input("Est-ce que vous souhaitez effectuer une comparaison ? [y/n]\n")
            
            if compare in ["yes","no","y","n"]:
                break
            
        path = input("Pour finir, veuillez saisir le chemin d'accès vers le dossier : \n").strip()
        print("Le pipeline sera démarré et le fichier sera sauvegardé.")
        os.environ["choice_compare"] = compare
        os.environ["choice_save"] = save
        os.environ["choice_draw"] = draw
        os.environ["path"] = path
        subprocess.run(["python", "-u", "annotvar.py"])
        
    
    
    
    