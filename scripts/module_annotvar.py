#!/bin/env python

import re
import time
import requests
import pandas as pd
from tqdm import tqdm 
from pathlib import Path 
from collections import Counter

def valid_file(file: Path) -> bool: 
    """
    Verify that the file is a valid file download from ClinVar.
    Returns a boolean

    Parameters:
        - file: The path of the file.
    """
    
    expected_columns = ['Name', 'Gene(s)', 'Protein', 'change', 'Condition(s)',
                         'Accession', 'GRCh37Chromosome', 'GRCh37Location', 'GRCh38Chromosome',
                         'GRCh38Location', 'VariationID', 'AlleleID(s)', 'dbSNP', 'ID', 'Canonical',
                         'SPDI', 'Variant', 'type', 'Molecular', 'consequence', 'Germline',
                         'classification', 'Germline', 'date', 'last', 'evaluated', 'Germline',
                         'review', 'status', 'Somatic', 'clinical', 'impact', 'Somatic', 'clinical',
                         'impact', 'date', 'last', 'evaluated', 'Somatic', 'clinical', 'impact',
                         'review', 'status', 'Oncogenicity', 'classification', 'Oncogenicity', 'date',
                         'last', 'evaluated', 'Oncogenicity', 'review', 'status']       

    
    
    with open(file, "r") as file:
        observed_columns = file.readline().split()
            
        if observed_columns != expected_columns:
            return False 
                
        return True


def valid_parameter(file: Path) -> bool:
    """
    Verify that the file 'parameter.tsv' that contains the parameter is conform to a template.
    Returns a boolean.

    Parameters:
        - file: The path of the file.
    """
    
    expected_columns = ["gene", "mode_transmission", "nombre_variants", "nombre_pathogene", "nombre_probablement_pathogene", "nombre_vus", "nombre_probablement_benin", "nombre_benin" ]

    with open(file, "r") as file:
        columns = file.readline().split()
        observed_columns = [o.lower() for o in columns]

        if observed_columns != expected_columns:
            return False 
        
        return True


def check_missing(file: Path) -> bool:
    """
    Verify that the file 'parameter.tsv' has no missing value in each columns.
    Returns a boolean.

    Parameters:
        - file: The path of the file.
    """
    with open(file, "r") as file:
        lines = file.readlines()
        
        for i in range(1,len(lines)):
            if len(lines[i].split()) == 8:
                return True
            
            else:
                return False

 
def data_parameter(file: Path, choice_draw: str) -> (list, dict):
    """
    Read the file 'parameter.tsv' and extract the value for each gene.
    Returns a list containing the transmission and the number of variants and a dictionnary with all the number of variants to sampled for each class.

    Parameters:
        - file: The path of the file.
        - choice_draw: A string that indicate the way of sampling. 
                       Depending on th term, certain values will be necessary.
    """
    
    parameter = {}
    gene = []
    transmission = []
    nb_variant = []
    nb_per_class = {}

    with open(file, "r") as file:
        lines = file.readlines()
        
        for i in range(1,len(lines)):
            gene.append(lines[i].split()[0])
            transmission.append(lines[i].split()[1])
            nb_variant.append(lines[i].split()[2])
            
            if choice_draw == "stratifie":
                nb_per_class[lines[i].split()[0]] = {}
                nb_per_class[lines[i].split()[0]]["Pathogenic"] = lines[i].split()[3]
                nb_per_class[lines[i].split()[0]]["Likely Pathogenic"] = lines[i].split()[4]
                nb_per_class[lines[i].split()[0]]["Uncertain significance"] = lines[i].split()[5]
                nb_per_class[lines[i].split()[0]]["Likely benign"] = lines[i].split()[6]
                nb_per_class[lines[i].split()[0]]["Benign"] = lines[i].split()[7]
        
    for i in range(len(gene)):   
        parameter[gene[i]] = {
            "Mode_transmission" : transmission[i],
            "Nb_variants" : nb_variant[i]
        }
    
    return parameter, nb_per_class


def variants_file(file: list, genes: list) -> dict: 
    """
    Extract all the variants in each file and verify if the most common gene in the file is in the list.
    This function will also create a DataFrame of all the files and returns a dictionnary with all the variants for each gene.

    Parameters:
        - file: The path of the file.
        - genes : The list of all the genes of interest.
    """
    
    df_clinvar = []
    hgvs = {}

    for f in file: 
        df_gene = pd.read_csv(f, sep="\t")
            
        g = []
        for i in df_gene["Name"]:
            for j in i.split("|"):
                g.append(j)
                
        count = Counter(g)

        gene = count.most_common(1)[0][0]
            
        if gene in genes:
            hgvs[gene] = list(df_gene[df_gene["Molecular consequence"] != "Conflicting classifications of pathogenicity"].index)
            df_clinvar.append(df_gene)
            
        else: 
            print(f"Le fichier ClinVar du gène {gene} n'a pas été pris en compte.\n")
            continue
    
    hgvs = dict(sorted(hgvs.items()))
    
    return hgvs, df_clinvar


def vep_apirest(hgvs: dict) -> list:
    """
    Use the VEP API REST for all variants.
    Returns a list of the results.

    Parameters:
        - hgvs: A dictionnary containing all the variants that were sampled for each gene.
    """
    
    url = "https://rest.ensembl.org/vep/human/hgvs"
    headers={ "Content-Type" : "application/json", "Accept" : "application/json"}
    vep = []
    values = list(hgvs.values())
    nb_hgvs = len([h for v in values for h in v])
    progress_bar = tqdm(total = nb_hgvs)
    i = 0


    while i < len(values):  
        payload = {
            "hgvs_notations" : values[i]
            }
    
        time.sleep(0.5)
        result = requests.post(url, headers = headers, json = payload, params = {"canonical": 1, "af_gnomad": 1, "LoF": 1, "LOEUF": 1,"vcf_string" : 1})
    
        if result.status_code == 200:
            vep.append(result.json())
            time.sleep(0.5)
            progress_bar.update(len(values[i]))
            i += 1 
    
        elif result.status_code == 429:
            time.sleep(2)
      
    progress_bar.close()
    
    return vep


def data_vep(vep: list, genes: list) -> list:
    """
    Extract multiple data from the VEP API REST's results.
    Returns a list with all the data for each variant.

    Parameters:
        - vep: A list containing the results of the VEP API REST.
        - genes: A list containing all the genes of interest.
    """
    
    nucleotides = str.maketrans("ACGT", "TGCA")
    data = [] 
    
    for results in vep:
        for variant in results: 
        
            for transcript  in variant.get("transcript_consequences", []): 
                if transcript.get("canonical") == 1 and transcript.get("gene_symbol") in genes:
                    allele_ref = variant.get("allele_string").split("/")[0]
                    allele_var = variant.get("allele_string").split("/")[1]
                       
                        
                    if transcript.get("consequence_terms")[0] == "synonymous_variant":
                        consequence = transcript.get("consequence_terms")
                        
                    else: 
                        consequence = transcript.get("consequence_terms")[0]
                    
                    strand = transcript.get("strand")
                    if strand == -1 and allele_var in ["A","C","T","G"]:
                        allele_ref = allele_ref.translate(nucleotides)
                        allele_var = allele_var.translate(nucleotides)
                        
                    data.append({
                        "HGVS" : variant.get("input"),
                        "VCF_string" : variant.get("vcf_string"),
                        "Gene" : transcript.get("gene_symbol"),
                        "Chromosome" : variant.get("seq_region_name"),
                        "Debut" : variant.get("start"),
                        "Sens" : strand,
                        "Allele_reference" : allele_ref,
                        "Allele_variant" : allele_var,
                        "Consequence" : consequence,
                        "LOF" : transcript.get("lof") or "NA",
                        "Score_LOEUF" : transcript.get("loeuf"),
                        "Impact" : transcript.get("impact")
                        })  
                
    return data
   

def gnomad_apigraph(DataFrame: pd.DataFrame) -> list:
    """
    Use the Broad Institute API GraphQL to get all data from gnomAD for each variant.
    Returns a list with all the data for each variant.

    Parameters:
        - DataFrame: A DataFrame with all the VEP's results for each variant.
    """
    
    url = "https://gnomad.broadinstitute.org/api"
    headers = {"Content-Type": "application/json"}
    gnomad = []  
    query = []
    res = []
    length = len(DataFrame)

    for i in range(length):
        variant = DataFrame.loc[i, "VCF_string"].strip()
       
        query.append(f"""
        q{i}: variant(variantId: "{variant}", dataset: gnomad_r4) {{
            variant_id
            exome {{
                ac
                an
                ac_hom
                }}
            genome {{
                ac
                an
                ac_hom
                }}
            }}
        """)
        
    progress_bar = tqdm(total = len(query))
    i = 0 
    
    while i < length:
        q = query[i:i+10]  
        
        query_f = "query GnomadBatch {" + "".join(q) + "}"
        time.sleep(2)
    
        result = requests.post(url, headers = headers, json = {"query": query_f})
        
        if result.status_code == 200:
            res.append(result.json())
            progress_bar.update(len(q))
            i += 10
            time.sleep(2)
            
        elif result.status_code == 429:
            time.sleep(3)
    
    if length % 10 == 0:
        l = length//10
    else: 
        l = (length//10)+1
        
    for i in range(l):
        variant = res[i].get("data").values()
    
        for j in variant:
            if not j:
                gnomad.append({
                    'ac': 0,
                    'an': 0,
                    'ac_hom': 0
                    })
                
            else:
                gnomad.append(j)
    
    progress_bar.close()
    
    return gnomad

 
def data_gnomad(gnomad: list) -> dict:
    """
    Extract multiple data from the Broad Institute API GraphQL's results.
    Returns a dictionnary with all the data from gnomAD for each variant.

    Parameters:
        - gnomad: A list containing the results of the Broad Institute API GraphQL.
    """
    
    ac = []
    sum_ac = 0
    an = []
    sum_an = 0
    hom = []
    sum_hom = 0
    freq = []

    for g in gnomad:
        for k, v in g.items():
            if k in ["exome", "genome"]:
                
                if v is not None:
                    sum_ac += v["ac"]
                    sum_an += v["an"]
                    sum_hom += v["ac_hom"]
                
                if k in ["genome"]:
                    ac.append(sum_ac)
                    an.append(sum_an)
                    hom.append(sum_hom)
                    
                    if sum_an != 0:
                        freq.append(sum_ac/sum_an)
                        
                    else:
                        freq.append(0)
                    
                    sum_ac = 0
                    sum_an = 0
                    sum_hom = 0
          
            else:
                if k not in ["variant_id"] and v == 0 and k in ["ac"]:
                    ac.append(0)
                    an.append(0)
                    hom.append(0)
                    freq.append(0)
                    
    data = {
        "Frequence" : freq,
        "AC" : ac,
        "AN" : an, 
        "Homozygote" : hom
        }
    
    return data
    
 
def cadd_score(DataFrame: pd.DataFrame) -> list: 
    """
    Use the CADD API REST and extract the PHRED score for each variant that is an SNV.
    Returns a list with all the PHRED score of each variant.

    Parameters:
        - DataFrame: A DataFrame with all the VEP's results for each variant.
    """
    
    url = "https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/"
    cadd = []
    progress_bar = tqdm(total = len(DataFrame))
    i = 0 
    
    while i < len(DataFrame): 
        if re.search(r"[ACGT]>[ACGT]", DataFrame.loc[i, "HGVS"]):
            start = DataFrame.loc[i, "Debut"]
            chrom = DataFrame.loc[i, "Chromosome"]
            allele_var = DataFrame.loc[i, "Allele_variant"]

            result = requests.get(url + str(chrom) + ":" + str(start))
            
            if result.status_code == 200:
                time.sleep(0.5)
            
                for j in result.json(): 
                    alt = j.get("Alt")
                
                    if alt == allele_var: 
                        cadd.append(j.get("PHRED"))
                
            elif result.status_code == 429:
                time.sleep(1)
        else:
            cadd.append(0)
        
        progress_bar.update(1)
        i += 1 
    
    progress_bar.close()
    
    return cadd


def acmg_classification(DataFrame: pd.DataFrame, parameter: dict) -> list: 
    """
    Extract multiple data from a DataFrame to verify all the criteria a variant validate and give the class based on the score.
    Returns two lists containing the criteria and class of each variant.

    Parameters:
        - DataFrame: A DataFrame with all the VEP's results for each variant.
        - parameter: A dictionnary containing the transmission and number of variants for each gene.
    """
    
    criteria = []
    points = []
    
    for i in range(len(DataFrame)): 
        criterion = []
        sum_points = 0
        
        lof = DataFrame.loc[i, "LOF"]
        loeuf = DataFrame.loc[i, "Score_LOEUF"]
        cadd = DataFrame.loc[i, "Score_CADD"]
        consequence = DataFrame.loc[i, "Consequence"]
        freq = DataFrame.loc[i, "Frequence"]
        gene = DataFrame.loc[i, "Gene"]
        transmission = parameter[gene]["Mode_transmission"]
        ac = DataFrame.loc[i, "AC"]
        an = DataFrame.loc[i, "AN"]
        hom = DataFrame.loc[i, "Homozygote"]
        
        if lof == "HC" and loeuf < 0.45:
            criterion.append("PVS1")
            sum_points += 8
        
        if an >= 2000 or an == 0:
            if freq >= 0.05: 
                criterion.append("BA1")
                sum_points -= 8
                
            elif freq > 0.001:
                criterion.append("BS1")
                sum_points -= 4
                
            elif freq == 0: 
                criterion.append("PM2")
                sum_points += 1
            
            elif transmission in ["AD", "X"] and ac < 5:
                criterion.append("PM2")
                sum_points += 1
                
            elif transmission == "AR" and (freq <= 0.0001 or hom < 2):
                criterion.append("PM2")
                sum_points += 1
                
        if cadd >= 25.3 and consequence == "missense_variant": 
            criterion.append("PP3")
            sum_points += 1
            
        elif cadd <= 22.7 and consequence == "missense_variant": 
            criterion.append("BP4")
            sum_points -= 1
            
        if "synonymous_variant" in consequence and "splice_region_variant" not in consequence:
            criterion.append("BP7")
            sum_points -= 1
        
        criteria.append(criterion)
        points.append(sum_points)
    
    classification = []
    
    for i in range(len(criteria)): 
        classes = []
        
        if points[i] >= 10:
            classes.append("Pathogenic")
            
        elif 6 <= points[i] <= 9:
            classes.append("Likely pathogenic")
            
        elif 0 <= points[i] <= 5:
            classes.append("Uncertain significance")
            
        elif -6 <= points[i] <= -1:
            classes.append("Likely benign")
            
        elif -7 >= points[i]:
            classes.append("Benign")
        
        classification.append(classes)
    
    return criteria, [c[0] for c in classification]

