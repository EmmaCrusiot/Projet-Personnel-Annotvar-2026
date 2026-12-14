#!/bin/bash

# Ce programme permet d'obtenir un fichier contenant les résultats de VEP et le score CADD pour les SNV à partir d'un fichier contenant les variants d'un gène.

set -eo 


# On va commencer par définir les fonctions à utiliser. 
# Pour extraire le nom du gène : 
extraire_gene() {
	local fichier=$1
	
	echo "$fichier" | cut -d'_' -f2 | cut -d'.' -f1
}


# Pour choisir 5 variants de manière aléatoire : 

choisir_variants() {
	local fichier=$1
	local gene=$2 

	cut -f1 "$fichier" | shuf -n 5 > HGVS_$2.tsv 
}

# Pour obtenir les identifiants pour VEP : 
obtenir_id() {
	local fichier=$1
	local identifiant=()

	for i in $(cat "$fichier"); do
		identifiant+=("\"$i\"")
	done 

	local IFS=,
	echo "${identifiant[*]}"
}

# Pour changer l'allèle quand le brin est dans le sens inverse : 
changer_allele_alt() {
	local sens=$1
	local allele=$2

	if [ "$sens" == "-1" ]; then 
		echo "$allele" | tr 'ACGT' 'TGCA'
	else 
		echo "$allele" 
	fi 
}

# Puis on vérifie qu'il y a bien un dossier valide saisi en argument : 
if [ $# -ne 1 ]; then 
	echo "Veuillez saisir un dossier." >&2 
	exit 1 
elif [ ! -d "$1" ]; then 
	echo "Vous n'avez pas saisi un dossier." >&2
	exit 1 
else 
	dossier=$1 && cd "$dossier" 

	for fichier in *.tsv; do 

		[[ "$fichier" != variants_*.tsv ]] && continue 

		gene=$(extraire_gene "$fichier") 

		choisir_variants "$fichier" "$gene" 

		id=$(obtenir_id "HGVS_${gene}.tsv")

		# Utilisation de l'API REST de VEP : 
		curl 'https://rest.ensembl.org/vep/human/hgvs?canonical=1&af_gnomad=1' \
			-H 'Content-type:application/json' \
			-H 'Accept:application/json' \
			-X POST \
			-d "{\"hgvs_notations\" : [$id]}" \
			> VEP_${gene}.json

		sleep 0.5

		echo -e "HGVS\tGene\tDebut\tChromosome\tSens\tConsequence\tAllele_variant\tImpact\tFrequence" \
			> VEP_${gene}.tsv 

		# Récupération des données dans les résultats : 
		jq -r --arg g "${gene}" '(.[] | . as $root
			| .colocated_variants[0].frequencies as $frequence
			| .transcript_consequences[]
			| .variant_allele as $allele 
			| select(.canonical==1 and .gene_symbol==$g)
			| [ $root.input, .gene_symbol, $root.start, $root.seq_region_name,
			.strand, .consequence_terms[0], .variant_allele, .impact, 
			($frequence[$allele].gnomade // $frequence[$allele].gnomadg // "NA") ]
			| @tsv)' VEP_${gene}.json >> VEP_${gene}.tsv 
	
	done

	
	for fichier in VEP_*.tsv; do 

		gene=$(extraire_gene "$fichier")

		[[ -d ../results ]] || mkdir -p ../results

		echo -e "HGVS\tGene\tDebut\tChromosome\tSens\tConsequence\tAllele_variant\tImpact\tFrequence\tScore_PHRED" > results_${gene}.tsv

		# Utilisation de l'API REST de CADD : 
		while IFS=$'\t' read -r hgvs gene start chrom sens consequence allele impact frequence; do 

			[ "$hgvs" == "HGVS" ] && continue 

			alt=$(changer_allele_alt "$sens" "$allele")

			phred="NA" 

			if echo "$hgvs" | grep -q '[ACGT]>[ACGT]$'; then 

				curl "https://cadd.gs.washington.edu/api/v1.0/GRCh38-v1.7/$chrom:$start" \
					> CADD_${hgvs}.json

				sleep 0.5 

				phred=$(jq -r --arg a "$alt" '(.[] | select(.Alt==$a)
					| [.PHRED]
					| @tsv)' CADD_${hgvs}.json) 
			fi 


			echo -e "$hgvs\t$gene\t$start\t$chrom\t$sens\t$consequence\t$allele\t$impact\t$frequence\t$phred" >> results_${gene}.tsv 
		
		done < "$fichier" 
	done 
fi 	

rm *.json
rm HGVS_*
rm VEP_*
mv $(ls --ignore="variants*.tsv") ../results

