#!/bin/bash

perl -wpe '
    BEGIN {
        # For each lines of the reference file
        open $refFile, "<", "data_for_gff_enrichment.tsv";
        for (<$refFile>) {
            # Drop end of line
            chomp;
            # Split line on tabulation
            ($locus_tag, $uniprot_id, $product) = split /\t/;
            # Add sequence to the hash table
            $h{$locus_tag} = "$uniprot_id\t$product"
        }
    }

    # For each line of the gtf file
    # Skip comment lines
    next if /^#/;                            
    # skip lines without locus_tag and product
    next unless /locus_tag "[^"]+"/ && /product "[^"]+"/;

    # Extract locus_tag
    ($locus_tag) = /locus_tag "([^"]+)"/;

    # value = "$uniprot_id\t$product" et locus_tag est celui du fichier gff et 
    # h est la table de hachage créee à partir du fichier de référence data_for_gff_enrichment.tsv
    $value = $h{$locus_tag};

    # skip if locus_tag not found in the hash table
    next unless defined $value;

    # découper la valeur en deux parties
    ($uniprot_id, $product) = split /\t/, $value;

    # Ajout à la fin de la ligne du gtf l attribut Uniprot_ID=<uniprot_id>
    s/$/Uniprot_ID "$uniprot_id";/ if defined $uniprot_id;

    # Remplacer le produit existant par le nouveau produit
    s/product "[^"]+"/product "$product"/ if defined $product;

' genomic.gtf > enriched_genomic.gtf 
