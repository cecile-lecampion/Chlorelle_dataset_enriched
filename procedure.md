# Ajout de la référence de la protéine dans une liste de séquences ADN au format FASTA

## Données

### en entrée

A: ***Liste de séquences ADN***: `cds_from_genomic.fna`

B: ***Liste de protéines de référence*** : `uniprotkb_proteome_UP001055712_2025_12_11.fasta`

### en sortie

***Liste de séquence ADN avec les lignes d'entête mise à jour*** : `gene_list_updated.fasta`

## Objectif

Trouver la correspondance entre les séquences ADN du fichier A et les séquence de protéines du fichier B afin de récupérer les entêtes correspondant dans le fichier B afin d'enrichir le fichier A.

## Prérequis

### Installation de l'outil `seqkit` pour traduire les séquences d'ADN en séquences de protéines

Cross-platform and ultrafast toolkit for FASTA/Q file manipulation in Golang
https://bioinf.shenwei.me/seqkit

```bash
brew install seqkit
```

## Préparation des fichiers intermédiaires

### Création de liens symboliques afin d'avoir des noms de fichiers plus simples à manipuler

```bash
ln -s cds_from_genomic.fna gene_list.fasta
ln -s uniprotkb_proteome_UP001055712_2025_12_11.fasta ref_protein_list.fasta
```

### Création d'un répertoire temporaire pour les fichiers intermédiaires

```
mdir tmp
```

### 1/3) Traduction des séquences ADN de `gene_list.fasta` en séquence de protéines

> fichier produit: `protein_list.fasta`

```bash
seqkit translate gene_list.fasta > tmp/protein_list.fasta
```

### 2/3) Conversion des fichiers de protéines FASTA en fichier TSV

> Fichiers produits: `protein_list.tsv` et `ref_protein_list.tsv`

Afin de faciliter la recherche de correspondances entre les séquences de protéines, on converti les fichier FASTA en TSV avec 2 champs, chaque champ étant sur une seule ligne et les caractères `*` éventuels marquant les condons STOP sont supprimés:

| Séquence de protéines | Entête FASTA |
| --------------------- | ------------ |

Exemple:

| MPATDGKKRLTVRLKSTPQKQTPDNRQDVELLRQAV... | >lcl\|SIDB01000003.1_cds_KAI3434468.1_3120 [locus_tag=...] [protein=hypothetical protein] |
| --------------------------------------- | ------------------------------------------------------------ |

#### Conversion du fichier "A" (source)

```bash
perl -wne '
    BEGIN { $header = ""; $seq = "" }

    chomp; # Drop end of line
    # Header line ?
    if (/^>/) {
        # If sequence not empty
        if ($seq ne "") {
            # We reached the next sequence, so add it ton the hash table
            $h{$seq} = $header;
            # Reset seq variable for the next sequence
            $seq = "";
        }
        # Retain the current FASTA header
        $header = $_;
    }
    else {
        # Drop * character if present at the end of the sequence
        s/\*$//;
        # Concatenate sequence lines
        $seq .= $_;
    }

    END {
        # Add the las sequence to the hash table
        $h{$seq} = $header;
        # Ouput resulting hash table
        for (keys %h) { print "$_\t$h{$_}\n" }
    }
' tmp/protein_list.fasta > tmp/protein_list.tsv
```

#### Conversion du fichier "B" (référence)

```bash
perl -wne '
    BEGIN { $header = ""; $seq = "" }

    chomp; # Drop end of line
    # Header line ?
    if (/^>/) {
        # If sequence not empty
        if ($seq ne "") {
            # We reached the next sequence, so add it ton the hash table
            $h{$seq} = $header;
            # Reset seq variable for the next sequence
            $seq = "";
        }
        # Retain the current FASTA header
        $header = $_;
    }
    else {
        # Drop * character if present at the end of the sequence
        s/\*$//;
        # Concatenate sequence lines
        $seq .= $_;
    }

    END {
        # Add the las sequence to the hash table
        $h{$seq} = $header;
        # Ouput resulting hash table
        for (keys %h) { print "$_\t$h{$_}\n" }
    }
' ref_protein_list.fasta > tmp/ref_protein_list.tsv
```

### 3/3) Recherche des correspondances entre les séquences de protéines

> Fichier produit: `protein_match.tsv`

Recherche les séquence de protéines de `protein_list.tsv` présentes dans `ref_protein_list.tsv` 

```bash
perl -wne '
    BEGIN {
        # For each lines of the reference file
        open $refFile, "<", "tmp/ref_protein_list.tsv";
        for (<$refFile>) {
            # Drop end of line
            chomp;
            # Split line on tabulation
            ($seq, $header) = split /\t/;
            # Add sequence to the hash table
            $h{$seq} = $header
        }
    }

    # Drop end of line
    chomp;
    # Split line on tabulation
    ($seq, $header) = split /\t/;
    # Get header from hash table if the sequence match reference sequence
    $refHeader = $h{$seq};
    # If match, prepare target FASTA header
    if (defined $refHeader) {
        # Drop 2 first pipe separated text chunks at header start
        $refHeader =~ s/^([^|]+\|){2}//;
        # Keep only the id part from the source header
        ($id) = split /\s/, $header;
        # Print target header
        print "$id\t$refHeader\n";
    }
' tmp/protein_list.tsv > tmp/protein_match.tsv
```

## Création du fichier de sortie final

> Fichier produit: `gene_list_updated.fasta`

à partir de `gene_list.fasta` et de `protein_match.tsv`

```bash
perl -wpe '
    BEGIN {
        # For each lines of the match file
        open $matchFile, "<", "tmp/protein_match.tsv";
        for (<$matchFile>) {
            # Drop end of line
            chomp;
            # Split line on tabulation
            ($id, $refHeader) = split /\t/;
            # Add id to the hash table
            $h{$id} = $refHeader
        }
    }

    # Skip line unless it is a header
    next unless /^>/;
    # Keep only the id part from the source header
    ($id) = split /\s/;
    # Get header from hash table if the id match
    $refHeader = $h{$id};
    # If match, replace header
    if (defined $refHeader) {
        s/^.+$/$id $refHeader/;
    }
' gene_list.fasta > gene_list_updated.fasta
```

### Suppression du répertoire temporaire des fichiers intermédiaires

```
rm -rf tmp
```
