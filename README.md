This README provides enriched versions of the coding sequences and annotation files for the *Chlorella vulgaris* genome GCA_023343905.1, linking NCBI genes to UniProt identifiers and more informative product descriptions.

## Context and Objective

The `cds_from_genomic.fna`, `genomic.gff`, and `genomic.gtf` files from NCBI for *Chlorella vulgaris* GCA_023343905.1 lack detailed functional annotations (protein names, UniProt IDs, etc.). A reference proteome from UniProt (`uniprotkb_proteome_UP001055712_2025_12_11.fasta`) was used to enrich these files with functional information based on protein sequence matching. The goal is to produce FASTA, GFF, and GTF files that link each CDS to a UniProt ID and consistent product name, suitable for genomic and transcriptomic analyses.

## Input and Output Data

**Input data:**

- `cds_from_genomic.fna`: NCBI coding sequences (CDS).
- `uniprotkb_proteome_UP001055712_2025_12_11.fasta`: UniProt reference proteome for *Chlorella vulgaris*.
- `genomic.gff`, `genomic.gtf`: Original NCBI genomic annotation files.

**Output data:**

- `cds_from_genomic_enriched.fasta`: CDS with FASTA headers enriched by UniProt information.
- `enriched_genomic.gff` and `enriched_genomic.gtf`: Genomic annotations with updated `product` field and added `Uniprot_ID`attribute.

## Processing Steps

##### Prerequisites

Installation of the `seqkit` tool for translating DNA sequences into protein sequences

> Cross-platform and ultrafast toolkit for FASTA/Q file manipulation in Golang
> https://bioinf.shenwei.me/seqkit

```bash
brew install seqkit
```

## 1. CDS Translation and Protein List Preparation

CDS from `cds_from_genomic.fna` were symlinked to `gene_list.fasta` and translated to proteins using `seqkit translate`, producing `tmp/protein_list.fasta`. 

UniProt sequences were symlinked to `ref_protein_list.fasta`.

```bash
ln -s cds_from_genomic.fna gene_list.fasta
ln -s uniprotkb_proteome_UP001055712_2025_12_11.fasta ref_protein_list.fasta

mkdir tmp

# Translation to protein
seqkit translate gene_list.fasta > tmp/protein_list.fasta
```

## 2. FASTA to TSV Conversion for Protein Files

Protein FASTA files (translated CDS and UniProt proteome) were converted to TSV files with two columns: 

- protein sequence (single line, stop `*` removed) 
- corresponding FASTA header.

```bash
# Translated CDS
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

# UniProt proteome (similar script)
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



| Protein seq | FASTA Header |
| ----------- | ------------ |

Exemple:

| MPATDGKKRLTVRLKSTPQKQTPDNRQDVELLRQAV... | >lcl\|SIDB01000003.1_cds_KAI3434468.1_3120 [locus_tag=...] [protein=hypothetical protein] |
| --------------------------------------- | ------------------------------------------------------------ |

## 3. Protein Sequence Matching (CDS/UniProt)

Exact sequence matching was performed between `tmp/protein_list.tsv` (translated CDS) and `tmp/ref_protein_list.tsv` (UniProt). 

Matches produce pairs "CDS ID – cleaned UniProt header" in `tmp/protein_match.tsv`. 

UniProt headers were trimmed (first two `|`-delimited fields removed).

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

## 4. CDS FASTA Header Enrichment

Original `gene_list.fasta` headers were updated using `tmp/protein_match.tsv`: CDS ID (pre-first space) + matched UniProt header, file was saved as `cds_from_genomic_enriched.fasta`.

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
' gene_list.fasta > cds_from_genomic_enriched.fasta
```

## GFF/GTF Enrichment

## 5. Annotation Data Extraction from Enriched FASTA

Enriched FASTA headers (`cds_from_genomic_enriched.fasta`) were parsed into `data_for_gff_enrichment.tsv`: locus_tag (GN=), UniProt ID, product description.

```bash
grep '>' cds_from_genomic_enriched.fasta | perl -wpe 's/^[^ ]+ //' | sed 's/ /\t/' | sed 's/ OS/\tOS/' | sed 's/ GN/\tGN/' | sed 's/ PE/\tPE/' | awk -F '\t' -v OFS='\t' '{print $4, $1, $2}' | sed 's/GN=//' > data_for_gff_enrichment.tsv
```

## 6. GFF Enrichment

A hash table is constructed from the `data_for_gff_enrichment.tsv` file, mapping each `locus_tag` to its corresponding UniProt ID and product description (in the format "Uniprot_ID\tproduct"). For each GFF line containing both a `locus_tag` and `product` attribute, the existing `product` value is updated with the new description from the hash table, and a new `;Uniprot_ID=<id>` attribute is appended to the end of the line.

```bash
# Prepare a hash table for data_for_gff_enrichment.tsv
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

    # For each line of the gff file
    # Skip comment lines
    next if /^#/;                            
    # skip lines without locus_tag and product
    next unless /locus_tag=[^;]+/ && /product=[^;]+/;

    # Extract locus_tag
    ($locus_tag) = /locus_tag=([^;]+)/;

    # value = "$uniprot_id\t$product" ,locus_tag is the one of the gff file and  
    # h is the hash table made with reference file data_for_gff_enrichment.tsv
    $value = $h{$locus_tag};

    # skip if locus_tag not found in the hash table
    next unless defined $value;

    # Split the value into 2 parts
    ($uniprot_id, $product) = split /\t/, $value;

    # Add the attibute Uniprot_ID=<uniprot_id> at the end of the gff file
    s/$/;Uniprot_ID=$uniprot_id/ if defined $uniprot_id;

    # Replace the existing product by the new one
    s/product=[^;]+/product=$product/ if defined $product;

' genomic.gff > enriched_genomic.gff

```

## 7. GTF Enrichment

Same logic for GTF (quoted attributes): update `product "<val>"`; append `Uniprot_ID "<id>";`.

```bash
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

    # value = "$uniprot_id\t$product" ,locus_tag is the one of the gff file and  
    # h is the hash table made with reference file data_for_gff_enrichment.tsv
    $value = $h{$locus_tag};

    # skip if locus_tag not found in the hash table
    next unless defined $value;

    # Split the value into 2 parts
    ($uniprot_id, $product) = split /\t/, $value;

    # Add the attibute Uniprot_ID=<uniprot_id> at the end of the gff file
    s/$/Uniprot_ID "$uniprot_id";/ if defined $uniprot_id;

    # Replace the existing product by the new one
    s/product "[^"]+"/product "$product"/ if defined $product;

' genomic.gtf > enriched_genomic.gtf 

```

## Usage Notes

Enrichment relies on exact protein sequence matches; only matched CDS receive UniProt IDs and updated products. Output files are suitable for RNA-seq, functional annotation, or public repositories.