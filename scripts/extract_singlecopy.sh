#!/bin/bash
ORTHO_NUMBER=$(grep 'Input proteomes' sonicparanoid_out/last_run_info.txt | cut -f2)
FRACTION=$1
MIN_ORTHOS=$(echo "$ORTHO_NUMBER*$FRACTION" | bc | cut -f1 -d'.') 
sonicparanoid-extract -i orthologs/ortholog_groups.tsv -o single_copy_orthogroups --single-copy-only -fd sonicparanoid_input/ --fasta -maxsp $ORTHO_NUMBER -minsp $MIN_ORTHOS