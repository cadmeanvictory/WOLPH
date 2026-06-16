import os
from glob import glob

configfile: "config.yaml"

ORTHO_GROUPS, = glob_wildcards("orthogroups_for_ali/{group}.fa")

rule all:
    input:
        "tree_done.txt",
        "all_orthogroups/",
        "reference_genomes_moved.txt",
        lambda wildcards: expand("annotation/{sample}/{sample}.faa", sample=get_samples_from_checkpoint(wildcards))



rule download_genomes:
    output:
        "wb_genomes.zip"
    conda:
        "envs/datasets_download.yaml"
    shell:
        """
        datasets download genome taxon Wolbachia --assembly-level complete --annotated --reference --filename {output}
        """

checkpoint move_downloaded_genomes:
    input:
        "wb_genomes.zip"
    output:
        "reference_genomes_moved.txt"
    shell:
        r"""
        unzip -d wb_genomes {input}
        mv wb_genomes/ncbi_dataset/data/*/*.fna genome_fastas/
        rename 's/fna/fa/g' genome_fastas/*.fna
        (cd genome_fastas && rename 's/^(GC[AF]_\d+\.\d+)_.*\.fa$/$1.fa/' *.fa)      
        rm -r wb_genomes
        touch {output}
        """

def get_samples_from_checkpoint(wildcards):
    checkpoint_output = checkpoints.move_downloaded_genomes.get().output[0]
    fa_files = glob("genome_fastas/*.fa")
    samples = [os.path.basename(f).replace(".fa", "") for f in fa_files]
    return samples


rule bakta:
    input:
        wait = "reference_genomes_moved.txt",
        fasta = "genome_fastas/{sample}.fa"
    output:
        "annotation/{sample}/{sample}.faa"
    conda:
        "envs/bakta.yaml"
    threads: 4
    params:
        db_path=config["bakta_db_path"],
        translation_table=config["translation_table"]
    shell:
        """
        bakta --db {params.db_path} --force --skip-crispr --output annotation/{wildcards.sample} --prefix {wildcards.sample} --locus-tag {wildcards.sample}\
        --translation-table {params.translation_table} {input.fasta}
        """


rule prepare_sonicparanoid_input:
    input:
        "annotation/{sample}/{sample}.faa"
    output:
        "sonicparanoid_input/{sample}.faa"
    shell:
        """
        cp {input} {output}

        """

checkpoint Sonicparanoid:
    input:
        lambda wildcards: expand("sonicparanoid_input/{sample}.faa", sample=get_samples_from_checkpoint(wildcards))
    output:
        directory("sonicparanoid_out")
    params:
        threads=config["threads"]
    conda:
        "envs/sonicparanoid.yaml"
    shell:
        """
        sonicparanoid -i sonicparanoid_input/ -o {output} -t {params.threads}
        """

def get_orthogroup_path(wildcards):
    # Hole Checkpoint-Output
    checkpoint_output = checkpoints.Sonicparanoid.get().output[0]
    # Suche Datei dynamisch
    import glob
    matches = glob.glob(os.path.join(checkpoint_output, "runs/*/ortholog_groups/ortholog_groups.tsv"))
    if not matches:
        raise ValueError("Keine ortholog_groups.tsv gefunden!")
    if len(matches) > 1:
        print(f"Warnung: mehrere Dateien gefunden, nehme: {matches[0]}")
    return matches[0]

rule move_ortho_tsv:
    input:
        orthogroups=lambda wildcards: get_orthogroup_path(wildcards)
    output:
        "orthologs/ortholog_groups.tsv"
    shell:
        """
        cp {input} {output}
        """



rule sonicparanoid_extract_singlecopy:
    input:
        "orthologs/ortholog_groups.tsv"
    output:
        directory("single_copy_orthogroups")
    params:
        prop_taxa=config["prop_taxa"]
    conda:
        "envs/sonicparanoid.yaml"
    shell:
        """
        sh scripts/extract_singlecopy.sh {params.prop_taxa}
        """


rule sonicparanoid_extract_all:
    input:
        "orthologs/ortholog_groups.tsv"
    output:
        directory("all_orthogroups")
    conda:
        "envs/sonicparanoid.yaml"
    shell:
        """
        sh scripts/extract_all_orthologs.sh
        """

checkpoint prepare_orthogroups_for_ali:
    input:
        "single_copy_orthogroups" 
    output:
        directory("orthogroups_for_ali")
    shell:
        """
        mkdir {output}
        mv {input}/*/*.faa {output}
        rename 's/.faa/.fa/g' orthogroups_for_ali/*.faa
        sed -i 's/GCA_/GCA./' orthogroups_for_ali/*.fa
        sed -i 's/GCF_/GCF./' orthogroups_for_ali/*.fa
        sed -i '/^>/ s/_.*//'  orthogroups_for_ali/*.fa
        rm -r single_copy_orthogroups
        """

def get_groups_from_checkpoint(wildcards):
    checkpoint_output = checkpoints.prepare_orthogroups_for_ali.get().output[0]
    files = glob(os.path.join(checkpoint_output, "group_*.fa"))
    groups = [os.path.basename(f).replace(".fa", "") for f in files]
    return expand("alignments/{group}.fa", group=groups)


rule mafft:
    input:
        "orthogroups_for_ali/{group}.fa"
    output:
        "alignments/{group}.fa"
    threads: 4
    conda:
        "envs/mafft.yaml"
    shell:
        """
        mkdir -p alignments
        mafft --reorder {input} > {output}
        """

# def get_alignments(wildcards):
#     checkpoint_output = checkpoints.mafft.get().output[0]
#     files = glob(os.path.join(checkpoint_output, ""))



rule concat:
    input:
        get_groups_from_checkpoint
    output:
        matrix = "matrix/supermatrix.fa",
        partition = "matrix/supermatrix_partition_file"
    conda:
        "envs/phyx.yaml"
    shell:
        """
        mkdir -p matrix
        pxcat -s alignments/*.fa -p {output.partition} -o {output.matrix}
        """


rule iqtree:
    input:
        matrix = "matrix/supermatrix.fa",
        partition = "matrix/supermatrix_partition_file"
    output:
        "tree_done.txt"
    conda:
        "envs/iqtree.yaml"
    params:
        organism=config["organism"],
        model=config["iqtree_model"],
        threads=config["iqtree_threads"]
    shell:
        """
        mkdir -p tree
        iqtree2 -s {input.matrix} -pre tree/{params.organism} -nt {params.threads} -m {params.model} -p {input.partition}
        echo 'This is not your treefile. The file you are looking for should be in the tree/ directory. Thank you for using this pipeline. Have a nice day :) ' > tree_done.txt
        """
