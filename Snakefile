import os
import pandas

LD_blocks_dir = "/data/abattle4/jweins17/PRS/data/ld_blocks"

if not os.path.isdir(LD_blocks_dir):
    IOError(f"{LD_blocks_dir} does not exist")

CHROMS, = glob_wildcards(f"{LD_blocks_dir}/{{ID}}.txt")

BLOCKS = []
BLOCK_TO_CHROM_container = {}
for CHROM in CHROMS:
    fname = f"{LD_blocks_dir}/{CHROM}.txt"
    with open(fname, "r") as file:
        for line in file.readlines():
            B = line.strip()
            BLOCKS.append(B)
            BLOCK_TO_CHROM_container[B] = CHROM

def BLOCK_TO_CHROM(block, container):
    return container[block]

print(f"Found {len(BLOCKS)} total blocks")

output_dir = "../output"
logs_dir = "logs"

JULIA_BINARY="/home/jweins17/downloads/bin/julia-1.9.4/bin/julia"

PROJECT_FILE = "/data/abattle4/jweins17/PRS/Project.toml"
#SYSIMAGE = "/data/abattle4/jweins17/PRS/Plots.so"
SYSIMAGE = "/data/abattle4/jweins17/PRS/PRSFNN.so"
SRC = "/data/abattle4/jweins17/PRS"
ANNOT_DIR = "/data/abattle4/april/hi_julia/annotations/ccre/celltypes"
LD_DIR = "/data/abattle4/jweins17/LD_REF_PANEL/output/bcf"
GWAS = "bmi_gwas.tsv"

CONDA = "/home/jweins17/data-abattle4/jweins17/mambaforge/etc/profile.d/conda.sh"
MAMBA = "/home/jweins17/data-abattle4/jweins17/mambaforge/etc/profile.d/mamba.sh"

rule all:
    input:
        SYSIMAGE,
        expand(os.path.join(output_dir, "{CHROM}.done"), CHROM = CHROMS),
        expand(os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_final.tsv"), BLOCK = BLOCKS),
        os.path.join(output_dir, "PRSFNN_out_final.tsv"),
        os.path.join(output_dir, "PRSFNN_GWAS_scatter.png")

rule create_sysimage:
    output:
        SYSIMAGE
    threads:
        6
    resources:
        mem = "12G",
        partition = "shared",
        time = "1:00:00"
    shell:
        """
        cd {SRC} 
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -e 'push!(LOAD_PATH, "{SRC}"); using PackageCompiler; create_sysimage(["PRSFNN"]; sysimage_path = "{output}")'
        """
    
rule run_method_first:
    input:
        blocks = os.path.join(LD_blocks_dir, "{CHROM}.txt"),
        sysimage = SYSIMAGE 
    output:
        os.path.join(output_dir, "{CHROM}.done")
    params:
        logs_dir = os.path.join(logs_dir, "{CHROM}"),
        output_dir = os.path.join(output_dir, "{CHROM}"),
        nn_file = os.path.join(output_dir, "{CHROM}", "trained_model.bson")
    resources:
        mem = "16G",
        partition = "shared",
        time = "2:00:00"
    threads:
        4
    shell:
        """
        mkdir -p {params.logs_dir}
        mkdir -p {params.output_dir}
        
        # first pass through each chunk in chromosome
        cat {input.blocks} | while read block; do 
            mkdir -p {params.output_dir}/$block
            beta_output_file={params.output_dir}/$block/PRSFNN_out.tsv
            interpretation_output_file={params.output_dir}/$block/PRSFNN_interpretation.tsv
            echo "block = $block" 1>{params.logs_dir}/$block.stdout 2>{params.logs_dir}/$block.stderr
            {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{params.nn_file}", ARGS[5], ARGS[6])' $block {ANNOT_DIR} {LD_DIR} {GWAS} $beta_output_file $interpretation_output_file 1>>{params.logs_dir}/$block.stdout 2>>{params.logs_dir}/$block.stderr
        done

        touch {output}
        """

rule run_method_second:
    input:
        expand(os.path.join(output_dir, "{CHROM}.done"), CHROM = CHROMS)
    output:
        out_betas  = os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_final.tsv"),
        out_interpretation  = os.path.join(output_dir, "{BLOCK}", "PRSFNN_interpretation_final.tsv")
    params:
        nn_file = lambda wildcards: os.path.join(
            output_dir, 
            BLOCK_TO_CHROM(wildcards.BLOCK, BLOCK_TO_CHROM_container),
            "trained_model.bson"
        ),
        logs_dir = lambda wildcards: os.path.join(
            logs_dir, 
            wildcards.BLOCK
        ),
        output_dir = lambda wildcards: os.path.join(
                output_dir,
                wildcards.BLOCK
        ),
    resources:
        mem = "16G",
        partition = "shared",
        time = "1:00:00"
    threads:
        4
    shell:
        """
        mkdir -p {params.output_dir}
        mkdir -p {params.logs_dir}
        block={wildcards.BLOCK}

        echo "Now running again in block {wildcards.BLOCK} with frozen nn" >> {params.logs_dir}/$block.stdout

        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{params.nn_file}", ARGS[5], ARGS[6]; train_nn = false)' $block {ANNOT_DIR} {LD_DIR} {GWAS} {output.out_betas} {output.out_interpretation} 1>>{params.logs_dir}/$block.stdout 2>>{params.logs_dir}/$block.stderr

        """

rule gather:
    input:
        expand(os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_final.tsv"), BLOCK = BLOCKS)
    output:
        os.path.join(output_dir, "PRSFNN_out_final.tsv") 
    resources:
        mem = "3G",
        partition = "shared",
        time = "1:00:00"
    threads:
        1
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """
        
rule plot:
    input:
        os.path.join(output_dir, "PRSFNN_out_final.tsv") 
    output:
        os.path.join(output_dir, "PRSFNN_GWAS_scatter.png")
    threads: 1 
    params:
        log_dir = os.path.join(logs_dir, "plot_effect_sizes")
    resources:
        mem = "12G",
        partition = "shared",
        time = "1:00:00"
    shell:
        """
        mkdir -p {params.log_dir}
        set +u
        source {CONDA} && source {MAMBA} 
        set -u
        mamba activate R  1>{params.log_dir}/stdout 2>{params.log_dir}/stderr
        Rscript -e "renv::restore()" 1>>{params.log_dir}/stdout 2>>{params.log_dir}/stderr
        Rscript plot_effect_sizes.R {input} {LD_blocks_dir} 1>>{params.log_dir}/stdout 2>>{params.log_dir}/stderr
        """
        

