import os

LD_blocks_dir = "/data/abattle4/jweins17/PRS/data/ld_blocks"

if not os.path.isdir(LD_blocks_dir):
    IOError(f"{LD_blocks_dir} does not exist")

CHROMS, = glob_wildcards(f"{LD_blocks_dir}/{{ID}}.txt")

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

rule all:
    input:
        expand(os.path.join(output_dir, "{CHROM}.done"), CHROM = CHROMS)
    
rule run_method:
    input:
        os.path.join(LD_blocks_dir, "{CHROM}.txt")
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
        cat {input} | while read block; do 
            mkdir -p {params.output_dir}/$block
            output_file={params.output_dir}/$block/PRSFNN_out.tsv
            echo "block = $block" 1>{params.logs_dir}/$block.stdout 2>{params.logs_dir}/$block.stderr
            {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{params.nn_file}", ARGS[5])' $block {ANNOT_DIR} {LD_DIR} {GWAS} $output_file 1>>{params.logs_dir}/$block.stdout 2>>{params.logs_dir}/$block.stderr
        done

        # TODO: Implement second pass through each chunk in chromosome with frozen nn

        touch {output}
        """
