import os
import pandas
import yaml

with open("config.yaml") as f:
    cfg = yaml.load(f, Loader=yaml.FullLoader)

LD_blocks_dir = cfg["LD_blocks_dir"]

if not os.path.isdir(LD_blocks_dir):
    IOError(f"{LD_blocks_dir} does not exist")

CHROMS, = glob_wildcards(os.path.join(LD_blocks_dir, "{ID}.txt"))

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

if not len(BLOCKS) > 0:
    raise Exception("Need at least 1 LD block")

output_dir = cfg["output_dir"]
logs_dir = cfg["logs_dir"]

JULIA_BINARY = cfg["JULIA_BINARY"]

PROJECT_FILE = cfg["PROJECT_FILE"]
SYSIMAGE = cfg["SYSIMAGE"]
SRC = cfg["SRC"]
ANNOT_DIR = cfg["ANNOT_DIR"]
ANNOT_SUFFIX = cfg["ANNOT_SUFFIX"]
LD_DIR = cfg["LD_DIR"]
LD_SUFFIX = cfg["LD_SUFFIX"]
GWAS_DIR = cfg["GWAS_DIR"]
GWAS_SUFFIX = cfg["GWAS_SUFFIX"]
# CONDA = cfg["CONDA"]
# MAMBA = cfg["MAMBA"]

# Load resource configurations
resources_cfg = cfg.get("resources", {})

rule all:
    input:
        SYSIMAGE,
        expand(os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_initial.tsv"), BLOCK = BLOCKS),
        os.path.join(output_dir, "PRSFNN_out_initial.tsv"),
        os.path.join(output_dir, "trained_model.bson"),
        os.path.join(output_dir, "PRSFNN_out_final.tsv")
        # os.path.join(output_dir, "PRSFNN_GWAS_scatter.png")

rule create_sysimage:
    output:
        SYSIMAGE
    threads:
        resources_cfg.get("create_sysimage", {}).get("threads", 6)
    resources:
        mem = resources_cfg.get("create_sysimage", {}).get("mem", "15G"),
        partition = resources_cfg.get("create_sysimage", {}).get("partition", "shared"),
        time = resources_cfg.get("create_sysimage", {}).get("time", "1:00:00")
    shell:
        """
        cd {SRC} 
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -e 'push!(LOAD_PATH, "{SRC}"); using Pkg; Pkg.instantiate(); using PackageCompiler; create_sysimage(["PRSFNN"]; sysimage_path = "{output}")'
        """
    
rule run_method_first:
    input:
        sysimage = SYSIMAGE 
    output:
        betas = os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_initial.tsv")
    params:
        logs_dir = lambda w: os.path.join(logs_dir, w.BLOCK),
        output_dir = lambda w: os.path.join(output_dir, w.BLOCK),
        LD_DIR = lambda w: os.path.join(LD_DIR, w.BLOCK, LD_SUFFIX),
        ANNOT_PATH = lambda w: os.path.join(ANNOT_DIR, w.BLOCK, ANNOT_SUFFIX),
        # GWAS_PATH = lambda w: os.path.join(GWAS_DIR, w.BLOCK, GWAS_SUFFIX),
        GWAS_PATH = lambda w: os.path.join(GWAS_DIR, GWAS_SUFFIX),
        nn_file = lambda w: os.path.join(output_dir, w.BLOCK, "trained_model.bson")
    resources:
        mem = resources_cfg.get("run_method_first", {}).get("mem", "16G"),
        partition = resources_cfg.get("run_method_first", {}).get("partition", "shared"),
        time = resources_cfg.get("run_method_first", {}).get("time", "2:00:00")
    threads:
        resources_cfg.get("run_method_first", {}).get("threads", 4)
    shell:
        """
        mkdir -p {params.logs_dir}
        mkdir -p {params.output_dir}
        
        interpretation_output_file={params.output_dir}/PRSFNN_interpretation.tsv
        echo "block = {wildcards.BLOCK}" 1>{params.logs_dir}/stdout.log 2>{params.logs_dir}/stderr.log
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{params.nn_file}", ARGS[5], ARGS[6])' {params.output_dir} {params.ANNOT_PATH} {params.LD_DIR} {params.GWAS_PATH} {output.betas} $interpretation_output_file 1>>{params.logs_dir}/stdout.log 2>>{params.logs_dir}/stderr.log

        """

rule gather_initial:
    input:
        expand(os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_initial.tsv"), BLOCK = BLOCKS)
    output:
        os.path.join(output_dir, "PRSFNN_out_initial.tsv") 
    resources:
        mem = resources_cfg.get("gather_initial", {}).get("mem", "3G"),
        partition = resources_cfg.get("gather_initial", {}).get("partition", "shared"),
        time = resources_cfg.get("gather_initial", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("gather_initial", {}).get("threads", 1)
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """
    

rule train_nn:
    input:
        betas = rules.gather_initial.output 
    output:
        os.path.join(output_dir, "trained_model.bson")
    params:
        ANNOT_DIR = ANNOT_DIR,
        logs_dir = logs_dir
    resources:
        mem = resources_cfg.get("train_nn", {}).get("mem", "12G"),
        partition = resources_cfg.get("train_nn", {}).get("partition", "shared"),
        time = resources_cfg.get("train_nn", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("train_nn", {}).get("threads", 4)
    shell:
        """
  {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.fit_genome_wide_nn(ARGS[1], ARGS[2], ARGS[3])' {input.betas} {params.ANNOT_DIR} {output}
        """


rule run_method_second:
    input:
        initial = rules.gather_initial.output,
        nn_file = rules.train_nn.output
    output:
        out_betas  = os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_final.tsv")
    params:
        logs_dir = lambda w: os.path.join(logs_dir, w.BLOCK),
        output_dir = lambda w: os.path.join(output_dir, w.BLOCK),
        LD_DIR = lambda w: os.path.join(LD_DIR, w.BLOCK, LD_SUFFIX),
        ANNOT_PATH = lambda w: os.path.join(ANNOT_DIR, w.BLOCK, ANNOT_SUFFIX),
        GWAS_PATH = lambda w: os.path.join(GWAS_DIR, GWAS_SUFFIX)
    resources:
        mem = resources_cfg.get("run_method_second", {}).get("mem", "16G"),
        partition = resources_cfg.get("run_method_second", {}).get("partition", "shared"),
        time = resources_cfg.get("run_method_second", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("run_method_second", {}).get("threads", 4)
    shell:
        """
        block={wildcards.BLOCK}
        interpretation_output_file={params.output_dir}/PRSFNN_interpretation.tsv

        echo "Now running again in block {wildcards.BLOCK} with frozen nn" >> {params.logs_dir}/stdout.log

        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{input.nn_file}", ARGS[5], ARGS[6])' {params.output_dir} {params.ANNOT_PATH} {params.LD_DIR} {params.GWAS_PATH} {output.out_betas} $interpretation_output_file 1>>{params.logs_dir}/stdout.log 2>>{params.logs_dir}/stderr.log

        """

rule gather_final:
    input:
        expand(os.path.join(output_dir, "{BLOCK}", "PRSFNN_out_final.tsv"), BLOCK = BLOCKS)
    output:
        os.path.join(output_dir, "PRSFNN_out_final.tsv") 
    resources:
        mem = resources_cfg.get("gather_final", {}).get("mem", "3G"),
        partition = resources_cfg.get("gather_final", {}).get("partition", "shared"),
        time = resources_cfg.get("gather_final", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("gather_final", {}).get("threads", 1)
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """
        
# rule plot:
#     input:
#         rules.gather_final.output
#     output:
#         os.path.join(output_dir, "PRSFNN_GWAS_scatter.png")
#     threads: 1 
#     params:
#         log_dir = os.path.join(logs_dir, "plot_effect_sizes")
#     resources:
#         mem = "12G",
#         partition = "shared",
#         time = "1:00:00"
#     shell:
#         """
#         mkdir -p {params.log_dir}
#         set +u
#         source {CONDA} && source {MAMBA} 
#         set -u
#         mamba activate R  1>{params.log_dir}/stdout 2>{params.log_dir}/stderr
#         Rscript -e "renv::restore()" 1>>{params.log_dir}/stdout 2>>{params.log_dir}/stderr
#         Rscript plot_effect_sizes.R {input} {LD_blocks_dir} 1>>{params.log_dir}/stdout 2>>{params.log_dir}/stderr
#         """
        

