import os
import pandas
import yaml

with open("config.yaml") as f:
    cfg = yaml.load(f, Loader=yaml.FullLoader)

LD_blocks_dir = cfg["LD_blocks_dir"]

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
CONDA = cfg["CONDA"]
MAMBA = cfg["MAMBA"]

# Load resource configurations
resources_cfg = cfg.get("resources", {})

# Iteration configuration
max_iterations = cfg.get("max_iterations", 2)
ITERATIONS = list(range(max_iterations))
print(f"Configured for {max_iterations} iterations")

# Neural network configuration
nn_hidden_units = cfg.get("nn_hidden_units", 3)

def get_nn_file_for_iteration(wildcards):
    """
    Returns the NN file dependency for a given iteration.
    Iteration 0: No prior NN (returns empty list)
    Iteration N: Uses trained_model_iter{N-1}.bson
    """
    iter_num = int(wildcards.iteration)
    if iter_num == 0:
        return []
    else:
        return os.path.join(output_dir, f"trained_model_iter{iter_num-1}.bson")

def get_nn_file_path(wildcards):
    """Returns the NN file path string to pass to PRSFNN"""
    iter_num = int(wildcards.iteration)
    if iter_num == 0:
        # Placeholder path for first iteration - PRSFNN handles missing file
        return os.path.join(output_dir, f"iter{iter_num}", wildcards.BLOCK, "trained_model.bson")
    else:
        return os.path.join(output_dir, f"trained_model_iter{iter_num-1}.bson")

rule all:
    input:
        SYSIMAGE,
        # All aggregated outputs from each iteration
        expand(os.path.join(output_dir, "iter{i}", "PRSFNN_out_aggregated.tsv"), i=ITERATIONS),
        # All trained models (except last iteration which is final output)
        expand(os.path.join(output_dir, "trained_model_iter{i}.bson"), i=ITERATIONS[:-1])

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
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -e 'push!(LOAD_PATH, "{SRC}"); using PackageCompiler; create_sysimage(["PRSFNN"]; sysimage_path = "{output}")'
        """

rule run_prsfnn:
    input:
        sysimage = SYSIMAGE,
        nn_file = get_nn_file_for_iteration
    output:
        betas = os.path.join(output_dir, "iter{iteration}", "{BLOCK}", "PRSFNN_out.tsv")
    params:
        logs_dir = lambda w: os.path.join(logs_dir, f"iter{w.iteration}", w.BLOCK),
        output_dir = lambda w: os.path.join(output_dir, f"iter{w.iteration}", w.BLOCK),
        LD_DIR = lambda w: os.path.join(LD_DIR, w.BLOCK, LD_SUFFIX),
        ANNOT_PATH = lambda w: os.path.join(ANNOT_DIR, w.BLOCK, ANNOT_SUFFIX),
        GWAS_PATH = lambda w: os.path.join(GWAS_DIR, w.BLOCK, GWAS_SUFFIX),
        nn_file_path = get_nn_file_path
    resources:
        mem = resources_cfg.get("run_prsfnn", {}).get("mem", "16G"),
        partition = resources_cfg.get("run_prsfnn", {}).get("partition", "shared"),
        time = resources_cfg.get("run_prsfnn", {}).get("time", "2:00:00")
    threads:
        resources_cfg.get("run_prsfnn", {}).get("threads", 4)
    shell:
        """
        mkdir -p {params.logs_dir}
        mkdir -p {params.output_dir}
        
        interpretation_output_file={params.output_dir}/PRSFNN_interpretation.tsv
        echo "block = {wildcards.BLOCK}, iteration = {wildcards.iteration}" 1>{params.logs_dir}/stdout.log 2>{params.logs_dir}/stderr.log
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.main(ARGS[1], ARGS[2], ARGS[3], ARGS[4], "{params.nn_file_path}", ARGS[5], ARGS[6])' {params.output_dir} {params.ANNOT_PATH} {params.LD_DIR} {params.GWAS_PATH} {output.betas} $interpretation_output_file 1>>{params.logs_dir}/stdout.log 2>>{params.logs_dir}/stderr.log
        """

rule gather_iteration:
    input:
        lambda w: expand(os.path.join(output_dir, f"iter{w.iteration}", "{block}", "PRSFNN_out.tsv"), block=BLOCKS)
    output:
        os.path.join(output_dir, "iter{iteration}", "PRSFNN_out_aggregated.tsv")
    resources:
        mem = resources_cfg.get("gather_iteration", {}).get("mem", "3G"),
        partition = resources_cfg.get("gather_iteration", {}).get("partition", "shared"),
        time = resources_cfg.get("gather_iteration", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("gather_iteration", {}).get("threads", 1)
    shell:
        """
        awk 'NR == 1 || FNR > 1' {input} > {output}
        """

rule train_nn:
    input:
        betas = os.path.join(output_dir, "iter{iteration}", "PRSFNN_out_aggregated.tsv")
    output:
        os.path.join(output_dir, "trained_model_iter{iteration}.bson")
    params:
        ANNOT_DIR = ANNOT_DIR,
        logs_dir = lambda w: os.path.join(logs_dir, f"train_nn_iter{w.iteration}"),
        H = nn_hidden_units
    resources:
        mem = resources_cfg.get("train_nn", {}).get("mem", "12G"),
        partition = resources_cfg.get("train_nn", {}).get("partition", "shared"),
        time = resources_cfg.get("train_nn", {}).get("time", "1:00:00")
    threads:
        resources_cfg.get("train_nn", {}).get("threads", 4)
    shell:
        """
        mkdir -p {params.logs_dir}
        echo "Training NN for iteration {wildcards.iteration} with H={params.H} hidden units" > {params.logs_dir}/stdout.log
        {JULIA_BINARY} --project={PROJECT_FILE} -t {threads} -J{SYSIMAGE} -e 'push!(LOAD_PATH, "{SRC}"); using PRSFNN; PRSFNN.fit_genome_wide_nn(ARGS[1], ARGS[2], ARGS[3]; H=parse(Int, ARGS[4]))' {input.betas} {params.ANNOT_DIR} {output} {params.H} 1>>{params.logs_dir}/stdout.log 2>>{params.logs_dir}/stderr.log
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
        

