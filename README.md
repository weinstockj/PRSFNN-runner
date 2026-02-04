# PRS Runner

A Snakemake pipeline for running PRSFNN (Polygenic Risk Score Functional Neural Network) analysis across genomic LD blocks.

## Overview

This pipeline orchestrates the execution of PRSFNN, a Julia-based tool for computing polygenic risk scores using functional neural networks. The pipeline is designed to:

1. **Run PRSFNN in LD blocks in parallel** - Run PRSFNN analysis on individual LD blocks
2. **Train genome-wide neural networks** - Aggregate results and train a neural network model
3. **Generate final predictions** - Apply the trained model for final PRS computation
4. **Scale on HPC clusters** - Designed for SLURM-based high-performance computing environments

## Pipeline Workflow

The pipeline uses an **iterative approach** that alternates between running PRSFNN on individual LD blocks and training a genome-wide neural network. The number of iterations is configurable via `max_iterations` in `config.yaml`.

### Workflow Structure

1. **System Image Creation** (`create_sysimage`) - Compiles Julia dependencies for faster execution

2. **Iteration Loop** (repeats for each iteration 0 to N-1):
   - **Block Processing** (`run_prsfnn`) - Runs PRSFNN on each LD block in parallel
     - Iteration 0: No neural network (initial estimates)
     - Iteration 1+: Uses neural network trained from previous iteration
   - **Results Aggregation** (`gather_iteration`) - Combines results from all blocks
   - **Neural Network Training** (`train_nn`) - Trains genome-wide neural network on aggregated results
     - Skipped for the final iteration (last iteration is the final output)

### Example: 3 Iterations (`max_iterations: 3`)

```
Iteration 0: run_prsfnn (no NN) → gather → train_nn_iter0
Iteration 1: run_prsfnn (uses iter0 NN) → gather → train_nn_iter1  
Iteration 2: run_prsfnn (uses iter1 NN) → gather (final output)
```

### Output Structure

```
output_dir/
├── iter0/
│   ├── {BLOCK}/PRSFNN_out.tsv (per-block results)
│   └── PRSFNN_out_aggregated.tsv
├── trained_model_iter0.bson
├── iter1/
│   ├── {BLOCK}/PRSFNN_out.tsv
│   └── PRSFNN_out_aggregated.tsv
├── trained_model_iter1.bson
...
└── iter{N-1}/
    └── PRSFNN_out_aggregated.tsv (final results)
```

## Requirements

### Software Dependencies
- **Snakemake** - Workflow management
- **Julia** - Core computational engine (version 1.10+ recommended)
- **PRSFNN Julia package** - Main analysis module (see [documentation](https://weinstockj.github.io/PRS/dev/))
- **SLURM** - Job scheduling (for cluster execution)
- **Python 3** with PyYAML - Configuration management

### Data Requirements
- **LD blocks definition files** - Text files defining genomic blocks
- **Annotation files** - Variant annotation data (Parquet format)
- **LD reference panel** - Linkage disequilibrium reference data
- **GWAS summary statistics** - Genome-wide association study results

## Installation & Setup

1. **Clone this repository**:
   ```bash
   git clone <repository-url>
   cd PRS_runner/scripts
   ```

2. **Configure your environment**:
   ```bash
   cp config.template.yaml config.yaml
   # Edit config.yaml with your specific paths and settings
   ```

3. **Set up Julia environment**:
   - Ensure Julia is installed and accessible at the path specified in config.yaml
   - Install PRSFNN package in your Julia environment
   - Set up the Project.toml file with required dependencies

## Configuration

### Main Configuration File

Edit `config.yaml` to specify your environment:

```yaml
# Core paths
LD_blocks_dir: "/path/to/your/ld_blocks"
output_dir: "/path/to/your/output"
JULIA_BINARY: "/path/to/julia/bin/julia"
SRC: "/path/to/your/prs/src"

# Number of iterations
max_iterations: 3  # Alternates between PRSFNN and NN training

# Neural network architecture
nn_hidden_units: 3  # Number of hidden units in the NN

# Data paths
ANNOT_DIR: "/path/to/your/annotations"
LD_DIR: "/path/to/your/ld_ref_panel"
GWAS_DIR: "/path/to/your/gwas"

# Resource allocation (customizable)
resources:
  run_prsfnn:
    threads: 4
    mem: "16G"
    time: "2:00:00"
  gather_iteration:
    threads: 1
    mem: "3G"
    time: "1:00:00"
  train_nn:
    threads: 4
    mem: "12G"
    time: "1:00:00"
```

### Iteration Configuration

The `max_iterations` parameter controls how many times the pipeline alternates between PRSFNN block processing and neural network training:

- `max_iterations: 2` (default) - Original behavior: initial run → train NN → final run
- `max_iterations: 3` - Adds one more refinement cycle
- `max_iterations: 5` - More iterations for potential convergence

### Neural Network Configuration

The `nn_hidden_units` parameter controls the number of hidden units in the neural network that learns annotation effects:

- `nn_hidden_units: 3` (default) - Small network, faster training
- `nn_hidden_units: 5` - Medium capacity
- `nn_hidden_units: 10` - Higher capacity for complex annotation patterns

### Resource Configuration

All computational resources (memory, threads, time limits, partitions) are configurable through the YAML file. This allows easy adaptation to different cluster environments and dataset sizes.

## Usage

### Basic Execution

```bash
# Run the complete pipeline
./run_cluster.sh
```

### Advanced Usage

```bash
# Run with custom Snakemake options
snakemake -p --profile slurm -j 150

# Dry run to check workflow
snakemake -n

# Run specific rules only
snakemake create_sysimage
snakemake gather_final
```

## Output Files

The pipeline generates outputs organized by iteration in your specified output directory:

- **`iter{N}/PRSFNN_out_aggregated.tsv`** - Aggregated PRS results for iteration N
- **`iter{N}/{BLOCK}/PRSFNN_out.tsv`** - Per-block results for iteration N
- **`trained_model_iter{N}.bson`** - Trained neural network model from iteration N
- **Log files** - Execution logs in `logs/iter{N}/{BLOCK}/`

The final results are in `iter{max_iterations-1}/PRSFNN_out_aggregated.tsv`.

## File Structure

```
scripts/
├── Snakefile              # Main workflow definition
├── config.yaml            # Your configuration
├── config.template.yaml   # Configuration template
├── run_cluster.sh         # Execution script
├── plot_effect_sizes.R    # Optional plotting script
├── environment.yml        # Conda environment
├── logs/                  # Execution logs
└── data/                  # Input data (LD blocks, etc.)
```

## Customization

### Modifying Resource Requirements

Edit the `resources` section in `config.yaml` to adjust:
- Memory allocation per job
- CPU thread counts
- Time limits
- SLURM partitions

### Log Files

Check the following for debugging:
- `logs/stdout.log` and `logs/stderr.log` - Main pipeline logs
- `logs/<block_name>/` - Block-specific execution logs
- SLURM job logs (if using cluster submission)

## Citation

If you use this pipeline in your research, please cite:
- The PRSFNN Julia package: [https://weinstockj.github.io/PRS/dev/](https://weinstockj.github.io/PRS/dev/)


## Support

For questions and support:
- Check the [PRSFNN documentation](https://weinstockj.github.io/PRS/dev/)
- Open an issue in this repository
- Contact Josh Weinstock and April Kim.
