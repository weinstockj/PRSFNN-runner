# PRS Runner

A Snakemake pipeline for running PRSFNN (Polygenic Risk Score Functional Neural Network) analysis across genomic LD blocks.

## Overview

This pipeline orchestrates the execution of PRSFNN, a Julia-based tool for computing polygenic risk scores using functional neural networks. The pipeline is designed to:

1. **Run PRSFNN in LD blocks in parallel** - Run PRSFNN analysis on individual LD blocks
2. **Train genome-wide neural networks** - Aggregate results and train a neural network model
3. **Generate final predictions** - Apply the trained model for final PRS computation
4. **Scale on HPC clusters** - Designed for SLURM-based high-performance computing environments

## Pipeline Workflow

The pipeline consists of several key steps:

1. **System Image Creation** (`create_sysimage`) - Compiles Julia dependencies for faster execution
2. **Initial Block Processing** (`run_method_first`) - Runs PRSFNN on each LD block independently
3. **Results Aggregation** (`gather_initial`) - Combines results from all blocks
4. **Neural Network Training** (`train_nn`) - Trains a genome-wide neural network model
5. **Final Processing** (`run_method_second`) - Re-runs analysis with the trained neural network
6. **Final Aggregation** (`gather_final`) - Produces final combined results

## Requirements

### Software Dependencies
- **Snakemake** - Workflow management
- **Julia** - Core computational engine (version 1.10+ recommended)
- **PRSFNN Julia package** - Main analysis module (see [documentation](https://weinstockj.github.io/PRS/dev/))
- **SLURM** - Job scheduling (for cluster execution)
- **Python 3** with PyYAML - Configuration management

### Data Requirements
- **LD blocks definition files** - Text files defining genomic blocks
- **Annotation files** - Variant annotation data (Parquet format) (see [documentation](https://github.com/weinstockj/SNP_annotations))
- **LD reference panel** - Linkage disequilibrium reference data (see [documentation](https://github.com/weinstockj/LD_REFERENCE_PANEL))
- **GWAS summary statistics** - Genome-wide association study results (see [documentation](https://github.com/weinstockj/process_neale_lab_GWAS)) 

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

# Data paths
ANNOT_DIR: "/path/to/your/annotations"
LD_DIR: "/path/to/your/ld_ref_panel"
GWAS_DIR: "/path/to/your/gwas"

# Resource allocation (customizable)
resources:
  run_method_first:
    threads: 4
    mem: "16G"
    time: "2:00:00"
  # ... additional resource configurations
```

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

The pipeline generates several key outputs in your specified output directory:

- **`PRSFNN_out_initial.tsv`** - Initial PRS results from all blocks
- **`trained_model.bson`** - Trained neural network model
- **`PRSFNN_out_final.tsv`** - Final PRS results with neural network integration
- **Block-specific directories** - Individual results for each LD block
- **Log files** - Execution logs in the logs directory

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
