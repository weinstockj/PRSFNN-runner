#!/bin/bash

snakemake --rerun-triggers mtime -p --profile slurm -j 150 1>stdout.log 2>stderr.log
