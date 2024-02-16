#!/bin/bash

snakemake -p --profile slurm -j 100 1>stdout.log 2>stderr.log
