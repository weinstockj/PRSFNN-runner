suppressPackageStartupMessages({
    library(cowplot)
    library(ggplot2)
    library(magrittr)
    library(dplyr)
    library(vroom)
    library(tidyr)
    library(arrow)
    library(fuzzyjoin)
    library(purrr)
    library(stringr)
    library(logger)
})

args = commandArgs(trailingOnly=TRUE)
input_file = args[1]
input_chunks = args[2]
# input_file = "../output/PRSFNN_out_final.tsv" 
# input_chunks = "/data/abattle4/jweins17/PRS/data/ld_blocks"

chunks = purrr::map(
    list.files(input_chunks, full.names = TRUE), 
    readLines
) %>%
    unlist

chunks = tibble(
        chunks 
 ) %>%
    separate_wider_delim(chunks, names = c("chrom", "start", "end"), delim = "_", cols_remove = FALSE) %>%
    mutate(
        start = as.integer(as.numeric(start)),
        end = as.integer(as.numeric(end))
    )

estimates = vroom::vroom(input_file) %>%
    separate_wider_delim(
        variant,
        names = c("chrom", "pos", "ref", "alt"),
        delim = "_",
        cols_remove = FALSE
    ) %>%
    mutate(pos = as.integer(as.numeric(pos))) %>%
    as_arrow_table()

log_info("Read in PRSFNN output")

# write_parquet(
#     estimates, 
#     str_replace("../output/PRSFNN_out_final.parquet", ".tsv", ".parquet")
# )

estimates = estimates %>%
    mutate(start = pos, end = pos) %>% 
    as_tibble %>%
    genome_inner_join(chunks) %>%
    as_arrow_table()

log_info("Computing correlations by chunk")

cor_by_chunk = estimates %>%
    group_by(chrom.x, chunks) %>%
    summarize(
        r = cor(mu, ss_beta)
    ) %>%
    ungroup %>%
    collect

log_info("Printing problematic chunks")
cor_by_chunk %>%
    arrange(r) %>%
    head %>%
    print

log_info("h2 by chrom") 

estimates %>%
    group_by(chrom.x) %>%
    summarize(
        h2 = sum((alpha * mu)^2)
    ) %>%
    ungroup %>%
    collect %>% 
    arrange(desc(h2)) %>%
    as.data.frame %>%
    print

log_info("Plot all points")
plot = estimates %>%
    inner_join(cor_by_chunk, by = c("chrom.x", "chunks")) %>%
    as_tibble %>%
    ggplot(aes(x = mu, y = ss_beta, colour = r)) +
        geom_point(alpha = .5) +
        scale_colour_viridis_c() +
        cowplot::theme_cowplot(font_size = 12) +
        # xlim(-.5, .5) +
        # ylim(-.5, .5) +
        labs(x = "PRSFNN posterior mean", y = "GWAS effect size") +
        geom_abline(aes(intercept = 0, slope = 1), linetype = "dashed") 

ggsave("../output/PRSFNN_GWAS_scatter.png", plot, width = 6, height = 6, units = "in")

log_info("Plot weird points")
plot = estimates %>%
    inner_join(cor_by_chunk, by = c("chrom.x", "chunks")) %>%
    mutate(diff = abs(mu + ss_beta)) %>%
    filter(abs(mu) > .10 & abs(ss_beta) > .10 & diff < .1) %>%
    as_tibble %>%
    ggplot(aes(x = mu, y = ss_beta, colour = chunks)) +
    # ggplot(aes(x = mu, y = ss_beta, colour = r)) +
        geom_point() +
        # scale_colour_brewer(palette = 3) +
        # scale_colour_viridis_c() +
        # scale_colour_viridis_d() +
        cowplot::theme_cowplot(font_size = 12) +
        # xlim(-.5, .5) +
        # ylim(-.5, .5) +
        labs(x = "PRSFNN posterior mean", y = "GWAS effect size") +
        geom_abline(aes(intercept = 0, slope = 1), linetype = "dashed") 

ggsave("../output/PRSFNN_GWAS_large_differences_scatter.png", plot, width = 6, height = 6, units = "in")
