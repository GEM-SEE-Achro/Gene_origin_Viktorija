suppressPackageStartupMessages({
    library(tidyverse)
    library(jsonlite)
})

# Load and process data from Bakta, EggNOG-mapper, ABRicate, geNomad, and MetaGraph outputs.

#Bakta
lines <- readLines(snakemake@input[["bakta_tsv"]])
header_line <- grep("^#Sequence", lines)
bakta_tsv <- read_tsv(
    paste(lines[header_line:length(lines)], collapse = "\n"),
    col_names = TRUE
) %>%
    rename_with(~ str_remove(., "^#"))

bakta_txt <- readLines(snakemake@input[["bakta_txt"]])
get_val <- function(key) {
  line <- grep(paste0("^\\s*", key, ":"), bakta_txt, value = TRUE)
  trimws(sub(".*:\\s*", "", line))
}

genome_length <- paste0(get_val("Length"), " bp")
gc_content <- paste0(get_val("GC"), " %")
coding_density <- paste0(get_val("coding density"), " %")
n_trna        <- get_val("tRNAs") 
n_tmrna        <- get_val("tmRNAs")
n_rrna        <- get_val("rRNAs")
n_ncrna        <- get_val("ncRNAs")
n_cds         <- get_val("CDSs")
n_pseudogenes <- get_val("pseudogenes")
n_hypothetical <- get_val("hypotheticals")
n_sorf <- get_val("sORFs")
n_orics <- get_val("oriCs")
n_orivs <- get_val("oriVs")
n_orits <- get_val("oriTs")
bakta_version <- get_val("Software")
db_version    <- get_val("Database")

#EggNOG
ann_lines <- readLines(snakemake@input[["eggnog_annotations"]])
emapper_version <- grep("^## emapper", ann_lines, value = TRUE) %>%
    str_extract("emapper-[\\d\\.]+-\\w+")
ann_header <- grep("^#query", ann_lines)
eggnog_ann <- read_tsv(
    paste(ann_lines[ann_header:length(ann_lines)], collapse = "\n"),
    comment = "##",
    col_names = TRUE
) %>%
    rename(query = `#query`)

orth_lines <- readLines(snakemake@input[["eggnog_orthologs"]]) 
orth_header <- grep("^#qseqid", orth_lines)
eggnog_orth <- read_tsv(
    paste(orth_lines[orth_header:length(orth_lines)], collapse = "\n"),
    comment = "##",
    col_names = TRUE
) %>%
    rename(query = `#qseqid`)

eggnog_combined <- eggnog_ann %>%
    left_join(
        eggnog_orth %>% select(query, sseqid, pident, qcov, scov),
        by = c("query", "seed_ortholog" = "sseqid")
    )

# Combined Bakta + EggNOG table for display, with column names prefixed by
# source since the two tools' columns are interleaved in one table.
bakta_eggnog_combined <- bakta_tsv %>%
    left_join(
        eggnog_combined %>%
            select(query, seed_ortholog, pident, qcov, scov, COG_category, Description),
        by = c("Locus Tag" = "query")
    ) %>%
    select(
        `Sequence Id`, `Locus Tag`, Type, Gene, Product,
        seed_ortholog, pident, qcov, scov, COG_category, Description
    ) %>%
    rename(
        `Bakta: Sequence Id`    = `Sequence Id`,
        `Bakta: Locus Tag`      = `Locus Tag`,
        `Bakta: Type`           = Type,
        `Bakta: Gene`           = Gene,
        `Bakta: Product`        = Product,
        `EggNOG: Seed ortholog` = seed_ortholog,
        `EggNOG: % identity`    = pident,
        `EggNOG: Query cov`     = qcov,
        `EggNOG: Subject cov`   = scov,
        `EggNOG: COG category`  = COG_category,
        `EggNOG: Description`   = Description
    )

#ABRicate
abricate_summary <- read_tsv(snakemake@input[["abricate_summary"]], comment = "",
        col_types = cols(.default = "c")) %>%
    mutate(`#FILE` = str_extract(`#FILE`, "abricate_(\\w+)\\.tab", group = 1)) %>%
    rename(Database = `#FILE`)

abricate_hits <- map_dfr(
    c(snakemake@input[["abricate_ncbi"]], 
        snakemake@input[["abricate_card"]], 
        snakemake@input[["abricate_resfinder"]],
        snakemake@input[["abricate_plasmidfinder"]]),
    function(f) {
        db_name <- str_extract(basename(f), "abricate_(\\w+)\\.tab", group = 1)
        # Fixed column types so files with no hits (header only) can be combined with the others.
        read_tsv(f, col_types = cols(START = "i", END = "i", .default = "c")) %>%
            mutate(source_db = db_name)
    }
)

abricate_hits_amr <- abricate_hits %>% filter(source_db != "PlasmidFinder")
abricate_hits_plasmid <- abricate_hits %>% filter(source_db == "PlasmidFinder")

abricate_mincov <- snakemake@params[["abricate_mincov"]]
abricate_minid  <- snakemake@params[["abricate_minid"]]

#GeNomad
genomad_virus <- read_tsv(snakemake@input[["genomad_virus"]])
genomad_plasmid <- read_tsv(snakemake@input[["genomad_plasmid"]])

genomad_regions <- bind_rows(
    # Coordinates are only given for proviruses; a whole-contig virus spans 1 to its length.
    if (nrow(genomad_virus) > 0) genomad_virus %>%
        mutate(origin = "Virus",
            coordinates = coalesce(as.character(coordinates), paste0("1-", length))) %>%
        select(seq_name, origin, coordinates, length, n_genes,
            any_of(c("virus_score", "taxonomy"))) %>%
        rename(score = virus_score),
    # geNomad plasmid summaries have no coordinates column: plasmids are whole contigs.
    if (nrow(genomad_plasmid) > 0) genomad_plasmid %>%
        mutate(origin = "Plasmid", coordinates = paste0("1-", length)) %>%
        select(seq_name, origin, coordinates, length, n_genes,
            any_of(c("plasmid_score", "conjugation_genes", "amr_genes"))) %>%
        rename(score = plasmid_score)
)

if (nrow(genomad_regions) > 0) {
    genomad_regions <- genomad_regions %>%
        separate(coordinates, into = c("genomad_start", "genomad_end"), 
            sep = "-", convert = TRUE, remove = FALSE)
} else {
    genomad_regions <- tibble(
        seq_name = character(), origin = character(),
        coordinates = character(), length = integer(),
        n_genes = integer(), score = numeric(),
        genomad_start = integer(), genomad_end = integer()
    )
}

#DefenseFinder
defense_genes <- read_tsv(snakemake@input[["defensefinder_genes"]], col_types = cols(.default = "c"))
defense_hmmer <- read_tsv(snakemake@input[["defensefinder_hmmer"]], col_types = cols(.default = "c"))

defense_genes_full <- defense_genes %>%
    left_join(
        bakta_tsv %>% select('Locus Tag', 'Gene', 'Product'),
        by = c("hit_id" = "Locus Tag")
    ) %>%
    mutate(system = str_remove(sys_id, "^bakta_")) %>%
    select(
        'Locus Tag' = hit_id, Gene, Product,
        System = system, Type = type, Subtype = subtype,
        Component = gene_name, 'E-value' = hit_i_eval, Coverage = hit_profile_cov
    )

# HMMER hits of proteins that are not part of any detected system (partial or unassigned hits)
defense_hmmer_full <- defense_hmmer %>%
    anti_join(defense_genes, by = "hit_id") %>%
    left_join(
        bakta_tsv %>% select('Locus Tag', 'Gene', 'Product'),
        by = c("hit_id" = "Locus Tag")
   ) %>%
    select(
        'Locus Tag' = hit_id, Gene, Product,
        Component = gene_name, 'E-value' = i_eval, Coverage = hit_profile_cov
    )

#ISEScan
isescan_file <- snakemake@input[["isescan_tsv"]]
isescan <- if(file.size(isescan_file) > 0){
    read_tsv(isescan_file, col_types = cols(.default = "c"))
} else {
    tibble(seqID = character(), family = character(), isBegin = character(), isEnd = character(),
        isLen = character(), ncopy4is = character(), irLen = character(), `E-value` = character(),
        type = character())
}
isescan <- isescan %>%
    mutate(
        across(c(isBegin, isEnd, isLen, ncopy4is), as.integer),
        Completeness = if_else(type == "c", "complete", "partial")
    )

#Integron Finder
integron_file <- snakemake@input[["integrons"]]
integron_elements <- read_tsv(integron_file, comment = "#", col_types = cols(.default = "c"))
if (ncol(integron_elements) == 0){
    integron_elements <- tibble(ID_integron = character(), ID_replicon = character(), element = character(),
    pos_beg = character(), pos_end = character(), strand = character(), evalue = character(),
    type_elt = character(), annotation = character(), model = character(), type = character())
}
integron_elements <- integron_elements %>%
    mutate(across(c(pos_beg, pos_end), as.integer))

integrons <- integron_elements %>%
    group_by(Integron = ID_integron, Contig = ID_replicon) %>%
    summarise(
        Type = first(type),
        Start = min(pos_beg),
        End = max(pos_end),
        Integrase = if_else(any(annotation == "intI"), "yes", "no"),
        'attC sites' = sum(type_elt == "attC"),
        'Cassette proteins' = sum(type_elt == "protein" & annotation != "intI"),
        .groups = "drop"
    )

#CONJScan
read_conjscan <- function(path) {
    lines <- readLines(path)
    data_lines <- lines[!startsWith(lines, "#") & lines != ""]
    if (length(data_lines) == 0) {
        return(tibble(hit_id = character(), model_fqn = character(), sys_id = character(),
            sys_wholeness = character(), gene_name = character(), hit_status = character()))
    }
    read_tsv(I(paste(data_lines, collapse = "\n")), col_types = cols(.default = "c"))
}

# Contigs classified as plasmids by geNomad. A PlasmidFinder replicon gene alone does not make a contig
# a plasmid: it can sit in a chromosome (e.g. an integrated plasmid), so it is not used here.
plasmid_contigs <- as.character(genomad_plasmid$seq_name)

conjscan_genes <- bind_rows(
    read_conjscan(snakemake@input[["conjscan_chromosome"]]) %>% mutate(modelset = "Chromosome"),
    read_conjscan(snakemake@input[["conjscan_plasmids"]]) %>% mutate(modelset = "Plasmid")
) %>%
    left_join(
        bakta_tsv %>% select('Locus Tag', 'Sequence Id', Start, Stop, Gene, Product),
        by = c("hit_id" = "Locus Tag")
    ) %>%
    mutate(on_plasmid = `Sequence Id` %in% plasmid_contigs) %>%
    filter((on_plasmid & modelset == "Plasmid") | (!on_plasmid & modelset == "Chromosome")) %>%
    mutate(
        system_type = str_extract(model_fqn, "[^/]+$"),
        likely_element = case_when(
            str_starts(system_type, "dCONJ") ~ "Decayed conjugation system",
            str_starts(system_type, "MOB") & on_plasmid ~ "Mobilizable plasmid",
            str_starts(system_type, "MOB") & !on_plasmid ~ "Likely integrative mobilizable element (IME)",
            on_plasmid ~ "Conjugative plasmid",
            TRUE ~ "Likely integrative conjugative element (ICE)"
        )
    )

conjscan_systems <- conjscan_genes %>%
    group_by(System = sys_id) %>%
    summarise(
        Type = first(system_type),
        `Likely element` = first(likely_element),
        Contig = first(`Sequence Id`),
        Start = min(Start), End = max(Stop),
        Completeness = first(sys_wholeness),
        Genes = n(),
        `Locus tags` = paste(hit_id, collapse = ", "),
        .groups = "drop"
    )

#REBASE
rebase_lines <- readLines(snakemake@input[["rebase_hits"]])
rebase_hits <- str_split_fixed(rebase_lines, "\t", 9) %>%
    as_tibble(.name_repair = ~ c("Locus Tag", "enzyme", "identity", "aln_length", "qlen", "slen", "evalue", "bitscore", "title")) %>%
    mutate(
        across(c(identity, aln_length, qlen, bitscore), as.numeric),
        coverage = round(100 * aln_length / qlen, 1),
        enzyme = str_remove(enzyme, "^REBASE:"),
        enzyme_type = str_trim(str_match(title, "EnzType:([^\t]*)")[, 2]),
        organism = str_trim(str_match(title, "OrgName:([^\t]*)")[, 2])
    ) %>%
    select(-title)

rebase_best <- rebase_hits %>%
    group_by(`Locus Tag`) %>%
    slice_max(bitscore, n = 1, with_ties = FALSE) %>%
    ungroup()

rebase_version <- readLines(snakemake@input[["rebase_version"]])

#PLSDB
plsdb_file <- snakemake@input[["plsdb_hits"]]
plsdb_hits <- if (file.size(plsdb_file) > 0) {
    read_tsv(plsdb_file, col_names = c("Locus Tag", "NUCCORE_ACC", "identity", "aln_length", "qlen", "slen", "evalue", "bitscore"),
        col_types = cols(.default = "c")) %>%
        mutate(across(c(identity, aln_length, qlen, bitscore), as.numeric),
            coverage = round(100 * aln_length / qlen, 1))
} else {
    tibble(`Locus Tag` = character(), NUCCORE_ACC = character(), identity = numeric(), aln_length = numeric(),
        qlen = numeric(), slen = character(), evalue = character(), bitscore = numeric(), coverage = numeric())
}

plsdb_meta <- read_csv(snakemake@input[["plsdb_nuccore"]], col_types = cols(.default = "c")) %>%
    select(NUCCORE_ACC, NUCCORE_Description, TAXONOMY_UID, BIOSAMPLE_UID) %>%
    left_join(read_csv(snakemake@input[["plsdb_taxonomy"]], col_types = cols(.default = "c")) %>%
        select(TAXONOMY_UID, TAXONOMY_genus, TAXONOMY_species), by = "TAXONOMY_UID") %>%
    left_join(read_csv(snakemake@input[["plsdb_biosample"]], col_types = cols(.default = "c")) %>%
        select(BIOSAMPLE_UID, LOCATION_name), by = "BIOSAMPLE_UID") %>%
    left_join(read_csv(snakemake@input[["plsdb_typing"]], col_types = cols(.default = "c")) %>%
        select(NUCCORE_ACC, `rep_type(s)`, predicted_mobility), by = "NUCCORE_ACC")

# One row per gene and plasmid: BLAST can match a gene to the same plasmid in several pieces, keep the best one,
# so counts of plasmids, host genera, countries and mobility are per plasmid, not per piece
plsdb_annotated <- plsdb_hits %>%
    group_by(`Locus Tag`, NUCCORE_ACC) %>%
    slice_max(bitscore, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    left_join(plsdb_meta, by = "NUCCORE_ACC") %>%
    # Country only (the location can also contain the city or institute after a comma)
    mutate(country = str_trim(str_remove(LOCATION_name, ",.*")))

top_values <- function(x, n = 5) {
    counts <- sort(table(x[!is.na(x) & x != "" & x != "-"]), decreasing = TRUE)
    if (length(counts) == 0) return("-")
    paste0(names(head(counts, n)), " (", head(counts, n), ")", collapse = ", ")
}

plsdb_genes <- plsdb_annotated %>%
    group_by(`Locus Tag`) %>%
    summarise(
        `PLSDB plasmids` = n_distinct(NUCCORE_ACC),
        `Best identity` = max(identity),
        `Host genera` = top_values(TAXONOMY_genus),
        Countries = top_values(country),
        Mobility = top_values(predicted_mobility),
        .groups = "drop"
    )

plsdb_best <- plsdb_annotated %>%
    group_by(`Locus Tag`) %>%
    slice_max(bitscore, n = 1, with_ties = FALSE) %>%
    ungroup()

plsdb_version <- readLines(snakemake@input[["plsdb_version"]])

#Metagraph
run_metagraph <- isTRUE(snakemake@params[["run_metagraph"]])

# If metagraph was not run, there is no JSON file, simply create empty list.
metagraph_raw <- if (run_metagraph) {
    fromJSON(snakemake@input[["metagraph"]], simplifyVector = FALSE)
} else {
    list()
}

# Value of a MetaGraph field, or NA if it is missing or empty
mg_val <- function(x) if (is.null(x) || length(x) == 0 || identical(x, "")) NA else x

# All MetaGraph hits, one row per gene and matching sample
metagraph_all <- map_dfr(metagraph_raw, function(entry) {
    map_dfr(entry$raw_results$results, function(r) {
        td <- r$table_data
        tibble(
            query            = entry$query_id,
            sequence_id      = as.character(mg_val(td$sequence_id)),
            organism         = as.character(mg_val(td$organism)),
            normalized_score = as.numeric(mg_val(td$normalized_score)),
            database         = as.character(mg_val(td$database)),
            country          = as.character(mg_val(td$country)),
            continent        = as.character(mg_val(td$continent)),
            isolation_source = as.character(mg_val(td$isolation_source)),
            host             = as.character(mg_val(td$host)),
            collection_year  = as.integer(mg_val(td$collection_year)),
            latitude         = as.numeric(mg_val(r$latitude)),
            longitude        = as.numeric(mg_val(r$longitude)),
            sequence_url     = as.character(mg_val(td$sequence_url)),
            biosample        = as.character(mg_val(td$biosample))
        )
    })
})

# Keeps the expected columns when MetaGraph returned nothing
metagraph_template <- tibble(
    query = character(), sequence_id = character(), organism = character(),
    normalized_score = numeric(), database = character(), country = character(),
    continent = character(), isolation_source = character(), host = character(),
    collection_year = integer(), latitude = numeric(), longitude = numeric(),
    sequence_url = character(), biosample = character()
)
metagraph_all <- bind_rows(metagraph_template, metagraph_all) %>%
    mutate(
        genus = word(organism, 1),
        # Matches that name no real organism (metagenomes, "uncultured bacterium", ...)
        specific = !is.na(organism) &
            !str_detect(organism, regex("metagenome|bacterium|uncultured|unidentified", ignore_case = TRUE))
    )

# Best hit per gene; genes without hits keep one row with NA
metagraph_top <- tibble(query = map_chr(metagraph_raw, "query_id")) %>%
    left_join(
        metagraph_all %>%
            group_by(query) %>%
            slice_max(normalized_score, n = 1, with_ties = FALSE) %>%
            ungroup(),
        by = "query"
    )

n_metagraph_queried <- nrow(metagraph_top)
has_metagraph_hits  <- any(!is.na(metagraph_top$organism))

# Genes selected for MetaGraph (with the reason each was selected) and requested genes/regions
selected_genes <- if (run_metagraph) {
    read_tsv(snakemake@input[["selected_genes"]], col_types = cols(.default = "c"))
} else {
    tibble(query = character(), gene = character(), product = character(), selected_by = character())
}
not_found <- if (run_metagraph) readLines(snakemake@input[["not_found"]]) else character()

# Add gene name, product and selection reason next to the gene ID in the MetaGraph tables
metagraph_top <- metagraph_top %>%
    left_join(selected_genes, by = "query") %>%
    relocate(gene, product, selected_by, .after = query)
metagraph_all <- metagraph_all %>%
    left_join(selected_genes, by = "query") %>%
    relocate(gene, product, selected_by, .after = query)

# Genus of the sample: the genus that the most queried genes match best
sample_genus <- metagraph_top %>%
    filter(specific) %>%
    count(genus, sort = TRUE) %>%
    slice_head(n = 1) %>%
    pull(genus)
if (length(sample_genus) == 0) sample_genus <- NA_character_

# Per gene: how many of its matches come from genera other than the sample's own
metagraph_gene_range <- metagraph_all %>%
    filter(specific) %>%
    group_by(query, gene, product, selected_by) %>%
    summarise(
        `Matches` = n(),
        `Genera` = n_distinct(genus),
        `Other genera (%)` = round(100 * mean(genus != sample_genus)),
        `Top other genera` = top_values(genus[genus != sample_genus], 3),
        .groups = "drop"
    ) %>%
    arrange(desc(`Other genera (%)`), desc(`Matches`))

# gene_summary: every CDS with one column per kind of evidence (NA = no evidence).
overlap_label <- function(contig, s, e, regions) {
    hit <- regions$label[regions$contig == contig & regions$start < e & regions$end > s]
    if (length(hit) == 0) NA_character_ else paste(unique(hit), collapse = "; ")
}

amr_regions <- abricate_hits_amr %>%
    transmute(contig = SEQUENCE, start = START, end = END, label = GENE)
replicon_regions <- abricate_hits_plasmid %>%
    transmute(contig = SEQUENCE, start = START, end = END, label = GENE)
is_regions <- isescan %>%
    transmute(contig = seqID, start = isBegin, end = isEnd,
        label = paste0(family, " (", Completeness, ")"))
integron_regions <- integrons %>%
    transmute(contig = Contig, start = Start, end = End,
        label = paste0(Integron, " (", Type, ")"))

prophage_regions <- genomad_regions %>%
    filter(origin == "Virus") %>%
    transmute(contig = str_remove(seq_name, "\\|.*"), start = genomad_start,
        end = genomad_end, label = seq_name)

defense_by_gene <- defense_genes_full %>%
    group_by(`Locus Tag`) %>%
    summarise(Defense = paste(unique(paste0(Type, " (", Component, ")")), collapse = "; "),
        .groups = "drop")
conj_by_gene <- conjscan_genes %>%
    group_by(`Locus Tag` = hit_id) %>%
    summarise(Conjugative = paste(unique(paste0(system_type, " - ", likely_element)), collapse = "; "),
        .groups = "drop")
metagraph_by_gene <- metagraph_top %>%
    filter(!is.na(organism)) %>%
    distinct(query, .keep_all = TRUE) %>%
    select(`Locus Tag` = query, `Closest organism` = organism)

# Identify genes associated with COG category V (defense mechanisms) and COG category X (mobilome) from both Bakta annotations and EggNOG-mapper results.
cog_v_genes <- union(
    bakta_tsv %>% filter(str_detect(DbXrefs, "COG:V")) %>% pull(`Locus Tag`),
    eggnog_combined %>% filter(str_detect(COG_category, "V")) %>% pull(query)
)
cog_x_genes <- union(
    bakta_tsv %>% filter(str_detect(DbXrefs, "COG:X")) %>% pull(`Locus Tag`),
    eggnog_combined %>% filter(str_detect(COG_category, "X")) %>% pull(query)
)

# Mobility genes: COG X (mobilome) or a product name typical of mobile element genes
mobility_pattern <- "transposase|integrase|recombinase|resolvase|invertase"

gene_summary <- bakta_tsv %>%
    filter(Type == "cds") %>%
    select(`Locus Tag`, Contig = `Sequence Id`, Start, Stop, Strand, Gene, Product) %>%
    left_join(eggnog_combined %>% select(`Locus Tag` = query, COG = COG_category), by = "Locus Tag") %>%
    left_join(defense_by_gene, by = "Locus Tag") %>%
    left_join(rebase_best %>% select(`Locus Tag`, REBASE = enzyme_type), by = "Locus Tag") %>%
    left_join(conj_by_gene, by = "Locus Tag") %>%
    left_join(plsdb_genes %>% select(`Locus Tag`, `PLSDB plasmids`), by = "Locus Tag") %>%
    left_join(metagraph_by_gene, by = "Locus Tag") %>%
    mutate(
        Location     = if_else(Contig %in% plasmid_contigs, "plasmid", "chromosome"),
        AMR          = pmap_chr(list(Contig, Start, Stop), overlap_label, regions = amr_regions),
        `IS element` = pmap_chr(list(Contig, Start, Stop), overlap_label, regions = is_regions),
        Integron     = pmap_chr(list(Contig, Start, Stop), overlap_label, regions = integron_regions),
        Prophage     = pmap_chr(list(Contig, Start, Stop), overlap_label, regions = prophage_regions),
        Replicon     = pmap_chr(list(Contig, Start, Stop), overlap_label, regions = replicon_regions),
        `Mobility gene` = `Locus Tag` %in% cog_x_genes |
            str_detect(coalesce(Product, ""), regex(mobility_pattern, ignore_case = TRUE)),
        `Defense (COG V)` = `Locus Tag` %in% cog_v_genes,
        Function = pmap_chr(list(AMR, Defense, REBASE), function(a, d, r) {
            f <- c(if (!is.na(a)) "Resistance",
                   if (!is.na(d)) "Defense system",
                   if (!is.na(r)) "Restriction-modification")
            if (length(f) == 0) NA_character_ else paste(f, collapse = "; ")
        }),
        `Mobile element` = pmap_chr(list(Location, `IS element`, Integron, Conjugative, Prophage),
            function(loc, is, int, conj, pro) {
            m <- c(if (loc == "plasmid") "plasmid",
                   if (!is.na(is))   "IS element",
                   if (!is.na(int))  "integron",
                   if (!is.na(conj)) "conjugative element",
                   if (!is.na(pro))  "prophage")
            if (length(m) == 0) NA_character_ else paste(m, collapse = "; ")
        })
    ) %>%
    relocate(Function, `Mobile element`, .after = Product)

genes_of_interest <- gene_summary %>%
    filter(!is.na(Function)) %>%
    arrange(is.na(`Mobile element`), Function)

# Values the report pages need (they have no snakemake object)
sample_name   <- snakemake@params[["sample"]]
groups        <- unlist(snakemake@params[["groups"]])
genes         <- unlist(snakemake@params[["genes"]])
regions       <- unlist(snakemake@params[["regions"]])
report_config <- snakemake@config

# Save all objects created above (tables and helper functions) for the report pages.
# The snakemake object itself is not saved: the pages get their own.
save(list = setdiff(ls(), "snakemake"), file = snakemake@output[["data"]])