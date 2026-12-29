rule report_data:
    input:
        bakta_tsv = "results/{sample}/bakta/bakta.tsv",
        bakta_txt = "results/{sample}/bakta/bakta.txt",
        eggnog_annotations = "results/{sample}/eggnog/eggnog.emapper.annotations",
        eggnog_orthologs = "results/{sample}/eggnog/eggnog.emapper.seed_orthologs",
        abricate_summary = "results/{sample}/abricate/abricate_summary.tab",
        abricate_ncbi = "results/{sample}/abricate/abricate_AMRFinderPlus.tab",
        abricate_card = "results/{sample}/abricate/abricate_CARD.tab",
        abricate_resfinder = "results/{sample}/abricate/abricate_Resfinder.tab",
        abricate_plasmidfinder = "results/{sample}/abricate/abricate_PlasmidFinder.tab",
        genomad_virus = "results/{sample}/genomad/{sample}_summary/{sample}_virus_summary.tsv",
        genomad_plasmid = "results/{sample}/genomad/{sample}_summary/{sample}_plasmid_summary.tsv",
        defensefinder_genes = "results/{sample}/defensefinder/bakta_defense_finder_genes.tsv",
        defensefinder_hmmer = "results/{sample}/defensefinder/bakta_defense_finder_hmmer.tsv",
        isescan_tsv = "results/{sample}/isescan/bakta/bakta.fna.tsv",
        integrons = "results/{sample}/integron_finder/Results_Integron_Finder_bakta/bakta.integrons",
        conjscan_chromosome = "results/{sample}/conjscan/Chromosome/best_solution.tsv",
        conjscan_plasmids = "results/{sample}/conjscan/Plasmids/best_solution.tsv",
        rebase_hits = "results/{sample}/rebase/rebase_hits.tsv",
        rebase_version = os.path.join(config["rebase"]["db"], "download_date.txt"),
        plsdb_hits = "results/{sample}/plsdb/plsdb_hits.tsv",
        plsdb_nuccore = os.path.join(config["plsdb"]["db"], "nuccore.csv"),
        plsdb_taxonomy = os.path.join(config["plsdb"]["db"], "taxonomy.csv"),
        plsdb_biosample = os.path.join(config["plsdb"]["db"], "biosample.csv"),
        plsdb_typing = os.path.join(config["plsdb"]["db"], "typing.csv"),
        plsdb_version = os.path.join(config["plsdb"]["db"], "download_date.txt"),
        metagraph = "results/{sample}/metagraph/metagraph_matches.json" if config["metagraph"]["run"] else [],
        selected_genes = "results/{sample}/metagraph/selected_genes.tsv" if config["metagraph"]["run"] else [],
        not_found = "results/{sample}/metagraph/not_found.txt" if config["metagraph"]["run"] else []
    output:
        data = "results/{sample}/report_data.RData"
    params:
        sample = "{sample}",
        run_metagraph = config["metagraph"]["run"],
        abricate_mincov = config["abricate"]["mincov"],
        abricate_minid = config["abricate"]["minid"],
        groups = config["metagraph"]["select"]["groups"],
        genes = config["metagraph"]["select"]["genes"],
        regions = lambda wc: config["metagraph"]["select"]["regions"].get(wc.sample, [])
    conda:
        "../envs/r_report.yaml"
    script:
        "../scripts/report_data.R"

rule report_site:
    input:
        data = "results/{sample}/report_data.RData",
        pages = glob.glob("scripts/report_site/*")
    output:
        directory("results/{sample}/report")
    params:
        sample = "{sample}",
        site_src = "scripts/report_site",
        work_dir = "results/{sample}/report_src"
    conda:
        "../envs/r_report.yaml"
    script:
        "../scripts/render_site.R"