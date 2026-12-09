rule plsdb_db:
    output:
        seqs = os.path.join(config["plsdb"]["db"], "sequences.fasta.bz2"),
        nuccore = os.path.join(config["plsdb"]["db"], "nuccore.csv"),
        taxonomy = os.path.join(config["plsdb"]["db"], "taxonomy.csv"),
        biosample = os.path.join(config["plsdb"]["db"], "biosample.csv"),
        typing = os.path.join(config["plsdb"]["db"], "typing.csv"),
        v = os.path.join(config["plsdb"]["db"], "download_date.txt")
    params:
        db = config["plsdb"]["db"]
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        curl -sSfL -o {params.db}/meta.tar.gz https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
        tar -xzf {params.db}/meta.tar.gz -C {params.db} README.md sequences.fasta.bz2 nuccore.csv taxonomy.csv biosample.csv typing.csv
        rm {params.db}/meta.tar.gz
        date +%F > {output.v}
        """

rule plsdb_db_update:
    input:
        seqs = os.path.join(config["plsdb"]["db"], "sequences.fasta.bz2")
    output:
        flag_done = temp("plsdb_update.done")
    params:
        db = config["plsdb"]["db"],
        tmp = os.path.join(config["plsdb"]["db"], "tmp_update"),
        v = os.path.join(config["plsdb"]["db"], "download_date.txt")
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        rm -rf {params.tmp} && mkdir -p {params.tmp}
        curl -sSfL -o {params.tmp}/meta.tar.gz https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
        tar -xzf {params.tmp}/meta.tar.gz -C {params.tmp} README.md sequences.fasta.bz2 nuccore.csv taxonomy.csv biosample.csv typing.csv
        rm {params.tmp}/meta.tar.gz
        mv {params.tmp}/* {params.db}/
        rmdir {params.tmp}
        date +%F > {params.v}
        touch {output.flag_done}
        """

rule plsdb_b_db:
    input:
        seqs = os.path.join(config["plsdb"]["db"], "sequences.fasta.bz2"),
        update_flag = "plsdb_update.done" if config["plsdb"]["update"] else []
    output:
        b_db = os.path.join(config["plsdb"]["db"], "plsdb.ndb")
    params:
        prefix = os.path.join(config["plsdb"]["db"], "plsdb")
    threads:
        config["plsdb"]["threads"]
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        bunzip2 -c {input.seqs} | makeblastdb -in - -dbtype nucl -out {params.prefix} -title PLSDB
        """ 

rule plsdb_search:
    input:
        ffn = "results/{sample}/bakta/bakta.ffn",
        b_db = os.path.join(config["plsdb"]["db"], "plsdb.ndb")
    output:
        hits = "results/{sample}/plsdb/plsdb_hits.tsv"
    params:
        db = os.path.join(config["plsdb"]["db"], "plsdb"),
        minid = config["plsdb"]["minid"],
        mincov = config["plsdb"]["mincov"]
    threads:
        config["plsdb"]["threads"]
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        blastn -task megablast -query {input.ffn} -db {params.db} -out {output.hits} \
            -perc_identity {params.minid} -qcov_hsp_perc {params.mincov} \
            -num_threads {threads} -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore"
        """