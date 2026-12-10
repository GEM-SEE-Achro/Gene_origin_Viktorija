rule rebase_db:
    output:
        db = os.path.join(config["rebase"]["db"], "protein_org_seqs.txt"),
        v = os.path.join(config["rebase"]["db"], "download_date.txt")
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        curl -sSf -o {output.db} ftp://ftp.neb.com/pub/rebase/protein_org_seqs.txt
        date +%F > {output.v}
        """

rule rebase_db_update:
    input:
        db = os.path.join(config["rebase"]["db"], "protein_org_seqs.txt")
    output:
        flag_done = temp("rebase_update.done")
    params:
        v = os.path.join(config["rebase"]["db"], "download_date.txt")
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        curl -sSf -o {input.db}.new ftp://ftp.neb.com/pub/rebase/protein_org_seqs.txt
        mv {input.db}.new {input.db}
        date +%F > {params.v}
        touch {output.flag_done}
        """

rule rebase_d_db:
    input:
        db = os.path.join(config["rebase"]["db"], "protein_org_seqs.txt"),
        update_flag = "rebase_update.done" if config["rebase"]["update"] else []
    output:
        d_db = os.path.join(config["rebase"]["db"], "rebase.dmnd")
    params:
        clean = os.path.join(config["rebase"]["db"], "protein_org_seqs.clean.faa")
    threads:
        config["rebase"]["threads"]
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        sed -n '/^>/,$p' {input.db} | sed -e 's/<>//g' -e '/^$/d' -e '/^>/!s/ //g' \
            | awk '/^>/ {{h = $0; next}} h != "" {{print h; h = ""}} {{print}}' > {params.clean}

        diamond makedb --in {params.clean} -d {output.d_db} --threads {threads}
        rm {params.clean}
        """ 

rule rebase_search:
    input:
        faa = "results/{sample}/bakta/bakta.faa",
        d_db = os.path.join(config["rebase"]["db"], "rebase.dmnd")
    output:
        hits = "results/{sample}/rebase/rebase_hits.tsv"
    params:
        minid = config["rebase"]["minid"],
        mincov = config["rebase"]["mincov"]
    threads:
        config["rebase"]["threads"]
    conda:
        "../envs/db_search.yaml"
    shell:
        """
        diamond blastp -d {input.d_db} -q {input.faa} -o {output.hits} --threads {threads} \
            --id {params.minid} --query-cover {params.mincov} \
            --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore stitle
        """