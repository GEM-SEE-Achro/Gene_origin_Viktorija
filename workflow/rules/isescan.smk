rule isescan:
    input:
        fna = "results/{sample}/bakta/bakta.fna"
    output:
        sum = "results/{sample}/isescan/bakta/bakta.fna.sum",
        tsv = "results/{sample}/isescan/bakta/bakta.fna.tsv"
    params:
        outdir = "results/{sample}/isescan"
    threads:
        config["isescan"]["threads"]
    conda:
        "../envs/isescan.yaml"
    shell:
        """
        # Creating temp directory so files would not be overwritten
        fna=$(realpath {input.fna})
        outdir=$(realpath -m {params.outdir})
        tmpdir={resources.tmpdir}/isescan_{wildcards.sample}

        rm -rf "$tmpdir"
        mkdir -p "$tmpdir"
        (cd "$tmpdir" && isescan.py --seqfile "$fna" --output "$outdir" --nthread {threads})
        rm -rf "$tmpdir"

        # create empty files when theres no results
        [ -f {output.tsv} ] || touch {output.tsv}
        [ -f {output.sum} ] || touch {output.sum}
        """
