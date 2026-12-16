rule kmc_nofilt:
    input:
        "results/biosample/{ID}_paired_R1.fastq.gz",
        "results/biosample/{ID}_paired_R2.fastq.gz",
        "results/biosample/{ID}_unpaired_R1.fastq.gz",
        "results/biosample/{ID}_unpaired_R2.fastq.gz"
    output:
        list=temp("results/nofilt/kmc/{ID}_list.txt"),
        counts=temp("results/nofilt/kmc/{ID}.txt"),
        tmp_pre=temp("results/nofilt/kmc_db_{ID}.kmc_pre"),
        tmp_suf=temp("results/nofilt/kmc_db_{ID}.kmc_suf"),
        tmp_sort=temp(expand("results/nofilt/sorted_kmc_db_{{ID}}.{ext}", ext=["kmc_pre", "kmc_suf"]))
    conda:
        "../envs/kmc.yaml"
    params:
        mincount=config["mincount"],
        maxcount=config["maxcount"],
        k=config["k"],
    shell:
        """
        if [ -d "tmp_kmc_nofilt_{wildcards.ID}" ]; then
            rm -r tmp_kmc_nofilt_{wildcards.ID}
        fi

        mkdir -p results/nofilt tmp_kmc_nofilt_{wildcards.ID}

        # fastp writes --unpaired1/--unpaired2 as 0-byte files when a library
        # has no unpaired reads, and KMC aborts on such a file with
        # "Error: Unexpected end of gzip file". Unpaired reads are optional,
        # so list only the inputs that actually hold data and fail loudly if
        # nothing is left.
        for f in {input}; do
            if [ -s "$f" ]; then
                echo "$f"
            else
                echo "skipping empty input: $f" >&2
            fi
        done > {output.list}

        if [ ! -s {output.list} ]; then
            echo "ERROR: no non-empty FASTQ input for {wildcards.ID}" >&2
            exit 1
        fi

        bash scripts/check_gzip_inputs.sh $(cat {output.list})

        kmc -sm -m25 -t{threads} -ci{params.mincount} -cs{params.maxcount} -k{params.k} @{output.list} results/nofilt/kmc_db_{wildcards.ID} tmp_kmc_nofilt_{wildcards.ID}

        kmc_tools -t{threads} transform results/nofilt/kmc_db_{wildcards.ID} sort results/nofilt/sorted_kmc_db_{wildcards.ID}

        kmc_tools -t{threads} transform results/nofilt/sorted_kmc_db_{wildcards.ID} dump -s {output.counts}

        rm -r tmp_kmc_nofilt_{wildcards.ID}
        """


rule kmc_combine_dbs_nofilt:
    input:
        pre=expand("results/nofilt/kmc_db_{ID}.kmc_pre", ID=get_unique_biosample_from_species),
        suf=expand("results/nofilt/kmc_db_{ID}.kmc_suf", ID=get_unique_biosample_from_species)
    output:
        db=temp(expand("results/nofilt/kmc_combine_dbs/{{species}}.{suffix}", suffix=["kmc_pre", "kmc_suf"])),
        complex=temp("results/nofilt/kmc_combine_dbs/{species}.complex")
    conda:
        "../envs/kmc.yaml"
    shell:
        """
        mkdir -p results/nofilt/kmc_combine_dbs

        {{
            echo "INPUT:"
            printf '%s\\n' {input.pre} | grep '\\.kmc_pre$' | sed 's/\\.kmc_pre$//' | awk '{{print "set" NR " = " $0 " -ci1"}}'
            echo "OUTPUT:"
            printf "results/nofilt/kmc_combine_dbs/{wildcards.species} = "
            printf '%s\\n' {input.pre} | grep '\\.kmc_pre$' | sed 's/\\.kmc_pre$//' | awk '{{printf "%sset%d", (NR>1?" + ":""), NR}} END{{print ""}}'
            echo "OUTPUT_PARAMS:"
            echo "-cs10000000000"
        }} > {output.complex}

        kmc_tools -t{threads} complex {output.complex}
        """


rule dump_combined_kmers_nofilt:
    input:
        expand("results/nofilt/kmc_combine_dbs/{{species}}.{suffix}", suffix=["kmc_pre", "kmc_suf"]),
    output:
        temp("results/nofilt/dump_combined_kmers/{species}.txt"),
    conda:
        "../envs/kmc.yaml"
    shell:
        """
        kmc_tools transform results/nofilt/kmc_combine_dbs/{wildcards.species} dump -s {output}
        """


rule prejoin_nofilt:
    input:
        comb=expand("results/nofilt/dump_combined_kmers/{species}.txt", species=get_species_from_biosample),
        sample="results/nofilt/kmc/{ID}.txt"
    output:
        temp("results/nofilt/prejoin/{ID}.txt")
    shell:
        "join -t $'\t' -a1 -a2 -e '0' -o auto {input.comb} {input.sample} | cut -f 3 > {output}"


def get_prejoin_group(wildcards):
    """Prejoin files for one paste group."""
    ids = get_unique_biosample_from_species(wildcards)
    g = int(wildcards.group)
    size = config["paste_group_size"]
    return expand("results/nofilt/prejoin/{ID}.txt", ID=ids[g * size:(g + 1) * size])


rule paste_nofilt_group:
    input:
        get_prejoin_group
    output:
        temp("results/nofilt/paste_groups/{species}.{group}.txt")
    shell:
        """
        paste {input} > {output}
        """


rule paste_nofilt:
    input:
        kmer_list="results/nofilt/dump_combined_kmers/{species}.txt",
        groups=expand("results/nofilt/paste_groups/{{species}}.{group}.txt", group=get_paste_groups)
    output:
        "results/nofilt/paste/{species}.txt.gz"
    shell:
        """
        paste <(cut -f 1 {input.kmer_list}) {input.groups} | pigz -p {threads} > {output}
        """


rule subset_kmer_table_nofilt:
    input:
        "results/nofilt/paste/{species}.txt.gz"
    output:
        table="results/nofilt/subset/kmer_tables/{species}.txt",
        # provenance of the sampler (hash threshold, seed, rows kept) so a
        # table's selection scheme is auditable next to the table itself
        info="results/nofilt/subset/kmer_tables/{species}_subset_info.txt"
    params:
        num_kmers_kept=config["num_kmers_kept"],
        # "threshold" (one pass, expected row count) or "bottomk" (two passes,
        # exact row count); see the bigK.py subset subcommand
        method=config.get("subset_method", "threshold"),
        seed=1
    # the subset sampler imports mmh3/joblib, which the snakemake base env
    # (setup.yaml) does not pin; run it in the same env as the distance rule
    conda:
        "../envs/cbf.yaml"
    shell:
        """
        python scripts/bigK.py subset --input {input} --output {output.table} \
            --info {output.info} --method {params.method} \
            --target {params.num_kmers_kept} --seed {params.seed} \
            --seperator $'\t' --threads {threads}
        """


rule subset_kmer_distances_nofilt:
    input:
        "results/nofilt/subset/kmer_tables/{species}.txt"
        #"results/nofilt/paste/{species}.txt.gz"
    output:
        dist="results/nofilt/subset/kmer_distances/{species}_dist.txt",
        # the per-sample sums and per-sample nonzero counts are needed by the
        # k-mer spectrum rule (depth estimates); declare them so the DAG can
        # produce them for species whose distance pass predates this output
        sums="results/nofilt/subset/kmer_distances/{species}_sums.txt",
        non_zero="results/nofilt/subset/kmer_distances/{species}_non_zero.txt"
        #"results/nofilt/kmer_distances/{species}_dist.txt"
    conda:
        "../envs/cbf.yaml"
    shell:
        """
        python scripts/bigK.py analyze --input {input} --prefix $(echo {output.dist} | sed 's:_dist.txt::g') --threads {threads} --seperator ' ' --no-kmer-column
        """


# K-mer incidence spectra (tier 2): h(k) at each depth standardization point and
# count threshold, plus the sampling-based rarefaction curve and the neutral
# (Ewens) comparison curve. These are accumulated inside the full-table distance
# pass (kmer_distances_nofilt) rather than in a separate rule, so the same cells
# and the same per-sample sums feed both analyses and the table is read once.
# The reference .fai comes from the jules reference_genome_path directory and
# supplies the genome size G for depth standardization. Because the table is
# full, no subset scaling is applied: the depth totals are used as-is and the
# row count comes from the streaming pass. The c-thresholded and d>0 incidence
# files are byproducts of the tracked outputs.
#
# The parser is config["kmer_reader"]: pandas by default; "polars" is
# experimental (only ~13% faster on very wide tables and slower on narrow
# ones), so keep pandas unless a benchmark on the specific table says otherwise.
SPECTRUM_DEPTHS = [0, 0.5, 1, 2, 4]
# a single threshold (equal to SPECTRUM_BASE_COUNT) means only the base
# spectra are written; no c-thresholded `_c<c>` incidence files
SPECTRUM_COUNTS = [1]
# Count threshold that defines "present" for the base spectrum (the one feeding
# the union size, rarefaction and Ewens comparison). Kept in config so the
# definition travels with the run; 1 means any count above zero.
SPECTRUM_BASE_COUNT = int(config.get("spectrum_base_count", 1))


def spectrum_depth_labels():
    return ["0" if d == int(d) else str(d) for d in SPECTRUM_DEPTHS]


rule kmer_distances_nofilt:
    input:
        table="results/nofilt/paste/{species}.txt.gz",
        fai=lambda wc: os.path.join(config["reference_genome_path"], wc.species, wc.species + ".fasta.fai"),
    output:
        dist="results/nofilt/kmer_distances/{species}_dist.txt",
        # the per-sample sums are also the depth estimates for the spectra
        sums="results/nofilt/kmer_distances/{species}_sums.txt",
        # spectrum tracked outputs, written from the same pass
        info="results/nofilt/spectrum/{species}_spectrum_info.txt",
        rarefaction="results/nofilt/spectrum/{species}_rarefaction.txt",
        inc0="results/nofilt/spectrum/{species}_incidence_d0.txt",
    params:
        prefix="results/nofilt/kmer_distances/{species}",
        spectrum_prefix="results/nofilt/spectrum/{species}",
        depth_grid=",".join(str(d) for d in SPECTRUM_DEPTHS),
        count_grid=",".join(str(c) for c in SPECTRUM_COUNTS),
        base_count=SPECTRUM_BASE_COUNT,
        reader=str(config.get("kmer_reader", "pandas")),
    conda:
        "../envs/cbf.yaml"
    shell:
        """
        python scripts/bigK.py analyze --input {input.table} --prefix {params.prefix} --threads {threads} --kmer-column --seperator $'\t' --spectrum --spectrum-prefix {params.spectrum_prefix} --genome-size $(awk '{{s+=$2}} END{{print s}}' {input.fai}) --depth-grid {params.depth_grid} --count-grid {params.count_grid} --base-count {params.base_count} --reader {params.reader} --chunk-size 20000 --print-freq 200
        """


rule batch_per_species_nofilt:
    input:
        "results/nofilt/paste/{species}.txt.gz",
        "results/nofilt/subset/kmer_distances/{species}_dist.txt",
        expand("results/fastp/post_trim/{ID}.json", ID=lookup(query="Species == '{species}'", within=reads, cols="Run"))
    output:
        touch("results/nofilt/batch_tracker/{species}.done")
