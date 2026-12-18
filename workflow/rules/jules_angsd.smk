# ANGSD per-sample heterozygosity for the jules track, run on the pipeline's own duplicate-marked BAMs
# (results/mark_reads/{srr}.bam). The ANGSD / realSFS commands and the heterozygosity formula are the
# same as the standalone workflow/scripts/angsd/angsd_heterozygosity_per_sample.sh (GL 1, unique reads,
# proper pairs, MAPQ/BQ >= 20, -C 50, -setMinDepth 4, -setMaxDepth 3x the sample's mean depth).
#
# Checks differ from the standalone script on purpose: the sample must reach the 4x floor, an empty or
# unusable SFS fails the job (it can never be mistaken for a finished sample), and no row is ever written
# with a blank heterozygosity.
#
# Separate target: `snakemake ... jules_angsd_only`. Not part of jules_only / jules_roh_only /
# jules_msmc2_only, so existing runs are unaffected.

ANGSD_MIN_COV = 4
# Very deep samples (e.g. SAMN11634134 at ~1230x, 6.8 billion reads) would run for days and are not a
# single normal individual; fail fast instead of burning a 48 h allocation.
ANGSD_MAX_COV = 250

# Memory needed does NOT scale smoothly with genome size or depth: Cornus_kousa (780 Mb, 19.6x) used
# under 1 GB RSS after 22h, while Cymbidium_tracyanum (3.79 Gb, only 48.9x -- so a modest -setMaxDepth)
# OOM-killed at 128G, and Gossypium_ekmanianum OOM-killed at 64G. A flat mem_mb for all 23 samples either
# wastes memory on everyone else or still isn't enough for these two. Give the known giants a high
# override (close to a savio4_htc node's ~257G total) and everyone else the standalone script's
# original 64G, which worked broadly before. If a new sample OOMs, add its Run ID here rather than
# raising the default for everyone.
ANGSD_HIGH_MEM_SAMPLES = {
    "SRR30285914",   # Cymbidium_tracyanum, 3.79 Gb genome -- OOM'd at 128G
    "SAMN19790799",  # Gossypium_ekmanianum -- OOM'd at 64G
}


def jules_angsd_mem_mb(wildcards):
    return 220000 if wildcards.srr in ANGSD_HIGH_MEM_SAMPLES else 64000


rule jules_angsd_het:
    input:
        ref=expand(
            "{path_start}{ref}/{ref}.fasta",
            path_start=config["reference_genome_path"],
            ref=lookup(query="Run == '{srr}'", within=reads, cols="Species"),
        ),
        fai=expand(
            "{path_start}{ref}/{ref}.fasta.fai",
            path_start=config["reference_genome_path"],
            ref=lookup(query="Run == '{srr}'", within=reads, cols="Species"),
        ),
        bam="results/mark_reads/{srr}.bam",
        cov="results/coverages/{srr}.50k.coverage.txt"
    output:
        sfs="results/angsd_het/{srr}/{srr}_mincov4.sfs",
        het="results/angsd_het/{srr}.het.csv"
    conda:
        "../envs/angsd.yaml"
    threads: 4
    resources:
        # Caps how many of these run at once (angsd_slots pool in profiles/default/config.yaml).
        angsd_slots=1,
        # NOTE: nothing in profiles/default/config.yaml's set-resources overrides mem_mb for this
        # rule -- a profile override would take precedence over this lambda and defeat it.
        mem_mb=jules_angsd_mem_mb
    params:
        min_cov=ANGSD_MIN_COV,
        max_cov=ANGSD_MAX_COV
    shell:
        # The mincov4 in the output names is the same value as params.min_cov (ANGSD_MIN_COV above).
        # The large .saf files are removed at the end; only the SFS and the one-row CSV are kept.
        """
        avg=$(awk '{{print $3}}' {input.cov})
        if [[ -z "$avg" ]]; then
            echo "Error: could not read average depth for {wildcards.srr} from {input.cov}" >&2
            exit 1
        fi
        if ! awk -v a="$avg" -v m={params.min_cov} 'BEGIN {{exit !(a+0 >= m)}}'; then
            echo "Sample {wildcards.srr} has average depth ${{avg}}x, below the {params.min_cov}x ANGSD floor." >&2
            exit 1
        fi
        if ! awk -v a="$avg" -v m={params.max_cov} 'BEGIN {{exit !(a+0 <= m)}}'; then
            echo "Sample {wildcards.srr} has average depth ${{avg}}x, above the {params.max_cov}x ANGSD ceiling -- not run." >&2
            exit 1
        fi
        maxcov=$(awk -v a="$avg" 'BEGIN {{printf "%d", a*3}}')
        species=$(basename "$(dirname {input.ref})")

        rm -rf results/angsd_het/{wildcards.srr}
        mkdir -p results/angsd_het/{wildcards.srr}
        prefix=results/angsd_het/{wildcards.srr}/{wildcards.srr}_mincov{params.min_cov}

        angsd \\
          -i {input.bam} \\
          -GL 1 -P {threads} \\
          -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -trim 0 -C 50 \\
          -minMapQ 20 -minQ 20 \\
          -doCounts 1 -setMinDepth {params.min_cov} -setMaxDepth "$maxcov" \\
          -ref {input.ref} -anc {input.ref} \\
          -doSaf 1 \\
          -out "$prefix"

        if [[ ! -s "$prefix.saf.idx" ]]; then
            echo "Error: ANGSD produced no .saf.idx for {wildcards.srr}" >&2
            exit 1
        fi

        realSFS "$prefix.saf.idx" -P {threads} > {output.sfs}

        if [[ ! -s {output.sfs} ]]; then
            echo "Error: realSFS produced an empty SFS for {wildcards.srr}" >&2
            rm -f {output.sfs}
            exit 1
        fi

        het=$(awk '{{if(NF>=2 && ($1+$2+$3)>0) print $2/($1+$2+$3)}}' {output.sfs})
        if [[ -z "$het" ]]; then
            echo "Error: unusable SFS for {wildcards.srr}, no heterozygosity computed" >&2
            rm -f {output.sfs}
            exit 1
        fi

        {{
            echo "Species,Sample,AvgCoverage,MinCovThreshold,Heterozygosity"
            echo "${{species}},{wildcards.srr},${{avg}},{params.min_cov},${{het}}"
        }} > {output.het}

        rm -f "$prefix.saf.gz" "$prefix.saf.pos.gz" "$prefix.saf.idx"
        """
