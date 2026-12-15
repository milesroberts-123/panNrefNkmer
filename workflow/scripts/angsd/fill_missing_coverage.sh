#!/bin/bash

# Find .dedup.bam files that have no <sample>.50k.coverage.txt next to them, and optionally compute it
# with the same command the pipeline uses (samtools depth -a | awk, writing "Average = X").
# The ANGSD heterozygosity and pi scripts silently drop any sample without that file, so run this
# before rerunning them.
#
# Usage:
#   ./fill_missing_coverage.sh <species_pattern> [<species_pattern> ...]            # dry run: list only
#   ./fill_missing_coverage.sh --submit <species_pattern> [<species_pattern> ...]    # also submit the jobs
# A pattern is matched against the species name and may contain a glob, e.g. 'Eucalyptus_*'.
# Both trees are searched: $POSTROT/SPECIES_PROCESSING_GOAT and $POSTROT/gatk_results.
# Environment (optional): POSTROT (default /global/scratch/projects/fc_moilab/julesperez/post_rot)

SUBMIT=0
if [ "${1:-}" = "--submit" ]; then SUBMIT=1; shift; fi
if [ $# -lt 1 ]; then
    echo "Usage: $0 [--submit] <species_pattern> [...]   (e.g. 'Eucalyptus_*')"
    exit 1
fi

POSTROT="${POSTROT:-/global/scratch/projects/fc_moilab/julesperez/post_rot}"
OUT_DIR="${OUT_DIR:-$PWD}"
TODO="${OUT_DIR}/missing_coverage_todo.tsv"
> "$TODO"

for tree in "$POSTROT/SPECIES_PROCESSING_GOAT" "$POSTROT/gatk_results"; do
    [ -d "$tree" ] || continue
    for pattern in "$@"; do
        for dir in "$tree"/${pattern}_aligned_to_*; do
            [ -d "$dir/mapped" ] || continue
            species=$(basename "$dir"); species=${species%%_aligned_to_*}
            for bam in "$dir"/mapped/*.dedup.bam; do
                [ -e "$bam" ] || continue
                sample=$(basename "$bam" .dedup.bam)
                cov="$dir/logs/${sample}.50k.coverage.txt"
                # present and holding a positive number = fine; empty, nan/inf or zero = missing
                if [ -s "$cov" ] && awk '/Average =/ && $3+0==$3 && $3>0 {ok=1} END{exit !ok}' "$cov"; then continue; fi
                mkdir -p "$dir/logs"
                printf '%s\t%s\t%s\t%s\n' "$species" "$sample" "$bam" "$cov" >> "$TODO"
            done
        done
    done
done

n=$(wc -l < "$TODO")
echo "BAMs with no usable coverage file: $n   (list: $TODO)"
cut -f1 "$TODO" | sort | uniq -c | sort -rn | head -40

if [ "$n" -eq 0 ]; then exit 0; fi
if [ "$SUBMIT" -ne 1 ]; then
    echo "Dry run only. Rerun with --submit to compute them."
    exit 0
fi

cat > "${OUT_DIR}/run_fill_coverage.sh" << 'EOF'
#!/bin/bash
#SBATCH --job-name=fill_cov
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=fill_cov_%A_%a.out

module load bio/samtools/1.17-gcc-11.4.0
todo="$1"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$todo")
species=$(echo "$line" | cut -f1); sample=$(echo "$line" | cut -f2)
bam=$(echo "$line" | cut -f3); cov=$(echo "$line" | cut -f4)

echo "Calculating coverage for ${sample} (${species})"
# same command as the pipeline; written to a temp name so a killed job never leaves a half-written file
samtools depth -a "$bam" | awk '{sum+=$3} END {print "Average =", sum/NR}' > "${cov}.tmp"
if awk '/Average =/ && $3+0==$3 && $3>0 {ok=1} END{exit !ok}' "${cov}.tmp"; then
    mv "${cov}.tmp" "$cov"
    cat "$cov"
else
    echo "ERROR: no coverage computed for ${sample}" >&2
    rm -f "${cov}.tmp"
    exit 1
fi
EOF
chmod +x "${OUT_DIR}/run_fill_coverage.sh"
sbatch --array=0-$((n-1))%10 "${OUT_DIR}/run_fill_coverage.sh" "$TODO"
echo "Submitted $n coverage jobs (10 at a time)."
