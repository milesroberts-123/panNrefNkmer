#!/bin/bash

# Per-sample ANGSD heterozygosity. The ANGSD / realSFS commands and the heterozygosity formula are
# unchanged from the original script; only the checks around them changed:
#   - an empty .sfs is NOT "done" (it used to be skipped forever)
#   - the summary header is written once; existing rows are never wiped on a rerun
#   - a sample with a good .sfs but no summary row gets its row recomputed, without rerunning ANGSD
#   - a blank / NA heterozygosity is an error, never a row
#   - stale blank rows from failed runs are removed from the summary before new jobs are submitted
#
# Usage: ./angsd_heterozygosity_per_sample.sh <species_name> [samples_file]
#   samples_file  optional: one sample name per line; only those samples are processed
# Environment (optional):
#   POSTROT   default /global/scratch/projects/fc_moilab/julesperez/post_rot
#   BASE_DIR  default $POSTROT/gatk_results   (use $POSTROT/SPECIES_PROCESSING_GOAT for GOAT species)
if [ $# -lt 1 ] || [ $# -gt 2 ]; then
    echo "Usage: $0 <species_name> [samples_file]"
    echo "Example: $0 Quercus_robur"
    exit 1
fi

module load bio/samtools/1.17-gcc-11.4.0

species_name="$1"
SAMPLES_FILE="${2:-}"
species_dir="${species_name}_aligned_to_${species_name}"
POSTROT="${POSTROT:-/global/scratch/projects/fc_moilab/julesperez/post_rot}"
BASE_DIR="${BASE_DIR:-${POSTROT}/gatk_results}"
WORKDIR="${BASE_DIR}/${species_dir}"
OUTPUT_BASE_DIR="${BASE_DIR}/angsd_heterozygosity"

# Create the heterozygosity directory if it doesn't exist
mkdir -p "$OUTPUT_BASE_DIR"

GENOMESDIR="${POSTROT}/new_refgenomes/${species_name}"
REF="${GENOMESDIR}/${species_name}.fasta"

if [ ! -f "$REF" ]; then
    echo "Error: Reference genome not found at $REF"
    exit 1
fi

samtools faidx ${REF}

BAM_DIR="${WORKDIR}/mapped"
COV_DIR="${WORKDIR}/logs"

if [ ! -d "$BAM_DIR" ]; then
    echo "Error: BAM directory not found at $BAM_DIR"
    exit 1
fi

if [ ! -d "$COV_DIR" ]; then
    echo "Error: Coverage directory not found at $COV_DIR"
    exit 1
fi

module load angsd
export PATH="/global/home/groups/consultsw/rocky-8.x86_64/manual/sources/angsd/angsd-0.94/misc:$PATH"
find "$BAM_DIR" -name "*.dedup.bam" > "$WORKDIR/all_dedup_bamlist.txt"
num_all_bams=$(wc -l < "$WORKDIR/all_dedup_bamlist.txt")

if [ "$num_all_bams" -eq 0 ]; then
    echo "Error: No .dedup.bam files found in $BAM_DIR."
    exit 1
fi

echo "Found $num_all_bams total .dedup.bam files in $BAM_DIR."

# Filter BAM files with average coverage >= 4
> "$WORKDIR/dedup_bamlist.txt"
min_avg_coverage=4
echo "Filtering BAM files with average coverage < $min_avg_coverage..."

while read -r bam_file; do
    sample_name=$(basename "$bam_file" .dedup.bam)
    coverage_file="${COV_DIR}/${sample_name}.50k.coverage.txt"
    if [ -f "$coverage_file" ]; then
        coverage=$(grep "Average" "$coverage_file" | awk '{print $3}')
        if (( $(echo "$coverage >= $min_avg_coverage" | bc -l) )); then
            echo "$bam_file" >> "$WORKDIR/dedup_bamlist.txt"
            echo "  Including $sample_name (coverage: $coverage)"
        else
            echo "  Excluding $sample_name (coverage: $coverage < $min_avg_coverage)"
        fi
    else
        echo "  Warning: No coverage file found for $sample_name in $COV_DIR, excluding from analysis"
    fi
done < "$WORKDIR/all_dedup_bamlist.txt"

# Optional: restrict to the samples listed in SAMPLES_FILE (used for reruns)
if [ -n "$SAMPLES_FILE" ]; then
    if [ ! -s "$SAMPLES_FILE" ]; then
        echo "Error: samples file $SAMPLES_FILE not found or empty"
        exit 1
    fi
    tr -d '\r' < "$SAMPLES_FILE" | sed '/^[[:space:]]*$/d; s#^#/#; s#$#.dedup.bam#' > "$WORKDIR/.rerun_patterns.txt"
    grep -F -f "$WORKDIR/.rerun_patterns.txt" "$WORKDIR/dedup_bamlist.txt" > "$WORKDIR/.rerun_bamlist.txt"
    mv "$WORKDIR/.rerun_bamlist.txt" "$WORKDIR/dedup_bamlist.txt"
    echo "Restricted to samples listed in $SAMPLES_FILE"
fi

num_bams=$(wc -l < "$WORKDIR/dedup_bamlist.txt")
if [ "$num_bams" -eq 0 ]; then
    echo "Error: No BAM files meet the minimum coverage requirement (or none match the samples file)."
    exit 1
fi

echo "Using $num_bams out of $num_all_bams BAM files that meet minimum coverage requirement."

# Create output directory for heterozygosity results
output_dir="${OUTPUT_BASE_DIR}/${species_name}_heterozygosity"
mkdir -p "$output_dir"
summary="${output_dir}/heterozygosity_summary.txt"
# Header only when the file is new or empty; never truncate existing rows
if [ ! -s "$summary" ]; then
    echo "Species,Sample,AvgCoverage,MinCovThreshold,Heterozygosity" > "$summary"
else
    # A summary written without a header line (seen for some species): add one
    if ! head -n 1 "$summary" | grep -q '^Species,Sample'; then
        { echo "Species,Sample,AvgCoverage,MinCovThreshold,Heterozygosity"; cat "$summary"; } > "${summary}.tmp" && mv "${summary}.tmp" "$summary"
    fi
    # Drop blank-heterozygosity rows left behind by failed runs (nothing is running yet)
    awk -F, 'NR==1 || $5 != ""' "$summary" > "${summary}.tmp" && mv "${summary}.tmp" "$summary"
fi
echo "Using output directory: $output_dir"

# Prepare BAM files for array job
mapfile -t bam_files < "$WORKDIR/dedup_bamlist.txt"
num_samples=${#bam_files[@]}

# Limit to 1000 samples if there are more
if [ "$num_samples" -gt 1000 ]; then
    echo "Warning: Found $num_samples BAM files, limiting to first 1000 to stay within array job limits."
    bam_files=("${bam_files[@]:0:1000}")
    num_samples=1000
fi

# Write BAM file paths to a file for the array job
bamlist_array_file="${WORKDIR}/bamlist_array.txt"
printf "%s\n" "${bam_files[@]}" > "$bamlist_array_file"

# CREATE THE ARRAY JOB SCRIPT FIRST (before calling sbatch)
cat > "${WORKDIR}/run_angsd_array_job.sh" << 'EOF'
#!/bin/bash

#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --time=48:00:00
#SBATCH --partition=savio4_htc
#SBATCH --account=co_moilab
#SBATCH --mem=64G
#SBATCH --mail-type=END
#SBATCH --mail-user=jules_perez@berkeley.edu
#SBATCH --cpus-per-task=8
#SBATCH --job-name=het_array

species_name="$1"
WORKDIR="$2"
COV_DIR="$3"
OUTPUT_BASE_DIR="$4"
REF="$5"
bamlist_array_file="$6"

module load angsd
export PATH="/global/home/groups/consultsw/rocky-8.x86_64/manual/sources/angsd/angsd-0.94/misc:$PATH"

bam_file=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$bamlist_array_file")
sample_name=$(basename "$bam_file" .dedup.bam)
coverage_file="${COV_DIR}/${sample_name}.50k.coverage.txt"

if [ ! -f "$coverage_file" ]; then
    echo "Warning: No coverage file found for $sample_name, skipping heterozygosity calculation"
    exit 0
fi

coverage=$(grep "Average" "$coverage_file" | awk '{print $3}')
output_dir="${OUTPUT_BASE_DIR}/${species_name}_heterozygosity"
sample_dir="${output_dir}/${sample_name}"
summary="${output_dir}/heterozygosity_summary.txt"
mkdir -p "$sample_dir"

# Heterozygosity from an SFS file (formula unchanged: SFS[1] / sum of the three entries).
# Prints nothing when the file is empty or unusable.
het_from_sfs() {
    awk '{if(NF>=2 && ($1+$2+$3)>0) print $2/($1+$2+$3)}' "$1" | head -n 1
}

# Append the summary row for this sample unless a row with a value already exists
append_row() {
    local min_cov="$1" het="$2"
    if awk -F, -v s="$species_name" -v m="$sample_name" -v c="$min_cov" '$1==s && $2==m && $4==c && $5!="" {f=1} END{exit !f}' "$summary"; then
        return 0
    fi
    echo "${species_name},${sample_name},${coverage},${min_cov},${het}" >> "$summary"
}

maxcov=$(echo "$coverage * 3" | bc | cut -d. -f1)

min_cov_thresholds=(4)
for min_cov in "${min_cov_thresholds[@]}"; do
    cov_dir="${sample_dir}/mincov${min_cov}"
    sfs_file="${cov_dir}/${sample_name}_mincov${min_cov}.sfs"

    # A non-empty SFS is done: make sure its row exists and move on without rerunning ANGSD
    if [ -s "$sfs_file" ]; then
        het=$(het_from_sfs "$sfs_file")
        if [ -n "$het" ]; then
            append_row "$min_cov" "$het"
            echo "SFS already exists for ${sample_name} (mincov ${min_cov}); summary row ensured, skipping ANGSD"
            continue
        fi
        echo "SFS for ${sample_name} exists but is unusable; rerunning"
    fi

    # Empty or partial outputs from an earlier failed run must not block a rerun
    rm -rf "$cov_dir"
    mkdir -p "$cov_dir"

    angsd \
      -i "$bam_file" \
      -GL 1 -P 4 \
      -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -trim 0 -C 50 \
      -minMapQ 20 -minQ 20 \
      -doCounts 1 -setMinDepth "$min_cov" -setMaxDepth "$maxcov" \
      -ref "$REF" -anc "$REF" \
      -doSaf 1 \
      -out "$cov_dir/${sample_name}_mincov${min_cov}"

    if [ ! -s "$cov_dir/${sample_name}_mincov${min_cov}.saf.idx" ]; then
        echo "ERROR: ANGSD produced no .saf.idx for ${sample_name} (mincov ${min_cov}); no row written" >&2
        exit 1
    fi

    realSFS "$cov_dir/${sample_name}_mincov${min_cov}.saf.idx" -P 4 > "$cov_dir/${sample_name}_mincov${min_cov}.sfs"

    het=$(het_from_sfs "$sfs_file")
    if [ -z "$het" ]; then
        echo "ERROR: empty or unusable SFS for ${sample_name} (mincov ${min_cov}); no row written" >&2
        exit 1
    fi
    append_row "$min_cov" "$het"
done

echo "All heterozygosity calculations complete for sample ${sample_name}"
EOF

chmod +x "${WORKDIR}/run_angsd_array_job.sh"

# NOW submit the array job with a concurrency limit of 5
cd "$WORKDIR"
sbatch --array=0-$(($num_samples-1))%5 run_angsd_array_job.sh "$species_name" "$WORKDIR" "$COV_DIR" "$OUTPUT_BASE_DIR" "$REF" "$bamlist_array_file"

echo "All heterozygosity calculation jobs submitted as an array. Results will be in ${summary}"
