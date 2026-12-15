#!/bin/bash

# ANGSD nucleotide diversity (pi) from random subsets of 4 individuals. The ANGSD / realSFS /
# thetaStat commands and the pi formula are unchanged from the original script; only the checks changed:
#   - a replicate is "done" only when its .thetasWindow.pestPG is NON-EMPTY (was: merely existed)
#   - every step is checked for output, and a blank / NA pi is an error, never a row in pi_summary.txt
#   - stale outputs of a failed replicate are removed before it is rerun
#   - blank-pi rows left behind by earlier failed runs are dropped before new jobs are submitted
#
# Usage: ./angsd_pi_subsampled.sh <species_name>
# Environment (optional):
#   POSTROT   default /global/scratch/projects/fc_moilab/julesperez/post_rot
#   BASE_DIR  default $POSTROT/gatk_results   (use $POSTROT/SPECIES_PROCESSING_GOAT for GOAT species)
if [ $# -ne 1 ]; then
    echo "Usage: $0 <species_name>"
    echo "Example: $0 Quercus_robur"
    exit 1
fi

species_name="$1"
species_dir="${species_name}_aligned_to_${species_name}"
POSTROT="${POSTROT:-/global/scratch/projects/fc_moilab/julesperez/post_rot}"
BASE_DIR="${BASE_DIR:-${POSTROT}/gatk_results}"
WORKDIR="${BASE_DIR}/${species_dir}"
OUTPUT_BASE_DIR="${BASE_DIR}/low_coverage_angsd"

# Create the low_coverage_angsd directory if it doesn't exist
mkdir -p "$OUTPUT_BASE_DIR"

GENOMESDIR="${POSTROT}/new_refgenomes/${species_name}"
REF="${GENOMESDIR}/${species_name}.fasta"

if [ ! -f "$REF" ]; then
    echo "Error: Reference genome not found at $REF"
    exit 1
fi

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
min_coverage=4
echo "Filtering BAM files with coverage < $min_coverage..."

while read -r bam_file; do
    sample_name=$(basename "$bam_file" .dedup.bam)
    coverage_file="${COV_DIR}/${sample_name}.50k.coverage.txt"
    if [ -f "$coverage_file" ]; then
        coverage=$(grep "Average" "$coverage_file" | awk '{print $3}')
        if (( $(echo "$coverage >= $min_coverage" | bc -l) )); then
            echo "$bam_file" >> "$WORKDIR/dedup_bamlist.txt"
            echo "  Including $sample_name (coverage: $coverage)"
        else
            echo "  Excluding $sample_name (coverage: $coverage < $min_coverage)"
        fi
    else
        echo "  Warning: No coverage file found for $sample_name in $COV_DIR, excluding from analysis (run fill_missing_coverage.sh first)"
    fi
done < "$WORKDIR/all_dedup_bamlist.txt"

num_bams=$(wc -l < "$WORKDIR/dedup_bamlist.txt")
if [ "$num_bams" -lt 4 ]; then
    echo "Error: Not enough BAM files meet the minimum coverage requirement. Need at least 4, found $num_bams."
    exit 1
fi

echo "Using $num_bams out of $num_all_bams BAM files that meet minimum coverage requirement."

# Calculate average coverage from filtered coverage files
filtered_cov=$(awk -v COV_DIR="$COV_DIR" -v BAMLIST="$WORKDIR/dedup_bamlist.txt" '
BEGIN{total=0; count=0}
{
    sample = FILENAME
    sub(COV_DIR "/", "", sample)
    sub(/\.50k\.coverage\.txt$/, "", sample)
    cmd = "grep -q \"" sample ".dedup.bam\" " BAMLIST
    if (system(cmd) == 0) {
        total += $3
        count++
    }
}
END{if(count>0) print total/count}' ${COV_DIR}/*.50k.coverage.txt)

echo "Average coverage of filtered samples: $filtered_cov"

# Set mincov to 4 as requested
mincov=4
maxcov=$(echo "$filtered_cov * 3" | bc | cut -d. -f1)
output_dir="${OUTPUT_BASE_DIR}/angsd_pi_level_final_${species_name}_mincov${mincov}_80pct"
mkdir -p "$output_dir"

# Changed n_ind to 4 as requested
n_ind=4

# Determine expected number of bootstrap replicates based on available samples
if [ "$num_bams" -le 4 ]; then
    expected_replicates=1
    echo "Only $num_bams samples available, expecting 1 replicate with all samples"
else
    max_replicates=30
    expected_replicates=$(echo "scale=0; ($num_bams / 4) * 3" | bc)
    if [ "$expected_replicates" -gt "$max_replicates" ]; then
        expected_replicates=$max_replicates
    fi
    echo "Based on $num_bams samples, expecting $expected_replicates bootstrap replicates"
fi

# Check existing completed replicates (complete = NON-EMPTY thetasWindow.pestPG)
existing_replicates=0
if [ -d "$output_dir" ]; then
    for replicate in $(seq 1 $expected_replicates); do
        ind_dir="${output_dir}/n_${n_ind}_rep${replicate}"
        if [ -s "${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG" ]; then
            ((existing_replicates++))
        fi
    done
fi

echo "Found $existing_replicates existing completed replicates out of $expected_replicates expected"

# Check if we need to submit more replicates
additional_replicates=$((expected_replicates - existing_replicates))

echo "Need to submit $additional_replicates additional replicates (if any)"

# Initialize pi_summary.txt if it is missing or empty; otherwise drop blank-pi rows from failed runs
if [ ! -s "${output_dir}/pi_summary.txt" ]; then
    echo "Directory,Species,n,Replicate,Pi" > "${output_dir}/pi_summary.txt"
else
    awk -F, 'NR==1 || ($5 != "" && $5 != "NA")' "${output_dir}/pi_summary.txt" > "${output_dir}/pi_summary.txt.tmp" \
        && mv "${output_dir}/pi_summary.txt.tmp" "${output_dir}/pi_summary.txt"
fi

# A finished replicate (non-empty pestPG) whose row is missing or blank gets its row recomputed from the
# pestPG with the same weighted-average formula, instead of being lost. If it has no usable sites, the
# pestPG is removed so the replicate is rerun below.
for replicate in $(seq 1 $expected_replicates); do
    ind_dir="${output_dir}/n_${n_ind}_rep${replicate}"
    pest="${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG"
    [ -s "$pest" ] || continue
    if awk -F, -v d="n_${n_ind}_rep${replicate}" '$1==d && $5!="" && $5!="NA" {f=1} END{exit !f}' "${output_dir}/pi_summary.txt"; then
        continue
    fi
    pi_fix=$(awk 'BEGIN {s=0; n=0} NR>1 {s+=$5; n+=$14} END {if (n>0) print s/n}' "$pest")
    if [ -n "$pi_fix" ]; then
        echo "n_${n_ind}_rep${replicate},${species_name},$n_ind,$replicate,$pi_fix" >> "${output_dir}/pi_summary.txt"
        echo "Recomputed missing pi row for replicate $replicate from its existing pestPG"
    else
        echo "Replicate $replicate has a pestPG with no usable sites; removing it so the replicate is rerun"
        rm -f "$pest"
    fi
done

# Recount completed replicates after the repair above
existing_replicates=0
for replicate in $(seq 1 $expected_replicates); do
    [ -s "${output_dir}/n_${n_ind}_rep${replicate}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG" ] && ((existing_replicates++))
done
if [ $((expected_replicates - existing_replicates)) -le 0 ]; then
    echo "All expected replicates ($expected_replicates) are already completed for $species_name"
    echo "Skipping analysis for $species_name"
    exit 0
fi

# Submit jobs for missing replicates only
jobs_submitted=0
for replicate in $(seq 1 $expected_replicates); do
    ind_dir="${output_dir}/n_${n_ind}_rep${replicate}"

    # Check if this specific replicate already exists and is complete
    if [ -s "${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG" ]; then
        echo "Replicate $replicate already completed, skipping..."
        continue
    fi

    mkdir -p "$ind_dir"
    job_script="${ind_dir}/run_angsd_n${n_ind}_rep${replicate}.sh"

    cat > "$job_script" << EOF
#!/bin/bash

#SBATCH --output=${ind_dir}/angsd_n${n_ind}_rep${replicate}_%j.out
#SBATCH --error=${ind_dir}/angsd_n${n_ind}_rep${replicate}_%j.err
#SBATCH --time=72:00:00
#SBATCH --partition=savio4_htc
#SBATCH --account=co_moilab
#SBATCH --mem=64G
#SBATCH --mail-type=END
#SBATCH --mail-user=jules_perez@berkeley.edu
#SBATCH --cpus-per-task=9
#SBATCH --job-name=pi_n${n_ind}_rep${replicate}_${species_name}_mincov${mincov}

module load angsd
export PATH="/global/home/groups/consultsw/rocky-8.x86_64/manual/sources/angsd/angsd-0.94/misc:$PATH"

# Outputs of an earlier failed attempt of this replicate must not be mistaken for results
rm -f ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.*

shuf "$WORKDIR/dedup_bamlist.txt" | head -n $n_ind > ${ind_dir}/subset_n${n_ind}_rep${replicate}.bamlist.txt
echo "Selected $n_ind random samples for bootstrap replicate $replicate"

min_ind=\$(echo "$n_ind * 0.8" | bc | cut -d. -f1)
if [ "\$min_ind" -lt 1 ]; then
    min_ind=1
fi

echo "Minimum individuals required: \$min_ind"

angsd \\
  -GL 1 -P 8 \\
  -uniqueOnly 1 -remove_bads 1 -only_proper_pairs 1 -trim 0 -C 50 \\
  -minMapQ 20 -minQ 20 \\
  -doCounts 1 -setMinDepthInd ${mincov} -setMaxDepthInd ${maxcov} \\
  -b ${ind_dir}/subset_n${n_ind}_rep${replicate}.bamlist.txt \\
  -minInd \$min_ind \\
  -ref ${REF} -anc ${REF} \\
  -doSaf 1 \\
  -out ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}

if [ ! -s ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.saf.idx ]; then
    echo "ERROR: ANGSD produced no .saf.idx for n=$n_ind, replicate $replicate; no row written" >&2
    exit 1
fi
echo "ANGSD analysis complete for n=$n_ind, replicate $replicate"

realSFS ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.saf.idx -P 8 -fold 1 > ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.sfs

if [ ! -s ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.sfs ]; then
    echo "ERROR: realSFS produced an empty SFS for n=$n_ind, replicate $replicate; no row written" >&2
    exit 1
fi
echo "RealSFS analysis complete for n=$n_ind, replicate $replicate"

realSFS saf2theta ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.saf.idx \\
    -sfs ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.sfs \\
    -outname ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}

window_size=50000

thetaStat do_stat ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetas.idx \\
    -win \$window_size -step \$window_size \\
    -outnames ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow

if [ ! -s ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG ]; then
    echo "ERROR: thetaStat produced no pestPG for n=$n_ind, replicate $replicate; no row written" >&2
    exit 1
fi

# Calculate pi correctly as weighted average by number of sites
global_pi=\$(awk 'BEGIN {sum_tP=0; sum_nSites=0}
    NR>1 {
        tP = \$5
        nSites = \$14
        sum_tP += tP
        sum_nSites += nSites
    }
    END {
        final_pi = (sum_nSites > 0) ? sum_tP / sum_nSites : "NA"
        print final_pi
    }' ${ind_dir}/${species_name}_n${n_ind}_rep${replicate}.thetasWindow.pestPG)

if [ -z "\$global_pi" ] || [ "\$global_pi" = "NA" ]; then
    echo "ERROR: no usable pi for n=$n_ind, replicate $replicate (no sites); no row written" >&2
    exit 1
fi

echo "n_${n_ind}_rep${replicate},${species_name},$n_ind,$replicate,\$global_pi" >> ${output_dir}/pi_summary.txt

echo "Complete analysis for n=$n_ind, replicate $replicate. Global pi: \$global_pi"
EOF

    chmod +x "$job_script"
    echo "Created job script: $job_script"
    sbatch "$job_script"
    ((jobs_submitted++))
done

echo "Submitted $jobs_submitted additional bootstrap replicate jobs for n=$n_ind with mincov=$mincov. Results will be in ${output_dir}/pi_summary.txt"
