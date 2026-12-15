species_name=Foo_bar; sample_name=S1; coverage=21.5; summary=$PWD/sum.txt
het_from_sfs() { awk '{if(NF>=2 && ($1+$2+$3)>0) print $2/($1+$2+$3)}' "$1"; }
append_row() {
    local min_cov="$1" het="$2"
    if awk -F, -v s="$species_name" -v m="$sample_name" -v c="$min_cov" '$1==s && $2==m && $4==c && $5!="" {f=1} END{exit !f}' "$summary"; then return 0; fi
    echo "${species_name},${sample_name},${coverage},${min_cov},${het}" >> "$summary"
}
: > empty.sfs; printf '9000 120 3\n' > good.sfs
echo "Species,Sample,AvgCoverage,MinCovThreshold,Heterozygosity" > sum.txt
echo "Foo_bar,S1,21.5,4," >> sum.txt        # blank row from an old failed run
echo "empty sfs -> het='$(het_from_sfs empty.sfs)'"
h=$(het_from_sfs good.sfs); echo "good sfs -> het=$h"
# the submit script drops blank rows first:
awk -F, 'NR==1 || $5 != ""' sum.txt > sum.tmp && mv sum.tmp sum.txt
append_row 4 "$h"; append_row 4 "$h"       # second call must not duplicate
cat sum.txt
