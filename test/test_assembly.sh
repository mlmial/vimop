#!/usr/bin/env bash
# Runs the miniasm assembly processes on error-free reads cut from the test genomes.
# Usage: NEXTFLOW=/path/to/nextflow PROFILE=conda test/test_assembly.sh

set -uo pipefail

NEXTFLOW=${NEXTFLOW:-nextflow}
PROFILE=${PROFILE:-standard}
REPO=$(cd "$(dirname "$0")/.." && pwd -P)
GENOMES=$REPO/test/data/custom_db_test/testdata_references.fasta
work_root=$(mktemp -d "${TMPDIR:-/tmp}/vimop_assembly_test.XXXXXX") || { echo "cannot create a temporary directory"; exit 1; }
work_root=$(cd "$work_root" && pwd -P)
trap 'rm -rf "${work_root:?}"' EXIT

cut_reads() {
    local id="$1" len="$2" step="$3"
    awk -v id="$id" -v len="$len" -v step="$step" '
        /^>/ { keep = ($1 == ">" id); next }
        keep { seq = seq $0 }
        END {
            for (i = 0; i < len; i++) qual = qual "I"
            for (s = 1; s + len - 1 <= length(seq); s += step)
                printf "@%s_%d\n%s\n+\n%s\n", id, s, substr(seq, s, len), qual
        }' "$GENOMES"
}

longest_seq() {
    awk '/^>/ { len = 0; next } { len += length($0); if (len > max) max = len } END { print max + 0 }' "$1"
}

cd "$work_root" || exit 1
cut_reads KM822052.1 2000 100 > tiled.fastq
cut_reads KM822052.1 500 2000 > sparse.fastq
cut_reads MH053551.1 2000 100 > second.fastq
cat tiled.fastq second.fastq > mixed.fastq
awk '/^>/ { keep = ($1 == ">KM822052.1") } keep' "$GENOMES" > known.fasta
ln -s "$REPO/bin" "$REPO/images" "$REPO/lib" "$REPO/nextflow.config" .

cat > main.nf <<'EOF'
include { assemble_miniasm; reassemble_miniasm } from './lib/processes'

workflow {
    assemble_miniasm(channel.of(
        [[alias: 'test', mapping_target: 'tiled'], file("${launchDir}/tiled.fastq"), true],
        [[alias: 'test', mapping_target: 'sparse'], file("${launchDir}/sparse.fastq"), true]
    ))
    reassemble_miniasm(channel.of(
        [[alias: 'test', mapping_target: 're-assembly'], [file("${launchDir}/known.fasta")], file("${launchDir}/mixed.fastq")]
    ))
    assemble_miniasm.out.contigs
    | mix(reassemble_miniasm.out.contigs)
    | subscribe { meta, contigs -> contigs.copyTo("${launchDir}/${meta.mapping_target}.contigs.fasta") }
}
EOF

"$NEXTFLOW" run main.nf -profile "$PROFILE" --min_cpus 2 --min_ram_gb 2 > nextflow.txt 2>&1 \
    || tail -n 20 nextflow.txt

failures=0

check() {
    local name="$1"
    shift
    if "$@"; then
        echo "ok      $name"
    else
        echo "FAILED  $name"
        failures=$((failures + 1))
    fi
}

contig_longer_than_reads() { [[ $(longest_seq tiled.contigs.fasta) -gt 2000 ]]; }
headers_have_len_and_reads() { grep -q '^>' tiled.contigs.fasta && ! grep '^>' tiled.contigs.fasta | grep -qvE '^>[^ ]+ len=[0-9]+ reads=[0-9]+$'; }
reads_replace_missing_contigs() { grep -q '^>raw_read_' sparse.contigs.fasta; }
unmapped_reads_reassembled() { [[ $(longest_seq re-assembly.contigs.fasta) -gt 2000 ]]; }

check should_assemble_contig_longer_than_reads contig_longer_than_reads
check should_write_len_and_reads_to_contig_headers headers_have_len_and_reads
check should_use_longest_reads_when_no_contigs reads_replace_missing_contigs
check should_reassemble_reads_not_covered_by_contigs unmapped_reads_reassembled

if [[ $failures -gt 0 ]]; then
    echo "$failures case(s) failed"
    exit 1
fi
echo "all cases passed"
