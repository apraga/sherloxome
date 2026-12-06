#!/bin/bash
# Download the NovaSeq + IDT BAMs from Baid et al. 2020 for varben, named with
# sherloxome's filenaming scheme (no renaming needed). Existing files are skipped,
# interrupted downloads are resumed. Writes the list of BAMs to bams.txt.
#
# Usage: scripts/download-novaseq-idt-bam.sh [OUTDIR]   (default: data/exp_raw)
set -euo pipefail

base="https://storage.googleapis.com/brain-genomics-public/research/sequencing/grch38/bam/novaseq/wes_idt"
out="${1:-data/exp_raw}"
mkdir -p "$out"
: > bams.txt

for p in HG001 HG002 HG003 HG004 HG005 HG006 HG007; do
    for d in 50x 75x 100x; do
        dst="$out/${p}_novaseq_idt_${d}.bam"
        # -c resumes partial files and is a no-op on complete ones
        wget -nv -c -O "$dst" "$base/$d/$p.novaseq.wes_idt.$d.dedup.bam"
        echo "$dst" >> bams.txt
    done
done
