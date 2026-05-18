"""
tsv_to_bed.py
-------------
Convert the human gene annotation TSV (from Ensembl / BioMart) into a
6-column BED file centred on each gene's Transcription Start Site (TSS).

Output columns:
    Col1  Chromosome (UCSC-style, e.g. chr1, chrX, chrM)
    Col2  TSS  (0-based BED start)
    Col3  TSS + 1
    Col4  chr1@TSS-(TSS+1)|gene_name
    Col5  .  (score placeholder)
    Col6  Strand  (+ or -)

Usage:
    python tsv_to_bed.py \
        --input  human_gene_annotation.tsv.gz \
        --output tss.bed
"""

import gzip
import argparse
import sys


# ── helpers ────────────────────────────────────────────────────────────────

def ucsc_chrom(raw: str) -> str:
    """
    Convert Ensembl chromosome name to UCSC-style.
    MT  -> chrM
    1-22, X, Y -> chr1 … chrX, chrY
    everything else -> chr<raw>  (patches, alt contigs, etc.)
    """
    if raw == "MT":
        return "chrM"
    return "chr" + raw


def strand_symbol(ensembl_strand: str) -> str:
    """1 -> '+',  -1 -> '-'"""
    return "+" if ensembl_strand.strip() == "1" else "-"


# ── main ───────────────────────────────────────────────────────────────────

def convert(input_path: str, output_path: str) -> None:
    opener = gzip.open if input_path.endswith(".gz") else open

    written = 0
    skipped = 0

    with opener(input_path, "rt") as fh_in, open(output_path, "w") as fh_out:

        header = fh_in.readline().strip().split("\t")

        # build a column-index map so the script survives minor header changes
        try:
            idx = {name: i for i, name in enumerate(header)}
            col_chrom  = idx["chromosome_name"]
            col_strand = idx["strand"]
            col_gene   = idx["external_gene_name"]
            col_tss    = idx["transcription_start_site"]
        except KeyError as exc:
            sys.exit(f"[ERROR] Expected column not found in header: {exc}\n"
                     f"        Header was: {header}")

        for line_no, line in enumerate(fh_in, start=2):
            fields = line.rstrip("\n").split("\t")

            # skip malformed rows
            if len(fields) <= max(col_chrom, col_strand, col_gene, col_tss):
                skipped += 1
                continue

            chrom     = ucsc_chrom(fields[col_chrom])
            strand    = strand_symbol(fields[col_strand])
            gene_name = fields[col_gene].strip()
            tss_str   = fields[col_tss].strip()

            # skip rows with missing TSS or gene name
            if not tss_str or not gene_name:
                skipped += 1
                continue

            tss   = int(tss_str)
            start = tss          # BED is 0-based; Ensembl TSS used directly
            end   = tss + 1

            name = f"{chrom}@{start}-{end}|{gene_name}"

            fh_out.write(f"{chrom}\t{start}\t{end}\t{name}\t.\t{strand}\n")
            written += 1

    print(f"[tsv_to_bed] Done.  Written: {written:,}  |  Skipped: {skipped:,}")
    print(f"[tsv_to_bed] Output -> {output_path}")


# ── entry point ─────────────────────────────────────────────────────────────

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Convert gene annotation TSV to TSS BED file")
    parser.add_argument("--input",  required=True, help="Path to human_gene_annotation.tsv(.gz)")
    parser.add_argument("--output", default="tss.bed", help="Output BED file (default: tss.bed)")
    args = parser.parse_args()

    convert(args.input, args.output)
