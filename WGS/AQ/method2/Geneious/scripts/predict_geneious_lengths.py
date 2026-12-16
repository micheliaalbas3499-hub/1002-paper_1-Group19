import argparse
import csv
import re
from pathlib import Path


CONTIG = "CM001528.1"
START, END = 622090, 624504
EXPORTS = {
    "yMCa": "yMCa_Geneious_variants.csv",
    "yMCb": "yMCb_Geneious_variants.csv",
    "yMCc": "yMCc_Geneious_variants.csv",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
BASES = "TCAG"
CODONS = dict(zip(
    (first + second + third for first in BASES for second in BASES for third in BASES),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
))


def read_reference_cds(reference_fasta):
    with reference_fasta.open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith(">") and line[1:].split()[0] == CONTIG:
                break
        else:
            raise ValueError(f"{CONTIG} is missing from {reference_fasta}")

        parts = []
        for line in stream:
            if line.startswith(">"):
                break
            parts.append(line.strip())

    plus_strand = "".join(parts)[START - 1:END].upper()
    if len(plus_strand) != END - START + 1 or set(plus_strand) - set("ACGT"):
        raise ValueError("Unexpected sequence in the YGR067C CDS interval")
    return plus_strand


def apply_calls(reference, filename):
    calls = []
    with filename.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if not row["Polymorphism Type"]:
                continue
            first = int(row["Minimum"].strip("<>").replace(",", ""))
            last = int(row["Maximum"].strip("<>").replace(",", ""))
            if min(first, last) <= END and max(first, last) >= START:
                calls.append((first, last, row["Change"]))

    if not calls:
        raise ValueError(f"No YGR067C variants found in {filename}")

    sequence = reference
    rightmost = len(reference)
    for first, last, change in sorted(calls, reverse=True):
        substitution = re.fullmatch(r"([ACGT]+)\s*->\s*([ACGT]+)", change)
        deletion = re.fullmatch(r"-([ACGT]+)", change)
        if substitution:
            old, new = substitution.groups()
        elif deletion:
            old, new = deletion.group(1), ""
        else:
            raise ValueError(f"Unsupported YGR067C variant in {filename}: {change}")

        offset = first - START
        end = offset + len(old)
        if (offset < 0 or end > rightmost or last - first + 1 != len(old)
                or reference[offset:end] != old):
            raise ValueError(f"Reference mismatch or overlapping call in {filename} at {first}")
        sequence = sequence[:offset] + new + sequence[end:]
        rightmost = offset
    return sequence


def translate_to_first_stop(plus_strand):
    coding_strand = plus_strand.translate(COMPLEMENT)[::-1]
    if not coding_strand.startswith("ATG"):
        raise ValueError("Missing start codon in the YGR067C CDS")
    protein = []
    for offset in range(0, len(coding_strand) - 2, 3):
        amino_acid = CODONS[coding_strand[offset:offset + 3]]
        if amino_acid == "*":
            return "".join(protein)
        protein.append(amino_acid)
    raise ValueError("No in-frame stop codon found in the YGR067C CDS")


def main():
    parser = argparse.ArgumentParser(description="Predict YGR067C lengths from Geneious variant exports.")
    parser.add_argument("--reference", type=Path, required=True, help="CEN.PK 113-7D genomic FASTA.")
    parser.add_argument("--results-dir", type=Path, required=True, help="Directory containing the Geneious CSVs.")
    args = parser.parse_args()

    reference_cds = read_reference_cds(args.reference)
    reference_protein = translate_to_first_stop(reference_cds)
    variants = {}
    for sample, filename in EXPORTS.items():
        export = args.results_dir / filename
        if sample == "yMCb" and not export.is_file():
            export = args.results_dir / "yMCb_Geneious_polymorphisms.csv"
        variants[sample] = apply_calls(reference_cds, export)
    rows = [("reference", len(reference_protein) + 1, len(reference_protein), 0, 0)]
    for sample, cds in variants.items():
        protein = translate_to_first_stop(cds)
        frameshift_tail = 0
        if (len(cds) - len(reference_cds)) % 3:
            shared = next((i for i, (expected, observed) in enumerate(zip(reference_protein, protein))
                           if expected != observed), min(len(reference_protein), len(protein)))
            frameshift_tail = len(protein) - shared
        rows.append((sample, len(protein) + 1, len(protein),
                     len(reference_protein) - len(protein), frameshift_tail))

    output = args.results_dir / "predicted_lengths_geneious.csv"
    with output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("Sample", "First_stop_codon", "Predicted_protein_aa",
                         "Shortening_aa", "Frameshift_tail_aa"))
        writer.writerows(rows)
    print(f"Saved {output}")


if __name__ == "__main__":
    main()
