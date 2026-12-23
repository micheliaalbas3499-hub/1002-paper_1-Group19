import csv
from pathlib import Path

ROOT = Path.cwd()
INPUT = ROOT / "WGS/Variant_analysis/results/YGR067C_variants.csv"
FASTA = ROOT / "WGS/AQ/method2/Geneious/reference/GCA_000269885.1_ASM26988v1_genomic.fna"
OUTPUT = ROOT / "WGS/Variant_analysis_validation/results"
CHROM, START, END = "CM001528.1", 622090, 624504
SAMPLES = ["yMCa", "yMCb", "yMCc", "yeCa", "yeCb", "yeCc"]
STOPS = {"TAA", "TAG", "TGA"}
EXPECTED = {
    "reference": 804, "yMCa": 262, "yMCb": 645, "yMCc": 391,
    "yeCa": 804, "yeCb": 804, "yeCc": 804,
}


def read_contig(path, contig):
    pieces, reading = [], False
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if reading:
                    break
                reading = line[1:].split()[0] == contig
            elif reading:
                pieces.append(line.strip().upper())
    if not pieces:
        raise ValueError(f"Contig not found: {contig}")
    return "".join(pieces)


def reverse_complement(dna):
    return dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def reconstruct(original, selected):
    seq = original
    # Descending coordinates avoid shifting the positions of other variants.
    for record in sorted(selected, key=lambda r: int(r["POS"]), reverse=True):
        pos = int(record["POS"])
        ref, alt = record["REF"].upper(), record["ALT"].upper()
        offset = pos - START
        if offset < 0 or offset + len(ref) > len(seq):
            raise ValueError(f"Variant outside gene: {pos}")
        if seq[offset:offset + len(ref)] != ref:
            raise ValueError(f"REF mismatch at {pos}")
        seq = seq[:offset] + alt + seq[offset + len(ref):]
    return seq


def first_stop(dna):
    for i in range(0, len(dna) - 2, 3):
        if dna[i:i + 3] in STOPS:
            return i // 3 + 1
    raise ValueError("No in-frame stop codon found")


with INPUT.open(newline="", encoding="utf-8-sig") as fh:
    variants = [
        r for r in csv.DictReader(fh)
        if r["CHROM"] == CHROM and r["FILTER"] == "PASS"
    ]
if len(variants) != 4:
    raise ValueError(f"Expected 4 PASS variants on {CHROM}, found {len(variants)}")

genome = read_contig(FASTA, CHROM)
gene = genome[START - 1:END]
if len(gene) != 2415:
    raise ValueError(f"Unexpected region length: {len(gene)}")

OUTPUT.mkdir(parents=True, exist_ok=True)
length_rows = []
for sample in ["reference"] + SAMPLES:
    selected = []
    if sample != "reference":
        for v in variants:
            genotype = v[f"{sample}_GT"].strip()
            if genotype not in {"0", "1"}:
                raise ValueError(f"Unexpected genotype for {sample}: {genotype!r}")
            if genotype == "1":
                selected.append(v)
    cds = reverse_complement(reconstruct(gene, selected))
    stop = first_stop(cds)
    length = stop - 1
    agreement = "MATCH" if length == EXPECTED[sample] else "DIFF"
    print(f"{sample:10s} stop={stop:3d} protein={length:3d} aa  {agreement}")
    length_rows.append({
        "sample": sample,
        "first_stop_codon": stop,
        "protein_length_aa": length,
        "matches_reported_length": agreement,
    })

with (OUTPUT / "independent_lengths.csv").open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=length_rows[0].keys())
    writer.writeheader()
    writer.writerows(length_rows)

reference_cds = reverse_complement(gene)
codon_rows = []
for v in variants:
    pos = int(v["POS"])
    # VCF deletions retain a left-anchor base. The first deleted base follows it.
    anchor_adjustment = 1 if len(v["REF"]) > len(v["ALT"]) else 0
    affected_pos = pos + anchor_adjustment
    cds_pos = END - affected_pos + 1  # Negative-strand gene
    codon_number = (cds_pos - 1) // 3 + 1
    start = (codon_number - 1) * 3
    changed_cds = reverse_complement(reconstruct(gene, [v]))
    codon_rows.append({
        "genomic_position": pos,
        "ref": v["REF"],
        "alt": v["ALT"],
        "codon_number": codon_number,
        "reference_codon": reference_cds[start:start + 3],
        "mutant_codon": changed_cds[start:start + 3],
    })

with (OUTPUT / "independent_codons.csv").open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=codon_rows[0].keys())
    writer.writeheader()
    writer.writerows(codon_rows)

print(f"\nSaved independent results to: {OUTPUT}")
print("Note: MATCH compares protein lengths with reported values, not entire CSV files.")