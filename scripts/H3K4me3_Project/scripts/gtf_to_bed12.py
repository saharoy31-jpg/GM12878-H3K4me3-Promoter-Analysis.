import re
from collections import defaultdict

gtf = "/home/group7/H3K4me3_Project/RNA-Seq/reference/Homo_sapiens.GRCh38.116.gtf"
out = "/home/group7/H3K4me3_Project/RNA-Seq/cufflinks/genomewide/refgene.bed"

transcripts = defaultdict(list)

with open(gtf) as f:
    for line in f:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2] != "exon":
            continue

        match = re.search(r'transcript_id "([^"]+)"', fields[8])
        if not match:
            continue

        chrom, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
        transcripts[(chrom, match.group(1), strand)].append((start - 1, end))

with open(out, "w") as o:
    for (chrom, transcript, strand), exons in transcripts.items():
        exons.sort()
        chrom_start = min(s for s, e in exons)
        chrom_end = max(e for s, e in exons)
        sizes = ",".join(str(e - s) for s, e in exons) + ","
        starts = ",".join(str(s - chrom_start) for s, e in exons) + ","

        o.write(
            f"{chrom}\t{chrom_start}\t{chrom_end}\t{transcript}\t"
            f"0\t{strand}\t{chrom_start}\t{chrom_end}\t0\t"
            f"{len(exons)}\t{sizes}\t{starts}\n"
        )

print("BED12 annotation created:", out)
print("Transcript models:", len(transcripts))
