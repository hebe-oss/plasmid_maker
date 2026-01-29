import sys
import random
from marker import get_marker_sequence

def read_fasta(path):
    seq = []
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip().upper())
    return "".join(seq)


def parse_design(design_file):
    requested = []
    with open(design_file) as f:
        for line in f:
            if line.strip():
                _, value = line.strip().split(",")
                requested.append("".join(random.choice("ATGTTCAA") for _ in range(random.randint(20,50))))
                requested.append(get_marker_sequence(value.strip()))
    return requested

def find_ori_region(seq, window=5000, step=500, flank=5000):
    skew = []
    positions = []

    for i in range(0, len(seq) - window, step):
        w = seq[i:i + window]
        g = w.count("G")
        c = w.count("C")
        val = 0 if g + c == 0 else (g - c) / (g + c)
        skew.append(val)
        positions.append(i)

    cumulative = []
    s = 0
    for v in skew:
        s += v
        cumulative.append(s)

    min_index = cumulative.index(min(cumulative))
    center = positions[min_index]

    start = max(0, center - flank)
    end = min(len(seq), center + flank)

    return seq[start:end]



DNA_A_BOXES = [
    "TTATCCACA",
    "TTATCCACG",
    "TTATTCACA",
    "CTATCCACA"
]

def score_window(seq):
    at = (seq.count("A") + seq.count("T")) / len(seq)
    motifs = sum(seq.count(m) for m in DNA_A_BOXES)
    return at * 2 + motifs * 5

def extract_best_ori(seq, window=500, step=50):
    best_score = -1
    best_seq = None

    for i in range(0, len(seq) - window, step):
        w = seq[i:i + window]
        score = score_window(w)
        if score > best_score:
            best_score = score
            best_seq = w

    return best_seq

def find_chromosomal_ori(genome):
    enriched = find_ori_region(genome)
    return extract_best_ori(enriched)

def build_plasmid(genome_fa, design_file, output_fa):
    genome = read_fasta(genome_fa)
    parts = parse_design(design_file)

    ori = find_chromosomal_ori(genome)

    plasmid = ori

    for part in parts:
        if part != ori:
            plasmid += part


    print(f"successfully built plasmid")
    with open(output_fa, "w") as f:
        f.write(">Synthetic_Plasmid\n")
        for i in range(0, len(plasmid), 60):
            f.write(plasmid[i:i + 60] + "\n")

if __name__ == "__main__":
    genome = sys.argv[1] if len(sys.argv) > 1 else r"C:\Users\surendra puri\OneDrive\Documents\Desktop\code\BIOINFO\Plasmid_builder\test.fa"
    design_file = sys.argv[2] if len(sys.argv) > 2 else r"C:\Users\surendra puri\OneDrive\Documents\Desktop\code\BIOINFO\Plasmid_builder\test_design.txt"
    output_fa = sys.argv[3] if len(sys.argv) > 3 else r"C:\Users\surendra puri\OneDrive\Documents\Desktop\code\BIOINFO\Plasmid_builder\output.fa"
    build_plasmid(genome, design_file, output_fa)
    
