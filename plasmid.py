import sys
import random
import os
from marker import get_marker_sequence

# DNA motifs that replication proteins (DnaA) look for to start copying DNA
DNA_A_BOX_MOTIFS = ["TTATCCACA", "TTATCCACG", "TTATTCACA", "CTATCCACA"]

def load_genome_sequence(file_path):
    """Loads a FASTA file, skipping headers, and returns the full DNA string."""
    if not os.path.exists(file_path):
        print(f"❌ Error: Genome file not found at: {file_path}")
        return ""
        
    sequence_fragments = []
    with open(file_path, "r") as fasta:
        for line in fasta:
            clean_line = line.strip()
            if not clean_line or clean_line.startswith(">"):
                continue
            sequence_fragments.append(clean_line.upper())
            
    full_sequence = "".join(sequence_fragments)
    print(f"🧬 Genome loaded: {len(full_sequence):,} base pairs.")
    return full_sequence

def find_ori_candidate_region(genome_seq, window=5000, step=500, flank=5000):
    """
    Identifies the general area of the Origin of Replication using GC Skew analysis.
    The 'Minimum' of a cumulative skew plot typically marks the Ori in bacteria.
    """
    
    if len(genome_seq) < window:
        return genome_seq

    skew_values = []
    positions = []

    for i in range(0, len(genome_seq) - window, step):
        chunk = genome_seq[i : i + window]
        g, c = chunk.count("G"), chunk.count("C")
        
        # GC Skew formula: (G-C) / (G+C)
        skew = (g - c) / (g + c) if (g + c) > 0 else 0
        skew_values.append(skew)
        positions.append(i)

    # Calculate cumulative skew to find the global minimum point
    cumulative_skew = []
    total = 0
    for s in skew_values:
        total += s
        cumulative_skew.append(total)

    min_index = cumulative_skew.index(min(cumulative_skew))
    center_point = positions[min_index]

    # Return the region surrounding the minimum point
    start = max(0, center_point - flank)
    end = min(len(genome_seq), center_point + flank)
    return genome_seq[start:end]

def refine_to_best_ori(region, window_size=500, step=50):
    """
    Searches an enriched region for the specific 500bp window that looks 
    most like a functional Origin based on AT-richness and DnaA box density.
    """
    
    if len(region) < window_size:
        return region

    best_score = -1
    best_segment = region[:window_size]

    for i in range(0, len(region) - window_size, step):
        window = region[i : i + window_size]
        
        # Scoring: High AT content + Many DnaA boxes = Strong Ori candidate
        at_content = (window.count("A") + window.count("T")) / len(window)
        motifs = sum(window.count(box) for box in DNA_A_BOX_MOTIFS)
        score = (at_content * 2) + (motifs * 5)
        
        if score > best_score:
            best_score = score
            best_segment = window
            
    return best_segment

def construct_plasmid(genome_path, design_path, output_path):
    """Orchestrates the assembly of the Ori and design components into a plasmid."""
    genome = load_genome_sequence(genome_path)
    if not genome:
        return

    # Algorithm Step: Locate and Refine the chromosomal Ori
    print("🔍 Searching for Origin of Replication...")
    search_region = find_ori_candidate_region(genome)
    origin_dna = refine_to_best_ori(search_region)
    print(f"✨ Found optimal Ori segment ({len(origin_dna)} bp)")

    # Assembly Step: Build the final sequence starting with the Ori
    plasmid_parts = [origin_dna]
    
    try:
        with open(design_path, "r") as design:
            for line in design:
                if "," not in line: continue
                
                _, marker_id = line.strip().split(",")
                
                # Create a synthetic linker sequence
                linker = "".join(random.choice("ATGTTCAA") for _ in range(random.randint(25, 45)))
                marker_dna = get_marker_sequence(marker_id.strip())
                
                plasmid_parts.extend([linker, marker_dna])
    except Exception as e:
        print(f"⚠️ Could not process design file: {e}")

    final_plasmid = "".join(plasmid_parts)

    # Output Step: Save to FASTA with 60-character line wrapping
    with open(output_path, "w") as out:
        out.write(">Synthetic_Plasmid_Construct\n")
        for i in range(0, len(final_plasmid), 60):
            out.write(final_plasmid[i : i + 60] + "\n")
            
    print(f"🚀 Success! Plasmid ({len(final_plasmid):,} bp) saved to: {output_path}")

if __name__ == "__main__":
    # Base configuration for your Mac
    HOME = os.path.expanduser("~")
    BASE_PATH = os.path.join(HOME, "Desktop", "plasmid", "plasmid")

    genome_in = sys.argv[1] if len(sys.argv) > 1 else "/Users/soup/Desktop/plasmid/plasmid/test.fa"
    design_in = sys.argv[2] if len(sys.argv) > 2 else "/Users/soup/Desktop/plasmid/plasmid/test_design.txt"
    output_out = sys.argv[3] if len(sys.argv) > 3 else "/Users/soup/Desktop/plasmid/plasmid/output.fa"

    construct_plasmid(genome_in, design_in, output_out)