import math

NUCLEOTIDES = ['A', 'T', 'C', 'G']

def count_transitions(sequences):
    counts = {frm: {to: 0 for to in NUCLEOTIDES} for frm in NUCLEOTIDES}
    from_totals = {frm: 0 for frm in NUCLEOTIDES}
    for seq in sequences:
        seq = ''.join(c for c in seq.upper() if c in NUCLEOTIDES)
        for i in range(len(seq) - 1):
            frm, to = seq[i], seq[i + 1]
            counts[frm][to] += 1
            from_totals[frm] += 1
    return counts, from_totals

def compute_probability_matrix(counts, from_totals, pseudocount=0.01):
    probs = {}
    for frm in NUCLEOTIDES:
        total = from_totals[frm] + pseudocount * len(NUCLEOTIDES)
        if total == 0:
            probs[frm] = {to: 0.25 for to in NUCLEOTIDES}
        else:
            probs[frm] = {
                to: (counts[frm][to] + pseudocount) / total
                for to in NUCLEOTIDES
            }
    return probs

def llr_matrix(probs_a, probs_b, floor=1e-6):
    """log2(P_a / P_b)"""
    llr = {}
    for frm in NUCLEOTIDES:
        llr[frm] = {}
        for to in NUCLEOTIDES:
            pa = max(probs_a[frm][to], floor)
            pb = max(probs_b[frm][to], floor)
            llr[frm][to] = math.log2(pa / pb)
    return llr

def print_matrix(matrix, title, fmt="{:.3f}"):
    print(f"\n{title}")
    header = "    " + "".join(f"{n:>9}" for n in NUCLEOTIDES)
    print(header)
    print("    " + "-" * (9 * 4))
    for frm in NUCLEOTIDES:
        row_vals = [fmt.format(matrix[frm][to]) for to in NUCLEOTIDES]
        print(f"{frm}  |" + "".join(f"{v:>9}" for v in row_vals))

def score_window(window, score_matrix):
    """Sum of transition LLR scores inside a window."""
    total = 0.0
    details = []
    for i in range(len(window) - 1):
        frm, to = window[i], window[i + 1]
        s = score_matrix.get(frm, {}).get(to, -100.0)
        total += s
        details.append((frm, to, s))
    return total, details

sequences = [
    "AGCTAAGATC",
    "CGCTACAACTGGTAC",
    "CATGCTAATCCGTACTGTAACACG",
]

WINDOW = 10

if __name__ == "__main__":
    print("Sequences:")
    for i, s in enumerate(sequences, 1):
        print(f"  {i}. {s}  (len={len(s)})")

    print("PROBABILITY MATRICES OF THE FIRST 2 SEQUENCES")

    per_seq_probs = []
    for idx in range(2):
        c, t = count_transitions([sequences[idx]])
        p = compute_probability_matrix(c, t, pseudocount=0.01)
        per_seq_probs.append(p)
        print_matrix(p, f"Sequence {idx+1}: {sequences[idx]}")

    print("\nLOG-LIKELIHOOD MATRIX")

    llm = llr_matrix(per_seq_probs[0], per_seq_probs[1])
    print_matrix(llm, "LLR matrix: Sequence 1 vs Sequence 2")

    print(f"\nWEIGHTS OF SLIDING WINDOWS OF LENGTH {WINDOW}")

    last_seq = sequences[-1]
    n_windows = len(last_seq) - WINDOW + 1
    print(f"Number of windows of length {WINDOW} = {n_windows}\n")

    weights = []
    for start in range(n_windows):
        window = last_seq[start:start + WINDOW]
        weight, _ = score_window(window, llm)
        weights.append(weight)
        print(f"Window {start+1:2d}  pos {start+1:2d}-{start+WINDOW:2d}  "
              f"{window}   weight = {weight:+8.3f}")

    print("\nSummary of window weights:")
    print([round(w, 3) for w in weights])
    print(f"Max weight: {max(weights):.3f}   Min weight: {min(weights):.3f}")
    print("\nDone.")
    
    import matplotlib.pyplot as plt

    windows = list(range(1, len(weights) + 1))
    
    plt.figure(figsize=(12, 6))
    plt.plot(windows, weights, marker='o', linestyle='-', color='#1f77b4',
             linewidth=2, markersize=8)

    plt.axhline(y=0, color='gray', linestyle='--', alpha=0.7)
    
    plt.title('Window Weights \n',
              fontsize=14, pad=15)
    plt.xlabel('Window starting position', fontsize=12)
    plt.ylabel('Weight ', fontsize=12)
    plt.xticks(windows)
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    

    plt.savefig('window_weights_plot.png', dpi=150, bbox_inches='tight')
    plt.show()