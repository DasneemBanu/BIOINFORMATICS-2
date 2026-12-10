import math
from collections import Counter


def _nw_pair(seq1: str, seq2: str, match: int = 2, mismatch: int = -1, gap: int = -2) -> tuple[str, str]:
    n, m = len(seq1), len(seq2)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[""] * (m + 1) for _ in range(n + 1)]

    for i in range(1, n + 1):
        dp[i][0] = i * gap
        bt[i][0] = "U"
    for j in range(1, m + 1):
        dp[0][j] = j * gap
        bt[0][j] = "L"

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sub = match if seq1[i - 1] == seq2[j - 1] else mismatch
            diag = dp[i - 1][j - 1] + sub
            up = dp[i - 1][j] + gap
            left = dp[i][j - 1] + gap
            best = max(diag, up, left)
            dp[i][j] = best
            bt[i][j] = "D" if best == diag else ("U" if best == up else "L")

    a1, a2 = [], []
    i, j = n, m
    while i > 0 or j > 0:
        move = bt[i][j]
        if move == "D":
            a1.append(seq1[i - 1])
            a2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif move == "U":
            a1.append(seq1[i - 1])
            a2.append("-")
            i -= 1
        else:
            a1.append("-")
            a2.append(seq2[j - 1])
            j -= 1

    return "".join(reversed(a1)), "".join(reversed(a2))



def build_msa(sequences: list[str], match: int = 2, mismatch: int = -1, gap: int = -2) -> list[str]:
    # Centre-star MSA using our own Needleman-Wunsch pairwise aligner.
    seqs = [s.strip().upper() for s in sequences if s and s.strip()]
    if len(seqs) <= 1:
        return seqs

    # Pick sequence with highest total pairwise NW score as centre
    best_idx = 0
    best_total = float("-inf")
    for i, s1 in enumerate(seqs):
        total = 0
        for j, s2 in enumerate(seqs):
            if i != j:
                al1, al2 = _nw_pair(s1, s2, match, mismatch, gap)
                score = 0
                for c1, c2 in zip(al1, al2):
                    if c1 == "-" or c2 == "-":
                        score += gap
                    elif c1 == c2:
                        score += match
                    else:
                        score += mismatch
                total += score
        if total > best_total:
            best_total = total
            best_idx = i

    centre = seqs[best_idx]
    centre_length = len(centre)

    # Store insertions in slots between centre residues
    # and aligned residues at each centre position.
    insertions = {}
    residues = {}

    insertions[best_idx] = [""] * (centre_length + 1)
    residues[best_idx] = list(centre)

    for idx, seq in enumerate(seqs):
        if idx == best_idx:
            continue

        al_c, al_s = _nw_pair(centre, seq, match, mismatch, gap)

        sequence_insertions = [""] * (centre_length + 1)
        sequence_residues = ["-"] * centre_length

        centre_pos = 0

        for c_centre, c_seq in zip(al_c, al_s):
            if c_centre == "-":
                # Sequence residue is an insertion between centre residues.
                if c_seq != "-":
                    sequence_insertions[centre_pos] += c_seq
            else:
                # Match this position to the next centre residue.
                sequence_residues[centre_pos] = c_seq
                centre_pos += 1

        insertions[idx] = sequence_insertions
        residues[idx] = sequence_residues

    # Find the maximum insertion length in each slot.
    max_insertions = [
        max(len(insertions[idx][slot]) for idx in range(len(seqs)))
        for slot in range(centre_length + 1)
    ]

    # Build all alignment rows using the same insertion-slot widths.
    alignment = []

    for idx in range(len(seqs)):
        aligned_sequence = []

        for pos in range(centre_length + 1):
            insertion = insertions[idx][pos]
            aligned_sequence.append(
                insertion.ljust(max_insertions[pos], "-")
            )

            if pos < centre_length:
                aligned_sequence.append(residues[idx][pos])

        alignment.append("".join(aligned_sequence))

    return alignment


def sp_score(alignment: list[str], match: int = 2, mismatch: int = -1, gap: int = -2) -> int:
    #Sum-of-pairs score across all columns and sequence pairs.
    if not alignment or len(alignment) < 2:
        return 0
    width = len(alignment[0])
    total = 0
    for col_idx in range(width):
        col = [row[col_idx] for row in alignment]
        for i in range(len(col)):
            for j in range(i + 1, len(col)):
                a, b = col[i], col[j]
                if a == "-" and b == "-":
                    continue
                if a == "-" or b == "-":
                    total += gap
                elif a == b:
                    total += match
                else:
                    total += mismatch
    return total


def column_entropy(column: str | list[str]) -> float:
    #Shannon entropy in bits over non-gap residues.
    residues = [c for c in column if c != "-"]
    n = len(residues)
    if n == 0:
        return 0.0
    counts = Counter(residues)
    return -sum((cnt / n) * math.log2(cnt / n) for cnt in counts.values())


def conservation_score(alignment: list[str]) -> float:
    #Mean of (log2(20) - entropy) over columns with <= 50% gaps.
    if not alignment:
        return 0.0
    n_rows = len(alignment)
    width = len(alignment[0])
    max_bits = math.log2(20)
    scores = []

    for col_idx in range(width):
        col = [row[col_idx] for row in alignment]
        gap_frac = sum(1 for c in col if c == "-") / n_rows
        if gap_frac <= 0.5:
            scores.append(max_bits - column_entropy(col))

    return sum(scores) / len(scores) if scores else 0.0


def run_task2_for_families(families: dict) -> dict[str, dict]:
    #Run build_msa, sp_score, and conservation_score for each of the 21 families.
    results = {}
    for protein, species_map in families.items():
        seqs = [
            entry["sequence"]
            for entries in species_map.values()
            for entry in entries
            if entry.get("sequence")
        ]
        msa = build_msa(seqs)
        results[protein] = {
            "num_sequences": len(seqs),
            "msa_length": len(msa[0]) if msa else 0,
            "msa": msa,
            "sp_score": sp_score(msa),
            "conservation_score": conservation_score(msa),
        }
    return results

def per_column_conservation(alignment: list[str]) -> list[dict]:
    """Return per-column gap fraction, entropy (bits), and conservation (log2(20) - entropy)."""
    if not alignment:
        return []
    n_rows = len(alignment)
    width = len(alignment[0])
    max_bits = math.log2(20)
    rows = []

    for idx in range(width):
        col = [row[idx] if idx < len(row) else "-" for row in alignment]
        gap_frac = sum(1 for c in col if c == "-") / n_rows
        ent = column_entropy(col)
        cons = (max_bits - ent) if gap_frac <= 0.5 else None
        rows.append(
            {
                "column": idx + 1,
                "gap_fraction": round(gap_frac, 4),
                "entropy_bits": round(ent, 4),
                "conservation": round(cons, 4) if cons is not None else None,
            }
        )
    return rows