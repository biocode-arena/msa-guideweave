#!/usr/bin/env python3
import math
import os
import sys
from collections import Counter
from dataclasses import dataclass
from heapq import heappop, heappush


AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_INDEX = {a: i for i, a in enumerate(AA_ORDER)}
TO_CAPS = str.maketrans(
    "abcdefghijklmnopqrstuvwxyz",
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
)

# BLOSUM62, in the AA_ORDER order above.
BLOSUM62 = (
    (4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0),
    (-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3),
    (-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3),
    (-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3),
    (0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1),
    (-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2),
    (-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2),
    (0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3),
    (-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3),
    (-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3),
    (-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1),
    (-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2),
    (-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1),
    (-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1),
    (-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2),
    (1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2),
    (0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0),
    (-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3),
    (-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1),
    (0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4),
)

GROUPS = {
    "A": "a", "G": "a", "P": "a", "S": "a", "T": "a",
    "D": "b", "E": "b", "N": "b", "Q": "b",
    "H": "c", "K": "c", "R": "c",
    "I": "d", "L": "d", "M": "d", "V": "d",
    "F": "e", "W": "e", "Y": "e",
    "C": "f",
}

NEG_INF = -1.0e30
CONSISTENCY_SCALE = 0.8


@dataclass
class Cluster:
    rows: list
    ids: list
    left: int = -1
    right: int = -1
    height: float = 0.0
    alive: bool = True


def read_fasta(path):
    records = []
    name = None
    parts = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).translate(TO_CAPS)))
                fields = line[1:].replace(",", " ").split()
                if not fields:
                    raise SystemExit(f"{path}: empty FASTA identifier")
                name = fields[0]
                parts = []
            elif name is None:
                raise SystemExit(f"{path}: sequence data before first header")
            else:
                parts.append("".join(ch for ch in line if ch != "-"))
    if name is not None:
        records.append((name, "".join(parts).translate(TO_CAPS)))
    if not records:
        raise SystemExit(f"{path}: no FASTA records")
    seen = set()
    for name, seq in records:
        if name in seen:
            raise SystemExit(f"{path}: duplicate FASTA identifier {name!r}")
        seen.add(name)
        if not seq:
            raise SystemExit(f"{path}: empty sequence {name!r}")
    return records


def write_fasta(path, names, rows):
    out_dir = os.path.dirname(os.path.abspath(path))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    tmp = f"{path}.tmp.{os.getpid()}"
    with open(tmp, "w", encoding="utf-8") as handle:
        for name, row in zip(names, rows):
            handle.write(f">{name}\n")
            for i in range(0, len(row), 80):
                handle.write(row[i:i + 80] + "\n")
    os.replace(tmp, path)


def reduced(seq):
    return "".join(GROUPS.get(ch, "x") for ch in seq)


def kmer_counts(seq, k):
    return Counter(seq[i:i + k] for i in range(max(0, len(seq) - k + 1)))


def kmer_distance(a, b):
    ar = reduced(a)
    br = reduced(b)
    score = 0.0
    weight = 0.0
    for seq_a, seq_b, k, w in (
        (a, b, 3, 0.50),
        (a, b, 4, 0.30),
        (ar, br, 5, 0.20),
    ):
        ca = kmer_counts(seq_a, k)
        cb = kmer_counts(seq_b, k)
        denom = min(sum(ca.values()), sum(cb.values()))
        if denom:
            shared = sum(min(v, cb.get(key, 0)) for key, v in ca.items())
            score += w * shared / denom
            weight += w
    if weight == 0.0:
        return 1.0
    sim = score / weight
    lr = abs(len(a) - len(b)) / max(len(a), len(b), 1)
    return min(1.0, max(0.0, 1.0 - sim + 0.08 * lr))


def self_score(seq):
    score = 0
    for ch in seq:
        idx = AA_INDEX.get(ch)
        score += BLOSUM62[idx][idx] if idx is not None else 4
    return score


def pair_score(a, b):
    nb = len(b)
    m_prev = [NEG_INF] * (nb + 1)
    x_prev = [NEG_INF] * (nb + 1)
    y_prev = [NEG_INF] * (nb + 1)
    m_prev[0] = 0.0
    for j in range(1, nb + 1):
        y_prev[j] = (0.0 if j == 1 else y_prev[j - 1]) - 0.4
        if j == 1:
            y_prev[j] -= 10.0

    for ca in a:
        ia = AA_INDEX.get(ca, 0)
        brow = BLOSUM62[ia]
        m_curr = [NEG_INF] * (nb + 1)
        x_curr = [NEG_INF] * (nb + 1)
        y_curr = [NEG_INF] * (nb + 1)
        x_curr[0] = (0.0 if x_prev[0] < NEG_INF / 2 else x_prev[0]) - 0.4
        if x_prev[0] < NEG_INF / 2:
            x_curr[0] -= 10.0
        for j, cb in enumerate(b, 1):
            m_curr[j] = max(m_prev[j - 1], x_prev[j - 1], y_prev[j - 1]) + brow[AA_INDEX.get(cb, 0)]
            x_curr[j] = max(m_prev[j] - 10.4, x_prev[j] - 0.4, y_prev[j] - 10.4)
            y_curr[j] = max(m_curr[j - 1] - 10.4, x_curr[j - 1] - 10.4, y_curr[j - 1] - 0.4)
        m_prev, x_prev, y_prev = m_curr, x_curr, y_curr
    return max(m_prev[nb], x_prev[nb], y_prev[nb])


def estimated_pair_work(records):
    total = 0
    for i, (_, a) in enumerate(records):
        for _, b in records[i + 1:]:
            total += len(a) * len(b)
    return total


def cluster_from_distances(records, dists):
    n = len(records)
    clusters = [Cluster([seq], [i]) for i, (_, seq) in enumerate(records)]
    if n == 1:
        return clusters

    heap = []
    for (i, j), d in dists.items():
        heappush(heap, (d, i, j))

    live = n
    while live > 1:
        while True:
            d, a, b = heappop(heap)
            if a < len(clusters) and b < len(clusters) and clusters[a].alive and clusters[b].alive:
                break
        ca, cb = clusters[a], clusters[b]
        ca.alive = cb.alive = False
        merged = Cluster([], ca.ids + cb.ids, a, b, d / 2.0, True)
        m = len(clusters)
        clusters.append(merged)
        live -= 1

        sa = len(ca.ids)
        sb = len(cb.ids)
        for x, cx in enumerate(clusters[:m]):
            if not cx.alive:
                continue
            da = dists[(min(a, x), max(a, x))]
            db = dists[(min(b, x), max(b, x))]
            nd = (sa * da + sb * db) / (sa + sb)
            dists[(min(m, x), max(m, x))] = nd
            heappush(heap, (nd, x, m))
    return clusters


def make_guide(records):
    n = len(records)
    dists = {}
    if n <= 40 and estimated_pair_work(records) <= 200_000_000:
        selfs = [self_score(seq) for _, seq in records]
        for i in range(n):
            for j in range(i + 1, n):
                ps = pair_score(records[i][1], records[j][1])
                denom = max(1.0, min(selfs[i], selfs[j]))
                dists[(i, j)] = 1.0 - max(0.0, min(1.0, ps / denom))
    else:
        for i in range(n):
            for j in range(i + 1, n):
                dists[(i, j)] = kmer_distance(records[i][1], records[j][1])
    return cluster_from_distances(records, dists)


def pair_alignment(a, b):
    nb = len(b)
    m_prev = [NEG_INF] * (nb + 1)
    x_prev = [NEG_INF] * (nb + 1)
    y_prev = [NEG_INF] * (nb + 1)
    m_prev[0] = 0.0
    for j in range(1, nb + 1):
        y_prev[j] = (0.0 if j == 1 else y_prev[j - 1]) - 0.4
        if j == 1:
            y_prev[j] -= 10.0

    trace_m = [bytearray(nb + 1) for _ in range(len(a) + 1)]
    trace_x = [bytearray(nb + 1) for _ in range(len(a) + 1)]
    trace_y = [bytearray(nb + 1) for _ in range(len(a) + 1)]
    for j in range(1, nb + 1):
        trace_y[0][j] = 2

    for i, ca in enumerate(a, 1):
        ia = AA_INDEX.get(ca, 0)
        brow = BLOSUM62[ia]
        m_curr = [NEG_INF] * (nb + 1)
        x_curr = [NEG_INF] * (nb + 1)
        y_curr = [NEG_INF] * (nb + 1)
        x_curr[0] = (0.0 if i == 1 else x_prev[0]) - 0.4
        if i == 1:
            x_curr[0] -= 10.0
        trace_x[i][0] = 1

        for j, cb in enumerate(b, 1):
            sub = brow[AA_INDEX.get(cb, 0)]

            pm = m_prev[j - 1]
            px = x_prev[j - 1]
            py = y_prev[j - 1]
            if px > pm and px >= py:
                m_curr[j] = px + sub
                trace_m[i][j] = 1
            elif py > pm:
                m_curr[j] = py + sub
                trace_m[i][j] = 2
            else:
                m_curr[j] = pm + sub

            x_from_m = m_prev[j] - 10.4
            x_from_y = y_prev[j] - 10.4
            x_from_x = x_prev[j] - 0.4
            if x_from_x >= x_from_m and x_from_x >= x_from_y:
                x_curr[j] = x_from_x
                trace_x[i][j] = 1
            elif x_from_y > x_from_m:
                x_curr[j] = x_from_y
                trace_x[i][j] = 2
            else:
                x_curr[j] = x_from_m

            y_from_m = m_curr[j - 1] - 10.4
            y_from_x = x_curr[j - 1] - 10.4
            y_from_y = y_curr[j - 1] - 0.4
            if y_from_y >= y_from_m and y_from_y >= y_from_x:
                y_curr[j] = y_from_y
                trace_y[i][j] = 2
            elif y_from_x > y_from_m:
                y_curr[j] = y_from_x
                trace_y[i][j] = 1
            else:
                y_curr[j] = y_from_m

        m_prev, x_prev, y_prev = m_curr, x_curr, y_curr

    end_vals = (m_prev[nb], x_prev[nb], y_prev[nb])
    state = max(range(3), key=lambda item: end_vals[item])
    i = len(a)
    j = len(b)
    pairs = []
    while i > 0 or j > 0:
        if i == 0:
            j -= 1
        elif j == 0:
            i -= 1
        elif state == 0:
            pairs.append((i - 1, j - 1))
            state = trace_m[i][j]
            i -= 1
            j -= 1
        elif state == 1:
            state = trace_x[i][j]
            i -= 1
        else:
            state = trace_y[i][j]
            j -= 1
    return end_vals[state], pairs


def build_pair_library(records):
    if len(records) > 40 or estimated_pair_work(records) > 80_000_000:
        return {}
    library = {}
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            _, pairs = pair_alignment(records[i][1], records[j][1])
            for a_pos, b_pos in pairs:
                library.setdefault((i, a_pos), []).append((j, b_pos))
                library.setdefault((j, b_pos), []).append((i, a_pos))
    return library


def make_guide_and_library(records):
    n = len(records)
    work = estimated_pair_work(records)
    if n <= 40 and work <= 80_000_000:
        selfs = [self_score(seq) for _, seq in records]
        dists = {}
        library = {}
        for i in range(n):
            for j in range(i + 1, n):
                ps, pairs = pair_alignment(records[i][1], records[j][1])
                denom = max(1.0, min(selfs[i], selfs[j]))
                dists[(i, j)] = 1.0 - max(0.0, min(1.0, ps / denom))
                for a_pos, b_pos in pairs:
                    library.setdefault((i, a_pos), []).append((j, b_pos))
                    library.setdefault((j, b_pos), []).append((i, a_pos))
        return cluster_from_distances(records, dists), library

    dists = {}
    if n <= 40 and work <= 200_000_000:
        selfs = [self_score(seq) for _, seq in records]
        for i in range(n):
            for j in range(i + 1, n):
                ps = pair_score(records[i][1], records[j][1])
                denom = max(1.0, min(selfs[i], selfs[j]))
                dists[(i, j)] = 1.0 - max(0.0, min(1.0, ps / denom))
        return cluster_from_distances(records, dists), {}

    for i in range(n):
        for j in range(i + 1, n):
            dists[(i, j)] = kmer_distance(records[i][1], records[j][1])

    selected = set()
    for i in range(n):
        neighbors = []
        for j in range(n):
            if i == j:
                continue
            neighbors.append((dists[(min(i, j), max(i, j))], j))
        for _, j in sorted(neighbors)[:3]:
            selected.add((min(i, j), max(i, j)))

    budget = 80_000_000
    library = {}
    for i, j in sorted(selected, key=lambda pair: dists[pair]):
        cost = len(records[i][1]) * len(records[j][1])
        if cost > budget:
            continue
        budget -= cost
        _, pairs = pair_alignment(records[i][1], records[j][1])
        for a_pos, b_pos in pairs:
            library.setdefault((i, a_pos), []).append((j, b_pos))
            library.setdefault((j, b_pos), []).append((i, a_pos))

    return cluster_from_distances(records, dists), library


def sequence_weights(clusters, nseq):
    weights = [0.0] * nseq

    def visit(idx, acc):
        node = clusters[idx]
        if node.left < 0:
            weights[node.ids[0]] += max(acc, 1.0e-6)
            return
        for child_idx in (node.left, node.right):
            child = clusters[child_idx]
            branch = max(0.0, node.height - child.height)
            visit(child_idx, acc + branch / max(1, len(child.ids)))

    visit(len(clusters) - 1, 0.0)
    mean = sum(weights) / len(weights)
    if mean <= 0.0:
        return [1.0] * nseq
    return [w / mean for w in weights]


def profile(rows, ids, weights):
    width = len(rows[0])
    total = sum(weights[i] for i in ids)
    freqs = [[0.0] * 20 for _ in range(width)]
    nongap = [0.0] * width
    occ = [0] * width
    for row, seq_id in zip(rows, ids):
        w = weights[seq_id]
        for col, ch in enumerate(row):
            idx = AA_INDEX.get(ch)
            if idx is not None:
                freqs[col][idx] += w
                nongap[col] += w
                occ[col] += 1
    inv_total = 1.0 / total
    compact = []
    for col in range(width):
        if nongap[col]:
            vals = [(a, freqs[col][a] * inv_total) for a in range(20) if freqs[col][a]]
            vals.sort(key=lambda item: item[1], reverse=True)
            compact.append(vals[:6])
            nongap[col] *= inv_total
        else:
            compact.append([])
    return compact, nongap, occ


def transformed_columns(freqs):
    cols = []
    for freq in freqs:
        col = []
        for a in range(20):
            row = BLOSUM62[a]
            col.append(sum(v * row[b] for b, v in freq))
        cols.append(col)
    return cols


def gap_costs(nongap):
    opens = []
    exts = []
    for ng in nongap:
        # Insertion-like columns already containing many gaps are cheaper to
        # skip when the sister profile does not share them.
        rare = max(0.35, min(1.0, ng))
        opens.append(-(8.5 * rare + 3.0 * ng))
        exts.append(-0.35 * rare)
    return opens, exts


def column_tokens(rows, ids, weights):
    width = len(rows[0])
    tokens = [[] for _ in range(width)]
    for row, seq_id in zip(rows, ids):
        pos = 0
        weight = weights[seq_id]
        for col, ch in enumerate(row):
            if ch != "-":
                tokens[col].append((seq_id, pos, weight))
                pos += 1
    return tokens


def consistency_bonus(rows_a, ids_a, rows_b, ids_b, weights, library):
    if not library:
        return None

    b_lookup = {}
    for row, seq_id in zip(rows_b, ids_b):
        pos = 0
        for col, ch in enumerate(row):
            if ch != "-":
                b_lookup[(seq_id, pos)] = col
                pos += 1

    total_a = sum(weights[i] for i in ids_a)
    total_b = sum(weights[i] for i in ids_b)
    scale = CONSISTENCY_SCALE / max(1.0e-9, total_a * total_b)

    bonuses = []
    for toks in column_tokens(rows_a, ids_a, weights):
        row_bonus = {}
        for seq_id, pos, wa in toks:
            for other_seq, other_pos in library.get((seq_id, pos), ()):
                col = b_lookup.get((other_seq, other_pos))
                if col is not None:
                    row_bonus[col] = row_bonus.get(col, 0.0) + scale * wa * weights[other_seq]
        bonuses.append(row_bonus)
    return bonuses


def align_profiles(left, right, weights, library=None):
    rows_a, ids_a = left.rows, left.ids
    rows_b, ids_b = right.rows, right.ids
    na = len(rows_a[0])
    nb = len(rows_b[0])
    freq_a, nongap_a, _ = profile(rows_a, ids_a, weights)
    freq_b, nongap_b, _ = profile(rows_b, ids_b, weights)
    sub_b = transformed_columns(freq_b)
    bonuses = consistency_bonus(rows_a, ids_a, rows_b, ids_b, weights, library)
    open_a, ext_a = gap_costs(nongap_a)
    open_b, ext_b = gap_costs(nongap_b)

    m_prev = [NEG_INF] * (nb + 1)
    x_prev = [NEG_INF] * (nb + 1)
    y_prev = [NEG_INF] * (nb + 1)
    m_prev[0] = 0.0
    for j in range(1, nb + 1):
        bj = j - 1
        y_prev[j] = (0.0 if j == 1 else y_prev[j - 1]) + ext_b[bj]
        if j == 1:
            y_prev[j] += open_b[bj]

    trace_m = [bytearray(nb + 1) for _ in range(na + 1)]
    trace_x = [bytearray(nb + 1) for _ in range(na + 1)]
    trace_y = [bytearray(nb + 1) for _ in range(na + 1)]
    for j in range(1, nb + 1):
        trace_y[0][j] = 2

    for i in range(1, na + 1):
        m_curr = [NEG_INF] * (nb + 1)
        x_curr = [NEG_INF] * (nb + 1)
        y_curr = [NEG_INF] * (nb + 1)
        ai = i - 1
        go_a = open_a[ai]
        ge_a = ext_a[ai]
        x_curr[0] = (0.0 if i == 1 else x_prev[0]) + ge_a
        if i == 1:
            x_curr[0] += go_a
        trace_x[i][0] = 1
        for j in range(1, nb + 1):
            bj = j - 1
            score = 0.0
            sb = sub_b[bj]
            for aa, v in freq_a[ai]:
                score += v * sb[aa]
            if bonuses is not None:
                score += bonuses[ai].get(bj, 0.0)

            pm = m_prev[j - 1]
            px = x_prev[j - 1]
            py = y_prev[j - 1]
            if px > pm and px >= py:
                m_curr[j] = px + score
                trace_m[i][j] = 1
            elif py > pm:
                m_curr[j] = py + score
                trace_m[i][j] = 2
            else:
                m_curr[j] = pm + score

            x_from_m = m_prev[j] + go_a + ge_a
            x_from_y = y_prev[j] + go_a + ge_a
            x_from_x = x_prev[j] + ge_a
            if x_from_x >= x_from_m and x_from_x >= x_from_y:
                x_curr[j] = x_from_x
                trace_x[i][j] = 1
            elif x_from_y > x_from_m:
                x_curr[j] = x_from_y
                trace_x[i][j] = 2
            else:
                x_curr[j] = x_from_m

            go_b = open_b[bj]
            ge_b = ext_b[bj]
            y_from_m = m_curr[j - 1] + go_b + ge_b
            y_from_x = x_curr[j - 1] + go_b + ge_b
            y_from_y = y_curr[j - 1] + ge_b
            if y_from_y >= y_from_m and y_from_y >= y_from_x:
                y_curr[j] = y_from_y
                trace_y[i][j] = 2
            elif y_from_x > y_from_m:
                y_curr[j] = y_from_x
                trace_y[i][j] = 1
            else:
                y_curr[j] = y_from_m

        m_prev, x_prev, y_prev = m_curr, x_curr, y_curr

    end_vals = (m_prev[nb], x_prev[nb], y_prev[nb])
    best_state = max(range(3), key=lambda state: end_vals[state])

    ops = []
    i = na
    j = nb
    state = best_state
    while i > 0 or j > 0:
        if i == 0:
            ops.append((0, 1))
            j -= 1
            continue
        if j == 0:
            ops.append((1, 0))
            i -= 1
            continue
        if state == 0:
            ops.append((1, 1))
            state = trace_m[i][j]
            i -= 1
            j -= 1
        elif state == 1:
            ops.append((1, 0))
            state = trace_x[i][j]
            i -= 1
        else:
            ops.append((0, 1))
            state = trace_y[i][j]
            j -= 1
    ops.reverse()

    built = [[] for _ in rows_a + rows_b]
    pa = 0
    pb = 0
    for take_a, take_b in ops:
        if take_a:
            for r, row in enumerate(rows_a):
                built[r].append(row[pa])
            pa += 1
        else:
            for r in range(len(rows_a)):
                built[r].append("-")
        off = len(rows_a)
        if take_b:
            for r, row in enumerate(rows_b):
                built[off + r].append(row[pb])
            pb += 1
        else:
            for r in range(len(rows_b)):
                built[off + r].append("-")
    return ["".join(row) for row in built], ids_a + ids_b


def build_alignment(clusters, weights, library=None):
    def rec(idx):
        node = clusters[idx]
        if node.left < 0:
            return Cluster(node.rows, node.ids)
        left = rec(node.left)
        right = rec(node.right)
        rows, ids = align_profiles(left, right, weights, library)
        return Cluster(rows, ids)

    return rec(len(clusters) - 1)


def strip_all_gap_columns(rows):
    keep = [
        any(row[c] != "-" for row in rows)
        for c in range(len(rows[0]))
    ]
    return ["".join(ch for ch, k in zip(row, keep) if k) for row in rows]


def remove_gaponly(rows, ids):
    rows = strip_all_gap_columns(rows)
    return Cluster(rows, ids)


def refine_once(aln, split_ids, weights, library=None):
    split = set(split_ids)
    left_rows = []
    left_ids = []
    right_rows = []
    right_ids = []
    for row, seq_id in zip(aln.rows, aln.ids):
        if seq_id in split:
            left_rows.append(row)
            left_ids.append(seq_id)
        else:
            right_rows.append(row)
            right_ids.append(seq_id)
    if not left_rows or not right_rows:
        return aln
    left = remove_gaponly(left_rows, left_ids)
    right = remove_gaponly(right_rows, right_ids)
    rows, ids = align_profiles(left, right, weights, library)
    return Cluster(rows, ids)


def refine(aln, clusters, weights, library=None):
    nseq = len(weights)
    if nseq < 4:
        return aln
    internal = [
        node.ids for node in clusters
        if node.left >= 0 and 1 < len(node.ids) < nseq - 1
    ]
    internal.sort(key=lambda ids: abs(len(ids) - nseq / 2.0))
    split_limit = 6 if nseq <= 40 else 4
    leaf_limit = nseq if nseq <= 40 else 8
    for ids in internal[:min(split_limit, len(internal))]:
        aln = refine_once(aln, ids, weights, library)
    if nseq <= 40:
        leaves = list(range(nseq))
    else:
        leaves = sorted(range(nseq), key=lambda seq_id: weights[seq_id], reverse=True)
    for seq_id in leaves[:min(nseq, leaf_limit)]:
        aln = refine_once(aln, [seq_id], weights, library)
    return aln


def main(argv):
    if len(argv) != 4:
        raise SystemExit("usage: msalign.py <in.fasta> <out.afa> <threads>")
    records = read_fasta(argv[1])
    clusters, library = make_guide_and_library(records)
    weights = sequence_weights(clusters, len(records))
    aln = build_alignment(clusters, weights, library)
    aln = refine(aln, clusters, weights, library)

    out_rows = [None] * len(records)
    for row, seq_id in zip(aln.rows, aln.ids):
        out_rows[seq_id] = row
    width = max(len(row) for row in out_rows)
    out_rows = [row + "-" * (width - len(row)) for row in out_rows]
    out_rows = strip_all_gap_columns(out_rows)
    write_fasta(argv[2], [name for name, _ in records], out_rows)


if __name__ == "__main__":
    main(sys.argv)
