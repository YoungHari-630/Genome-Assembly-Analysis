"""Assembly baselines for the D-2 synthetic short-read experiments."""

from collections import defaultdict
from heapq import heappop, heappush
from itertools import permutations
from random import Random

BASES = "ACGT"


def build_virtual_dna(length, repeat_length=0, repeat_count=0, seed=42):
    """Generate seeded DNA and substitute evenly spaced copies of one motif."""
    if length < 1 or repeat_length < 0 or repeat_count < 0:
        raise ValueError("Invalid DNA or repeat length/count")
    if repeat_length * repeat_count > length:
        raise ValueError("Repeat copies exceed the reference length")
    rng = Random(seed)
    dna = list(rng.choices(BASES, k=length))
    if repeat_length and repeat_count:
        motif = rng.choices(BASES, k=repeat_length)
        slack = length - repeat_length * repeat_count
        for i in range(repeat_count):
            start = i * repeat_length + (i + 1) * slack // (repeat_count + 1)
            dna[start:start + repeat_length] = motif
    return "".join(dna)


def generate_reads(dna, read_count, read_length, error_rate=0, seed=1000):
    """Sample forward single-end reads with replacement, anchoring both termini."""
    if read_count < 0 or not 1 <= read_length <= len(dna):
        raise ValueError("Invalid read count or length")
    if not 0 <= error_rate <= 1:
        raise ValueError("Error rate must be between 0 and 1")
    rng = Random(seed)
    last = len(dna) - read_length
    starts = [0, last] if read_count >= 2 else []
    starts.extend(rng.randrange(last + 1) for _ in range(read_count - len(starts)))
    reads = [dna[start:start + read_length] for start in starts]
    rng.shuffle(reads)
    if error_rate:
        alternatives = {base: BASES.replace(base, "") for base in BASES}
        reads = [
            "".join(rng.choice(alternatives[base]) if rng.random() < error_rate else base
                    for base in read)
            for read in reads
        ]
    return reads


def overlap_len(left, right, min_overlap=1):
    """Return the length of the longest suffix of left that prefixes right."""
    if min_overlap < 1:
        raise ValueError("Minimum overlap must be positive")
    largest = min(len(left), len(right))
    if largest < min_overlap:
        return 0
    prefix = right[:min_overlap]
    pos = left.find(prefix, len(left) - largest)
    while pos != -1:
        if right.startswith(left[pos:]):
            return len(left) - pos
        pos = left.find(prefix, pos + 1)
    return 0


def exhaustive_overlap_assembly(reads):
    """Score every input read ordering using a cached directed overlap matrix."""
    if not reads:
        return []
    overlaps = [[overlap_len(left, right) for right in reads] for left in reads]
    best_score = -1
    best_order = ()
    for order in permutations(range(len(reads))):
        total = 0
        prev = order[0]
        for current in order[1:]:
            total += overlaps[prev][current]
            prev = current
        if total > best_score:
            best_score, best_order = total, order
    pieces = [reads[best_order[0]]]
    for left, right in zip(best_order, best_order[1:]):
        pieces.append(reads[right][overlaps[left][right]:])
    return ["".join(pieces)]


def naive_overlap_assembly(reads, min_overlap=12):
    """Merge the strongest live overlap and return the remaining contigs."""
    if min_overlap < 1:
        raise ValueError("Minimum overlap must be positive")
    unique = sorted({read for read in reads if read}, key=lambda read: (-len(read), read))
    maximal = []
    for read in unique:
        if not any(len(read) < len(other) and read in other for other in maximal):
            maximal.append(read)

    live = dict(enumerate(maximal))
    candidates = []

    def add_pair(left, right):
        size = overlap_len(live[left], live[right], min_overlap)
        if size:
            heappush(candidates, (-size, left, right))

    for right in live:
        for left in range(right):
            add_pair(left, right)
            add_pair(right, left)
    next_id = len(live)
    while candidates:
        neg_size, left, right = heappop(candidates)
        if left not in live or right not in live:
            continue
        merged = live.pop(left) + live.pop(right)[-neg_size:]
        live[next_id] = merged
        for other in live:
            if other != next_id:
                add_pair(other, next_id)
                add_pair(next_id, other)
        next_id += 1
    return sorted(live.values(), key=lambda seq: (-len(seq), seq))


def kmer_set(sequences, k):
    if k < 2:
        raise ValueError("k must be at least 2")
    return {seq[i:i + k] for seq in sequences for i in range(len(seq) - k + 1)}


def debruijn_graph(words):
    """Build an edge-centric graph from distinct k-mers."""
    outgoing = defaultdict(list)
    incoming = defaultdict(int)
    for word in sorted(words):
        left, right = word[:-1], word[1:]
        outgoing[left].append(right)
        outgoing.setdefault(right, [])
        incoming[right] += 1
    return outgoing, incoming


def weak_component_count(outgoing):
    neighbors = {node: set(children) for node, children in outgoing.items()}
    for parent, children in outgoing.items():
        for child in children:
            neighbors[child].add(parent)
    remaining = set(neighbors)
    count = 0
    while remaining:
        count += 1
        stack = [remaining.pop()]
        while stack:
            for node in neighbors[stack.pop()]:
                if node in remaining:
                    remaining.remove(node)
                    stack.append(node)
    return count


def eulerian_trail(outgoing, incoming):
    """Return a directed edge-covering trail if degree and reachability permit it."""
    if not outgoing:
        return []
    starts, ends = [], []
    for node, children in outgoing.items():
        diff = len(children) - incoming.get(node, 0)
        if diff == 1:
            starts.append(node)
        elif diff == -1:
            ends.append(node)
        elif diff:
            return []
    if len(starts) != len(ends) or len(starts) > 1:
        return []

    start = starts[0] if starts else next(iter(outgoing))
    remaining = {node: iter(children) for node, children in outgoing.items()}
    stack, trail = [start], []
    while stack:
        child = next(remaining[stack[-1]], None)
        if child is None:
            trail.append(stack.pop())
        else:
            stack.append(child)
    edges = sum(map(len, outgoing.values()))
    return trail[::-1] if len(trail) == edges + 1 else []


def non_branching_paths(outgoing, incoming):
    """Yield maximal unitigs, including isolated directed cycles."""
    single = {node for node, children in outgoing.items()
              if len(children) == incoming.get(node, 0) == 1}
    seen = set()

    def walk(left, right):
        path = [left, right]
        seen.add((left, right))
        while right in single:
            child = outgoing[right][0]
            if (right, child) in seen:
                break
            seen.add((right, child))
            path.append(child)
            right = child
        return path

    for node, children in outgoing.items():
        if node not in single:
            for child in children:
                yield walk(node, child)
    for node, children in outgoing.items():
        for child in children:
            if (node, child) not in seen:
                yield walk(node, child)


def debruijn_assembly(reads, k=31):
    """Use an Eulerian trail when possible, otherwise return maximal unitigs."""
    outgoing, incoming = debruijn_graph(kmer_set(reads, k))
    trail = eulerian_trail(outgoing, incoming)
    paths = [trail] if trail else non_branching_paths(outgoing, incoming)
    contigs = [path[0] + "".join(node[-1] for node in path[1:]) for path in paths]
    return sorted(contigs, key=lambda seq: (-len(seq), seq))
