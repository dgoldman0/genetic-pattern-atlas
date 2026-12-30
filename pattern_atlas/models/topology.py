"""Joint evidence complexes through tetrahedra. All linear algebra is over F2.

Faces use increasing vertex tuples. A filtration value is the largest
support threshold at which a face exists. Zero means it never enters.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations


def boundary(face):
    return (face[:i] + face[i+1:] for i in range(len(face)))


def common_counts(sets):
    """Count common witnesses without inferring joint support from pairs."""
    incident = defaultdict(list)
    for vertex in sorted(sets):
        for witness in set(sets[vertex]):
            incident[witness].append(vertex)
    return Counter(face for group in incident.values() for d in range(1, 5)
                   for face in combinations(group, d))


def complex_at(counts, threshold):
    return frozenset(f for f, n in counts.items() if n >= threshold)


def strata(faces):
    layers = [[], [], [], []]
    for f in faces:
        layers[len(f)-1].append(f)
    return layers


def reduce_vector(vector, basis):
    while vector:
        lead = vector.bit_length()
        if lead not in basis:
            break
        vector ^= basis[lead]
    return vector


def echelon(vectors):
    basis = {}
    for v in vectors:
        v = reduce_vector(v, basis)
        if v:
            basis[v.bit_length()] = v
    return basis


def bars(counts):
    """Column reduction from high to low support, breaking ties by dimension.

    Each tuple is (dimension, first included level, last included level,
    multiplicity). Values tied at birth and death contribute no interval.
    """
    faces = sorted((f for f, n in counts.items() if n), key=lambda f: (-counts[f], len(f), f))
    indices = {f: i for i, f in enumerate(faces)}
    columns, births, intervals = {}, {}, Counter()
    for i, face in enumerate(faces):
        d = len(face)-1
        level = counts[face]
        if not (0 <= d <= 3 and level > 0 and tuple(sorted(set(face))) == face):
            raise ValueError("Invalid filtered face")
        v = 0
        if d:
            for facet in boundary(face):
                j = indices.get(facet, i)
                if j >= i:
                    raise ValueError("Filtration is not closed under faces")
                v |= 1 << j
        v = reduce_vector(v, columns)
        if v:
            lead = v.bit_length()
            columns[lead] = v
            birth = births.pop(lead-1)
            if birth > level:
                intervals[d-1, birth, level+1] += 1
        elif d <= 2:
            births[i] = level
    for i, birth in births.items():
        intervals[len(faces[i])-1, birth, 1] += 1
    return [(*key, n) for key, n in sorted(intervals.items())]


def at_level(intervals, k):
    return [sum(n for d, first, last, n in intervals if d == dim and last <= k <= first)
            for dim in range(3)]


def betti(faces):
    """Independent levelwise count using transposed boundary matrices."""
    layers = strata(faces)
    ranks = [0]
    for layer in layers[1:]:
        rows = defaultdict(int)
        for i, f in enumerate(layer):
            for facet in boundary(f):
                rows[facet] |= 1 << i
        ranks.append(len(echelon(rows.values())))
    return [len(layers[d])-ranks[d]-ranks[d+1] for d in range(3)]


def _cycles(middle, d, indices):
    """Generate a basis of cycles as bit sets in the common ambient space."""
    pivots, chains = {}, {}
    rows = {f: i for i, f in enumerate(middle[d-1])}
    for f in middle[d]:
        z = 1 << indices[f]
        v = sum(1 << rows[g] for g in boundary(f))
        while v and v.bit_length() in pivots:
            z ^= chains[v.bit_length()]
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
            chains[v.bit_length()] = z
        else:
            yield z


def _quotient(z, basis):
    # Unlike echelon insertion, reduce *all* pivot coordinates. This makes
    # the representative a linear function of z, also for stacked maps.
    remainder = 0
    while z:
        pivot = z.bit_length()
        if pivot in basis:
            z ^= basis[pivot]
        else:
            bit = 1 << (pivot-1)
            remainder |= bit
            z ^= bit
    return remainder


def through(left, right, middle=None):
    """Ranks of the through intervals in left <- middle -> right, H1 and H2."""
    if middle is None:
        middle = left & right
    if not (middle <= left and middle <= right):
        raise ValueError("Invalid inclusion")
    a, b, m = map(strata, (left, right, middle))
    result = []
    for d in (1, 2):
        indices = {f: i for i, f in enumerate(sorted(set(a[d]) | set(b[d])))}
        def boundaries(layer):
            return echelon(sum(1 << indices[f] for f in boundary(face)) for face in layer)
        u, v = boundaries(a[d+1]), boundaries(b[d+1])
        pairs = [(_quotient(z, u), _quotient(z, v)) for z in _cycles(m, d, indices)]
        ra = len(echelon(x for x, _ in pairs))
        rb = len(echelon(y for _, y in pairs))
        joint = len(echelon(x | (y << len(indices)) for x, y in pairs))
        result.append(ra+rb-joint)
    return result


def possible_fill(faces, unknown):
    """Largest completion consistent with every measured, missing and positive face."""
    complete = set(faces)
    for layer in strata(unknown):
        for f in layer:
            if len(f) == 1 or all(g in complete for g in boundary(f)):
                complete.add(f)
    return frozenset(complete)


def skeleton(faces):
    """DFS low links count cuts, branches and bridges, including disconnected graphs."""
    vertices, edges, triangles, _ = strata(faces)
    adjacent = {x: set() for x, in vertices}
    for i, j in edges:
        adjacent[i].add(j)
        adjacent[j].add(i)
    seen, low = {}, {}
    sizes, pieces, bridges = [], [], []

    def visit(x, parent):
        low[x] = seen[x] = len(seen)
        count = int(parent is not None)
        for y in sorted(adjacent[x]):
            if y not in seen:
                visit(y, x)
                low[x] = min(low[x], low[y])
                count += low[y] >= seen[x]
                if low[y] > seen[x]:
                    bridges.append((x, y))
            elif y != parent:
                low[x] = min(low[x], seen[y])
        pieces.append(count)

    for x in sorted(adjacent):
        if x not in seen:
            start = len(seen)
            visit(x, None)
            sizes.append(len(seen)-start)
    cycles3 = sum(len(adjacent[i] & adjacent[j]) for i, j in edges) // 3
    return dict(components=sorted(sizes, reverse=True), cuts=sum(n >= 2 for n in pieces),
                branches=sum(n >= 3 for n in pieces), bridges=len(bridges),
                hollow_triangles=cycles3-len(triangles))


# Induced four-vertex complexes. Permutations act on all dimensions together.
FOUR = tuple(range(4))
PARTS = tuple(f for n in (2, 3, 4) for f in combinations(FOUR, n))
EDGE_TYPES = {(1, 1, 2, 2): "path", (1, 1, 1, 3): "star", (2, 2, 2, 2): "ring",
              (1, 2, 2, 3): "tail", (2, 2, 3, 3): "diamond", (3, 3, 3, 3): "complete"}


@lru_cache(maxsize=2048)
def quartet_shape(code):
    """Canonical exact shape or None for disconnected. Bits follow PARTS."""
    parts = [face for i, face in enumerate(PARTS) if code & (1 << i)]
    degree = Counter(v for face in parts if len(face) == 2 for v in face)
    if len(degree) != 4 or sum(degree.values()) < 6:
        return None
    kind = EDGE_TYPES[tuple(sorted(degree.values()))]
    canonical = min(sum(1 << PARTS.index(tuple(sorted(p[i] for i in face))) for face in parts)
                    for p in permutations(FOUR))
    return f"{kind}-{sum(len(f)==3 for f in parts)}-{int(FOUR in parts)}-{canonical}"


@lru_cache(maxsize=32768)
def quartet_parts(vertices):
    return tuple(tuple(vertices[i] for i in f) for f in PARTS)


def quartets(faces, eligible):
    """Only fully measured quartets are eligible. Isolated vertices cannot connect."""
    out = {}
    for q in eligible:
        parts = quartet_parts(q)
        if sum(f in faces for f in parts[:6]) >= 3:
            code = sum(1 << i for i, f in enumerate(parts) if f in faces)
            shape = quartet_shape(code)
            if shape:
                out[q] = shape
    return out
