"""Numerical certificate for (17,18) self-products and the affine example.

Run with Python 3.10 or later: python -I -S -B verify_high_degree.py
No downloads, local imports, seeds or numerical optimization are required.

The first three tables are feasibility witnesses, checked in validate_profiles.
CREDITS limits donors per action and singleton. PROFILES interleaves width
18 and width 17 credits, with the second limit applied to each arm. PACK
adds a reserved profile to each of the two tail certificates. Credits are
in millionths of a bit. The five successive rows of WITNESS are the three
action types in s, p, c, v and g. The test uses integers for log costs,
fractions for channel probabilities and directed decimal upper bounds
for the sums. Printed decimals are for orientation. Assertions use
unrounded bounds. The finite affine coefficient polynomial and the code
dimensions are inputs from the geometry in Appendix D.
"""

from decimal import ROUND_CEILING, localcontext
from decimal import Decimal as D
from fractions import Fraction
from functools import cache
from math import factorial, isqrt

# fmt: off
CREDITS = {
    (3, 2): (238083, 238083, 238083, 238083, 238083, 238083, 238083, 238083, 442000, 5508750, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000),
    (4, 2): (195555, 195555, 195555, 195555, 195555, 195555, 195555, 195555, 195555, 5508750, 6681180, 6681180, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000),
    (3, 3): (260740, 260740, 260740, 260740, 260740, 260740, 260740, 260740, 260740, 3834938, 4593833, 4593833, 4593833, 7040000, 7040000, 7040000, 7040000, 7040000),
    (4, 3): (178333, 178333, 178333, 178333, 178333, 178333, 178333, 178333, 333333, 3865208, 3865208, 3865208, 6535451, 6535451, 7040000, 7040000, 7040000, 7040000),
    (5, 3): (0, 132939, 132939, 132939, 132939, 132939, 247767, 247767, 247767, 3865208, 4901914, 4901914, 4901914, 6095575, 7040000, 7040000, 7040000, 7040000),
    (6, 3): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 3785625, 4513587, 4513587, 4787200, 7040000, 7040000, 7040000, 7040000, 7040000),
    (7, 3): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 3680914, 3680914, 3680914, 6100375, 6100375, 6927934, 6927934, 6997718, 7040000),
    (8, 4): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 3004375, 3283802, 4142916, 4672500, 6650625, 6650625, 6650625, 7040000, 7040000),
    (9, 4): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2956800, 3238400, 4051911, 5522488, 5710222, 6189985, 6933965, 7040000, 7040000),
    (9, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2466000, 3015965, 4348760, 5033786, 5341238, 6489726, 6861778, 7040000, 7040000),
    (10, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2466000, 3015965, 4234835, 5118779, 5520228, 6115516, 7040000, 7040000, 7040000),
    (11, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2444800, 2675200, 4364800, 4748800, 5670400, 6235927, 6529163, 7040000, 7040000),
    (12, 6): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2099270, 2842378, 4084684, 4715315, 5612185, 5648757, 7026035, 7040000, 7040000),
    (13, 6): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 2090338, 2849822, 3983969, 4680646, 5537204, 6019519, 6587924, 7036986, 7040000),
    (14, 7): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1830625, 2889732, 3880153, 4668529, 5350666, 6028650, 6467721, 7040000, 7040000),
    (15, 7): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1830400, 2889860, 3814065, 4712352, 5302627, 5961372, 6388967, 7040000, 7040000),
    (14, 8): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1627187, 2833632, 3802636, 4618430, 5302974, 5900366, 6302454, 7040000, 7040000),
    (17, 9): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1465466, 2735521, 3727673, 4561103, 5258761, 5863464, 6383694, 6841160, 7040000),
    (18, 10): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1333000, 2621762, 3651210, 4500699, 5213157, 5825796, 6354272, 6816009, 7040000),
    (20, 11): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1333000, 2504602, 3568274, 4438552, 5165338, 5787490, 6323640, 6790741, 7040000),
    (22, 12): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1333000, 2504602, 3479635, 4373415, 5115628, 5748072, 6292100, 6764957, 7040000),
}
PROFILES = {
    (6, 3): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1518541, 3785625, 4513587, 4513587, 4513587, 4513587, 4513587, 4787200, 6648558, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000),
    (8, 4): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1244375, 3004375, 3713359, 3713359, 3713359, 3713359, 4772187, 4772187, 5181796, 5772187, 7040000, 7040000, 7040000, 7040000, 7040000, 7040000),
    (9, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1058000, 2466000, 3015965, 3015965, 3518953, 4348760, 5033786, 5033786, 5454967, 5454967, 5952879, 6372871, 6864903, 6864903, 7040000, 7040000),
    (10, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1058000, 2466000, 3015965, 3015965, 3690560, 4234835, 4862179, 5118779, 5256562, 5520228, 6086414, 6225743, 6929773, 6929773, 7040000, 7040000),
    (11, 4): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1244375, 3004375, 3713359, 3713359, 3713359, 3713359, 4772187, 4833164, 6067656, 6597070, 6597070, 6597070, 6597070, 6597070, 7040000, 7040000),
    (13, 5): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1058000, 2466000, 3015965, 3015965, 3433960, 4234835, 5118779, 5118779, 5256562, 5520228, 6083289, 6115516, 6932898, 7040000, 7040000, 7040000),
    (13, 6): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 925937, 2099270, 2777708, 2842378, 3450347, 4084684, 4682256, 4715315, 5242789, 5612185, 6058854, 6084115, 6547042, 6590677, 7003304, 7040000),
    (15, 7): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 824910, 1830625, 2556466, 2889732, 3480679, 3880153, 4484603, 4668529, 5156143, 5350666, 5868767, 6028650, 6359994, 6467721, 7040000, 7040000),
    (19, 8): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 747187, 1627187, 2359453, 2833632, 3439033, 3777387, 4379936, 4634210, 5137617, 5291138, 5793583, 5910722, 6152187, 6301159, 7040000, 7040000),
    (21, 9): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1465466, 2187415, 2735521, 3357310, 3694328, 4302632, 4575923, 5087788, 5250528, 5748381, 5868953, 6319273, 6379425, 6811398, 6844955),
    (23, 10): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2621762, 3255362, 3609823, 4228490, 4513115, 5031515, 5208191, 5704831, 5828279, 6283959, 6352782, 6783374, 6817052),
    (25, 11): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2504602, 3144602, 3520000, 4150092, 4447329, 4972767, 5162944, 5659643, 5788361, 6247743, 6323244, 6754434, 6790957),
    (22, 12): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2504602, 3144602, 3479635, 4066302, 4373415, 4911193, 5115628, 5612665, 5748072, 6210479, 6292100, 6724631, 6764957),
    (25, 13): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2504602, 3144602, 3479635, 4066302, 4304663, 4846201, 5063823, 5563705, 5707392, 6172026, 6259640, 6693955, 6738572),
    (28, 14): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2504602, 3144602, 3479635, 4066302, 4304663, 4846201, 5009598, 5512455, 5665296, 6132235, 6226207, 6662359, 6711526),
    (306, 18): (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 683263, 1333000, 2037000, 2504602, 3144602, 3479635, 4066302, 4304663, 4846201, 5009598, 5512455, 5621583, 6090916, 6156093, 6596093, 6625882),
}
PACK = [
    (14,5,650000,
     (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1058000, 2003054, 2681532, 3106459, 3700286, 4002081, 4578723, 4788794, 5274166, 5407045, 5941375, 6049772, 6390000, 6390000, 6390000, 6390000),
     (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 214843, 662945, 1392467, 2003054, 2681532, 3106459, 3700286, 4002081, 4578723, 4788794, 5274166, 5407045, 5941375, 6049772, 6390000, 6390000)),
    (11,4,500000,
     (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 1244375, 2117223, 2777228, 3182515, 3787505, 4073875, 4623895, 4823937, 5346392, 5473750, 5927613, 6028125, 6540000, 6540000, 6540000, 6540000),
     (140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 140800, 234375, 810184, 1543514, 2117223, 2777228, 3182515, 3787505, 4073875, 4623895, 4823937, 5346392, 5473750, 5927613, 6028125, 6540000, 6540000)),
]
WITNESS = tuple(map(Fraction, [
    "2.41341e-18", "2.52413e-20", "2.30159e-17",
    "1.92513e-11", "2.92369e-13", "2.23359e-10",
    "5.57345e-23", "3.57055e-23", "1.80614e-20",
    "1.37958e-21", "1.46073e-21", "2.48368e-20",
    "7.67153e-7", "8.12277e-7", "1.38093e-5",
]))
# fmt: on

U = 10**6
K = 7040000
Y = D("2.52e-10")
N = 1420146
LIMIT = D("3.1e-23")
XI = D("2.08e-10")
SIG = D(".01096")
W = [0]
for m in range(1, 307):
    k = 0
    while (3 * m) ** 64 << k < 50**64:
        k += 1
    W.append(15625 * k)
assert W[1] < K and all(W[i] <= 260000 * max(17 - i, 0) for i in range(1, 307))

# Upper bounds on 2^(1/2^j) by successive integer square roots.
bits = 20
scale = 10**45
v = 2 * scale
roots = []
for _ in range(bits):
    v = isqrt(v * scale) + 1
    roots.append(D(f"{v}e-45"))


@cache
def p2(t):
    """Upper bound on 2^(t/(40*U)), also for negative t."""
    integer, rem = divmod(-((-t << bits) // (40 * U)), 1 << bits)
    a = D(2) ** integer
    for j, root in enumerate(roots, 1):
        if rem & (1 << (bits - j)):
            a *= root
    return a


def exp(x):
    """Bound terms from order 26 on by a geometric tail of ratio 1/27."""
    assert 0 <= x <= 1
    f = z = D(1)
    for i in range(1, 27):
        f = f * x / i
        z += f if i < 26 else f * D(27) / 26
    return z


def signatures():
    # Retain all orientations with the same feasible (area, lit count).
    all_shapes = []
    possible = set()
    orient = [0, 0]
    for x in range(19):
        for y in range(18):
            A = x * (17 - y) + y * (18 - x)
            assert 2 * A >= 17 * min(x + y, 35 - x - y)
            if not A or 2 * A < 17 * (x + y):
                continue
            for h in range(A // 2 + 1, A + 1):
                delta = 2 * h - A
                a, b = (17 * h) // A, (18 * h) // A
                aa, bb = min(a, 17 - y), min(b, 18 - x)
                if delta * 100 < A or h > x * aa + y * bb:
                    continue
                assert x + y <= 11 * delta and (x + y == 1 or h >= 17)
                all_shapes.append((x, y, a, b, h, delta))
                if h == A:
                    possible.add((A, h))
                    continue
                for cells, rr, cc, hr, hc in [
                    (x * (17 - y), 17 - y, x, h - (x - 1) * aa - y * bb, 0),
                    (y * (18 - x), y, 18 - x, 0, h - x * aa - (y - 1) * bb),
                ]:
                    if not cells:
                        continue
                    # Lower bounds after toggling the output row and column.
                    row = max(0, hr, h - (A + 17 - 2 * rr) * h // A)
                    col = max(0, hc, h - (A + 18 - 2 * cc) * h // A)
                    if delta == 1 or (delta == 2 and h < 28):
                        orient[delta - 1] += 1
                        assert row >= 4 or col >= 7 if delta == 1 else row + col >= 1
                    if row < rr and col < cc and row + col <= h:
                        possible.add((A, h))
    forms = [item for item in all_shapes if (2 * item[-2] - item[-1], item[-2]) in possible]
    print("Shapes, signatures, critical orientations", len(forms), len(possible), orient)
    assert (len(forms), len(possible), orient) == (15906, 9194, [21, 4])
    return forms


def steps(forms, z=0, axis=0):
    """
    A row and a column have capacities a=floor(17h/A), b=floor(18h/A).
    For z distinct global axes, sum the largest z capacities of the full
    rectangle lines restricted to the cut. Double counting at crossings
    is safe. For the common-axis pair a transverse singleton takes at most
    one. Suffix minima allow all steps of at least the required capacity
    and individual rank. A sentinel above 306 excludes impossible moves.
    """
    tables = [[[500] * 307 for a in range(19)] for _ in range(2)]
    for x, y, a, b, h, d in forms:
        top = b
        take = h
        if axis:
            top = a if axis == 17 else b
            take = 1 if x + y == 1 and (17 * x + 18 * y) != axis else min(top, h)
        elif z:
            arms = (
                [min(a, 17 - y)] * x
                + [min(a, y)] * (18 - x)
                + [min(b, 18 - x)] * y
                + [min(b, x)] * (17 - y)
            )
            take = min(h, sum(sorted(arms, reverse=True)[:z]))
        row = tables[int(x + y == 1)][top]
        row[take] = min(d, row[take])
    for table in tables:
        for a in range(18, 0, -1):
            for m in range(306, 0, -1):
                if a < 18:
                    table[a][m] = min(table[a][m], table[a + 1][m])
                if m < 306:
                    table[a][m] = min(table[a][m], table[a][m + 1])
    return tables


def pair(form, all_steps):
    """
    The price in bits is charged before multiplication by alpha = 37/40.
    Choose all first-extinction counts for the two donors. For a remaining
    balance u,v use max(u,v) for the necessary singleton comparison. The
    starting syndrome size S fixes the terminal deduction K*(S-u-v).
    Along one axis all contributions to one step fit on one physical line.
    Forbid a singleton receiving at least b from each donor if there is no
    line with at least b common checks on each. Every other mask on the pair
    is allowed in this bound.

    Separate overlapping parallel lines by their intersection size. For
    disjoint pairs sharing a line with multiplicity at least two on each
    side, allow the b-excluded price on all placements and add the full
    axis price on those meeting b. The counts use incidences with multiplicity.
    Otherwise S >= 33 and no singleton can take two from each side. Parity
    zero on either nonzero data label requires multiple control flips, so use
    the unrestricted price with twice the multiple-control budget there.
    If a linked readout connects nonadjacent data, the second datum has
    N*M placements with a factor Y. When that readout is already the root,
    allow M more choices without another Y. Other linked readouts give
    exp(2*N*Y). A readout root first chooses one of M adjacent data and pays Y.
    """
    def dp(n, b):
        multi, single = all_steps if b else steps(form, axis=n)
        t = {(0, 0): 0}
        for p in range(n + 1):
            for q in range(n + 1):
                if p + q == 0:
                    continue
                allowed = []
                for i in range(p + 1):
                    for j in range(q + 1):
                        m = i + j
                        if not m:
                            continue
                        dd = multi[max(p, q)][m]
                        if not b or min(i, j) < b:
                            dd = min(dd, single[max(p, q)][m])
                        if dd <= 306:
                            allowed.append(t[p - i, q - j] + K * (m - dd) + W[m])
                if not allowed:
                    t[p, q] = -(10**12)
                else:
                    t[p, q] = max(allowed)
        return [
            max(v - K * (s - p - q) for (p, q), v in t.items() if p + q <= s) for s in range(2 * n + 1)
        ]

    common = max(dp(18, 2)[33:])
    assert common == 40012500
    exceptional = []
    for n, b, left, right in [(17, 7, 102778750, 107553125), (18, 8, 102685000, 114421250)]:
        axis = dp(n, 0)
        restricted = dp(18, b)[2 * n]
        assert restricted == left and axis[-1] == right

        def count(t, n=n):
            return (n * (35 - n) // t) * ((n - t) * (35 - n) // t)

        shared = max(p2(37 * axis[2 * (n - i)]) / i for i in range(1, n + 1)) * n * (34 - n)
        exceptional.append(shared + count(2) * p2(37 * restricted) + count(b) * p2(37 * axis[-1]))
        print("Pair prices in microbits", n, restricted, axis[-1], common)
    many = max(unrestricted(2, all_steps))
    volume = 46870021 + 2766309 * (1 + N * Y)
    return exp(2 * N * Y) * (max(exceptional) + volume * (p2(37 * common) + D("2e-29") * p2(37 * many)))


def unrestricted(e, tables):
    a, b = tables
    cost = [0]
    for u in range(1, 18 * e + 1):
        r = (u + e - 1) // e
        cost.append(max(cost[u - i] + K * (i - min(a[r][i], b[r][i])) + W[i] for i in range(1, u + 1)))
    return cost


def validate_profiles(forms):
    """Test ranked credits against every shape, even above the minimum descent."""
    tests = 0

    @cache
    def price(c, higher, n, a, b, width):
        assert tuple(sorted(c)) == c and 0 <= c[0] <= c[-1] <= K
        if width:
            x, y = c[1::2], c[::2]
            assert len(c) == 33 and 1 <= a <= 16 and 1 <= b <= 17
            pts = [max(x[a - 1 - i] if i < a else 0, y[b - 1 - i]) for i in range(b)] * n
            if higher:
                assert (
                    len(higher) == 33
                    and tuple(sorted(higher)) == higher
                    and 0 <= higher[0] <= higher[-1] <= K
                )
                pts += [max(higher[2 * a - 1], higher[2 * b - 2])] * 306
        else:
            assert len(c) == 18
            pts = list(c[:b]) * n
        ordered = sorted(pts, reverse=True)[:306]
        high = [0]
        paid = 0
        for i, value in enumerate(ordered, 1):
            paid += value
            high.append(max(high[-1], paid + W[i]))
        return high

    cases = [(s, l, c, (), False) for (s, l), c in CREDITS.items()]
    cases.extend((s, l, c, (), True) for (s, l), c in PROFILES.items())
    cases.extend((s, l, c, res, True) for s, l, eta, c, res in PACK)
    for s, l, c, res, width in cases:
        for x, y, a, b, h, delta in forms:
            if width and h == delta:
                continue
            n = min(s, l * (x + y)) if width else (l if x + y == 1 else s)
            line = price(c, res, n, a, b, width)
            assert line[min(h, len(line) - 1)] <= K * delta
            tests += 1
    assert tests == 616284
    print("Profile checks by shape", tests)


def trace(e, z, moves, single, multi):
    """
    At fixed e,z the table stores an upper bound with u lights remaining
    and maximum individual balance at least a. Maximize over the actual
    largest balance, then take the upper envelope over a. Excluding k donors
    of at least d each limits the m contributions to (k-1)a+(e-k+1)(d-1).
    The next maximum is at least a-m and at least
    ceil((u-(k-1)a)/(e-k+1))-d+1. For a singleton, only data on its axis
    can give two, so e-z+2 such donors are always impossible. Maximize over
    z after completing the recurrence. z=0 omits the extra restriction.
    """
    neg = -(10**12)
    vals = [[0] + [neg] * 18]
    for u in range(1, 18 * e + 1):
        row = [neg] * 19
        for a in range((u + e - 1) // e, min(18, u) + 1):
            for tab, conditions in zip(moves, [(multi,), (single, (e - z + 2, 2))]):
                cap = u
                low = 0
                for k, d in conditions:
                    if k > e:
                        continue
                    rem = e - k + 1
                    cap = min(cap, (k - 1) * a + rem * (d - 1))
                    low = max(low, (u - (k - 1) * a + rem - 1) // rem - d + 1)
                for m in range(1, cap + 1):
                    dd = tab[a][m]
                    if dd <= 306:
                        row[a] = max(row[a], vals[u - m][max(low, a - m)] + W[m] + K * (m - dd))
        for i in range(17, -1, -1):
            row[i] = max(row[i], row[i + 1])
        vals.append(row)
    return [v[0] for v in vals]


def critical(e, tables):
    """Small-group prices for either channel, indexed by number of centre marks."""
    any_z = (e + 1, 1)

    def caps(vals):
        return [
            max(g - K * max(u - 18 * e + (33 * j + 1) // 2, 0) for u, g in enumerate(vals))
            for j in range(2 * e + 1)
        ]

    yield any_z, any_z, caps(unrestricted(e, tables[0]))
    for (s, l), cr in CREDITS.items():
        # Give the remaining slots credits in order of increasing rank.
        fees = []
        for j in range(2 * e + 1):
            slots = 18 * e - (33 * j + 1) // 2
            fees.append(K * slots - sum(cr[i // e] for i in range(slots)))
        yield (l + 1, 1), (s + 1, 1), fees
    single = [(k, b) for k in range(3, e + 1) for b in (1, 2, 3) if k * b <= 18]
    choices = [(q, any_z) for q in single]
    if e <= 7:
        choices.append((any_z, any_z))
    for k, t, bs in {
        3: [(3, 3, (1, 3, 5))],
        4: [(3, 4, (1, 3))],
        5: [(4, 4, (1, 3, 5, 7)), (4, 5, (1, 3, 5, 7)), (3, 5, (5,))],
        6: [(4, 6, (1, 3, 5)), (4, 5, (1, 3, 5)), (5, 6, (3,))],
        7: [(5, 6, (1, 3))],
    }.get(e, ()):
        choices.extend(((k, 1), (t, b)) for b in bs)
    for si, mu in choices:
        # For eight donors omit the axis constraint.
        vals = zip(*(trace(e, z, tables[z], si, mu) for z in (range(1, e + 1) if e < 8 else [0])))
        yield si, mu, caps(list(map(max, vals)))


def width_cost(c, eta):
    """
    After setting aside first extinctions in perfect actions, the donor
    ranks are at most width minus one. At a nonperfect step each rank is
    bounded by floor(width*h/A). For the i-th extinction of a donor take
    the larger admissible rank credit at the two widths after i-1 uses.
    At most min(s,l*(x+y)) free donors contribute if each arm has at most
    l and the whole action at most s. An arm is contained in a physical
    singleton line. Reserved donors may use the larger initial credit at
    every extinction. validate_profiles checks the ordered prefix sums plus
    w_m against K*delta for every shape. For small-group credits without
    width splitting use up to 18 ranks and include perfect steps.

    D = max(D18,D17+4), with Dn=sum max(K-credit,eta), gives
    e*D - 4*e17 - eta*H_j + eta*(e-L0), before deducting terminal misses.
    Here L0 is the total number of data incidences minus assigned lights.
    Indeed missing residual ranks number L0-e plus the lights set aside.
    Any other position in a perfect centre pays at least K-.26 >= eta.
    After scaling use alpha*e*D + .3*e - 4*e17 - alpha*eta*H_j and
    charge the common extra mu*max(e-L0,0) bits, 0 <= eta <= mu.
    The upper bound uses only tested values of eta, with no interpolation.
    """
    return max(sum(max(K - q, eta) for q in c[i::2]) + i * 4 * U for i in (0, 1))


def type_fees(e, mu):
    for (s, l), cr in PROFILES.items():
        steps = {0, mu} | {K - c for c in cr if K - c < mu}
        prices = [(e * width_cost(cr, t), t) for t in steps]
        # An arm has at most 18 donors.
        yield (
            (l + 1 if l < 18 else e + 1, 1),
            (s + 1, 1),
            [min(m - t * ((33 * j + 1) // 2) for m, t in prices) for j in range(2 * e + 1)],
        )


def block(k, t, single, L, B):
    """
    For a specified entering datum count incident singletons or rectangles
    and then readers, with unordered distinct other donors. For t>=2 shared
    first extinctions per donor on one line require parallel lines. Each side
    has at most 306 incidences. For rectangles divide both 18*306 and 306*35
    by t. A repeated neighbourhood consumes its incidences again.
    """
    if t == 1:
        a, b = (613, L) if single else (5508, B)
    else:
        a, b = (306 // t, 306 // t) if single else (5508 // t, 10710 // t)
    return D(a * b ** (k - 1)) / factorial(k - 1)


def layers(total, bounds):
    # Integrate the price distribution in increasing order, taking the least excess mass so far.
    remaining = total
    charge = D(0)
    for q, m in sorted(bounds):
        if m < remaining:
            charge += (remaining - m) * p2(q)
            remaining = m
            if not m:
                break
    assert not remaining
    return charge


def pieces(e, g, F, d, prices):
    """
    The input g here is the already inflated activity X. Write v for a datum
    with attached branches, t for marks, a for the common surcharge factor.
    Let T=v exp(O*T). The three entries of each raw row are coefficients
    of 1,t,t^2 in C(v,t), the sum of
        O*v^2 + a*(T-v-O*v^2) + a*v*(18Y+d),
        a*F*v*t  *(1+ 613*(exp(L*a*F*v)-1)),
        a*F*v*t^2*(1+5508*(exp(B*a*F*v)-1)).
    The first terms count overlap components and isolated exceptions.
    An isolated line can absorb an incident readout, whose neighbours
    are covered by the datum, or pay for an incomplete label. Full lines
    are grouped by their first-contact centre. Only those still needing
    a centre after reserving donors retain marks. Each block is connected.
    Contract blocks and root a spanning tree at the specified site.

    For e>=9 the width-17 weight is 1/16. Normalize the data-root sum by
    its root weight. Every child again carries its own weight. The matrix
    test in branches bounds V,M,O,J,L,B after this weighting. Charge a=2^mu
    per isolated free datum, reserved datum or satellite, and once for each
    overlap component of size >=3. A component of size h loses at least h-1
    incidences since a check with k readers joins at most k components. A pair
    loses at least two by parity on the shared check, by a further incidence
    there, or by a zero-parity datum. Distinct free components share no checks.
    Thus these charges suffice for max(e-L0,0), even after reserving a block.

    With z counting data, v=z exp(V*C+N*Y*exp(M*C)). Root series are C
    and Y exp(M*C)+J*Y*a*v. Let P=exp(e*V*C). In Lagrange inversion expand
    the outer readout exponential in i. For powers C^r up to r=e use
    (1+i*M/(e*V))^r <= exp(i*M/V) <= 1.1^i. This yields gamma=exp(1.1*e*N*Y)
    and the data coefficient gamma*[v^e t^j]P/(e*V). The extra exp(M*C)
    at a readout root costs another 1.1. The second summand uses degree e-1.

    To bound an exceptional mass, distinguish k donors of one action or arm.
    Among remaining free data, assign each isolated neighbour of the reserved
    set to one of its k members. The trees on other free data are unchanged.
    The block term is H=block*(a*v)^k exp(O*k*a*v)*(1+O*a*v) allowing
    entry via such a satellite. Add lambda*H to C. Differentiation at zero
    gives H divided by 1-v*(V+N*M*Y*exp(M*C))*dC/dv. The denominator
    cancels the Jacobian when extracting in v. The additional v at a
    readout entry costs at most (e-k)/(O*k*a) by comparing consecutive
    exponential coefficients. Sum surviving marks only up to j. At fixed
    group labels and j take the largest price over admissible surrounding
    histories. To exceed a conditional price some history must exhibit the
    corresponding geometric block. Count that existence without charging
    for the number of contexts. This gives the common mass bounds in layers.
    """
    small = e <= 8
    if small:
        O, V, M, J, L, B = 612, 46870021, 2766309, 35, 630, 10133
    else:
        O, V, M, J, L, B = 309, 24231838, 1430316, 19, 327, 5547
    mu = 600000 if d else 750000
    a = D(1) if small else p2(40 * mu)
    options = prices[e] if small else list(type_fees(e, mu))
    gamma = exp(D("1.1") * N * e * Y)
    # Coefficients in the site and mark variables from the derivative of an exponential.
    P = [[D(1)]]
    C = [None]
    for i in range(1, e + 1):
        if i == 1:
            raw = (a * (18 * Y + d), a * F, a * F)
        else:
            raw = (
                (D(1) if i == 2 else a) * D((i * O) ** (i - 1)) / factorial(i),
                613 * (a * F) ** i * L ** (i - 1) / factorial(i - 1),
                5508 * (a * F) ** i * B ** (i - 1) / factorial(i - 1),
            )
        C.append([e * V * i * x for x in raw])
        row = [D(0)] * (2 * i + 1)
        for h in range(i):
            for j, q in enumerate(P[h]):
                for k, c in enumerate(C[i - h]):
                    row[j + k] += c * q
        P.append([t / i for t in row])

    @cache
    def excess(k, t, single):
        if k > e:
            return [(D(0), D(0))] * (2 * e + 1)
        n = e - k
        cm = block(k, t, single, L, B) * gamma * a**k
        ratio = D("1.1") * Y * (M + J * (V + N * M * Y) * n / (O * k))
        v = [D(0)] * (2 * e + 1)
        for i in range(n + 1):
            mult = cm * (O * k * a) ** i * (k + i) / (k * factorial(i))
            for j, c in enumerate(P[n - i]):
                v[j] += c * mult
        out = []
        s = D(0)
        for u in v:
            s += u
            out.append((s, s * ratio))
        return out

    val = [D(0), D(0)]
    for j, item in enumerate(P[e]):
        p = gamma * item / (e * V)
        measure = Y * (D("1.1") * M * p + J * a * gamma * (P[e - 1][j] if j < len(P[e - 1]) else 0) / e)
        bars = [[], []]
        for si, mu, fees in options:
            counts = zip(excess(*si, True)[j], excess(*mu, False)[j])
            for out, (m1, m2) in zip(bars, counts):
                out.append((37 * fees[j] + (0 if small else 12 * e * U), m1 + m2))
        val[0] += layers(p, bars[0])
        val[1] += layers(measure, bars[1])
    return tuple(g**e * q for q in val)


def tail(g, F, d):
    """
    Take a maximal disjoint packing of blocks of l+1 donors on one arm or
    s+1 in an action. Unreserved donors satisfy the free profile. Pay the
    last eta*(e-L0) term by eta per datum, so a=1. Mark weight <=1 permits
    loss of centre marks on reservation. The two block terms replace free
    prices by the packed price once per reserved donor. At inflated rate u
    the four positive substitutions at (a,t,y,H) bound the datum, overlap
    tree, readout and data-root series by induction on height. The variable
    a here denotes the datum series v. Scaling back pays (g/u)^41 for all
    orders >=41, including the additional readout-root term 19*Y*v.
    """
    s, l, eta, c, h = PACK[int(bool(d))]
    assert 0 <= eta <= K - 260000 and eta % 2 == 0
    lo, hi = [37 * (width_cost(z, eta) + eta) + 12 * U for z in (c, h)]
    mark = p2(-37 * 33 * eta // 2)
    u, a, t, y, H = map(
        D,
        ("3.1e-29", "2e-6", "2.006e-6", "3e-10", "2.85e-8")
        if d
        else ("5.6e-29", "5e-6", "5.015e-6", "3e-10", "2.06e-8"),
    )
    assert u > g
    packed = a * p2(hi - lo) * exp(309 * a)
    total = a * (exp(309 * t) - 1 + 18 * Y + d)
    for line, k, L, degree, weight in [
        (True, l + 1, 327, 613, mark),
        (False, s + 1, 5547, 5508, mark**2),
    ]:
        total += a * F * weight * (1 + degree * (exp(L * F * a) - 1))
        total += block(k, 1, line, 327, 5547) * (1 + 309 * a) * packed**k
    worst = max(
        D("1.24") * u * p2(lo) * exp(24231838 * H + N * y) / a,
        a * exp(309 * t) / t,
        Y * exp(1430316 * H) / y,
        total / H,
    )
    assert worst < (D(".997628") if d else D(".998556"))
    print("Maximum tail ratio", f"{worst:.9f}")
    assert H * (g / u) ** 41 < (D("2.55e-25") if d else D("4.088e-35"))
    return [r * (g / u) ** 41 for r in (H, y + 19 * Y * a)]


def wire(rc, q):
    """Put every movable wait at the largest allowed weight for each case."""
    u = 2 * rc / (3 - 2 * rc)
    v = 8 * rc / (15 - 8 * rc)
    tau = 4 * rc / (15 - 8 * rc)
    for n in (17, 18):
        total = (1 + u) ** (54 - n) * (1 + v) ** n - 1
        extra = total - (54 - n) * u - n * v
        # At most 34 internal waits precede the last gate. The first missed check costs the most.
        complete = 35 * u + v / 2
        part = u * (34 * Fraction(SIG) + (19 - n) * Fraction(SIG) ** n)
        part += v * (sum(Fraction(SIG) ** i for i in range(1, n)) + Fraction(SIG) ** n / 2)
        assert total < 34 * rc and extra < Fraction("1e-29") * 34 * rc
        assert complete < Fraction(".704") * 34 * rc and part + extra < Fraction(".0075") * 34 * rc
    return max((1 - 2 * rc / 3) ** (-19) / (1 - q) / (1 - tau) ** 35 - 1, q / (1 - 2 * q))


def branches(p, rc, q):
    # Reconstruct contact bounds from the sizes of the two types of Tanner balls.
    v2, c2 = 290, 289
    v3, c3 = 18 * 273, 17 * 273
    v4, c4 = 1 + 289 * 273, 1 + 288 * 273
    mat = [
        [v2 * v4, c3 * c3, v2 * c3, c3 * v4],
        [v3 * v3, c4 * c2, v3 * c2, c4 * v3],
        [v2 * v3, c3 * c2, v2 * c2, c3 * v3],
        [v3 * v4, c4 * c3, v3 * c3, c4 * v4],
    ]
    for h in (1, 16):
        V, M, O, J, L, B = (
            (46870021, 2766309, 612, 35, 630, 10133)
            if h == 1
            else (24231838, 1430316, 309, 19, 327, 5547)
        )
        assert all(row[0] + h * row[1] <= V * h and row[2] <= N for row in mat[:2])
        assert mat[2][0] + h * mat[2][1] <= M * h and mat[2][2] < 83811
        assert O * h >= max(17 * (17 + 17 * h), 18 * (18 + 16 * h))
        assert J * h >= 18 + 17 * h and L * h >= 18 * (18 + 17 * h)
        assert (
            (B == 10133 and 306 * 35 - 18 * 16 - 17 * 17 <= B)
            if h == 1
            else B * h >= 306 * (18 + 17 * h)
        )
        assert exp(D(M) / V) < D("1.1")
    f, c = SIG / 4, SIG / 7
    assert p2(-37 * K) <= SIG and SIG**2 <= min(f, c) and SIG**3 / 9 <= f * c
    assert all(p2(-37 * W[m]) / m <= D(".0742") for m in range(1, 307))
    # Use a denominator exact at this precision for the sum over the coordinate lists.
    weight = D(28) / ((4 - 289 * SIG) * (7 - 289 * SIG))
    assert 0 < weight < D("8.77513") and 289 * SIG < 4

    def dec(a):
        return D(a.numerator) / a.denominator

    T = [dec(w) for w in WITNESS]
    assert all(Fraction(a) == b for a, b in zip(T, WITNESS, strict=True))
    s, pw, ca, t, g = [T[j : j + 3] for j in range(0, 15, 3)]
    common = [a + b for a, b in zip(s, t)]

    def scalar(w):
        return 18 * w[0] + 17 * w[1] + 306 * w[2]

    ratios = []
    for i, n in enumerate((17, 18, 1, 17, 18, 306)):
        row = mat[(0, 1, 2, 0, 1, 3)[i]]
        bridges = sum(row[:3]) * LIMIT + row[0] * common[0] + row[1] * common[1] + row[3] * common[2]
        paths = n * weight * scalar(pw)
        z = bridges + paths + (n * scalar(g) if i < 2 else 0)
        if i < 3:
            assert z < (D(".077") if i < 2 else D(".001"))
            continue
        j = i - 3
        b = n * XI
        start = (SIG / 9, SIG**2 / 10, SIG / 17)[j]
        later = (f, c, f)[j]
        assert start <= later
        A = SIG * b**3 * exp(z + b)
        past = n * weight * (36 * LIMIT + scalar(ca) + scalar(t))
        plain = exp(bridges + 2 * b)
        one = exp(paths) - 1
        # Subtract the same upper paths value. The whole expression is increasing.
        ratios.extend(
            (
                (A + past * plain * (start + later * one)) / s[j],
                (start * (plain - 1) + later * (plain * one - paths)) / pw[j],
                (A + later * past * (exp(z + 2 * b) - 1)) / ca[j],
                D(".0742") * n * 35 * LIMIT * exp(z) / t[j],
                D(".0742") * (exp(z) - 1) / g[j],
            )
        )
    assert len(ratios) == 15 and max(ratios) < D(".992067")
    print("Maximum of 15 tree ratios", f"{max(ratios):.10f}")
    rv = LIMIT + max(common[0] + 17 * common[2], common[1] + 18 * common[2])
    rm = XI + LIMIT + 35 * rv
    load = 2766309 * rv + 83811 * rm
    assert rv < D("4.148e-16") and rm < D("2.081e-10")
    assert 199 * (46870022 * rv + N * rm) < D(".058791") and load < D(".000017436")
    print("Root masses", f"{rv:.9E}", f"{rm:.9E}")
    assert max(rv, rm) < D(".005") and 199 * (46870022 * rv + N * rm) < D(".060") and load < D(".010")
    assert dec(wire(rc, q)) * exp(D(".025") + max(load, 83811 * XI)) < XI
    assert dec(1 / (1 - 2 * p)) * exp(D(".152") + 199 * N * XI) < D("1.24")
    assert XI * exp(D(".001")) * p2(40 * 260000) < Y


def support_bound():
    """Bound the union of visited data by 135e for the Bernoulli compiler.

    At the first score strictly below t, each original singleton has
    fewer than 9(1+t) lights. At most b(t)e lights are in their union.
    Outside it, any light above the discrepancy background must have
    been created before the crossing, by a step of score >= t. Thus
       sum_{score < t} delta - sum_{score >= t} (A-delta)/2 <= b(t)e.
    With no crossing the left side is nonpositive. Add the nine
    inequalities at k/9 with the weights below to 2/17 times total
    descent. The resulting coefficient pays for every flipped qubit.
    Include the original e sites. This refinement is only used for
    enumerating connected sets, not for the rate inequalities.
    """
    weights = list(
        map(
            Fraction,
            [
                "169/85",
                "15314/8415",
                "5101/3366",
                "5105/3978",
                "2186/1989",
                "2188/2295",
                "15301/18360",
                "53/72",
                "100/153",
            ],
        )
    )
    assert 1 + Fraction(2, 17) * 18 + sum(w * (8 + k) for k, w in enumerate(weights, 1)) < 135
    for x in range(19):
        for y in range(18):
            a = 17 * x + 18 * y - 2 * x * y
            if not a or 2 * a < 17 * (x + y):
                continue
            for d in range(2 - a % 2, a + 1, 2):
                if 100 * d < a:
                    continue
                credit = Fraction(2 * d, 17) + sum(
                    w * (d if d * 9 < k * a else (d - a) // 2) for k, w in enumerate(weights, 1)
                )
                assert x + y <= min(credit, 11 * d)


def affine(p, rc, q):
    """Evaluate the two Bernoulli witnesses and the affine finite circuit sector."""
    n, m = 177157, 88434
    z = p / (1 - p)
    bounds = [z**34 / (1 + z**34), 5202 * p**17 * (1 - (n - 17) * p - m * q)]
    R = n * Fraction("4.148e-16") + m * Fraction("2.081e-10")
    assert R < Fraction("1.841e-5")

    # Replace exp(1) by a rational lower bound, dropping the extra 1 in M+1.
    def show(v):
        return f"{D(v.numerator) / v.denominator:.9E}"

    for lower, floor, M in zip(bounds, ("1.97e-983", "2.31e-488"), (227000, 113000), strict=True):
        assert lower > Fraction(floor)
        assert M % 100 == 0
        base = sum(Fraction(1, factorial(i)) for i in range(13))
        assert R * 5120 < Fraction(floor) * base ** (M // 100)
        print("Bernoulli lower bound and sufficient order", show(lower), M)
    # Finite primitive tail, followed by the affine sector at the same rates.
    S = 11246724 * rc / (1 - rc) + m * q / ((1 - rc) * (1 - q))
    assert S < Fraction("1.769e-5") and exp(2 * D("1.769e-5")) < 2
    pw, pa = 2 * rc / 3, 8 * rc / 15
    theta = (1 - (1 - 2 * pw) ** 19 * ((15 - 16 * rc) / (15 - 8 * rc)) ** 35 * (1 - 2 * q)) / 2
    zw, zc = pw / (1 - pw), pa / (1 - pa)
    w = 1 - 6471288 * pw - 3095190 * pa
    empty = 1 - (m - 18) * theta
    assert w > 0 and empty > 0
    X, Y = ((h * zw * theta + zc / 2) / (h * zw + zc) for h in (17, 2))
    x, y = X / (1 - X), Y / (1 - Y)
    poly = (
        1
        + 2 * x
        + 21 * x**2
        + 100 * x**3
        + 66 * x**4
        + 220 * x**5
        + y * (3 * x + 33 * x**2 + 78 * x**3 + 286 * x**4)
    )
    result = (
        306
        * w
        * (17 * zw + zc) ** 14
        * (2 * zw + zc)
        * theta**3
        * empty
        * (1 - X) ** 14
        * (1 - Y)
        * poly
    )
    assert result > Fraction("4.86e-469")
    print("Circuit lower bound", show(result))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    forms = signatures()
    validate_profiles(forms)
    tbl = [steps(forms, z) for z in range(8)]
    for n in (17, 18):
        assert max(v - K * (n - i) for i, v in enumerate(unrestricted(1, tbl[0])[: n + 1])) <= 18 * U
    pairs = pair(forms, tbl[0])
    p, rc, q = map(Fraction, ("1.25e-29", "3.5e-31", "2e-10"))
    branches(p, rc, q)
    support_bound()
    affine(p, rc, q)
    prices = {e: list(critical(e, tbl)) for e in range(3, 9)}
    for title, g, ff, dd in [
        ("Bernoulli", D("1.25e-29"), "1", "0"),
        ("Circuit", 34 * D("3.5e-31"), ".704", ".0075"),
    ]:
        assert Fraction(g) == (p if title == "Bernoulli" else 34 * rc)
        print(title)
        x = D("1.24") * g
        f, d = D(ff), D(dd)
        a = x * exp(N * Y) * p2(37 * 18 * U) + x * x * pairs
        rows = [(a, a * 2766309 * Y)]
        rows.extend(pieces(e, x, f, d, prices) for e in range(3, 41))
        rows.append(tail(g, f, d))
        data, measure = map(sum, zip(*rows))
        cap, mcap = (
            ("2.52871e-23", "1.78264e-26") if title == "Bernoulli" else ("2.56136e-23", "2.11205e-26")
        )
        assert data < D(cap) < LIMIT and measure < D(mcap) < LIMIT
        print(
            "Data / readout / data budget used",
            f"{data:.8E}",
            f"{measure:.8E}",
            f"{100 * data / LIMIT:.5f}%",
        )
    print("PASS  (17,18)  p <= 1.25e-29, q <= 2e-10, rc <= 3.5e-31, rm <= 2e-10")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 65
        ctx.rounding = ROUND_CEILING
        main()
