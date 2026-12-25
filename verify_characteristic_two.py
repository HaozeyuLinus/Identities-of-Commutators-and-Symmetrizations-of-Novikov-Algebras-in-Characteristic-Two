#!/usr/bin/env python3
"""Exact finite checks for the characteristic-two Wronskian identities.

Run with Python 3.9 or newer:  python3 verify_characteristic_two.py
Print a pair of TeX formulas: python3 verify_characteristic_two.py --generate 6
The generator uses factorially many candidate words, so start at 4, 6 or 8.
Only the standard library is needed. The script reads and writes no files.

The first calculation uses generic jets, independently of the proposed
generators. The second constructs small formal Lie quotients by linear
algebra on bracket trees. These finite tests do not prove any assertion
in all degrees.
"""

from functools import lru_cache
from itertools import permutations, product

MAX_DEGREE = 8


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def bits(x):
    """Yield the powers of two occurring in a nonnegative integer."""
    while x:
        bit = x & -x
        yield bit
        x ^= bit


def insert(rows, v):
    """GF(2) elimination with the highest set bit as pivot."""
    while v:
        k = v.bit_length() - 1
        if k not in rows:
            rows[k] = v
            return True
        v ^= rows[k]
    return False


def encode(poly, columns):
    return sum(1 << columns.setdefault(m, len(columns)) for m in poly)


def rank(polynomials):
    columns, rows = {}, {}
    for f in polynomials:
        insert(rows, encode(f, columns))
    return len(rows)


# ---------- Generic jets and the dimension formula ----------

# Each exponent of x_{i,r} occupies a 4-bit field. All exponents are at
# most 8, so multiplying monomials amounts to adding the integers. The
# low bits detect exactly the odd exponents in Leibniz's rule.
STRIDE = MAX_DEGREE + 1
LOW_BITS = sum(1 << (4*j) for j in range(STRIDE * MAX_DEGREE))


def jet(i, r=0):
    return 1 << (4 * (STRIDE*i + r))


def letter(i):
    return frozenset([jet(i)])


def multiply(f, g):
    out = set()
    for a in f:
        for b in g:
            m = a+b
            if m in out:
                out.remove(m)
            else:
                out.add(m)
    return frozenset(out)


@lru_cache(maxsize=50000)
def diff_monomial(m):
    # Replacing one x_{i,r} by x_{i,r+1} adds (16-1) times its low bit.
    return tuple(m + 15*b for b in bits(m & LOW_BITS))


def derivative(f):
    out = set()
    for m in f:
        out.symmetric_difference_update(diff_monomial(m))
    return frozenset(out)


def bracket(f, g):
    return derivative(multiply(f, g))


def word_images(counts):
    """All nested words with one marked occurrence at the innermost end.

    Jacobi moves any prescribed occurrence there. This spans the image
    also for repeated letters, without factorial division.
    """
    remaining = list(counts)
    anchor = len(counts)-1
    remaining[anchor] -= 1

    def extend(f):
        if not any(remaining):
            yield f
            return
        for i, count in enumerate(remaining):
            if count:
                remaining[i] -= 1
                x = jet(i)
                yield from extend(derivative(m+x for m in f))
                remaining[i] += 1

    yield from extend(letter(anchor))


def coefficient(counts, q):
    """[t^q] prod_{j>=1}(1-t^j) / prod_i prod_{j=1}^{m_i}(1-t^j)."""
    a = [1] + [0]*q
    for d in counts:
        for j in range(1, min(q, d)+1):
            for w in range(j, q+1):
                a[w] += a[w-j]
    for j in range(1, q+1):
        for w in range(q, j-1, -1):
            a[w] -= a[w-j]
    return a[q]


def dimension(counts):
    n = sum(counts)
    if n == 1:
        return 1
    result = coefficient(counts, n-2)
    if all(d % 2 == 0 for d in counts):
        result -= coefficient(tuple(d//2 for d in counts), n//2-1)
    return result


def partitions(n, bound):
    if n == 0:
        yield ()
    for d in range(min(n, bound), 0, -1):
        for tail in partitions(n-d, d):
            yield (d,) + tail


def check_images():
    expected_multilinear = (1, 1, 2, 5, 15, 49, 169, 602)
    total = 0
    print("Degree   Multidegrees   Multilinear image dimension")
    for n in range(1, MAX_DEGREE+1):
        checked = 0
        for counts in partitions(n, n):
            observed = rank(word_images(counts))
            expected = dimension(counts)
            require(observed == expected, ("jet rank", counts, observed, expected))
            checked += 1
            if len(counts) == n:
                require(observed == expected_multilinear[n-1], ("multilinear", n))
                print(f"{n:6d}   {checked:12d}   {observed:28d}", flush=True)
        total += checked
    print(f"All {total} multidegrees up to relabelling passed.")


# ---------- Explicit examples ----------

def cyclic(a, b, c):
    return ((a, b, c), (b, c, a), (c, a, b))


def jacobi_pairs(B, a, b, c):
    for u, v, w in cyclic(a, b, c):
        yield u, B(v, w)


def q4_pairs(B, a, b, c, d):
    for u, v, w in cyclic(b, c, d):
        yield B(a, u), B(v, w)


def q6_pairs(B, a, b, c, d, e, f):
    for u, v, w in cyclic(d, e, f):
        x, y = B(a, u), B(v, w)
        yield B(x, b), B(c, y)
        yield x, B(B(b, c), y)


def combine(B, pairs):
    """Sum the final brackets. Both sets and bit vectors use XOR."""
    first, *rest = pairs
    result = B(*first)
    for term in rest:
        result ^= B(*term)
    return result


def h_value(B, x, z, a, b, c):
    return combine(B, ((B(x, u), B(B(v, w), z)) for u, v, w in cyclic(a, b, c)))


def j8_pairs(B, z, a, b, c):
    for u, v, w in cyclic(a, b, c):
        yield h_value(B, u, z, a, b, c), B(B(v, w), z)


def special_indices(f):
    """For a multilinear image f, return the i with coefficient c_i(f)=1."""
    if not f:
        return []
    sample = next(iter(f))
    block = (1 << (4*STRIDE))-1
    letters = [i for i in range(MAX_DEGREE)
               if sample & (block << (4*STRIDE*i))]
    first = sum(jet(i, 1) for i in letters)
    return [i for i in letters if first-15*jet(i) in f]


def ell(pairs):
    return sum(i < j for f, g in pairs
               for i in special_indices(f) for j in special_indices(g)) % 2


def check_examples():
    for n, generator in ((4, q4_pairs), (6, q6_pairs)):
        pairs = list(generator(bracket, *map(letter, range(n))))
        require(not combine(multiply, pairs), ("primitive", n))
        require(not combine(bracket, pairs), ("identity", n))
        require(ell(pairs) == 1, ("ell", n))

    z, a, b, c = map(letter, range(4))
    pairs = list(j8_pairs(bracket, z, a, b, c))
    delta = frozenset(sum(jet(i, r) for i, r in enumerate(perm, 1))
                      for perm in permutations(range(3)))
    root = multiply(z, delta)
    require(combine(multiply, pairs) == multiply(root, root), "J8 primitive")
    require(not combine(bracket, pairs), "J8 identity")
    words = list(word_images((1, 1, 1, 1)))
    require(rank(words + [root]) == rank(words)+1, "J8 square obstruction")
    print("Q4, Q6, their ell values, J8 and its square obstruction passed.")


# ---------- Formal quotients, without using the predicted ranks ----------

def subdegrees(m):
    return product(*(range(d+1) for d in m))


class FormalQuotient:
    """Alternating free Lie algebra modulo Q4 and Q6, up to one target.

    Work in order of increasing total degree. An unordered pair of distinct
    basis vectors of smaller degrees is one tentative bracket coordinate.
    Build all Jacobi, Q4, Q6 rows in these coordinates. Previous relations
    inside either argument have already been imposed by using quotient
    bases there. Thus root relations and the reductions in the arguments
    account for all consequences, including substitutions by longer words.

    A basis element is named by a single bit, unique across multidegrees.
    Products in the current degree temporarily use local bits instead.
    """

    def __init__(self):
        self.bases = {}
        self.table = {}
        self.images = {}
        self.factors = {}
        self.next_bit = 1

    def new_vector(self, m, value):
        name = self.next_bit
        self.next_bit <<= 1
        self.bases[m].append(name)
        self.images[name] = value
        return name

    def B(self, u, v):
        out = 0
        for a in bits(u):
            for b in bits(v):
                if a != b:
                    out ^= self.table[(a, b) if a < b else (b, a)]
        return out

    def tuples(self, m, length, after=0):
        """Increasing tuples of basis names whose multidegrees sum to m."""
        if length == 1:
            for a in self.bases.get(m, ()):
                if a > after:
                    yield (a,)
            return
        n = sum(m)
        if n < length:
            return
        for sub in subdegrees(m):
            if not 1 <= sum(sub) <= n-length+1:
                continue
            names = self.bases[sub]
            if not names or names[-1] <= after:
                continue
            rest = tuple(a-b for a, b in zip(m, sub))
            for a in names:
                if a > after:
                    for tail in self.tuples(rest, length-1, a):
                        yield (a,) + tail

    def root_rows(self, m, include_q6=True, before=9):
        pairs = list(self.tuples(m, 2))
        for i, pair in enumerate(pairs):
            self.table[pair] = 1 << i
        rows = {}
        laws = [(3, jacobi_pairs), (4, q4_pairs)]
        if include_q6:
            laws.append((6, q6_pairs))
        # These laws are alternating in their slots, Q6 modulo Jacobi
        # and Q4. The latter point is checked separately below.
        for arity, relation in laws:
            if arity >= before and arity != 3:
                continue
            for args in self.tuples(m, arity):
                insert(rows, combine(self.B, relation(self.B, *args)))
        return pairs, rows

    def component(self, m, before=9):
        self.bases[m] = []
        if sum(m) == 1:
            self.new_vector(m, letter(m.index(1)))
            return
        pairs, rows = self.root_rows(m, before=before)
        # A pivot is the XOR of earlier coordinates in its row.
        reduced = []
        for i, (a, b) in enumerate(pairs):
            if i in rows:
                v = 0
                for bit in bits(rows[i] ^ (1 << i)):
                    v ^= reduced[bit.bit_length()-1]
            else:
                v = self.new_vector(m, bracket(self.images[a], self.images[b]))
                self.factors[v] = self.images[a], self.images[b]
            reduced.append(v)
            self.table[a, b] = v

    def build(self, target, proper_only=False):
        for m in sorted(subdegrees(target), key=sum):
            if sum(m) and (m != target or not proper_only):
                self.component(m)


def check_q6_symmetry():
    """Check Q6 modulo Jacobi and Q4 before omitting permuted Q6 rows.

    Its last three slots are visibly alternating. Symmetry in all six
    slots modulo the earlier laws then permits us to omit repetitions.
    """
    model = FormalQuotient()
    m = (1,)*6
    model.build(m, proper_only=True)
    pairs, rows = model.root_rows(m, include_q6=False)
    require(len(pairs)-len(rows) == 50, "Q4 quotient in degree 6")
    letters = next(model.tuples(m, 6))
    q = combine(model.B, q6_pairs(model.B, *letters))
    require(insert(rows.copy(), q), "Q6 independent of Q4")
    for perm in permutations(letters):
        diff = q ^ combine(model.B, q6_pairs(model.B, *perm))
        require(not insert(rows.copy(), diff), "permuted Q6")
    print("All 720 permutations of Q6 agree modulo Jacobi and Q4.", flush=True)


def check_multilinear_quotient():
    m = (1,)*MAX_DEGREE
    model = FormalQuotient()
    model.build(m)
    dims = []
    for n in range(1, MAX_DEGREE+1):
        names = model.bases[(1,)*n + (0,)*(MAX_DEGREE-n)]
        dims.append(len(names))
    require(dims == [1, 1, 2, 5, 15, 49, 169, 603], ("formal ranks", dims))
    print("Multilinear dimensions modulo Jacobi, Q4, Q6:", *dims)

    # Retain the change of basis during elimination to recover the actual
    # degree-eight dependency and verify its primitive and ell directly.
    rows, columns, kernel = {}, {}, []
    for name in model.bases[m]:
        v, rep = encode(model.images[name], columns), name
        while v:
            k = v.bit_length()-1
            if k not in rows:
                rows[k] = v, rep
                break
            w, tag = rows[k]
            v ^= w
            rep ^= tag
        else:
            kernel.append(rep)
    require((len(rows), len(kernel)) == (602, 1), "degree 8 kernel")
    pairs = [model.factors[t] for t in bits(kernel[0])]
    require(not combine(multiply, pairs), "degree 8 primitive")
    require(ell(pairs) == 1, "degree 8 ell")
    print("Degree 8 has one remaining multilinear relation with ell = 1.")


def check_repeated_quotient():
    m = (2, 2, 2, 2)
    model = FormalQuotient()
    model.build(m)
    names = model.bases[m]
    require(len(names) == 82, "formal dimension in (2,2,2,2)")
    require(rank(model.images[v] for v in names) == 81, "image in (2,2,2,2)")
    generators = []
    for i in range(4):
        degree = tuple(int(i == j) for j in range(4))
        generators.append(model.bases[degree][0])
    row = combine(model.B, j8_pairs(model.B, *generators))
    require(row != 0, "J8 nonzero modulo Jacobi, Q4 and Q6")
    image = frozenset()
    for v in bits(row):
        image ^= model.images[v]
    require(not image, "J8 formal kernel")
    print("In (2,2,2,2), J8 reduces the formal dimension from 82 to 81.")



# ---------- Direct generators in any even arity ----------

def direct_relation(n):
    """Solve I(R)=0, ell(R)=1 in the right-nested basis over GF(2).

    A sequence (i_1,...,i_n) represents [x_i1,[...,[x_i(n-1),x_in]]].
    Its root product is the product of the suffix sums of lengths
    2 through n-1 in the derivative symbols. Base n stores the exponents,
    each of which is at most n-2. The last letter is fixed. For these
    words the c-vector of the right argument is supported on the
    innermost pair, hence ell is the test p[-2]<p[0]<p[-1].
    """
    if n < 4 or n % 2:
        raise ValueError("Use an even arity at least 4")
    variables = [n**i for i in range(n)]
    columns, rows, words = {}, {}, []
    for perm in permutations(range(n-1)):
        p = perm + (n-1,)
        f = {0}
        for j in range(n-2, 0, -1):
            g = set()
            for i in p[j:]:
                g.symmetric_difference_update(t+variables[i] for t in f)
            f = g
        v = (encode(f, columns) << 1) | int(p[-2] < p[0] < p[-1])
        rep = 1 << len(words)
        words.append(p)
        while v:
            if v == 1:
                return [words[bit.bit_length()-1] for bit in bits(rep)]
            pivot = v.bit_length()
            if pivot not in rows:
                rows[pivot] = v, rep
                break
            row, tag = rows[pivot]
            v ^= row
            rep ^= tag
    raise ArithmeticError("No solution")


def square_pairs(B, pairs):
    for i, (a, b) in enumerate(pairs):
        for c, d in pairs[i+1:]:
            yield B(a, c), B(b, d)


def check_square(pairs):
    """Direct jet check of I(J)=B(R)^2. Exponents are at most two."""
    h = frozenset()
    for a, b in pairs:
        h ^= multiply(derivative(a), b)
    square = frozenset(2*t for t in h)
    root = frozenset()
    for a, b in square_pairs(bracket, pairs):
        root ^= multiply(a, b)
    require(square and root == square, "quadratic construction")
    require(not derivative(root), "square is D-constant")


def check_direct():
    for n in (4, 6, 8):
        words = direct_relation(n)
        pairs = []
        for p in words:
            f = letter(p[-1])
            for i in reversed(p[1:-1]):
                f = bracket(letter(i), f)
            pairs.append((letter(p[0]), f))
        require(not combine(multiply, pairs), ("direct relation", n))
        require(ell(pairs) == 1, ("direct test", n))
        if n <= 6:
            check_square(pairs)
            grouped = {}
            for a, b in pairs:
                grouped[a] = grouped.get(a, frozenset()) ^ b
            check_square(list(grouped.items()))
        print(f"Direct Q{n} passed with {len(words)} nested words.", flush=True)
    check_square(list(q4_pairs(bracket, *map(letter, range(4)))))
    check_square(list(q6_pairs(bracket, *map(letter, range(6)))))
    print("Direct square formulas passed for J8 and J12.", flush=True)


def check_all_formal():
    """Test the new-identity spaces in every multidegree up to total degree 8.

    First form the quotient using the lower-degree laws only. Then evaluate
    its basis in generic jets to count all remaining independent relations.
    The test of T6 before this function checks the alternating reduction.
    """
    count = 0
    print("Degree   Multidegree   Formal   Jet   New")
    for n in range(1, MAX_DEGREE+1):
        for m in partitions(n, n):
            model = FormalQuotient()
            model.build(m, proper_only=True)
            if n == 1:
                size = actual = 1
            else:
                model.component(m, before=n)
                names = model.bases[m]
                size = len(names)
                actual = rank(model.images[t] for t in names)
            excess = size - actual
            one = (n >= 4 and n % 2 == 0 and m == (1,) * n)
            two = (n >= 8 and n % 4 == 0 and m == (2,) * (n // 2))
            require(excess == int(one) + int(two), ("new relation", m, excess))
            require(actual == dimension(m), ("formal image", m, actual))
            key = "".join(map(str, m))
            print(f"{n:6d}   {key:11s}   {size:6d}   {actual:3d}   {excess:3d}")
            count += 1
    require(count == 66, "partition count")
    print("All 66 formal quotients by lower-degree identities passed.", flush=True)


def check_j8_symmetry():
    """Check all permutations of J8 and both printed representatives."""
    model = FormalQuotient()
    m = (2,) * 4
    model.build(m)
    entries = [model.bases[tuple(int(i == j) for j in range(4))][0]
               for i in range(4)]
    B = model.B
    value = combine(B, j8_pairs(B, *entries))
    require(value != 0, "J8 needs a nonzero class")
    for perm in permutations(entries):
        require(value == combine(B, j8_pairs(B, *perm)), "permuted J8")
        require(value == combine(B, square_pairs(B, list(q4_pairs(B, *perm)))),
                "J8 from the three root pairs of T4")
    print("All 24 permutations of both representatives of J8 agree.", flush=True)



def show_generators(n):
    """Print both identities for use in a TeX document with amsmath."""
    def pretty(p):
        ans = f"x_{{{p[-1]+1}}}"
        for i in reversed(p[:-1]):
            ans = "[x_{" + str(i+1) + "}," + ans + "]"
        return ans

    groups = {}
    for p in direct_relation(n):
        groups.setdefault(p[0], []).append(pretty(p[1:]))
    print(r"\begingroup\allowdisplaybreaks[4]")
    print(r"\begin{align*}")
    for i, suffixes in groups.items():
        for j, suffix in enumerate(suffixes):
            prefix = ("V_{" + str(i+1) + "}&=") if j == 0 else r"&\quad+"
            print(prefix + suffix + r"\\")
    print("S&=" + r"\{" + ",".join(str(i+1) for i in groups) + r"\}\\")
    print(f"Q_{{{n}}}&=" + r"\sum_{i\in S}[x_i,V_i]=0,\\")
    print(f"J_{{{2*n}}}&=" + r"\sum_{\substack{i,j\in S\\i<j}}[[x_i,x_j],[V_i,V_j]]=0.")
    print(r"\end{align*}")
    print(r"\endgroup")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", type=int, metavar="N",
                        help="print Q_N and J_(2N) as TeX for even N >= 4")
    options = parser.parse_args()
    if options.generate is not None:
        if options.generate < 4 or options.generate % 2:
            parser.error("Use an even arity at least 4")
        show_generators(options.generate)
        raise SystemExit(0)
    check_direct()
    check_examples()
    check_images()
    check_q6_symmetry()
    check_all_formal()
    check_j8_symmetry()
    check_multilinear_quotient()
    check_repeated_quotient()
    print("All characteristic-two checks passed.")
