"""Dense univariate arithmetic over F_p; low coefficient first, zero returned as [].

PolyOps accepts noncanonical input coefficients and trailing zeroes. Multipoint
evaluation shares one product/remainder tree across its input polynomials. For
large balanced products multiplication uses byte-aligned Kronecker substitution.
This delegates integer multiplication to Python; the mathematical tree bound is
in terms of that multiplication cost, not an FFT performance claim for CPython.
"""


def _trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


class PolyOps:
    def __init__(self, p):
        if not isinstance(p, int) or p < 2:
            raise ValueError("the modulus must be an integer at least two")
        self.p = p

    def _normal(self, a):
        return _trim([x % self.p for x in a])

    def add(self, a, b):
        length = max(len(a), len(b))
        out = [0] * length
        for i, x in enumerate(a):
            out[i] = x
        for i, x in enumerate(b):
            out[i] += x
        return self._normal(out)

    def sub(self, a, b):
        length = max(len(a), len(b))
        out = [0] * length
        for i, x in enumerate(a):
            out[i] = x
        for i, x in enumerate(b):
            out[i] -= x
        return self._normal(out)

    def derivative(self, a):
        return self._normal([i * a[i] for i in range(1, len(a))])

    def mul(self, a, b):
        a, b = self._normal(a), self._normal(b)
        if not a or not b:
            return []
        if len(a) > len(b):
            a, b = b, a
        length = len(a) + len(b) - 1
        if len(a) <= 4 or len(a) * len(b) <= 256:
            out = [0] * length
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    out[i + j] += x * y
            return self._normal(out)
        # Every integer convolution coefficient is below the packing base.
        bound = len(a) * (self.p - 1) ** 2
        width = (bound.bit_length() + 7) // 8

        def pack(coefficients):
            data = b"".join(x.to_bytes(width, "little") for x in coefficients)
            return int.from_bytes(data, "little")

        data = (pack(a) * pack(b)).to_bytes(width * length, "little")
        view = memoryview(data)
        return _trim([
            int.from_bytes(view[k:k + width], "little") % self.p
            for k in range(0, len(data), width)
        ])

    def _inverse_series(self, a, length):
        """First length coefficients of 1/a, where a[0] is a unit."""
        inv = [pow(a[0], -1, self.p)]
        precision = 1
        while precision < length:
            precision = min(2 * precision, length)
            error = self.sub([2], self.mul(a[:precision], inv)[:precision])
            inv = self.mul(inv, error)[:precision]
        return inv + [0] * (length - len(inv))

    def _remainder(self, a, divisor, inverse_cache, node):
        """Remainder modulo a monic polynomial of positive degree."""
        degree = len(divisor) - 1
        if len(a) <= degree:
            return a
        qlen = len(a) - degree
        if degree == 1:
            x = -divisor[0]
            value = 0
            for coefficient in reversed(a):
                value = (value * x + coefficient) % self.p
            return [value] if value else []
        if degree * qlen <= 256:
            work = a.copy()
            for i in range(len(a) - 1, degree - 1, -1):
                leading = work[i] % self.p
                if leading:
                    offset = i - degree
                    for j in range(degree):
                        work[offset + j] -= leading * divisor[j]
            return self._normal(work[:degree])
        inverse = inverse_cache.get(node)
        if inverse is None or len(inverse) < qlen:
            inverse = self._inverse_series(divisor[::-1], qlen)
            inverse_cache[node] = inverse
        reversed_high = a[-qlen:][::-1]
        reversed_q = self.mul(reversed_high, inverse[:qlen])[:qlen]
        reversed_q += [0] * (qlen - len(reversed_q))
        low_product = self.mul(reversed_q[::-1], divisor[:degree])[:degree]
        return self.sub(a[:degree], low_product)

    def evaluate_many(self, polys, xs):
        """Return one row per polynomial, with one value per supplied x."""
        xs = [x % self.p for x in xs]
        if not xs:
            return [[] for _ in polys]
        positions = {x: i for i, x in enumerate(dict.fromkeys(xs))}
        ordered_indices = [positions[x] for x in xs]
        levels = [[[(-x) % self.p, 1] for x in positions]]
        while len(levels[-1]) > 1:
            level = levels[-1]
            parents = [self.mul(level[i], level[i + 1])
                       for i in range(0, len(level) - 1, 2)]
            if len(level) % 2:
                parents.append(level[-1])
            levels.append(parents)
        inverse_cache = {}
        rows = []
        for poly in polys:
            top = len(levels) - 1
            rems = [self._remainder(self._normal(poly), levels[top][0],
                                    inverse_cache, (top, 0))]
            for height in range(top - 1, -1, -1):
                rems = [self._remainder(rems[i // 2], modulus,
                                        inverse_cache, (height, i))
                        for i, modulus in enumerate(levels[height])]
            values = [r[0] if r else 0 for r in rems]
            rows.append([values[i] for i in ordered_indices])
        return rows
