"""Exact certificate for the color-index bounds. Run with assertions enabled."""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from pathlib import Path

from sympy import Matrix, Poly, SparseMatrix, binomial, diag, eye, factor, symbols, zeros


def color(left, right):
    weights = Counter()
    for upper in range(right, left + right + 1):
        for lower in range(right + 1):
            weights[3 * (upper + lower) - 2 * (left + 2 * right)] += upper - lower + 1
    moments = []
    for power, norm in [(2, 6), (3, -6), (5, -30)]:
        value = sum(count * weight**power for weight, count in weights.items())
        assert value % norm == 0
        moments.append(value // norm)
    assert (moments[0] - moments[1]) % 2 == (moments[1] - moments[2]) % 2 == 0
    return sum(weights.values()), *moments


def projections(limit):
    blocks = []
    for left in range(limit):
        for right in range(limit):
            if (left + 1) * (right + 1) * (left + right + 2) > 2 * limit:
                continue
            size, index, cubic, fifth = color(left, right)
            for weak in range(1, limit // size + 1):
                if size * weak == 1:
                    continue
                level = comb(weak + 1, 3)
                blocks.append((size * weak, index * weak, level * size, cubic * weak,
                               fifth * weak, cubic * level, (left, right, weak)))
    blocks.sort()

    def visit(start, dim, strong, weak, cubic, fifth, mixed, pattern):
        if strong >= 5 and strong % 2 and weak % 2 and cubic > 0 and cubic % 2:
            det = fifth * weak * cubic - 12 * mixed * strong * cubic
            assert det % 2
            if det and not (3 * fifth % det or 3 * strong * cubic % det):
                yield dim, strong, -3 * strong * cubic // det, 3 * fifth // det, pattern
        for pos in range(start, len(blocks)):
            size, inc, level, third, high, cross, label = blocks[pos]
            if dim + size > limit:
                break
            yield from visit(pos, dim + size, strong + inc, weak + level, cubic + third,
                             fifth + high, mixed + cross, pattern + (label,))

    yield from visit(0, 0, 0, 0, 0, 0, 0, ())


def indices(rank):
    def visit(columns, rows):
        boxes = sum(rows)
        dimension = prod(Fraction(rows[first] - rows[last] + last - first, last - first)
                         for last in range(rank) for first in range(last) if rows[first] != rows[last])
        casimir = sum(length * (length + rank - 1 - 2 * pos) for pos, length in enumerate(rows))
        cost = dimension * Fraction(rank * casimir - boxes**2, rank * (rank**2 - 1))
        assert cost.denominator == 1
        if cost >= 11 * rank:
            return
        dual = tuple(rank - height for height in reversed(columns))
        if columns < dual:
            yield columns, int(cost)
        for height in range(columns[-1] if columns else 1, rank):
            yield from visit(columns + (height,), [length + (pos < height) for pos, length in enumerate(rows)])

    return dict(visit((), [0] * rank))


def moments(left, right):
    def raw(first, second):
        weights = Counter()
        for low in range(first + 1):
            for high in range(second + 1):
                weights[first - second - 3 * (low - high)] += (first + 1 - low) * (second + 1 - high)
        return weights

    weights = raw(left, right)
    weights.subtract(raw(left - 1, right - 1))
    assert min(weights.values()) >= 0
    result = []
    for power, divisor in [(0, 1), (2, 6), (3, -6), (5, -30)]:
        value = sum(count * weight**power for weight, count in weights.items())
        assert value % divisor == 0
        result.append(value // divisor)
    assert len({entry % 2 for entry in result[1:]}) == 1
    return result


def cores():
    blocks = []
    for left, right in product(range(6), repeat=2):
        size, index, cubic, fifth = moments(left, right)
        for weak in range(1, 27 // size + 1):
            if 2 <= size * weak <= 26:
                level = sum(weight**2 for weight in range(1 - weak, weak, 2)) // 2
                blocks.append(((size * weak, index * weak, size * level, cubic * weak, fifth * weak, cubic * level), (left, right, weak)))
    states = [((0,) * 6, ())]
    for increments, label in sorted(blocks, reverse=True):
        for totals, labels in states.copy():
            for count in range(1, (26 - totals[0]) // increments[0] + 1):
                states.append((tuple(old + count * step for old, step in zip(totals, increments)), labels + (label,) * count))
    passed = []
    for (size, strong, weak, cubic, fifth, mixed), labels in states:
        if strong < 5:
            continue
        if not (weak * cubic) % 2:
            continue
        determinant = cubic * (weak * fifth - 12 * mixed * strong)
        assert determinant % 2
        if (3 * fifth) % determinant == (3 * strong * cubic) % determinant == 0:
            passed.append((size, strong, -3 * strong * cubic // determinant, 3 * fifth // determinant, labels, cubic))
    print('blocks, multisets incl empty, both signs:', len(blocks), len(states), len(passed))
    positive = [row[:-1] for row in passed if row[-1] > 0]
    print('positive by (size,K):', sorted(Counter(row[:2] for row in positive).items()))
    print('surviving block labels:', sorted({label for row in positive for label in row[-1]}))
    assert len(passed) == 56 and len(positive) == 28 and min(row[0] for row in positive) == 13
    assert (len(blocks), len(states)) == (64, 33737)
    def canonical(rows):
        return sorted((*row[:-1], sorted(row[-1])) for row in rows)
    assert canonical(positive) == canonical(projections(26))
    return canonical(positive)


def traces(rank):
    probes = [[1, 1, -2], [1, 1, 1, 1, -4]]
    def power(weights, degree):
        return sum(entry**degree for entry in weights)
    basis = Matrix([[power(probe, 5), 10 * power(probe, 2) * power(probe, 3)] for probe in probes])
    table = []
    for order, choose in [(1, combinations), (2, combinations), (2, combinations_with_replacement), (3, combinations), (3, combinations_with_replacement)]:
        values = []
        for probe in probes:
            weights = list(map(sum, choose(probe + [0] * (rank - len(probe)), order)))
            index, anomaly, fifth = [power(weights, degree) for degree in (2, 3, 5)]
            values.append((index // power(probe, 2), anomaly // power(probe, 3), fifth))
            assert index % power(probe, 2) == anomaly % power(probe, 3) == 0
        assert values[0][:2] == values[1][:2]
        leading, mixed = basis.inv() * Matrix([value[2] for value in values])
        assert (leading - values[0][1]) % 12 == 0
        table.append((*values[0][:2], int((leading - values[0][1])/12), int(mixed)))
    assert table == [(1, 1, 0, 0), (rank-2, rank-4, -1, 1), (rank+2, rank+4, 1, 1),
                     (comb(rank-2, 2), (rank-3)*(rank-6)//2, 6-rank, rank-6),
                     (comb(rank+3, 2), (rank+3)*(rank+6)//2, rank+6, rank+6)]
    return table


def screen(rows):
    results = {}
    for rank in range(13, 27):
        table = traces(rank)
        types = [(1,), (2,), (1, 1), (3,), (1, 1, 1)]
        assert indices(rank) == {key: row[0] for key, row in zip(types, table) if row[0] < 11*rank}
        targets = {(row[2], row[3]) for row in rows if row[0] <= rank}
        def scan(position, budget, anomaly, primitive, mixed, higher):
            if not position:
                return int(higher and abs(anomaly) <= budget and (primitive, mixed) in targets)
            cost, cubic, first, second = table[position]
            maximum = budget // cost
            return sum(scan(position-1, budget-abs(count)*cost, anomaly+count*cubic, primitive+count*first,
                            mixed+count*second, higher or (position >= 3 and count != 0))
                       for count in range(-maximum, maximum+1))
        hits = scan(4, 11*rank-1, 0, 0, 0, False)
        assert hits == 0
        results[rank] = dict(targets=len(targets), higher_hits=hits)
    return results


def conjugate(weights):
    return [tuple(-entry for entry in weight) for weight in weights]


def witness(level):
    triplet = [(1, 0), (0, 1), (-1, -1)]
    trivial = [(0, 0)]

    def block(colors, weak, charge):
        return [(*color_weight, spin, charge) for color_weight, spin in product(colors, weak)]

    doublet = [-1, 1]
    colored = block(triplet, [0], 1)
    minus = block(trivial, [0], -3)
    if level == 1:
        defining = block(triplet, [0], -2) + block(trivial, doublet, 3) + [(0, 0, 0, 0)]*2
    else:
        positive, negative = (level + 3) // 2, (level - 3) // 2
        defining = (positive * colored + negative * conjugate(colored) + block(trivial, doublet, 0)
                    + (positive - 1) * minus + (negative - 1) * conjugate(minus))
    rank = len(defining)
    assert rank == (7 if level == 1 else 4 * level) and not any(map(sum, zip(*defining)))
    assert sum(weight[0]**2 for weight in defining) == 2*level
    family = (block(triplet, doublet, 1) + block(conjugate(triplet), [0], -4)
              + block(conjugate(triplet), [0], 2) + block(trivial, doublet, -3) + block(trivial, [0], 6))
    anti, sym = (level + 1) // 2, (level - 1) // 2
    residual = Counter()
    if level == 1:
        assert (rank-3)*(rank-6)//2 == 2
        cost = 3*(comb(rank-2, 2)+2)
        terms = [(combinations(defining, 3), 3), (combinations(defining, 1), -6)]
    else:
        assert anti * (rank - 4) == sym * (rank + 4)
        cost = anti * (rank - 2) + sym * (rank + 2)
        terms = [(combinations(defining, 2), anti), (combinations_with_replacement(defining, 2), -sym)]
    for tuples, coefficient in terms:
        for weights in tuples:
            residual[tuple(map(sum, zip(*weights)))] += coefficient
    if level != 1:
        ordered = Counter(tuple(map(sum, zip(first, second))) for first, second in product(defining, repeat=2))
        for weight in defining:
            ordered[tuple(2*entry for entry in weight)] -= level
        assert all(ordered[key] == 2*residual[key] for key in ordered.keys() | residual.keys())
    residual.subtract(3 * family)
    assert all(residual[conjugate([weight])[0]] == count for weight, count in residual.items())
    assert cost == {1:36, 9:322, 11:482}[level] < 11 * rank
    result = dict(n=rank, K=level, F=cost, limit=11*rank, net_families=3, cubic=0)
    if level == 9:
        scalar = Fraction(2*rank, 4) + Fraction(rank-2, 2)
        assert scalar == 35 and cost + scalar == 357 < 11 * rank
        result.update(H=int(scalar), total=int(cost+scalar), stabilizer=stabilizer([weight[-1] for weight in defining]))
    print(f'SU({rank}): K={level}, full chirality OK, fermion cost={cost}, slack={11 * rank - cost}')
    return result


def stabilizer(charges):
    widths = [3]*9 + [2] + [1]*7
    adjoint = diag(*(block*eye(width) for block, width in enumerate(widths)))
    adjoint = 36*adjoint - adjoint.trace()*eye(36)
    form = zeros(36)
    for first, second in product(range(6), range(6,9)):
        for offset in range(3):
            form[3*first+offset,3*second+offset] = 1
    form[27,28] = 1
    for first, second in product(range(29,34), range(34,36)):
        form[first,second] = 1
    form -= form.T
    def flatten(matrix):
        return matrix.reshape(1296,1)
    sectors = {}
    for sign in (-1,1):
        columns = []
        for row in range(36):
            for col in range(row + (sign == -1),36):
                if adjoint[row,row] != adjoint[col,col]:
                    continue
                generator = SparseMatrix(36,36,{(row,col):1,(col,row):sign})
                action = generator*form
                columns.append(flatten(action-action.T).col_join(Matrix([generator.trace()])))
        rank = SparseMatrix(Matrix.hstack(*columns)).rank()
        values = (len(columns), rank, len(columns)-rank)
        assert values == ((28,24,4) if sign == -1 else (64,56,8))
        sectors['real_skew' if sign == -1 else 'imaginary_symmetric'] = dict(zip(('variables','rank','nullity'), values))
    assert charges == [1]*18 + [-1]*9 + [0]*2 + [-3]*5 + [3]*2
    expected = [diag(*charges)]
    for width in (3,2):
        for row, col in product(range(width), repeat=2):
            if row == col == width-1:
                continue
            basis = zeros(width)
            basis[row,col] = 1
            if row == col:
                basis[-1,-1] = -1
            expected.append(diag(*([basis]*6+[-basis.T]*3+[zeros(9)])) if width == 3 else diag(zeros(27),basis,zeros(7)))
    for generator in expected:
        assert generator.trace() == 0 and generator*adjoint == adjoint*generator
        assert generator*form + form*generator.T == zeros(36)
    dimension = sum(data['nullity'] for data in sectors.values())
    assert dimension == Matrix.hstack(*map(flatten, expected)).rank() == 12
    return dict(sectors=sectors, basis_rank=dimension, six_Y=charges)


def symbolic_bounds():
    size = symbols('n')

    def positive(expression, start, strict=True):
        polynomial = Poly(expression.subs(size, size + start), size)
        assert all(value >= 0 for value in polynomial.all_coeffs())
        assert not strict or polynomial.eval(0) > 0

    def choose(height):
        distance = size - height if height.has(size) else height
        return binomial(size, int(distance)).expand(func=True)

    def dimension(columns):
        ordered = sorted(columns, key=lambda height: int(height.subs(size, 13)), reverse=True)
        return factor(Matrix(len(ordered), len(ordered),
                             lambda row, col: choose(ordered[row] - row + col)).det())

    cases = [((1,1,1), (size+2)*(size+3)/2), ((1,1,size-1), (3*size**2+5*size-2)/2),
             ((1,2), size**2-3), ((1,size-2), (3*size**2-5*size-2)/2),
             ((2,2), size*(size**2-4)/3), ((2,size-2), size**2*(size-3))]
    records = []
    for heights, expected in cases:
        columns = [size*0 + height for height in heights]
        dim = dimension(columns)
        casimir = sum(height*(size-height) for height in columns)
        casimir += sum(min(first, second, key=lambda height: height.subs(size, 13)) - first*second/size
                       for first, second in product(columns, repeat=2))
        assert factor(dim*casimir/(size**2-1) - expected) == 0
        start = 27 if heights == (1,1,1) else 13
        positive(expected-11*size, start)
        records.append(dict(columns=list(map(str, heights)), dimension=str(dim), index=str(expected), excluded_from=start))
    lower = size*(size-1)*(size-2)*(size+1)/8
    positive(lower-11*size**2, 13)
    for other in (1,2,3,size-3,size-2,size-1):
        positive(dimension([0*size+3, 0*size+other])-lower, 13, False)
    positive((size-2)*(size-3)*(size-4)/6-11*size, 13)
    positive((size-2)*(size-3)/2-11*size, 27)
    return dict(minimal=records, height_three_minimum=str(lower), height_three_pairs_checked=6)


def scalar_limits():
    cases = []
    for rank in (43, 44, 45):
        minimum = abs(rank-44) + 11*rank - 2
        slack = 11*rank - minimum
        vectors = 2*slack - 1
        assert Fraction(rank-2, 4) > slack and (rank-vectors)**2-1 > 12
        cases.append(dict(n=rank, minimum_F=minimum, strict_H_limit=slack, max_vectors=vectors))
    assert [case['max_vectors'] for case in cases] == [1, 3, 1]
    return cases


def main():
    if not __debug__:
        raise SystemExit('Assertions required')
    rows = cores()
    certificate = dict(bounds=symbolic_bounds(), core_fields=['dimension','K','u','v','blocks'],
                       cores=rows, core_count=len(rows), below_13=sum(row[0]<13 for row in rows),
                       screen=screen(rows), scalar_limits_K11=scalar_limits(),
                       witnesses=[witness(level) for level in (1,9,11)])
    output = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(certificate, indent=2, sort_keys=True)+'\n', encoding='utf-8')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
