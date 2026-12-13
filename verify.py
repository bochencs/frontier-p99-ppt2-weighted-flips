"""Exact finite checks for the constructions in Proof.md. No external inputs."""

from fractions import Fraction as Q
from itertools import product


def check(condition, label):
    if not condition:
        raise ValueError(label)


def zeros(size):
    return [[0] * size for row in range(size)]


def identity(size):
    return [[int(row == col) for col in range(size)] for row in range(size)]


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def outer(left, right):
    return [[first * second for second in right] for first in left]


def add(matrix, other, scale=1):
    for row, values in enumerate(other):
        for col, value in enumerate(values):
            if value:
                matrix[row][col] += scale * value


def psd(matrix, label):
    check(matrix == transpose(matrix), label + ': symmetry')
    rows = [{col: value for col, value in enumerate(row) if col >= index and value}
            for index, row in enumerate(matrix)]
    for index, row in enumerate(rows):
        pivot = row.pop(index, 0)
        check(pivot > 0 or (not pivot and not row), label + ': pivot ' + str(index))
        if not pivot:
            continue
        for first, value in row.items():
            factor = Q(value, pivot)
            for second, entry in row.items():
                if second >= first:
                    updated = rows[first].get(second, 0) - factor * entry
                    if updated:
                        rows[first][second] = updated
                    else:
                        rows[first].pop(second, None)


def channel(matrix, dim, out):
    partial = zeros(dim * out)
    for first, second in product(range(dim), repeat=2):
        left, right = first * out, second * out
        check(sum(matrix[left + pos][right + pos] for pos in range(out)) ==
              int(first == second), 'trace preservation')
        for row, col in product(range(out), repeat=2):
            partial[left + row][right + col] = matrix[left + col][right + row]
    psd(matrix, 'CP')
    psd(partial, 'PPT')


def link(first, second, dim):
    result = zeros(dim ** 2)
    blocks = [[[(row, col, second[mid * dim + row][other * dim + col])
                for row, col in product(range(dim), repeat=2)
                if second[mid * dim + row][other * dim + col]]
               for other in range(dim)] for mid in range(dim)]
    for left, right in product(range(dim ** 2), repeat=2):
        if first[left][right]:
            source, mid = divmod(left, dim)
            target, other = divmod(right, dim)
            for row, col, entry in blocks[mid][other]:
                result[source * dim + row][target * dim + col] += first[left][right] * entry
    return result


def dual(witness, choi, dim):
    lifted = zeros(dim ** 3)
    for left, right in product(range(dim ** 2), repeat=2):
        value = witness[left][right]
        if value:
            for pos in range(dim):
                lifted[left * dim + pos][right * dim + pos] += value
                swapped = [(index // dim * dim + pos) * dim + index % dim
                           for index in (left, right)]
                lifted[swapped[0]][swapped[1]] += value
    psd(lifted, 'dual on full tensor product')
    score = sum(value * choi[col][row] for row, values in enumerate(witness)
                for col, value in enumerate(values) if value)
    check(score < 0, 'strict dual separation')
    return score


def extension(choi, dim, out, terms):
    marginals = [zeros(dim * out), zeros(dim * out)]
    for weight, vector in terms:
        check(weight >= 0, 'Gram weight')
        for (source, left, right), value in vector.items():
            for (target, first, second), other in vector.items():
                if right == second:
                    marginals[0][source * out + left][target * out + first] += weight * value * other
                if left == first:
                    marginals[1][source * out + right][target * out + second] += weight * value * other
    check(marginals == [choi, choi], 'both marginals')


def controls():
    omega = [1, 0, 0, 1]
    pure = outer(omega, omega)
    witness = identity(4)
    add(witness, pure, -Q(2, 3))
    check(dual(witness, pure, 2) == -Q(2, 3), 'identity')
    erased = zeros(6)
    add(erased, outer([1, 0, 0, 0, 1, 0], [1, 0, 0, 0, 1, 0]), Q(1, 2))
    erased[2][2] = erased[5][5] = Q(1, 2)
    extension(erased, 2, 3, [(Q(1, 2), {(pos, pos, 2): 1 for pos in range(2)}),
                             (Q(1, 2), {(pos, 2, pos): 1 for pos in range(2)})])


def flip(kernel):
    dim = len(kernel)
    matrix = zeros(dim ** 2)
    for source, target in product(range(dim), repeat=2):
        index = source * dim + target
        matrix[index][index] = 1 if source == target else abs(kernel[source][target])
        if source != target:
            matrix[index][target * dim + source] = kernel[source][target]
    return matrix


def scaled(matrix, factor):
    return [[factor * value for value in row] for row in matrix]


def rotate(matrix, rotation):
    dim = len(rotation)
    result = zeros(dim ** 2)
    for left, right in product(range(dim ** 2), repeat=2):
        if matrix[left][right]:
            source, mid = divmod(left, dim)
            target, other = divmod(right, dim)
            for row, col in product(range(dim), repeat=2):
                result[source * dim + row][target * dim + col] += (
                    matrix[left][right] * rotation[row][mid] * rotation[col][other])
    return result


def separable(kernel, rotation, expected):
    # Specialized for orthogonal reflections where H^T H = I, so the third
    # completion slack of Theorem 1 vanishes identically.
    dim = len(kernel)
    indices = range(dim)
    result = zeros(dim ** 2)
    for source in indices:
        base = source * dim
        remainder = zeros(dim)
        for pos in indices:
            remainder[pos][pos] = rotation[pos][source] ** 2
        for end in indices:
            vec = [kernel[source][mid] * rotation[end][mid] for mid in indices]
            out = [kernel[end][pos] * rotation[pos][source] for pos in indices]
            cost = sum(abs(kernel[source][mid]) * rotation[end][mid] ** 2 for mid in indices)
            slack = zeros(dim)
            for mid in indices:
                slack[mid][mid] = cost * abs(kernel[mid][source])
            add(slack, outer(vec, vec), -1)
            psd(slack, 'input slack')
            add(remainder, outer(out, out), -1)
            result[base + end][base + end] += cost
            for row, col in product(indices, repeat=2):
                result[base + row][base + col] += out[row] * out[col]
                result[row * dim + end][col * dim + end] += vec[row] * vec[col]
                result[base + row][col * dim + end] += out[row] * vec[col]
                result[col * dim + end][base + row] += out[row] * vec[col]
            for row, col in product(indices, repeat=2):
                if cost:
                    entry = Q(vec[row] * vec[col] + slack[row][col], cost)
                else:
                    check(not any(vec), 'zero cost')
                    entry = int(row == col) * abs(kernel[row][source])
                if entry:
                    for first, second in product(indices, repeat=2):
                        result[row * dim + first][col * dim + second] += entry * out[first] * out[second]
        psd(remainder, 'output slack')
        for row, col in product(indices, repeat=2):
            result[base + row][base + col] += remainder[row][col]
            for mid in indices:
                result[mid * dim + row][mid * dim + col] += abs(kernel[mid][source]) * remainder[row][col]
    result = scaled(result, Q(1, 2))
    for source, mid, end, pos in product(indices, repeat=4):
        mass = int(source == mid) + abs(kernel[source][mid])
        result[source * dim + pos][source * dim + pos] += (
            mass * rotation[end][mid] ** 2 * abs(kernel[end][pos]))
    check(result == expected, 'separable expansion')


def main():
    controls()
    print('Identity dual and half-erasure extension: OK')
    dim = 12
    kernel = zeros(dim)
    for row, col in product(range(6), repeat=2):
        kernel[row][col + 6] = kernel[col + 6][row] = int(row == col) - Q(1, 3)
    raw = flip(kernel)
    base = scaled(raw, Q(3, 10))
    channel(base, dim, dim)
    witness = identity(dim ** 2)
    terms = []
    for row, col in product(range(dim), repeat=2):
        index = row * dim + col
        if row == col:
            witness[index][index] = Q(9, 20)
        elif kernel[row][col]:
            sign = 1 if kernel[row][col] > 0 else -1
            witness[index][index] = Q(4, 5)
            witness[index][col * dim + row] = -sign
            terms.append((abs(kernel[row][col]) / 7, {(row, row, col): 1,
                          (row, col, row): 1, (col, row, row): sign}))
    score = dual(witness, base, dim)
    check(score == -Q(3, 50), 'individual score')
    print('Individual PPT channel dual:', score)
    boundary = scaled(flip(scaled(kernel, Q(6, 7))), Q(1, 3))
    channel(boundary, dim, dim)
    extension(boundary, dim, dim, terms)
    print('Sharp boundary extension: OK')
    rotation = [[int(row == col) - Q(int(row // 6 == col // 6), 3)
                 for col in range(dim)] for row in range(dim)]
    first = rotate(base, rotation)
    channel(first, dim, dim)
    composed = link(first, base, dim)
    channel(composed, dim, dim)
    separable(kernel, rotation, scaled(composed, Q(100, 9)))
    print('Rotated composition CP, TP, PPT and separable: OK')


if __name__ == '__main__':
    main()
