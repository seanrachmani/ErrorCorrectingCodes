"""Two shared tools: Gaussian elimination and exact polynomial division."""


def solve(matrix, rhs, q, nonzero=False):
    """Solve A*x = rhs modulo prime q. Return None for no solution.

    nonzero=True is for the homogeneous Sudan system (rhs is all zero).
    We set one free variable to 1 to avoid the all-zero answer.
    """
    rows = []
    for row, value in zip(matrix, rhs):
        rows.append([entry % q for entry in row] + [value % q])

    width = len(matrix[0])
    pivots = []
    for col in range(width):
        top = len(pivots)
        # Find a row whose entry in this column is invertible.
        pivot = None
        for i in range(top, len(rows)):
            if rows[i][col] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[top], rows[pivot] = rows[pivot], rows[top]

        # Scale the pivot to 1, then clear this column in all other rows.
        inverse = pow(rows[top][col], -1, q)
        rows[top] = [(x * inverse) % q for x in rows[top]]
        for i in range(len(rows)):
            factor = rows[i][col]
            if i != top and factor != 0:
                for j in range(col, width + 1):
                    rows[i][j] = (rows[i][j] - factor * rows[top][j]) % q
        pivots.append(col)

    for row in rows:
        if not any(row[:-1]) and row[-1] != 0:  # 0 = a nonzero constant
            return None

    answer = [0] * width
    free = [j for j in range(width) if j not in pivots]
    if nonzero:
        if not free:
            return None
        answer[free[0]] = 1
    for i, col in enumerate(pivots):
        value = rows[i][-1]
        for j in free:
            value -= rows[i][j] * answer[j]
        answer[col] = value % q
    return answer


def divide_exact(numerator, divisor, q):
    """Long division by monic E. Keep zeros so the message has length k."""
    remainder = numerator.copy()
    degree = len(divisor) - 1
    quotient = [0] * (len(numerator) - degree)
    for i in reversed(range(len(quotient))):
        # The highest remaining coefficient is the next quotient coefficient.
        quotient[i] = remainder[i + degree]
        for j, coefficient in enumerate(divisor):
            remainder[i + j] = (remainder[i + j] - quotient[i] * coefficient) % q
    if any(remainder):
        return None
    return quotient
