"""Check prefix decisions, the centered digit table and the finite matching model."""

from itertools import product


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def prefix_table():
    targets = words = branches = ties = 0
    for b, length in ((8, 3), (16, 2), (64, 1)):
        # Keep every tail over the same denominator as its target.
        values = {(a, d) for d in (3, 5, 7, 11, 13) for a in range(1, d)}
        values.update((a, b) for a in range(b+1))
        values.update((a, b**length) for a in (1, 2, b**length-1))
        for num, den in sorted(values):
            true, tails, prefix = [], [num], 0
            targets += 1
            for i in range(length):
                digit = max(0, (b*tails[-1]-1)//den)
                nxt = b*tails[-1] - den*digit
                true.append(digit)
                tails.append(nxt)
                prefix = b*prefix + digit
                require(0 <= digit < b and 0 <= nxt <= den, "tail range")
                require(num == 0 or nxt > 0, "terminating positive expansion")
                require(prefix == 0 or prefix*den < num*b**(i+1), "true prefix")
            for trial in product(range(b), repeat=length):
                words += 1
                follows = True
                word = cumulative = 0
                for i, digit in enumerate(trial):
                    branches += 1
                    word = b*word + digit
                    agrees = follows and digit == true[i]
                    excessive = follows and digit > true[i]
                    before = tails[i] if follows else den
                    after = tails[i+1] if agrees else den
                    z = digit*den + after - b*before
                    if not follows:
                        expected = (digit+1-b)*den
                    elif agrees:
                        expected = 0
                    else:
                        expected = (digit+1-true[i])*den - tails[i+1]
                    require(z == expected and abs(z) <= b*den, "centered digit")
                    if excessive:
                        require(word and word*den >= num*b**(i+1), "accepted excess")
                        ties += word*den == num*b**(i+1)
                    require(z*b*den + z*z <= 2*(b*den)**2*excessive, "quadratic bound")
                    cumulative = b*cumulative + z
                    require(cumulative == den*word+after-num*b**(i+1), "prefix sum")
                    follows = agrees
    require(ties > 0, "no strict endpoints")
    print(f"Digit table: {targets} target representations, {words} words, {branches} entries")
    print(f"Negative control: a weak upper cut would admit {ties} first excesses")


def flip(n, parity, size):
    return (n + (1 if n % 2 == parity else -1)) % size


def bit(n, size, mass):
    return (n+1)*mass//size - n*mass//size


def flow(n, parity, size, mass):
    if n % 2 == parity:
        return ((n+1)*mass) % size
    return -(n*mass % size)


def check_angle(u, size):
    # For a positive edge flow, the diagonal numerators are x,y and
    # the off-diagonal numerator is +/-sqrt(x*y), all over 2*size.
    # A zero flow instead gives three zero projections.
    if u == 0:
        return
    x, y = size+u, size-u
    require(x > 0 and y > 0, "angle range")
    require(x*x + x*y == 2*size*x and y*y + x*y == 2*size*y, "idempotence")
    require(x+y == 2*size, "off-diagonal multiplier")
    require(x-size == u and y-size == -u, "difference from mask")


def conjugated_row(n, parity, size, mass, swap_size, wrong_parity=False):
    """Child data lifted into two halves, then conjugated by a swap.

    Each row encodes both angle projections and the mask. On an active
    pair the mask is identity. The tuple gives the partner column, diagonal
    numerator and squared off-diagonal numerator, whose sign is fixed by
    which projection is used. All denominators before squaring are 2*size.
    """
    def swap(vertex):
        block, j = divmod(vertex, swap_size)
        return block*swap_size + flip(j, parity ^ wrong_parity, swap_size)

    block, j = divmod(swap(n), size)
    u = flow(j, parity, size, mass)
    if u == 0:
        return None
    partner = block*size + flip(j, parity, size)
    return swap(partner), size+u, size*size-u*u


def grade(b, digit, size, mass, child):
    half = size//2
    require(size % 2 == 0 and 0 <= mass < size, "parent grade")
    require(child is None or half % 2 == 0, "odd child")
    c = child or 0
    require(b*mass == digit*size + 2*c, "scalar recursion")
    carry = []
    for n in range(size):
        u = ((n+1)*mass) % size
        check_angle(u, size)
        q, rem = divmod(b*u, size)
        require(0 <= q < b and rem == 2*(((n+1)*c) % half), "edge carry")
        carry.append(q)
    require(carry[-1] == 0, "nonzero wrap")
    for n in range(size):
        source, lifted = bit(n, size, mass), bit(n % half, half, c)
        require(source in (0, 1) and lifted in (0, 1), "nonbinary increments")
        readout = source*size
        correction = 0
        for r in (0, 1):
            other = flip(n, r, size)
            require(flip(other, r, size) == n, "matching involution")
            u = flow(n, r, size, mass)
            require(u == -flow(other, r, size, mass), "matching sign")
            readout += u
            lifted_u = 0
            if child is not None:
                lifted_u = 2*flow(n % half, r, half, c)
                require(conjugated_row(n, r, half, c, size) ==
                        conjugated_row(n, r, half, c, half), "lifted conjugation")
            j = n if n % 2 == r else other
            # Evaluate the threshold projections at the source, then swap.
            count = sum(carry[j] >= level for level in range(1, b))
            signed = count if n == j else -count
            require(b*u-lifted_u == signed*size, "angle and threshold sum")
            correction += signed
        require(readout == mass, "nonscalar readout")
        require(b*source-digit-lifted+correction == 0, "carry atom")


def matchings():
    prefixes = grades = vertices = 0
    families = [(8, range(8), 1), (8, range(8), 2), (16, range(16), 2),
                (8, (0, 1, 4, 7), 3)]
    for b, digits, length in families:
        for word in product(digits, repeat=length):
            prefixes += 1
            size = b**length
            mass = sum(a*b**(length-i-1) for i, a in enumerate(word))
            for i, digit in enumerate(word):
                child, rem = divmod(b*mass-digit*size, 2)
                last = i+1 == length
                require(rem == 0 and (not last or child == 0), "child mass")
                grade(b, digit, size, mass, None if last else child)
                grades += 1
                vertices += size
                size, mass = size//2, child
    print(f"Matchings: {prefixes} digit words, {grades} grades, {vertices} vertices")
    # Deliberately use the even parent swap with the odd child matching.
    require(conjugated_row(0, 1, 4, 1, 8, wrong_parity=True) !=
            conjugated_row(0, 1, 4, 1, 4), "missing parity control")
    print("Negative control: a wrong matching parity breaks lifted conjugation")


if __name__ == "__main__":
    prefix_table()
    matchings()
